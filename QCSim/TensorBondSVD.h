#pragma once

#include "ThreeSiteTensor.h"

#include <Eigen/LU>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

#ifdef QCSIM_USE_LAPACKE
#include <stdexcept>

// Netlib's C interface permits C++ callers to specify its compatible complex types.
#ifndef lapack_complex_double
#define lapack_complex_double std::complex<double>
#endif
#ifndef lapack_complex_float
#define lapack_complex_float std::complex<float>
#endif
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4190) // LAPACKE also declares C functions returning complex values.
#endif
#include <lapacke.h>
#ifdef _MSC_VER
#pragma warning(pop)
#endif
#ifdef QCSIM_LAPACKE_OPENBLAS
extern "C" int openblas_get_num_threads();
#endif
#endif

namespace QC
{
namespace TensorNetworks
{
namespace detail
{
// The QR step of a rectangular SVD can underflow when it squares a weak
// column. Balance the columns only during QR, then restore their physical
// scales on the triangular factor before computing the singular values.
class ScaledBondQR
{
  public:
    const Eigen::MatrixXcd &Reduce(const Eigen::MatrixXcd &input, double limit)
    {
        const bool wide = input.rows() < input.cols();
        if (input.rows() == input.cols() ||
            !(wide ? NeedsScaling(input.transpose(), limit) : NeedsScaling(input, limit)))
            return input;

        Eigen::MatrixXcd tall;
        if (wide)
            tall = input.adjoint();
        else
            tall = input;
        const Eigen::Index n = tall.cols();
        std::vector<int> powers(n);
        for (Eigen::Index j = 0; j < n; ++j)
        {
            auto column = tall.col(j);
            const double peak = std::max(column.real().cwiseAbs().maxCoeff(), column.imag().cwiseAbs().maxCoeff());
            powers[j] = peak > 0. ? std::ilogb(peak) : 0;
            ThreeSite::ScalePowerOfTwo(column, -powers[j]);
        }
        qr.compute(tall);
        reduced = qr.matrixQR().topRows(n).template triangularView<Eigen::Upper>();
        for (Eigen::Index j = 0; j < n; ++j)
        {
            auto column = reduced.col(j);
            ThreeSite::ScalePowerOfTwo(column, powers[j]);
        }
        if (wide)
            reduced.adjointInPlace();
        return reduced;
    }

    // For wide inputs the reduction acted on the right. Lift V back into
    // the original basis, using caller storage that outlives the factorization.
    const Eigen::MatrixXcd &RightVectors(const Eigen::MatrixXcd &vectors, Eigen::Index cols,
                                         Eigen::MatrixXcd &basis) const
    {
        if (vectors.rows() == cols)
            return vectors;
        basis = Eigen::MatrixXcd::Zero(cols, vectors.cols());
        basis.topRows(vectors.rows()) = vectors;
        basis.applyOnTheLeft(qr.householderQ());
        return basis;
    }

  private:
    template <class Matrix> static bool NeedsScaling(const Matrix &tall, double limit)
    {
        for (Eigen::Index j = 0; j < tall.cols(); ++j)
        {
            double peak = 0.;
            for (Eigen::Index i = 0; i < tall.rows() && peak <= limit; ++i)
            {
                const auto z = tall(i, j);
                peak = std::max({peak, std::abs(z.real()), std::abs(z.imag())});
            }
            if (peak > 0. && peak <= limit)
                return true;
        }
        return false;
    }

    Eigen::HouseholderQR<Eigen::MatrixXcd> qr;
    Eigen::MatrixXcd reduced;
};
} // namespace detail

// Numerical rank limits which directions may survive. Their budget still
// includes every singular value within the structural extent, including
// the tail already filtered out. Match MakeTensorCut's normalization and
// summation order so a reported loss at the threshold keeps the direction.
inline Eigen::Index RankWithinDiscardedWeight(const Eigen::VectorXd &values, Eigen::Index supported, double cutoff,
                                              Eigen::Index extent)
{
    extent = std::min(extent, values.size());
    Eigen::Index kept = std::min(supported, extent);
    if (kept <= 1 || cutoff == 0. || !(values[0] > 0.))
        return kept;
    const auto weight = [&](Eigen::Index i) {
        const double ratio = values[i] / values[0];
        return ratio * ratio;
    };
    double discarded = 0.;
    for (Eigen::Index i = extent; i > kept;)
        discarded += weight(--i);
    double total = discarded;
    for (Eigen::Index i = kept; i > 0;)
        total += weight(--i);
    while (kept > 1)
    {
        const double candidate = discarded + weight(kept - 1);
        if (candidate / total >= cutoff)
            break;
        discarded = candidate;
        --kept;
    }
    return kept;
}

// A global cutoff can erase a weak physical row even when all its entries are
// accurate. Verify independence at the local scale before raising the rank.
// Balance a scratch copy only. The original singular vectors, spectrum and
// user cutoff remain in the physical metric. Pass a finite bound only when
// support above it cannot affect rank reporting or threshold selection.
inline Eigen::Index SupportedRank(const Eigen::MatrixXcd &input, const Eigen::VectorXd &values, Eigen::Index rank,
                                  Eigen::Index bound = std::numeric_limits<Eigen::Index>::max())
{
    if (rank >= values.size() || !(values[rank] > 0.) || rank > bound)
        return rank;

    // Test the weaker rows and columns first. Ordinary dense, rank-deficient
    // matrices need no additional factorization or matrix-sized allocation.
    const auto magnitude = [](const std::complex<double> &z) {
        return std::max(std::abs(z.real()), std::abs(z.imag()));
    };
    const auto largest = input.unaryExpr(magnitude).maxCoeff();
    if (!(largest > 0.))
        return rank;
    const double limit = largest * (std::numeric_limits<double>::epsilon() * values.size() * 4.);
    const auto weak = [limit, &magnitude](const auto &matrix) {
        for (Eigen::Index j = 0; j < matrix.cols(); ++j)
        {
            double peak = 0.;
            for (Eigen::Index i = 0; i < matrix.rows() && peak <= limit; ++i)
                peak = std::max(peak, magnitude(matrix(i, j)));
            if (peak > 0. && peak <= limit)
                return true;
        }
        return false;
    };
    if (!weak(input) && !weak(input.transpose()))
        return rank;

    Eigen::MatrixXcd scaled = input;
    const auto balance = [&magnitude](auto line) {
        const double peak = line.unaryExpr(magnitude).maxCoeff();
        if (peak > 0.)
        {
            const int shift = -std::ilogb(peak);
            for (Eigen::Index i = 0; i < line.size(); ++i)
                line[i] = {std::scalbn(line[i].real(), shift), std::scalbn(line[i].imag(), shift)};
        }
    };
    for (Eigen::Index i = 0; i < scaled.rows(); ++i)
        balance(scaled.row(i));
    for (Eigen::Index j = 0; j < scaled.cols(); ++j)
        balance(scaled.col(j));

    // Demand well resolved pivots after balancing. In particular, do not
    // restore cancellation noise in nearly dependent rows of comparable size.
    Eigen::FullPivLU<Eigen::MatrixXcd> lu(scaled);
    // Reserve a quarter of the significand for roundoff on the balanced
    // matrix. A sqrt(epsilon) threshold loses resolved weak rotations.
    const double eps = std::numeric_limits<double>::epsilon();
    lu.setThreshold(std::sqrt(eps * std::sqrt(eps)));
    if (lu.rank() <= rank)
        return rank;
    // Balancing cannot tell us where an independent direction occurs in
    // the original spectrum. Cancellation noise can precede a still weaker
    // isolated block. Preserve the positive tail before applying user limits.
    while (rank < values.size() && values[rank] > 0.)
        ++rank;
    return rank;
}
#ifdef QCSIM_USE_LAPACKE
// GESDD returns both thin factors. The Hastings update needs only V; local matrices
// are released after each split so a large intermediate bond does not pin their storage.
class TensorBondSVD
{
  public:
    template <class Derived> static bool UseLapack(const Eigen::MatrixBase<Derived> &matrix, bool allowThreads)
    {
        // A library can run its own worker pool outside the OpenMP guard. Never change
        // its process-wide thread count while other simulators may be executing.
#ifdef QCSIM_LAPACKE_SINGLE_THREADED
        return true;
#elif defined(QCSIM_LAPACKE_OPENBLAS)
        const int workers = openblas_get_num_threads();
        // OpenBLAS starts parallel work even on modest splits. A large pool can
        // cost more than the decomposition on both Windows and Linux.
        const bool smallSplit = std::max(matrix.rows(), matrix.cols()) <= 32;
        return workers == 1 || (allowThreads && (workers <= 4 || smallSplit));
#else
        return allowThreads;
#endif
    }

    void compute(const Eigen::MatrixXcd &matrix, bool allowThreads)
    {
        useLapack = UseLapack(matrix, allowThreads);
        if (!useLapack)
        {
            eigen.compute(matrix);
            return;
        }
        if (matrix.rows() > std::numeric_limits<lapack_int>::max() ||
            matrix.cols() > std::numeric_limits<lapack_int>::max())
            throw std::length_error("Tensor bond matrix exceeds the LAPACK index range");
        const auto rows = static_cast<lapack_int>(matrix.rows());
        const auto cols = static_cast<lapack_int>(matrix.cols());
        const auto size = std::min(rows, cols);
        Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor> input(matrix),
            left(rows, size), rightAdjoint(size, cols);
        values.resize(size);
        if (!input.allFinite())
        {
            status = Eigen::InvalidInput;
            return;
        }
        const auto result =
            LAPACKE_zgesdd(LAPACK_COL_MAJOR, 'S', rows, cols, reinterpret_cast<lapack_complex_double *>(input.data()),
                           rows, values.data(), reinterpret_cast<lapack_complex_double *>(left.data()), rows,
                           reinterpret_cast<lapack_complex_double *>(rightAdjoint.data()), size);
        if (result != 0 || !values.allFinite())
        {
            status = result > 0 ? Eigen::NoConvergence : Eigen::InvalidInput;
            return;
        }
        right = rightAdjoint.adjoint();
        status = Eigen::Success;
    }

    Eigen::ComputationInfo info() const
    {
        return useLapack ? status : eigen.info();
    }

    const Eigen::MatrixXcd &matrixV() const
    {
        return useLapack ? right : eigen.matrixV();
    }

    const Eigen::VectorXd &singularValues() const
    {
        return useLapack ? values : eigen.singularValues();
    }

    Eigen::Index nonzeroSingularValues() const
    {
        // GESDD provides the full spectrum. The MPO's scale-aware rank check trims its zero tail.
        return useLapack ? values.size() : eigen.nonzeroSingularValues();
    }

    double threshold() const
    {
        return useLapack ? values.size() * std::numeric_limits<double>::epsilon() : eigen.threshold();
    }

    // Match Eigen's SVDBase::rank(), including its absolute floor for subnormal input.
    Eigen::Index rank() const
    {
        if (!useLapack)
            return eigen.rank();
        if (values.size() == 0)
            return 0;
        const double cutoff = std::max(values[0] * threshold(), std::numeric_limits<double>::min());
        auto count = values.size();
        while (count > 0 && values[count - 1] < cutoff)
            --count;
        return count;
    }

  private:
    bool useLapack = false;
    Eigen::BDCSVD<Eigen::MatrixXcd, Eigen::ComputeThinV> eigen;
    Eigen::VectorXd values;
    Eigen::MatrixXcd right;
    Eigen::ComputationInfo status = Eigen::InvalidInput;
};
#else
using TensorBondSVD = Eigen::BDCSVD<Eigen::MatrixXcd, Eigen::ComputeThinV>;
#endif

inline void ComputeTensorBondSVD(TensorBondSVD &solver, const Eigen::MatrixXcd &matrix, bool allowThreads)
{
#ifdef QCSIM_USE_LAPACKE
    solver.compute(matrix, allowThreads);
#else
    (void)allowThreads;
    solver.compute(matrix);
#endif
}
} // namespace TensorNetworks
} // namespace QC
