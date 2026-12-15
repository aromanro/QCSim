#pragma once

#include <Eigen/SVD>

#ifdef QCSIM_USE_LAPACKE
#include <algorithm>
#include <complex>
#include <limits>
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
// A weighted partial permutation has one independent singular direction per
// occupied entry, however small. A norm-relative floor can otherwise drop
// a Bell population while retaining both of its coherences. Inspect support
// only if the solver would drop a positive value. Dense inputs exit early.
inline Eigen::Index SupportedRank(const Eigen::MatrixXcd &input, const Eigen::VectorXd &values, Eigen::Index rank)
{
    if (rank >= values.size() || !(values[rank] > 0.))
        return rank;
    Eigen::Index occupied = 0;
    for (Eigen::Index c = 0; c < input.cols(); ++c)
    {
        bool seen = false;
        for (Eigen::Index r = 0; r < input.rows(); ++r)
        {
            if (input(r, c) == 0.)
                continue;
            if (seen)
                return rank;
            seen = true;
            ++occupied;
        }
    }
    for (Eigen::Index r = 0; r < input.rows(); ++r)
    {
        bool seen = false;
        for (Eigen::Index c = 0; c < input.cols(); ++c)
        {
            if (input(r, c) == 0.)
                continue;
            if (seen)
                return rank;
            seen = true;
        }
    }
    while (rank < occupied && values[rank] > 0.)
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
