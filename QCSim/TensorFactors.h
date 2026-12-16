#pragma once

#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>

namespace QC::TensorNetworks::detail
{
// These routines operate on small, validated logical matrices in little-endian wire order.
// Never drop a coupling based on its magnitude. A later filter can amplify it.
inline bool DropSpectator(const Eigen::MatrixXcd &matrix, int bit, Eigen::MatrixXcd *reduced, int localDim = 2)
{
    const int dim = static_cast<int>(matrix.rows());
    const int stride = localDim == 2 ? 1 << bit : (bit == 0 ? 1 : localDim);
    const auto at = [&](int row, int col) { return matrix(row, col); };
    if (at(0, 0) != at(stride, stride) || at(0, stride) != 0. || at(stride, 0) != 0.)
        return false;
    const auto insertZero = [&](int i) { return (i / stride) * stride * localDim + i % stride; };
    const int reducedDim = dim / localDim;
    for (int col = 0; col < reducedDim; ++col)
        for (int row = 0; row < reducedDim; ++row)
        {
            const int r = insertZero(row), c = insertZero(col);
            const auto z = at(r, c);
            for (int b = 0; b < localDim; ++b)
                for (int a = 0; a < localDim; ++a)
                    if (at(r + stride * a, c + stride * b) != (a == b ? z : std::complex<double>{}))
                        return false;
        }
    if (reduced)
    {
        reduced->resize(reducedDim, reducedDim);
        for (int col = 0; col < reducedDim; ++col)
            for (int row = 0; row < reducedDim; ++row)
            {
                const auto z = at(insertZero(row), insertZero(col));
                (*reduced)(row, col) = z;
            }
    }
    return true;
}

// The one-hot columns determine the wiring. Check the entire matrix so that
// controlled operations cannot be mistaken for pure exchanges of labels.
inline bool ClassifyWirePermutation(const Eigen::MatrixXcd &matrix, int *outputFromInput)
{
    const int n = matrix.rows() == 4 ? 2 : 3;
    const int dim = 1 << n;
    const auto at = [&](int row, int col) { return matrix(row, col); };
    const auto z = at(0, 0);
    if (z == 0. || at(dim - 1, dim - 1) != z || !std::isfinite(z.real()) || !std::isfinite(z.imag()))
        return false;
    unsigned used = 0;
    for (int out = 0; out < n; ++out)
    {
        int in = 0;
        while (in < n && at(1 << out, 1 << in) != z)
            ++in;
        if (in == n || (used & (1u << in)))
            return false;
        outputFromInput[out] = in;
        used |= 1u << in;
    }
    for (int col = 0; col < dim; ++col)
    {
        int dest = 0;
        for (int out = 0; out < n; ++out)
            dest |= ((col >> outputFromInput[out]) & 1) << out;
        for (int row = 0; row < dim; ++row)
            if (at(row, col) != (row == dest ? z : std::complex<double>{}))
                return false;
    }
    return true;
}

// Recover local unitary factors from slices through the largest coefficient.
// Refuse ambiguous reconstructions. The ordinary split handles those matrices.
inline bool ExactLocalProduct(const Eigen::MatrixXcd &matrix, Eigen::MatrixXcd local[3])
{
    const int n = matrix.rows() == 4 ? 2 : 3;
    const int dim = 1 << n;
    const auto at = [&](int row, int col) { return matrix(row, col); };
    int pivot = 0;
    double peak = 0.;
    for (int r = 0; r < dim; ++r)
    {
        const auto entry = at(r, 0);
        if (std::abs(entry.real()) > 2. || std::abs(entry.imag()) > 2.)
            return false;
        const double weight = std::norm(entry);
        if (weight > peak)
        {
            peak = weight;
            pivot = r;
        }
    }
    if (!(peak >= 0.0625 && peak <= 1. + 32. * std::numeric_limits<double>::epsilon()))
        return false;
    // In a local product, toggling one input cannot change the other output factors.
    bool monomial = peak >= 1. - 32. * std::numeric_limits<double>::epsilon();
    for (int q = 0; q < n; ++q)
    {
        const int bit = 1 << q;
        if (at(pivot, bit) == 0. && at(pivot ^ bit, bit) == 0.)
            return false;
        monomial = monomial && at(pivot ^ bit, 0) == 0. && at(pivot, bit) == 0.;
    }
    std::complex<double> f[3][4];
    auto remaining = at(pivot, 0);
    for (int q = 0; q < n; ++q)
    {
        const int bit = 1 << q, r = pivot & ~bit;
        const double length = std::sqrt(std::norm(at(r, 0)) + std::norm(at(r | bit, 0)));
        if (!(length > 0.))
            return false;
        for (int i = 0; i < 4; ++i)
        {
            const auto v = at(r | ((i & 1) << q), (i >> 1) << q);
            if (std::abs(v.real()) > 2. || std::abs(v.imag()) > 2.)
                return false;
            // A monomial product can keep its common phase on the last
            // wire. Repeated division of the phase can spoil an otherwise
            // exact reconstruction. Verify every matrix entry below.
            if (monomial)
                f[q][i] = q + 1 == n ? v : v == at(pivot, 0) ? 1. : v / at(pivot, 0);
            else
                f[q][i] = q + 1 < n ? v / length : v / at(pivot, 0) * remaining;
        }
        const auto *u = f[q];
        const double tol = 32. * std::numeric_limits<double>::epsilon();
        if (!(std::abs(std::norm(u[0]) + std::norm(u[1]) - 1.) <= tol &&
              std::abs(std::norm(u[2]) + std::norm(u[3]) - 1.) <= tol &&
              std::abs(std::conj(u[0]) * u[2] + std::conj(u[1]) * u[3]) <= tol))
            return false;
        if (!monomial)
            remaining /= u[(pivot >> q) & 1];
    }
    for (int c = 0; c < dim; ++c)
        for (int r = 0; r < dim; ++r)
        {
            std::complex<double> v = 1.;
            for (int q = 0; q < n; ++q)
                v *= f[q][((r >> q) & 1) + 2 * ((c >> q) & 1)];
            if (v != at(r, c))
                return false;
        }
    for (int q = 0; q < n; ++q)
    {
        local[q].resize(2, 2);
        for (int i = 0; i < 4; ++i)
        {
            local[q](i % 2, i / 2) = f[q][i];
        }
    }
    return true;
}

// Extract the positive magnitude of a scaled local unitary. Its
// phase stays in the factors. Require an exact reconstruction even for
// tiny matrix entries. A zero member is allowed but can never be chosen.
inline bool NormalizeLocalProduct(const Eigen::MatrixXcd &matrix, int dim, double &gain, Eigen::MatrixXcd &unit,
                                  bool skipUnitGain = false)
{
    if (matrix.rows() != dim || matrix.cols() != dim)
        return false;
    if (!matrix.allFinite())
        return false;
    double peak = 0.;
    for (int i = 0; i < dim; ++i)
        peak = std::max({peak, std::abs(matrix(i, 0).real()), std::abs(matrix(i, 0).imag())});
    gain = 0.;
    if (!peak)
        return (matrix.array() == std::complex<double>{}).all();
    double length = 0.;
    for (int i = 0; i < dim; ++i)
        length += std::norm(matrix(i, 0) / peak);
    gain = peak * std::sqrt(length);
    if (!std::isfinite(gain) || (skipUnitGain && gain == 1.))
        return false;
    unit.resize(dim, dim);
    for (int i = 0; i < dim * dim; ++i)
    {
        const auto z = matrix.data()[i];
        auto &u = unit.data()[i];
        u = z / gain;
        if (u * gain != z)
            return false;
    }
    return true;
}

// For a product gate the first column is separable with or without a
// common gain. A clear nonzero minor rules out both attempts. Acceptance
// still requires exact reconstruction, including the phase.
inline bool ScaledLocalProduct(const Eigen::MatrixXcd &matrix, Eigen::MatrixXcd local[3], double &gain)
{
    const auto x = matrix(0, 0) * matrix(3, 0), y = matrix(1, 0) * matrix(2, 0);
    const double scale = std::max(std::norm(x), std::norm(y));
    constexpr double tolerance = 64. * std::numeric_limits<double>::epsilon();
    if (scale >= std::numeric_limits<double>::min() && std::norm(x - y) > tolerance * tolerance * scale)
        return false;
    gain = 1.;
    if (ExactLocalProduct(matrix, local))
        return true;
    Eigen::MatrixXcd unit;
    return NormalizeLocalProduct(matrix, static_cast<int>(matrix.rows()), gain, unit, true) && gain &&
           ExactLocalProduct(unit, local);
}

inline bool NormalizePair(const Eigen::MatrixXcd &matrix, double &gain, Eigen::MatrixXcd &unit)
{
    return NormalizeLocalProduct(matrix, 4, gain, unit);
}

// A nonzero two-row minor disproves proportionality. Use this only
// for early rejection. Every accepted family still has to reconstruct
// exactly, including zero members and the other columns.
inline bool IndependentPair(const Eigen::MatrixXcd &a, const Eigen::MatrixXcd &b)
{
    int pivot = 0;
    while (pivot < 4 && a.data()[pivot] == 0. && b.data()[pivot] == 0.)
        ++pivot;
    if (pivot == 4)
        return false;
    for (int i = pivot + 1; i < 8; ++i)
    {
        const auto x = a.data()[pivot] * b.data()[i], y = b.data()[pivot] * a.data()[i];
        if (x != y &&
            std::abs(x - y) > 32. * std::numeric_limits<double>::epsilon() * std::max(std::abs(x), std::abs(y)))
            return true;
    }
    return false;
}

// Given a unitary reference, test a complex scalar multiple without
// mistaking a correlated mixture of different local gates for one map.
inline bool ProportionalPair(const Eigen::MatrixXcd &matrix, const Eigen::MatrixXcd &reference,
                             std::complex<double> &scale)
{
    int pivot = 0;
    for (int i = 1; i < 4; ++i)
        if (std::norm(reference(i, 0)) > std::norm(reference(pivot, 0)))
            pivot = i;
    scale = matrix(pivot, 0) / reference(pivot, 0);
    if (!std::isfinite(scale.real()) || !std::isfinite(scale.imag()))
        return false;
    for (int i = 0; i < 16; ++i)
        if (scale * reference.data()[i] != matrix.data()[i] ||
            (matrix.data()[i] == 0. && scale != 0. && reference.data()[i] != 0.))
            return false;
    return true;
}

// Reshape (ket0, ket1, bra0, bra1) into one local map index per wire.
// A rank-one reshaping has the same two factors at every entry.
inline bool FactorPairMap(const Eigen::MatrixXcd &matrix, Eigen::MatrixXcd &a, Eigen::MatrixXcd &b)
{
    const auto join = [](int i, int j) { return (i & 1) + 2 * (j & 1) + 2 * (i & 2) + 4 * (j & 2); };
    const auto at = [&](int i, int j) { return matrix(join(i & 3, j & 3), join(i >> 2, j >> 2)); };
    int x = 0, y = 0;
    double peak = 0.;
    // A unit-sized pivot already suffices for common permutation maps.
    // Verify the whole outer product below regardless of pivot choice.
    for (int j = 0; j < 16 && peak < 1.; ++j)
        for (int i = 0; i < 16; ++i)
        {
            const auto v = at(i, j);
            const double size = std::max(std::abs(v.real()), std::abs(v.imag()));
            if (size > peak)
            {
                x = i;
                y = j;
                peak = size;
            }
        }
    if (!peak)
        return false;
    a.resize(4, 4);
    b.resize(4, 4);
    const auto exact = [&] {
        for (int j = 0; j < 16; ++j)
        {
            const auto v = b.data()[j];
            // Sparse permutation channels have only four live columns.
            if (v == 0.)
            {
                for (int i = 0; i < 16; ++i)
                    if (at(i, j) != 0.)
                        return false;
                continue;
            }
            for (int i = 0; i < 16; ++i)
            {
                const auto u = a.data()[i];
                if (u * v != at(i, j) || (at(i, j) == 0. && u != 0.))
                    return false;
            }
        }
        return true;
    };
    // Only one orientation may round-trip the pivot division exactly.
    const auto pivot = at(x, y);
    for (bool reverse : {false, true})
    {
        for (int i = 0; i < 16; ++i)
        {
            a.data()[i] = reverse && pivot != 1. ? at(i, y) / pivot : at(i, y);
            b.data()[i] = reverse || pivot == 1. ? at(x, i) : at(x, i) / pivot;
        }
        if (exact())
            return true;
        if (pivot == 1.)
            break;
    }
    // For independent channels, trace out the other output on |0><0|.
    // This also recovers dyadic factors when neither ratio is representable.
    const auto total = (at(0, 0) + at(3, 0)) + (at(0, 3) + at(3, 3));
    if (total == 0. || !std::isfinite(total.real()) || !std::isfinite(total.imag()))
        return false;
    for (int i = 0; i < 16; ++i)
    {
        a.data()[i] = at(i, 0) + at(i, 3);
        b.data()[i] = (at(0, i) + at(3, i)) / total;
    }
    return exact();
}
} // namespace QC::TensorNetworks::detail
