#pragma once

#include <Eigen/Core>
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
    for (int q = 0; q < n; ++q)
    {
        const int bit = 1 << q;
        if (at(pivot, bit) == 0. && at(pivot ^ bit, bit) == 0.)
            return false;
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
            f[q][i] = q + 1 < n ? v / length : v / at(pivot, 0) * remaining;
        }
        const auto *u = f[q];
        const double tol = 32. * std::numeric_limits<double>::epsilon();
        if (!(std::abs(std::norm(u[0]) + std::norm(u[1]) - 1.) <= tol &&
              std::abs(std::norm(u[2]) + std::norm(u[3]) - 1.) <= tol &&
              std::abs(std::conj(u[0]) * u[2] + std::conj(u[1]) * u[3]) <= tol))
            return false;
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
} // namespace QC::TensorNetworks::detail
