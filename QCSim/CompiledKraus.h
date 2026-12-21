#pragma once

#include "KrausDraw.h"
#include "LocalCliffordRecognition.h"
#include "MPSKraus.h"
#include "TensorFactors.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace QC
{
namespace TensorNetworks
{
class MPSSimulator;
class MPSSimulatorImpl;
} // namespace TensorNetworks

namespace detail
{
class FrameKraus;

inline double KrausMagnitude(std::complex<double> z)
{
    return std::max(std::abs(z.real()), std::abs(z.imag()));
}

inline std::complex<double> KrausScale(std::complex<double> z, int exponent)
{
    return {std::ldexp(z.real(), exponent), std::ldexp(z.imag(), exponent)};
}

// The global scale and phase disappear on normalization. Match the
// remaining phases by exact sign changes and swaps before testing the
// canonical matrix, so a nearby non-Clifford is never rounded to one.
inline std::shared_ptr<const LocalGate> KrausClifford(const Eigen::MatrixXcd &op, KrausWeight *weight = nullptr)
{
    using Complex = std::complex<double>;
    const unsigned d = unsigned(op.rows());
    unsigned support = 0;
    Complex first{};
    for (unsigned r = 0; r < d; ++r)
        if (op(r, 0) != Complex{})
        {
            first = op(r, 0);
            ++support;
        }
    if (!support || (support & (support - 1)))
        return nullptr;
    const double magnitude = 1. / std::sqrt(double(support));
    const Complex rotated(-first.imag(), first.real());
    Eigen::MatrixXcd canonical(d, d);
    for (Eigen::Index i = 0; i < op.size(); ++i)
    {
        const Complex v = op(i);
        if (v == Complex{})
            canonical(i) = 0.;
        else if (v == first || v == -first)
            canonical(i) = v == first ? magnitude : -magnitude;
        else if (v == rotated || v == -rotated)
            canonical(i) = Complex(0., v == rotated ? magnitude : -magnitude);
        else
            return nullptr;
    }
    auto gate = FindCanonicalCliffordOwned(canonical);
    if (gate && weight)
    {
        const int exponent = std::ilogb(KrausMagnitude(first));
        weight->Set(support * std::norm(KrausScale(first, -exponent)), exponent);
    }
    return gate;
}

// A common scalar cancels on normalization. Only use this relative
// test for error accounting, never for the draw or the actual image.
inline bool KrausPreservesBound(const Eigen::MatrixXcd &op)
{
    double largest = 0.;
    for (Eigen::Index i = 0; i < op.size(); ++i)
        largest = std::max(largest, KrausMagnitude(op(i)));
    const int exponent = std::ilogb(largest);
    Eigen::MatrixXcd normalized = op.unaryExpr([exponent](std::complex<double> z) { return KrausScale(z, -exponent); });
    normalized /= std::sqrt(normalized.squaredNorm() / double(op.cols()));
    return Gates::IsUnitaryMatrix(normalized);
}

// Requires disjoint row support and equal, nonzero column weights. For
// X^x Z^z, column c has row c xor x and sign (-1)^(z.c) relative to column
// zero. The first entry carries the overall phase, including Y factors.
inline bool KrausPauli(const Eigen::MatrixXcd &op, LocalPauli &pauli)
{
    using Complex = std::complex<double>;
    const unsigned Dimension = unsigned(op.rows());
    unsigned x = 0;
    while (x < Dimension && op(x, 0) == Complex{})
        ++x;
    if (x == Dimension)
        return false;
    const auto a = op(x, 0);
    unsigned z = 0;
    for (unsigned c = 1; c < Dimension; ++c)
    {
        const auto v = op(x ^ c, c);
        // Columns with one set bit determine z. All remaining
        // columns must agree with the resulting parity.
        if ((c & (c - 1)) == 0 && v == -a)
            z |= c;
        if (v != ((Clifford::detail::Popcount(c & z) & 1U) ? -a : a))
            return false;
    }
    pauli = {uint8_t(x), uint8_t(z)};
    return true;
}

// Test whether every input column selects the same branch. Only compute
// joint populations when the columns disagree. Return size if the threshold
// is too close to a cut to decide with the available precision.
template <unsigned Dimension, class Columns, class Populations>
size_t DrawKrausColumns(const Columns *cumulative, size_t size, bool independent, double random, size_t components,
                        Populations populations)
{
    constexpr double Rounding = 64. * std::numeric_limits<double>::epsilon();
    const auto &total = cumulative[size - 1];
    const double largest = *std::max_element(total.begin(), total.begin() + Dimension);
    // The raw cache holds at most 64 branches. A prepared family can
    // be longer, so include all additions in the cumulative error bound.
    const double margin = std::max(Rounding, double(size) * std::numeric_limits<double>::epsilon() * 4.) * largest;
    for (size_t i = 0; i < size; ++i)
    {
        // If every column crosses the threshold at the same index,
        // so does every nonnegative combination of the columns.
        // This covers correlated Paulis and many no-jump draws.
        const double first = cumulative[i][0] - random * total[0];
        if (independent)
        {
            if (std::abs(first) <= margin)
                return size;
            if (first > 0.)
                return i;
            continue;
        }
        double lower = first, upper = first;
        for (unsigned c = 1; c < Dimension; ++c)
        {
            const double delta = cumulative[i][c] - random * total[c];
            lower = std::min(lower, delta);
            upper = std::max(upper, delta);
        }
        if (lower > margin)
            return i;
        if (upper < -margin)
            continue;

        // Different columns disagree. Allow for absolute rounding
        // in the Pauli expectations, even near a zero sector.
        const auto p = populations();
        for (; i < size; ++i)
        {
            double delta = 0.;
            for (unsigned c = 0; c < Dimension; ++c)
                delta += p[c] * (cumulative[i][c] - random * total[c]);
            if (std::abs(delta) <= margin * (double(components) + 1.))
                return size;
            if (delta > 0.)
                return i;
        }
        break;
    }
    return size;
}

} // namespace detail

// A snapshot of a trajectory channel. Copies share the immutable matrices
// and plans. State, target wires, scratch buffers and RNG stay with the caller.
class CompiledKraus
{
    using Matrix = Eigen::MatrixXcd;
    using Family = std::vector<Matrix>;
    using Columns = std::array<double, 8>;
    using MPSKrausPlan = TensorNetworks::detail::MPSKrausPlan;

  public:
    explicit CompiledKraus(Family operators) : data(std::make_shared<Data>(std::move(operators)))
    {
    }

    unsigned GetNrQubits() const
    {
        return data->arity;
    }

    size_t size() const
    {
        return data->operators.size();
    }

    const Family &Operators() const
    {
        return data->operators;
    }

  private:
    template <class, class> friend class QubitRegister;
    friend class ExtendedStabilizer;
    friend class detail::FrameKraus;
    friend class TensorNetworks::MPSSimulator;
    friend class TensorNetworks::MPSSimulatorImpl;

    void RequireArity(unsigned arity) const
    {
        if (arity != GetNrQubits())
            throw std::invalid_argument("Kraus operators must match their target qubits");
    }

    bool IsRowSparse() const
    {
        return data->sparse;
    }

    bool IsReal() const
    {
        return data->real;
    }

    bool MayAmplify() const
    {
        return data->amplified != 0;
    }

    bool MayAmplify(unsigned column) const
    {
        return (data->amplified >> column) & 1U;
    }

    bool HasExtremeColumns(double limit) const
    {
        return data->largest > limit || data->smallest < 1. / limit;
    }

    // Ordinary effects are used only within a conservative exponent range.
    // Outside it the backends balance the original matrices against actual support.
    bool HasSafeEffects() const
    {
        return data->safe;
    }

    const Matrix &Effect(size_t k) const
    {
        return data->effects[k];
    }

    const Columns &ColumnWeights(size_t k) const
    {
        return data->weights[k];
    }

    // A common draw for scaled unitaries. Close to a cut, defer to the
    // simulator's original arithmetic, including its treatment of ties.
    size_t TryConstantDraw(double random) const
    {
        const auto &cuts = data->cuts;
        if (cuts.empty())
            return size();
        const double threshold = random * cuts.back();
        const auto it = std::upper_bound(cuts.begin(), cuts.end(), threshold);
        const double margin = data->tolerance * cuts.back();
        if (it == cuts.end() || *it - threshold <= margin || threshold - (it == cuts.begin() ? 0. : it[-1]) <= margin)
            return size();
        return size_t(it - cuts.begin());
    }

    template <unsigned Arity, class Populations>
    size_t TrySparseDraw(double random, size_t components, Populations populations) const
    {
        if (data->cumulative.empty() || GetNrQubits() != Arity)
            return size();
        return detail::DrawKrausColumns<1U << Arity>(data->cumulative.data(), size(), false, random, components,
                                                     populations);
    }

    struct FrameAction
    {
        detail::LocalPauli pauli;
        std::shared_ptr<const detail::LocalGate> clifford;
        bool isPauli = false, preservesBound = false;
        int outputRow = -1;
    };

    const FrameAction &Action(size_t k) const
    {
        return data->actions[k];
    }

    size_t DrawCliffords(double random) const
    {
        return data->cliffordWeights.empty() ? size() : detail::DrawKraus(data->cliffordWeights, random);
    }

    bool IsScalarFamily() const
    {
        return data->scalar;
    }

    int SpectatorBit() const
    {
        return data->spectator;
    }

    const CompiledKraus &Reduced() const
    {
        return *data->reduced;
    }

    const MPSKrausPlan &MPSPlan() const
    {
        return data->mps;
    }

    struct Data
    {
        explicit Data(Family ops) : operators(std::move(ops))
        {
            if (operators.empty())
                throw std::invalid_argument("A channel must contain at least one Kraus operator");
            const auto d = operators.front().rows();
            if (d != 2 && d != 4 && d != 8)
                throw std::invalid_argument("Kraus operators must act on one, two or three qubits");
            arity = d == 2 ? 1 : d == 4 ? 2 : 3;
            const size_t n = operators.size();
            actions.resize(n);
            cliffordWeights.resize(n);
            bool cliffords = true;
            for (size_t k = 0; k < n; ++k)
            {
                const auto &op = operators[k];
                if (op.rows() != d || op.cols() != d || !op.allFinite())
                    throw std::invalid_argument("Kraus operators must be finite square matrices of the same size");
                if (!Inspect(op, actions[k], cliffordWeights[k]))
                    cliffords = false;
            }
            if (!cliffords)
                cliffordWeights.clear();
            tolerance = std::max(1e-12, 64. * std::numeric_limits<double>::epsilon() * n);
            if (safe)
                PrepareEffects();
            if (arity == 2)
                PreparePair();
        }

        bool Inspect(const Matrix &op, FrameAction &action, detail::KrausWeight &weight)
        {
            unsigned occupied = 0;
            bool disjoint = true;
            for (unsigned c = 0; c < unsigned(op.cols()); ++c)
            {
                double peak = 0.;
                for (unsigned r = 0; r < unsigned(op.rows()); ++r)
                {
                    const auto v = op(r, c);
                    if (v == std::complex<double>{})
                        continue;
                    disjoint &= !(occupied & (1U << r));
                    occupied |= 1U << r;
                    real &= v.imag() == 0.;
                    if (std::abs(v) > 1.)
                        amplified |= 1U << c;
                    peak = std::max(peak, detail::KrausMagnitude(v));
                    for (double x : {std::abs(v.real()), std::abs(v.imag())})
                        if (x != 0. && (x < 0x1p-240 || x > 0x1p240))
                            safe = false;
                }
                if (peak != 0.)
                    smallest = std::min(smallest, peak);
                largest = std::max(largest, peak);
            }
            sparse &= disjoint;
            if (!occupied)
                return true;
            if ((occupied & (occupied - 1)) == 0)
                action.outputRow = int(Clifford::detail::Popcount(occupied - 1));
            // Every column of a Pauli has a nonzero in its own row. With
            // disjoint support it suffices to check these entries and signs.
            action.isPauli = disjoint && detail::KrausPauli(op, action.pauli);
            if (action.isPauli)
            {
                const auto a = op(action.pauli.x, 0);
                const int exponent = std::ilogb(detail::KrausMagnitude(a));
                weight.Set(std::norm(detail::KrausScale(a, -exponent)), exponent);
            }
            else
                action.clifford = detail::KrausClifford(op, &weight);
            const bool clifford = action.isPauli || action.clifford;
            action.preservesBound = clifford || detail::KrausPreservesBound(op);
            return clifford;
        }

        void PrepareEffects()
        {
            const size_t n = operators.size();
            effects.resize(n);
            weights.resize(n);
            cuts.resize(n);
            if (sparse)
                cumulative.resize(n);
            Columns sum{};
            bool constant = true;
            for (size_t k = 0; k < n; ++k)
            {
                const auto &op = operators[k];
                auto &effect = effects[k];
                effect.noalias() = op.adjoint() * op;
                for (Eigen::Index c = 0; c < op.cols(); ++c)
                {
                    weights[k][c] = effect(c, c).real();
                    sum[c] += weights[k][c];
                    // Require equality here. The tolerance for reporting a
                    // frame error bound must never decide a trajectory.
                    for (Eigen::Index r = 0; r < op.rows(); ++r)
                        constant &= effect(r, c) == (r == c ? weights[k][0] : 0.);
                }
                cuts[k] = sum[0];
                if (sparse)
                    cumulative[k] = sum;
            }
            if (!constant)
                cuts.clear();
            else if (arity == 1)
            {
                // In a normalized MPS these act directly on one tensor and
                // leave its environments valid, just like local products.
                mps.unitaries.resize(n);
                for (size_t k = 0; k < n; ++k)
                    if (weights[k][0] > 0.)
                        mps.unitaries[k] = operators[k] / std::sqrt(weights[k][0]);
            }
        }

        void PreparePair()
        {
            scalar = MPSKrausPlan::IsScalarFamily(operators);
            if (!scalar)
                for (int bit = 0; bit < 2; ++bit)
                {
                    Family local(operators.size());
                    size_t k = 0;
                    while (k < operators.size() && TensorNetworks::detail::DropSpectator(operators[k], bit, &local[k]))
                        ++k;
                    if (k == operators.size())
                    {
                        spectator = bit;
                        reduced = std::make_shared<CompiledKraus>(std::move(local));
                        return;
                    }
                }
            mps.Prepare(operators, scalar);
        }

        Family operators;
        unsigned arity = 0, amplified = 0;
        bool sparse = true, real = true, safe = true, scalar = false;
        double smallest = std::numeric_limits<double>::max(), largest = 0., tolerance = 0.;
        Family effects;
        std::vector<Columns> weights, cumulative;
        std::vector<double> cuts;
        std::vector<FrameAction> actions;
        std::vector<detail::KrausWeight> cliffordWeights;
        int spectator = -1;
        std::shared_ptr<const CompiledKraus> reduced;
        MPSKrausPlan mps;
    };

    std::shared_ptr<const Data> data;
};
} // namespace QC
