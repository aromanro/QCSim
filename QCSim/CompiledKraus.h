#pragma once

#include <Eigen/Core>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <utility>
#include <vector>

namespace QC
{
namespace TensorNetworks
{
class MPSSimulator;
class MPSSimulatorImpl;

namespace detail
{
struct MPSKrausPlan;
}
} // namespace TensorNetworks

namespace detail
{
struct FrameKrausPlan;

inline double KrausMagnitude(std::complex<double> z)
{
    return std::max(std::abs(z.real()), std::abs(z.imag()));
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
    friend struct detail::FrameKrausPlan;
    friend struct TensorNetworks::detail::MPSKrausPlan;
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
        return data->info[k].columns;
    }

    static bool SafeEffectEntry(std::complex<double> z)
    {
        for (double x : {std::abs(z.real()), std::abs(z.imag())})
            if (x != 0. && !(x >= 0x1p-240 && x <= 0x1p240))
                return false;
        return true;
    }

    // Require equality here. The tolerance for reporting a frame error
    // bound must never decide a trajectory.
    template <class EffectMatrix> static bool ScalarEffect(const EffectMatrix &effect)
    {
        const double weight = effect(0, 0).real();
        for (Eigen::Index c = 0; c < effect.cols(); ++c)
            for (Eigen::Index r = 0; r < effect.rows(); ++r)
                if (effect(r, c) != (r == c ? weight : 0.))
                    return false;
        return true;
    }

    // A common draw for scaled unitaries. Close to a cut, defer to the
    // simulator's original arithmetic, including its treatment of ties.
    size_t TryConstantDraw(double random) const
    {
        const auto &cuts = data->cuts;
        if (cuts.empty())
            return size();
        return TryConstantDraw(cuts.data(), cuts.size(), random);
    }

    static size_t TryConstantDraw(const double *cuts, size_t count, double random)
    {
        const double total = cuts[count - 1];
        const double threshold = random * total;
        const auto it = std::upper_bound(cuts, cuts + count, threshold);
        const double margin = std::max(1e-12, 64. * std::numeric_limits<double>::epsilon() * count) * total;
        if (it == cuts + count || *it - threshold <= margin || threshold - (it == cuts ? 0. : it[-1]) <= margin)
            return count;
        return size_t(it - cuts);
    }

    const detail::FrameKrausPlan &FramePlan() const;
    const MPSKrausPlan &MPSPlan() const;

    // Keep backend-specific headers out of the statevector. Each backend
    // builds its immutable plan once on first use, shared across all copies
    // of the channel and safe for concurrent trajectories.
    template <class Plan> struct BackendPlan
    {
        const Plan &Get(const CompiledKraus &channel) const
        {
            std::call_once(once, [&] { plan = std::make_shared<const Plan>(channel); });
            return *plan;
        }

        mutable std::once_flag once;
        mutable std::shared_ptr<const Plan> plan;
    };

    struct OperatorInfo
    {
        Columns columns{};
        unsigned occupiedRows = 0;
        bool disjoint = true;
    };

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
            info.resize(n);
            for (size_t k = 0; k < n; ++k)
            {
                const auto &op = operators[k];
                if (op.rows() != d || op.cols() != d || !op.allFinite())
                    throw std::invalid_argument("Kraus operators must be finite square matrices of the same size");
                Inspect(op, info[k]);
            }
            if (safe)
                PrepareEffects();
        }

        void Inspect(const Matrix &op, OperatorInfo &branch)
        {
            for (unsigned c = 0; c < unsigned(op.cols()); ++c)
            {
                double peak = 0.;
                for (unsigned r = 0; r < unsigned(op.rows()); ++r)
                {
                    const auto v = op(r, c);
                    if (v == std::complex<double>{})
                        continue;
                    branch.disjoint &= !(branch.occupiedRows & (1U << r));
                    branch.occupiedRows |= 1U << r;
                    real &= v.imag() == 0.;
                    if (std::abs(v) > 1.)
                        amplified |= 1U << c;
                    peak = std::max(peak, detail::KrausMagnitude(v));
                    safe &= SafeEffectEntry(v);
                }
                if (peak != 0.)
                    smallest = std::min(smallest, peak);
                largest = std::max(largest, peak);
            }
            sparse &= branch.disjoint;
        }

        void PrepareEffects()
        {
            const size_t n = operators.size();
            effects.resize(n);
            cuts.resize(n);
            double sum = 0.;
            bool constant = true;
            for (size_t k = 0; k < n; ++k)
            {
                const auto &op = operators[k];
                auto &effect = effects[k];
                auto &weights = info[k].columns;
                effect.noalias() = op.adjoint() * op;
                for (Eigen::Index c = 0; c < op.cols(); ++c)
                    weights[c] = effect(c, c).real();
                constant = constant && ScalarEffect(effect);
                sum += weights[0];
                cuts[k] = sum;
            }
            if (!constant)
                cuts.clear();
        }

        Family operators;
        unsigned arity = 0, amplified = 0;
        bool sparse = true, real = true, safe = true;
        double smallest = std::numeric_limits<double>::max(), largest = 0.;
        Family effects;
        std::vector<OperatorInfo> info;
        std::vector<double> cuts;
        BackendPlan<detail::FrameKrausPlan> frame;
        BackendPlan<MPSKrausPlan> mps;
    };

    std::shared_ptr<const Data> data;
};
} // namespace QC
