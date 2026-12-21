#pragma once

#include "CompiledKraus.h"
#include "TensorFactors.h"

#include <Eigen/Cholesky>
#include <array>
#include <stdexcept>
#include <utility>
#include <vector>

namespace QC::TensorNetworks::detail
{
// Logical shortcuts for the MPS wrapper. Keep the same gain, phase and
// rounding conventions for a prepared family and a one-off trajectory.
struct MPSKrausPlan
{
    using MatrixClass = Eigen::MatrixXcd;
    using Pair = std::array<MatrixClass, 2>;
    static constexpr double DensityRounding = 1e-12;
    template <int D> static constexpr double ColumnLimit = D == 2 ? 0x1p448 : 0x1p240;

    // A one-off family can use the same guarded cuts without allocating a plan.
    static size_t TryLocalDraw(const std::vector<MatrixClass> &ops, double random, double &weight)
    {
        const size_t count = ops.size();
        if (!count || !random)
            return count;
        double few[32];
        std::vector<double> many(count > 16 ? 2 * count : 0);
        double *const cuts = count > 16 ? many.data() : few;
        double *const weights = cuts + count;
        double total = 0.;
        MatrixClass effect;
        for (size_t k = 0; k < count; ++k)
        {
            const auto &op = ops[k];
            if (op.rows() != 2 || op.cols() != 2)
                return count;
            for (int j = 0; j < 4; ++j)
                if (!CompiledKraus::SafeEffectEntry(op.data()[j]))
                    return count;
            // Keep the compiled path's product and divisor, even when
            // subtracting neighboring cuts would lose low bits.
            effect.noalias() = op.adjoint() * op;
            if (!CompiledKraus::ScalarEffect(effect))
                return count;
            weights[k] = effect(0, 0).real();
            total += weights[k];
            cuts[k] = total;
        }
        const size_t chosen = CompiledKraus::TryConstantDraw(cuts, count, random);
        if (chosen < count)
            weight = weights[chosen];
        return chosen;
    }

    enum class ScalarAction
    {
        Other,
        Identity,
        Swap01
    };

    // Pair only. The physical simulator also uses an identity to split a
    // specific bond. A logical operation must match every entry exactly.
    static ScalarAction ClassifyScalarAction(const MatrixClass &matrix)
    {
        const auto c = matrix(0, 0);
        if (matrix(3, 3) != c || !std::isfinite(c.real()) || !std::isfinite(c.imag()))
            return ScalarAction::Other;
        const bool swap = matrix(1, 1) != c;
        for (int j = 0; j < 4; ++j)
        {
            const int row = swap && (j == 1 || j == 2) ? 3 - j : j;
            for (int i = 0; i < 4; ++i)
                if (matrix(i, j) != (i == row ? c : std::complex<double>{}))
                    return ScalarAction::Other;
        }
        return swap ? ScalarAction::Swap01 : ScalarAction::Identity;
    }

    static bool InspectScalars(const std::vector<MatrixClass> &ops, size_t &first, double &peak)
    {
        first = ops.size();
        peak = 0.;
        for (size_t k = 0; k < ops.size(); ++k)
        {
            const auto &matrix = ops[k];
            if (matrix.rows() != 4 || matrix.cols() != 4 || ClassifyScalarAction(matrix) == ScalarAction::Other)
                return false;
            const auto c = matrix(0, 0);
            if (c != std::complex<double>{})
            {
                if (first == ops.size())
                    first = k;
                peak = std::max({peak, std::abs(c.real()), std::abs(c.imag())});
            }
        }
        return !ops.empty();
    }

    static bool IsScalarFamily(const std::vector<MatrixClass> &ops)
    {
        size_t first;
        double peak;
        return InspectScalars(ops, first, peak);
    }

    static std::complex<double> ScaledCoefficient(std::complex<double> z, int exponent)
    {
        return {std::ldexp(z.real(), -exponent), std::ldexp(z.imag(), -exponent)};
    }

    static double ScalarWeights(const std::vector<MatrixClass> &ops, double peak, std::vector<double> &weights)
    {
        const int exponent = std::ilogb(peak);
        weights.resize(ops.size());
        double total = 0.;
        for (size_t k = 0; k < ops.size(); ++k)
            total += weights[k] = std::norm(ScaledCoefficient(ops[k](0, 0), exponent));
        return total;
    }

    // A scaled Pauli pair has one nonzero entry per column, at row
    // c xor x. The two single-bit signs determine the last sign. For
    // a real or imaginary coefficient the gain is exact, so a one-off
    // draw needs to factor only the winner.
    static bool PauliPairGain(const MatrixClass &op, double &gain)
    {
        if (op.rows() != 4 || op.cols() != 4)
            return false;
        int x = 0;
        while (x < 4 && op(x, 0) == 0.)
            ++x;
        if (x == 4)
            return false;
        const auto a = op(x, 0);
        if ((a.real() != 0. && a.imag() != 0.) || !std::isfinite(a.real()) || !std::isfinite(a.imag()))
            return false;
        const bool low = op(x ^ 1, 1) == -a, high = op(x ^ 2, 2) == -a;
        const std::complex<double> values[]{a, low ? -a : a, high ? -a : a, low != high ? -a : a};
        for (int c = 0; c < 4; ++c)
            for (int r = 0; r < 4; ++r)
                if (op(r, c) != (r == (x ^ c) ? values[c] : std::complex<double>{}))
                    return false;
        gain = QC::detail::KrausMagnitude(a);
        return true;
    }

    // Only the prepared path retains all local factors. A one-off draw
    // needs just a scratch pair, then reconstructs the winner if necessary.
    static double InspectProducts(const std::vector<MatrixClass> &ops, size_t &first, std::vector<double> &gains,
                                  MatrixClass &unit, MatrixClass local[3], std::vector<Pair> *keep = nullptr)
    {
        double peak = 0.;
        first = ops.size();
        if (ops.size() > 1)
            gains.reserve(ops.size());
        for (size_t k = 0; k < ops.size(); ++k)
        {
            double gain;
            // Renormalizing an already unitary product can change one
            // coefficient by an ulp and defeat exact reconstruction.
            if (ops.size() == 1 && ops[k].rows() == 4 && ops[k].cols() == 4 && ExactLocalProduct(ops[k], local))
                gain = 1.;
            else if (keep || ops.size() == 1 || !PauliPairGain(ops[k], gain))
            {
                if (!NormalizePair(ops[k], gain, unit) || (gain && !ExactLocalProduct(unit, local)))
                    return 0.;
            }
            if (gain && first == ops.size())
                first = k;
            peak = std::max(peak, gain);
            if (ops.size() > 1)
                gains.push_back(gain);
            if (keep)
                keep->push_back({std::move(local[0]), std::move(local[1])});
        }
        return peak;
    }

    static double ProductWeights(std::vector<double> &gains, double peak)
    {
        double total = 0.;
        for (auto &value : gains)
        {
            const double relative = value / peak;
            value = relative * relative;
            total += value;
        }
        return total;
    }

    // Inspect columns as we validate the coefficients. Keep headroom for
    // both the cancellation test and the determinant in ProjectionLike
    // (two factors for one site, four for a pair).
    template <int D> static bool ExtremeChannelColumn(const MatrixClass &op, bool validate = true)
    {
        constexpr double limit = ColumnLimit<D>;
        if (op.rows() != D || op.cols() != D)
        {
            if (!validate)
                return true;
            throw std::invalid_argument(D == 2 ? "Matrix product state Kraus operators must be finite 2x2 matrices"
                                               : "Two-qubit Kraus operators must be finite 4x4 matrices");
        }
        bool extreme = false;
        for (int col = 0; col < D; ++col)
        {
            double maximum = 0.;
            for (int row = 0; row < D; ++row)
            {
                const auto z = op.data()[col * D + row];
                if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
                {
                    if (!validate)
                        return true;
                    throw std::invalid_argument("Kraus operators must be finite");
                }
                maximum = std::max(maximum, std::max(std::abs(z.real()), std::abs(z.imag())));
            }
            extreme |= maximum > limit || (maximum > 0. && maximum < 1. / limit);
        }
        return extreme;
    }

    // On a normalized state, the weights sum to <psi| sum_k E_k^dagger E_k |psi>. A sum within Frobenius
    // distance 0.5 of the identity guarantees total weight of at least 0.5. The wrapper separately checks
    // whether routing can discard the state before these operators reach it.
    static bool MayLeaveNothing(const MatrixClass *kraus, size_t count)
    {
        Eigen::Matrix4cd sum = Eigen::Matrix4cd::Zero();
        for (size_t k = 0; k < count; ++k)
        {
            // Support is only known after routing. Avoid squaring an
            // out-of-range operator in this optional rollback shortcut.
            if (ExtremeChannelColumn<4>(kraus[k], false))
                return true;
            const Eigen::Matrix4cd e = kraus[k];
            sum.noalias() += e.adjoint() * e;
        }
        if ((sum - Eigen::Matrix4cd::Identity()).squaredNorm() <= 0.25)
            return false;

        // A scaled unitary or an invertible filter can also have positive weight everywhere. Leave room
        // for rounding both in the sum of the effects and in the sampled weights. Keep extreme scales guarded.
        const double scale = sum.diagonal().real().maxCoeff();
        if (!sum.allFinite() || scale < std::sqrt(std::numeric_limits<double>::min()) ||
            scale > std::sqrt(std::numeric_limits<double>::max()))
            return true;
        sum /= scale;
        const double margin = 16. * (DensityRounding + count * std::numeric_limits<double>::epsilon());
        sum.diagonal().array() -= margin;
        return sum.llt().info() != Eigen::Success;
    }

    explicit MPSKrausPlan(const CompiledKraus &channel)
    {
        const auto &ops = channel.Operators();
        // On one site only the constant draw shortcut requests a plan.
        if (channel.GetNrQubits() == 1)
        {
            unitaries.resize(ops.size());
            for (size_t k = 0; k < ops.size(); ++k)
                if (const double w = channel.ColumnWeights(k)[0]; w > 0.)
                    unitaries[k] = ops[k] / std::sqrt(w);
            return;
        }
        scalar = IsScalarFamily(ops);
        if (scalar)
        {
            double peak;
            InspectScalars(ops, first, peak);
            if (peak && ops.size() > 1)
                ScalarWeights(ops, peak, cuts);
        }
        else
        {
            for (int bit = 0; bit < 2; ++bit)
            {
                std::vector<MatrixClass> local(ops.size());
                size_t k = 0;
                while (k < ops.size() && DropSpectator(ops[k], bit, &local[k]))
                    ++k;
                if (k == ops.size())
                {
                    spectator = bit;
                    reduced = std::make_unique<const CompiledKraus>(std::move(local));
                    return;
                }
            }

            MatrixClass unit, local[3];
            std::vector<double> gains;
            std::vector<Pair> products;
            const double peak = InspectProducts(ops, first, gains, unit, local, &products);
            if (!peak)
            {
                mayLeaveNothing = MayLeaveNothing(ops.data(), ops.size());
                return;
            }
            ProductWeights(gains, peak);
            cuts = std::move(gains);
            factors = std::move(products);
        }

        // Match DrawOperator's accumulation order and fallback if rounding
        // places the threshold at the total. Zero members keep their indices.
        double total = 0.;
        for (size_t i = 0; i < cuts.size(); ++i)
        {
            if (cuts[i] > 0.)
                last = i;
            total += cuts[i];
            cuts[i] = total;
        }
    }

    // A zero draw selects the first nonzero branch even if its weight
    // underflows after common scaling. For an all-zero family first is
    // the end index, so the wrapper refuses it at application time.
    size_t Draw(double random) const
    {
        if (random == 0. || cuts.empty())
            return first;
        const auto it = std::upper_bound(cuts.begin(), cuts.end(), random * cuts.back());
        return it == cuts.end() ? last : size_t(it - cuts.begin());
    }

    bool scalar = false;
    int spectator = -1;
    std::unique_ptr<const CompiledKraus> reduced;
    size_t first = 0, last = 0;
    std::vector<double> cuts;
    std::vector<MatrixClass> unitaries;
    std::vector<Pair> factors;
    bool mayLeaveNothing = true;
};
} // namespace QC::TensorNetworks::detail

inline const QC::TensorNetworks::detail::MPSKrausPlan &QC::CompiledKraus::MPSPlan() const
{
    return data->mps.Get(*this);
}
