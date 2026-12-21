#pragma once

#include "CompiledKraus.h"
#include "Frame.h"
#include "KrausDraw.h"
#include "LocalCliffordRecognition.h"
#include "LocalPauli.h"
#include <Eigen/Eigen>
#include <cstring>

namespace QC
{
namespace detail
{

// Expose the target wires as computational bits inside each occupied group of
// frame labels. The remaining coordinates are orthogonal spectator states.
// Thus the *original* matrix can act on short vectors, even when expanding it
// in Paulis would round away a small entry (e.g. diag(1, 1e-200)).
class FrameKraus
{
    using Complex = std::complex<double>;
    using Word = PackedComponentLabels::Word;
    static constexpr unsigned MaxDimension = 1U << LocalPauli::MaxQubits;
    static constexpr unsigned MaxLabels = MaxDimension * MaxDimension;
    static constexpr double Rounding = 64. * std::numeric_limits<double>::epsilon();

    // The change of basis only adds signed real and imaginary parts. Screen
    // cancellation separately in each part before scaling a nearly empty
    // column up to unit size. A small isolated contribution always survives.
    struct BasisSum
    {
        Complex sum{}, reach{};

        void Add(Complex value)
        {
            sum += value;
            reach += Complex(std::abs(value.real()), std::abs(value.imag()));
        }

        Complex Value() const
        {
            return {std::abs(sum.real()) <= Rounding * reach.real() ? 0. : sum.real(),
                    std::abs(sum.imag()) <= Rounding * reach.imag() ? 0. : sum.imag()};
        }
    };

  public:
    FrameKraus(const ExtendedFrame &frame, unsigned targets) : source(frame), arity(targets), dimension(1U << targets)
    {
    }

    struct Selection
    {
        size_t index;
        int exponent;
        std::shared_ptr<const LocalGate> clifford;
    };

    // A matrix with at most one nonzero entry per row has diagonal K†K.
    // Its contribution to the draw is a dot product of its column weights
    // with the *joint* populations of the targets. No factorization of the
    // channel or of the input state is assumed.
    template <unsigned Arity> class SparseChannel
    {
        static constexpr unsigned Dimension = 1U << Arity;
        static constexpr size_t Capacity = Dimension * Dimension;
        using Columns = std::array<double, Dimension>;

      public:
        static const SparseChannel *Lookup(const std::vector<Eigen::MatrixXcd> &operators)
        {
            if (operators.size() > Capacity)
                return nullptr;
            // Noise models often reuse a family on many different targets.
            // Cache only operator data. Check dimensions and every byte on
            // reuse, since callers can change the matrices in place.
            thread_local SparseChannel last;
            if (last.Matches(operators) || last.Compile(operators))
                return &last;
            return nullptr;
        }

        bool ConstantWeight(size_t i) const
        {
            return constant[i];
        }

        static bool Pauli(const Eigen::MatrixXcd &op, LocalPauli &pauli)
        {
            return KrausPauli(op, pauli);
        }

        template <class Populations> size_t Draw(double random, size_t components, Populations populations) const
        {
            return DrawKrausColumns<Dimension>(cumulative.data(), size, independent, random, components, populations);
        }

      private:
        bool Matches(const std::vector<Eigen::MatrixXcd> &operators) const
        {
            if (size != operators.size())
                return false;
            for (size_t i = 0; i < size; ++i)
                if (operators[i].rows() != Dimension || operators[i].cols() != Dimension ||
                    std::memcmp(keys[i].data(), operators[i].data(), Dimension * Dimension * sizeof(Complex)) != 0)
                    return false;
            return true;
        }

        bool Compile(const std::vector<Eigen::MatrixXcd> &operators)
        {
            size = 0;
            independent = true;
            keys.resize(operators.size());
            Columns sum{};
            for (size_t i = 0; i < operators.size(); ++i)
            {
                const auto &op = operators[i];
                if (op.rows() != Dimension || op.cols() != Dimension || !op.allFinite())
                    return false;
                Columns weights{};
                for (unsigned r = 0; r < Dimension; ++r)
                {
                    bool occupied = false;
                    for (unsigned c = 0; c < Dimension; ++c)
                        if (op(r, c) != Complex{})
                        {
                            const double w = std::norm(op(r, c));
                            // Leave headroom for every row of every operator
                            // to contribute to the same column.
                            if (occupied || w < std::numeric_limits<double>::min() ||
                                w > std::numeric_limits<double>::max() / (2 * Dimension * Capacity))
                                return false;
                            occupied = true;
                            weights[c] += w;
                        }
                }
                constant[i] =
                    std::all_of(weights.begin() + 1, weights.end(), [&](double w) { return w == weights[0]; });
                independent &= constant[i];
                for (unsigned c = 0; c < Dimension; ++c)
                    sum[c] += weights[c];
                cumulative[i] = sum;
                std::memcpy(keys[i].data(), op.data(), Dimension * Dimension * sizeof(Complex));
            }
            size = operators.size();
            return true;
        }

        size_t size = 0;
        bool independent = false;
        std::vector<std::array<Complex, Dimension * Dimension>> keys;
        std::array<Columns, Capacity> cumulative;
        std::array<bool, Capacity> constant;
    };

    Selection Draw(const std::vector<Eigen::MatrixXcd> &operators, double random, const size_t *qubits)
    {
        // For a mixture of scaled Cliffords the weights are independent of
        // the state. In particular, Pauli noise never needs a frame scan.
        std::vector<KrausWeight> weights(operators.size());
        for (size_t k = 0; k < operators.size(); ++k)
        {
            if ((operators[k].array() == Complex{}).all())
                continue;
            if (!KrausClifford(operators[k], &weights[k]))
            {
                Prepare(qubits);
                weights.assign(operators.size(), {});
                ComputeWeights(operators, weights);
                break;
            }
        }
        const size_t chosen = DrawKraus(weights, random);
        return {chosen, weights[chosen].imageExponent, KrausClifford(operators[chosen])};
    }

    // If the compiled probabilities already settled the draw, balance
    // just the selected image. Otherwise evaluate the original matrices
    // on occupied blocks, without repeating Clifford recognition.
    Selection Draw(const CompiledKraus &channel, size_t selected, double random, const size_t *qubits)
    {
        Prepare(qubits);
        const auto &operators = channel.Operators();
        if (selected < operators.size())
        {
            const int exponent = ImageExponent(operators[selected]);
            if (exponent != std::numeric_limits<int>::min())
                return {selected, exponent, nullptr};
        }
        std::vector<KrausWeight> weights(operators.size());
        ComputeWeights(operators, weights);
        const size_t chosen = DrawKraus(weights, random);
        return {chosen, weights[chosen].imageExponent, channel.Action(chosen).clifford};
    }

    void Apply(const Eigen::MatrixXcd &op, int exponent, FrameComponents &result) const
    {
        const auto matrix = Bounded(op, exponent);
        result.amplitudes.clear();
        result.signs.clear();
        size_t input = 0;
        double squaredNorm = 0.;
        for (const size_t base : bases)
        {
            const auto *label = source.signs.LabelWords(base);
            std::array<BasisSum, MaxLabels> output{};
            ForEachBlock(label, [&](unsigned row, auto entries) {
                const Complex value = Dot(matrix.data() + row * dimension, inputs.data() + input);
                entries([&](unsigned slot, Complex phase) { output[slot].Add(phase * value); });
                if (row + 1 == dimension)
                    input += dimension;
            });
            for (unsigned slot = 0; slot < count; ++slot)
                if (const auto value = output[slot].Value(); value != Complex{})
                {
                    result.signs.AppendXor(label, Mask(slot));
                    result.amplitudes.push_back(value);
                    squaredNorm += std::norm(value);
                }
        }
        if (!(squaredNorm > 0.) || !std::isfinite(squaredNorm))
            throw std::domain_error("The Kraus operator drawn leaves nothing of this state");
        const double norm = std::sqrt(squaredNorm);
        for (auto &a : result.amplitudes)
            a /= norm;
    }

  private:
    void Prepare(const size_t *qubits)
    {
        count = nx = nz = 0;
        bases.clear();
        inputs.clear();
        population.fill(0.);
        images = Clifford::detail::PackedTableau(dimension * dimension, source.GetNrQubits());
        // Image index x*d+z means U^dagger X^x Z^z U. The Hermitian tableau
        // product uses Y at overlaps, so remove one i for each physical Y.
        for (unsigned x = 0; x < dimension; ++x)
            for (unsigned z = 0; z < dimension; ++z)
            {
                const unsigned op = x * dimension + z;
                auto row = images[op];
                const LocalPauli pauli{uint8_t(x), uint8_t(z)};
                for (unsigned q = 0; q < arity; ++q)
                    if (pauli.Factor(q) != 'I')
                        source.cliffordBasis.MultiplyImageInto(row, qubits[q], pauli.Factor(q));
                unsigned phase = 2 * unsigned(row.PhaseSign) - Clifford::detail::Popcount(x & z);
                for (size_t w = 0; w < row.Words(); ++w)
                    phase += Clifford::detail::Popcount(row.X.words[w] & row.Z.words[w]);
                phases[op] = LocalPauliSum::IPower(phase);

                // Distinct flip masks enumerate a coset of at most d*d labels.
                // Visit Z products first, then one X representative per Z coset.
                unsigned slot = 0;
                while (slot < count && !std::equal(row.X.words, row.X.words + row.Words(), Mask(slot)))
                    ++slot;
                slots[op] = slot;
                if (slot == count)
                {
                    offsets[count++] = op;
                    if (x == 0)
                        zReps[nz++] = z;
                    if (z == 0)
                        xReps[nx++] = x;
                }
            }
        Gather();
    }

    int ImageExponent(const Eigen::MatrixXcd &op) const
    {
        // Balance each occupied input column and then the whole image by
        // powers of two, as in QubitRegister::ApplyScaledKraus.
        int exponent = std::numeric_limits<int>::min();
        for (unsigned c = 0; c < dimension; ++c)
            if (population[c] != 0.)
                for (unsigned r = 0; r < dimension; ++r)
                    if (const double m = KrausMagnitude(op(r, c)); m != 0.)
                        exponent = std::max(exponent, shift[c] + std::ilogb(m));
        return exponent;
    }

    void ComputeWeights(const std::vector<Eigen::MatrixXcd> &operators, std::vector<KrausWeight> &weights) const
    {
        for (size_t k = 0; k < operators.size(); ++k)
        {
            const auto &op = operators[k];
            const int exponent = ImageExponent(op);
            if (exponent == std::numeric_limits<int>::min())
                continue;
            const auto matrix = Bounded(op, exponent);
            double diagonal = 0., weight = 0.;
            for (unsigned r = 0; r < dimension; ++r)
            {
                const auto *row = matrix.data() + r * dimension;
                for (unsigned c = 0; c < dimension; ++c)
                    diagonal += std::norm(row[c]) * population[c];
                for (size_t i = 0; i < inputs.size(); i += dimension)
                    weight += std::norm(Dot(row, inputs.data() + i));
            }
            // Reject only unresolved cancellation, never an isolated small branch.
            if (weight > 0. && weight >= Rounding * Rounding * dimension * diagonal)
                weights[k].Set(weight, exponent);
        }
    }

    const Word *Mask(unsigned slot) const
    {
        return images[offsets[slot]].X.words;
    }

    // Let P0 project all target bits to zero. For each representative t with
    // P0 X^t |base> nonzero, the d vectors X^j P0 X^t |base> are a target
    // block. Here X and Z denote their logical images. Expand P0 as a sum
    // of Z products. Products with identical flips agree on a surviving
    // block, so keep one per flip. The common 1/sqrt(nz) cancels from the
    // relative weights and from the final normalization.
    template <class Visit> void ForEachBlock(const Word *label, Visit visit) const
    {
        std::array<Complex, MaxLabels> action;
        for (unsigned op = 0; op < dimension * dimension; ++op)
        {
            const auto row = images[op];
            Word parity = 0;
            for (size_t w = 0; w < row.Words(); ++w)
                parity ^= label[w] & row.Z.words[w];
            action[op] = (Clifford::detail::Popcount(parity) & 1) ? -phases[op] : phases[op];
        }
        for (unsigned i = 0; i < nx; ++i)
        {
            const unsigned t = xReps[i];
            // A Z product with no flip fixes a parity of the target bits.
            const auto negative = [t](unsigned z) { return Clifford::detail::Popcount(t & z) & 1U; };
            bool compatible = true;
            for (unsigned z = 1; z < dimension; ++z)
                if (slots[z] == 0 && negative(z) != (action[z].real() < 0.))
                    compatible = false;
            if (!compatible)
                continue;
            for (unsigned j = 0; j < dimension; ++j)
                visit(j, [&](auto term) {
                    for (unsigned k = 0; k < nz; ++k)
                    {
                        const unsigned z = zReps[k];
                        const unsigned op = (j ^ t) * dimension + z;
                        term(slots[op], negative(z) ? -action[op] : action[op]);
                    }
                });
        }
    }

    void Gather()
    {
        source.EnsureComponentIndex();
        std::vector<bool> visited(source.GetFrameSize());
        std::array<double, MaxDimension> maxima{};
        for (size_t base = 0; base < visited.size(); ++base)
        {
            if (visited[base])
                continue;
            bases.push_back(base);
            const auto *label = source.signs.LabelWords(base);
            std::array<Complex, MaxLabels> amplitudes{};
            for (unsigned slot = 0; slot < count; ++slot)
            {
                const size_t member = source.FindXorComponent(label, Mask(slot));
                if (member != PackedComponentIndex::NotFound)
                {
                    visited[member] = true;
                    amplitudes[slot] = source.amplitudes[member];
                }
            }
            ForEachBlock(label, [&](unsigned c, auto entries) {
                BasisSum sum;
                entries([&](unsigned slot, Complex phase) { sum.Add(std::conj(phase) * amplitudes[slot]); });
                inputs.push_back(sum.Value());
                maxima[c] = std::max(maxima[c], KrausMagnitude(inputs.back()));
            });
        }
        assert(inputs.size() == count * bases.size());
        for (unsigned c = 0; c < dimension; ++c)
            if (maxima[c] > 0.)
            {
                shift[c] = std::ilogb(maxima[c]);
                for (size_t i = c; i < inputs.size(); i += dimension)
                {
                    inputs[i] = KrausScale(inputs[i], -shift[c]);
                    population[c] += std::norm(inputs[i]);
                }
            }
    }

    std::array<Complex, MaxLabels> Bounded(const Eigen::MatrixXcd &op, int exponent) const
    {
        std::array<Complex, MaxLabels> matrix{};
        for (unsigned c = 0; c < dimension; ++c)
            if (population[c] != 0.)
                for (unsigned r = 0; r < dimension; ++r)
                    matrix[r * dimension + c] = KrausScale(op(r, c), shift[c] - exponent);
        return matrix;
    }

    Complex Dot(const Complex *row, const Complex *input) const
    {
        Complex sum = 0.;
        for (unsigned c = 0; c < dimension; ++c)
            sum += row[c] * input[c];
        return sum;
    }

    const ExtendedFrame &source;
    const unsigned arity, dimension;
    Clifford::detail::PackedTableau images;
    std::array<Complex, MaxLabels> phases;
    std::array<unsigned, MaxLabels> offsets{}, slots{};
    std::array<unsigned, MaxDimension> xReps{}, zReps{};
    unsigned count = 0, nx = 0, nz = 0;
    std::vector<size_t> bases;
    std::vector<Complex> inputs;
    std::array<int, MaxDimension> shift{};
    std::array<double, MaxDimension> population{};
};

} // namespace detail
} // namespace QC
