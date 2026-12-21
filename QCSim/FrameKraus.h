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
    constexpr double epsilon = std::numeric_limits<double>::epsilon();
    const auto &total = cumulative[size - 1];
    const double largest = *std::max_element(total.begin(), total.begin() + Dimension);
    // The raw cache holds at most 64 branches. A prepared family can
    // be longer, so include all additions in the cumulative error bound.
    const double margin = (size <= 64 ? 64. : 4. * double(size)) * epsilon * largest;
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

// Keep frame actions and exact Clifford weights with the channel. The
// register and tensor backends never need to compile these structures.
struct FrameKrausPlan
{
    struct FrameAction
    {
        detail::LocalPauli pauli;
        std::shared_ptr<const detail::LocalGate> clifford;
        bool isPauli = false, preservesBound = false;
        int outputRow = -1;
    };

    explicit FrameKrausPlan(const CompiledKraus &channel)
    {
        const size_t n = channel.size();
        actions.resize(n);
        cliffordWeights.resize(n);
        bool cliffords = true;
        for (size_t k = 0; k < n; ++k)
        {
            const auto &branch = channel.data->info[k];
            if (!Inspect(channel.Operators()[k], branch.occupiedRows, branch.disjoint, actions[k], cliffordWeights[k]))
                cliffords = false;
        }
        if (!cliffords)
            cliffordWeights.clear();
        if (channel.IsRowSparse() && channel.HasSafeEffects() && !cliffords)
        {
            CompiledKraus::Columns sum{};
            cumulative.resize(n);
            for (size_t k = 0; k < n; ++k)
            {
                const auto &weights = channel.ColumnWeights(k);
                for (unsigned c = 0; c < (1U << channel.GetNrQubits()); ++c)
                    sum[c] += weights[c];
                cumulative[k] = sum;
            }
        }
    }

    static bool Inspect(const Eigen::MatrixXcd &op, unsigned occupied, bool disjoint, FrameAction &action,
                        KrausWeight &weight)
    {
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

    template <unsigned Arity, class Populations>
    size_t TrySparseDraw(double random, size_t components, Populations populations) const
    {
        if (cumulative.empty())
            return actions.size();
        return DrawKrausColumns<1U << Arity>(cumulative.data(), actions.size(), false, random, components, populations);
    }

    size_t DrawCliffords(double random) const
    {
        return cliffordWeights.empty() ? actions.size() : DrawKraus(cliffordWeights, random);
    }

    std::vector<FrameAction> actions;
    std::vector<KrausWeight> cliffordWeights;
    std::vector<CompiledKraus::Columns> cumulative;
};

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
    Selection Draw(const std::vector<Eigen::MatrixXcd> &operators, const FrameKrausPlan &plan, size_t selected,
                   double random, const size_t *qubits)
    {
        Prepare(qubits);
        if (selected < operators.size())
        {
            const int exponent = ImageExponent(operators[selected]);
            if (exponent != std::numeric_limits<int>::min())
                return {selected, exponent, nullptr};
        }
        std::vector<KrausWeight> weights(operators.size());
        ComputeWeights(operators, weights);
        const size_t chosen = DrawKraus(weights, random);
        return {chosen, weights[chosen].imageExponent, plan.actions[chosen].clifford};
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

inline const QC::detail::FrameKrausPlan &QC::CompiledKraus::FramePlan() const
{
    return data->frame.Get(*this);
}
