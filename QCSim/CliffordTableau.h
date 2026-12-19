#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "BitOps.h"
#if !defined(QCSIM_DISABLE_SIMD) && !defined(QCSIM_DISABLE_AVX2) && (defined(__AVX2__) || defined(_M_AVX2))
#include <immintrin.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace QC
{
namespace Clifford
{
namespace detail
{

struct BitReference
{
    Word *word;
    Word mask;

    operator bool() const noexcept
    {
        return (*word & mask) != 0;
    }

    BitReference &operator=(bool value) noexcept
    {
        *word = (*word & ~mask) | (value ? mask : 0);
        return *this;
    }

    BitReference &operator=(const BitReference &other) noexcept
    {
        return *this = bool(other);
    }
};

template <bool Const> struct BitSpan
{
    using Pointer = std::conditional_t<Const, const Word *, Word *>;
    Pointer words;
    size_t bits;

    size_t size() const noexcept
    {
        return bits;
    }

    auto operator[](size_t bit) const noexcept
    {
        assert(bit < bits);
        if constexpr (Const)
            return (words[bit / 64] & (Word(1) << (bit % 64))) != 0;
        else
            return BitReference{words + bit / 64, Word(1) << (bit % 64)};
    }
};

// A row's two Pauli planes are adjacent. Bits 0..1 of its phase hold either
// a Hermitian sign or an ordered exponent (bit 2). Bit 3 marks a directly
// writable public view, whose caller may subsequently edit raw words.
inline constexpr uint8_t OrderedPhaseFlag = 4;
inline constexpr uint8_t WritablePhaseFlag = 8;
inline constexpr uint8_t PhaseEncodingMask = 7;

struct RowStorage
{
    Word *x, *z;
    uint8_t *phase;

    unsigned Ys(size_t words) const noexcept
    {
        unsigned count = 0;
        for (size_t w = 0; w < words; ++w)
            count += Popcount(x[w] & z[w]);
        return count;
    }

    bool Sign(size_t words) const noexcept
    {
        return (*phase & OrderedPhaseFlag) ? ((unsigned(*phase) - Ys(words)) & 2U) != 0 : (*phase & 1) != 0;
    }

    unsigned OrderedPhase(size_t words) const noexcept
    {
        return (*phase & OrderedPhaseFlag) ? *phase & 3U : (2U * *phase + Ys(words)) & 3U;
    }

    bool Writable() const noexcept
    {
        return (*phase & WritablePhaseFlag) != 0;
    }

    void SetOrdered(unsigned ordered, size_t words) noexcept
    {
        *phase = Writable() ? uint8_t(WritablePhaseFlag + (((ordered - Ys(words)) & 2U) >> 1))
                            : uint8_t(OrderedPhaseFlag + (ordered & 3U));
    }
};

template <bool Const> struct SignReference
{
    std::conditional_t<Const, const uint8_t *, uint8_t *> value;
    const Word *x;
    size_t words;

    operator bool() const noexcept
    {
        if (!(*value & OrderedPhaseFlag))
            return (*value & 1) != 0;
        unsigned ys = 0;
        for (size_t w = 0; w < words; ++w)
            ys += Popcount(x[w] & x[words + w]);
        return ((unsigned(*value) - ys) & 2U) != 0;
    }

    SignReference &operator=(bool sign) noexcept
    {
        static_assert(!Const, "Read-only row");
        *value = uint8_t((*value & WritablePhaseFlag) | unsigned(sign));
        return *this;
    }

    SignReference &operator=(const SignReference &other) noexcept
    {
        return *this = bool(other);
    }

    SignReference &operator^=(bool flip) noexcept
    {
        static_assert(!Const, "Read-only row");
        if (flip)
            *value ^= (*value & OrderedPhaseFlag) ? 2 : 1;
        return *this;
    }
};

// Views never own storage and must not outlive their tableau. Rows and signs
// have separate storage so independent rows can be updated by separate threads.
template <bool Const> struct TableauRow
{
    BitSpan<Const> X, Z;
    SignReference<Const> PhaseSign;
    // Copy construction aliases a complete view; assigning its proxy members
    // would rebind the bits but write through the old sign pointer.
    TableauRow &operator=(const TableauRow &) = delete;

    size_t Words() const noexcept
    {
        return X.bits / 64 + (X.bits % 64 != 0);
    }

    size_t GetNrQubits() const noexcept
    {
        return X.bits;
    }

    template <bool C> bool operator==(const TableauRow<C> &other) const noexcept
    {
        if (X.bits != other.X.bits || bool(PhaseSign) != bool(other.PhaseSign))
            return false;
        for (size_t w = 0; w < Words(); ++w)
            if (X.words[w] != other.X.words[w] || Z.words[w] != other.Z.words[w])
                return false;
        return true;
    }

    void Clear() noexcept
    {
        static_assert(!Const, "Read-only row");
        std::fill_n(X.words, Words(), Word(0));
        std::fill_n(Z.words, Words(), Word(0));
        PhaseSign = false;
    }

    template <bool C> void CopyFrom(const TableauRow<C> &source) noexcept
    {
        assert(X.bits == source.X.bits);
        for (size_t w = 0; w < Words(); ++w)
        {
            X.words[w] = source.X.words[w];
            Z.words[w] = source.Z.words[w];
        }
        PhaseSign = bool(source.PhaseSign);
    }

    template <bool C> bool Anticommutes(const TableauRow<C> &other) const noexcept
    {
        Word parity = 0;
        for (size_t w = 0; w < Words(); ++w)
            parity ^= (X.words[w] & other.Z.words[w]) ^ (Z.words[w] & other.X.words[w]);
        return (Popcount(parity) & 1) != 0;
    }

    bool HasX() const noexcept
    {
        return Words() && std::any_of(X.words, X.words + Words(), [](Word word) { return word != 0; });
    }

    // P(x,z) = (-1)^sign i^popcount(x&z) X^x Z^z. The extra phase
    // allows products of anticommuting rows when conjugating inverse images.
    template <bool C> void Multiply(const TableauRow<C> &right, unsigned extraPhase = 0) noexcept
    {
        unsigned phase = 2 * unsigned(bool(PhaseSign) != bool(right.PhaseSign)) + extraPhase;
        for (size_t w = 0; w < Words(); ++w)
        {
            const Word x = X.words[w], z = Z.words[w], rx = right.X.words[w], rz = right.Z.words[w];
            const Word nx = x ^ rx, nz = z ^ rz;
            phase += Popcount(x & z) + Popcount(rx & rz) + 2 * Popcount(z & rx) - Popcount(nx & nz);
            X.words[w] = nx;
            Z.words[w] = nz;
        }
        assert((phase & 1) == 0);
        PhaseSign = (phase & 2) != 0;
    }
};

inline void SwapRows(TableauRow<false> left, TableauRow<false> right) noexcept
{
    assert(left.GetNrQubits() == right.GetNrQubits());
    for (size_t w = 0; w < left.Words(); ++w)
    {
        std::swap(left.X.words[w], right.X.words[w]);
        std::swap(left.Z.words[w], right.Z.words[w]);
    }
    const bool sign = left.PhaseSign;
    left.PhaseSign = bool(right.PhaseSign);
    right.PhaseSign = sign;
}

// Logical rows have fixed locations in the bit slab. Phases occupy a separate byte array.
class PackedTableau
{
  public:
    PackedTableau() = default;

    explicit PackedTableau(size_t nrRows) : PackedTableau(nrRows, nrRows)
    {
    }

    PackedTableau(size_t nrRows, size_t nrQubits) : PackedTableau(nrRows, nrQubits, true)
    {
    }

    PackedTableau(const PackedTableau &other) : PackedTableau(other.rows, other.qubits, false)
    {
        CopyFrom(other);
    }

    // Keep the stored phases of the selected rows, including repeated indices.
    PackedTableau(const PackedTableau &source, const std::vector<size_t> &selected)
        : PackedTableau(selected.size(), source.qubits)
    {
        for (size_t row = 0; row < rows; ++row)
        {
            assert(selected[row] < source.rows);
            const auto from = source.Storage(selected[row]);
            std::copy_n(from.x, 2 * words, Storage(row).x);
            phases[row] = *from.phase & PhaseEncodingMask;
        }
    }

    PackedTableau(PackedTableau &&other) noexcept
    {
        swap(other);
    }

    PackedTableau &operator=(const PackedTableau &other)
    {
        if (this != &other)
        {
            PackedTableau copy(other);
            swap(copy);
        }
        return *this;
    }

    PackedTableau &operator=(PackedTableau &&other) noexcept
    {
        swap(other);
        return *this;
    }

    size_t size() const noexcept
    {
        return rows;
    }

    size_t GetNrQubits() const noexcept
    {
        return qubits;
    }

    bool empty() const noexcept
    {
        return rows == 0;
    }

    bool HasSameShape(const PackedTableau &other) const noexcept
    {
        return rows == other.rows && qubits == other.qubits;
    }

    void CopyFrom(const PackedTableau &other) noexcept
    {
        assert(HasSameShape(other));
        if (this == &other || !rows)
            return;
        std::memcpy(bits.get(), other.bits.get(), WordOffset(rows) * sizeof(Word));
        if (!hasWritableView && !other.hasWritableView)
        {
            std::memcpy(phases.get(), other.phases.get(), rows);
            return;
        }
        for (size_t r = 0; r < rows; ++r)
        {
            if (hasWritableView && (phases[r] & WritablePhaseFlag))
                phases[r] = uint8_t(WritablePhaseFlag + other.Storage(r).Sign(words));
            else
                phases[r] = other.phases[r] & PhaseEncodingMask;
        }
    }

    static void CopyInversePair(PackedTableau &x, PackedTableau &z, const PackedTableau &fromX,
                                const PackedTableau &fromZ) noexcept
    {
        x.CopyFrom(fromX);
        z.CopyFrom(fromZ);
    }

    static void CloneInversePair(PackedTableau &x, PackedTableau &z, const PackedTableau &fromX,
                                 const PackedTableau &fromZ)
    {
        PackedTableau newX(fromX), newZ(fromZ);
        x.swap(newX);
        z.swap(newZ);
    }

    void clear() noexcept
    {
        PackedTableau empty;
        swap(empty);
    }

    void Clear() noexcept
    {
        if (!rows)
            return;
        std::fill_n(bits.get(), WordOffset(rows), Word(0));
        if (!hasWritableView)
            std::fill_n(phases.get(), rows, uint8_t(0));
        else
            for (size_t r = 0; r < rows; ++r)
                phases[r] &= WritablePhaseFlag;
    }

    void swap(PackedTableau &other) noexcept
    {
        std::swap(rows, other.rows);
        std::swap(qubits, other.qubits);
        std::swap(words, other.words);
        std::swap(stride, other.stride);
        std::swap(hasWritableView, other.hasWritableView);
        bits.swap(other.bits);
        phases.swap(other.phases);
    }

    TableauRow<false> operator[](size_t row) noexcept
    {
        assert(row < rows);
        auto result = EditRow(row);
        phases[row] |= WritablePhaseFlag;
        hasWritableView = true;
        return result;
    }

    TableauRow<true> operator[](size_t row) const noexcept
    {
        assert(row < rows);
        const auto s = Storage(row);
        return {{words ? s.x : nullptr, qubits}, {words ? s.z : nullptr, qubits}, {s.phase, s.x, words}};
    }

    // If an image is diagonal it has no Y factors. Its Hermitian sign
    // can then be read directly from either phase representation.
    bool DiagonalSign(size_t row) const noexcept
    {
        const auto phase = phases[row];
        return (phase & ((phase & OrderedPhaseFlag) ? 2U : 1U)) != 0;
    }

    // Accumulate in the ordered i^phase X^x Z^z representation.
    void MultiplyInto(size_t row, Word *x, Word *z, unsigned &phase) const noexcept
    {
        const auto source = Storage(row);
        phase += source.OrderedPhase(words) + 2 * Popcount(XorProduct(x, z, source.x, source.z, words));
    }

    // All subsequent observables commute with this measured row. After rebasing,
    // a row that had X at the pivot has Z there, and all others have identity.
    void RebaseCommutingRowsAfter(size_t measured, size_t pivot) noexcept
    {
        const size_t w = pivot / 64;
        const Word mask = Word(1) << (pivot % 64);
        for (size_t next = measured + 1; next < rows; ++next)
        {
            auto row = Storage(next);
            if (row.x[w] & mask)
            {
                MultiplyRow(next, *this, measured);
                // The product has no X at the pivot, so setting Z preserves its phase.
                row.z[w] |= mask;
            }
            else if (row.z[w] & mask)
                row.z[w] &= ~mask;
        }
    }

    void SwapRows(size_t a, size_t b) noexcept
    {
        if (a != b)
            Exchange(a, *this, b);
    }

    bool operator==(const PackedTableau &other) const noexcept
    {
        if (!HasSameShape(other))
            return false;
        for (size_t r = 0; r < rows; ++r)
            if (!((*this)[r] == other[r]))
                return false;
        return true;
    }

  private:
    friend class InverseMap;

    PackedTableau(size_t nrRows, size_t nrQubits, bool zero)
        : rows(nrRows), qubits(nrQubits), words(nrQubits / 64 + (nrQubits % 64 != 0))
    {
        const auto maxWords = std::vector<Word>().max_size();
        if (nrRows > std::vector<uint8_t>().max_size() || (stride && nrRows > maxWords / stride))
            throw std::length_error("Clifford tableau exceeds container capacity");
        if (!nrRows)
            return;
        // A zero-width scratch row still has a sign; give empty word ranges a valid base.
        bits.reset(new Word[std::max(size_t(1), WordOffset(nrRows))]);
        phases.reset(new uint8_t[nrRows]);
        if (zero)
        {
            std::fill_n(bits.get(), WordOffset(nrRows), Word(0));
            std::fill_n(phases.get(), nrRows, uint8_t(0));
        }
    }

    static constexpr size_t CacheLineWords = 64 / sizeof(Word);

    size_t WordOffset(size_t row) const noexcept
    {
        return row * stride;
    }

    RowStorage Storage(size_t row) const noexcept
    {
        Word *x = &bits[WordOffset(row)];
        return {x, x + words, &phases[row]};
    }

    TableauRow<false> EditRow(size_t row) noexcept
    {
        auto s = Storage(row);
        if (*s.phase & OrderedPhaseFlag)
            *s.phase = s.Sign(words);
        return {{words ? s.x : nullptr, qubits}, {words ? s.z : nullptr, qubits}, {s.phase, s.x, words}};
    }

    // Callers exchange disjoint rows. Fixed-size blocks can move both planes
    // without the overlap checks in a general range swap.
    template <size_t Count> static void ExchangeWords(Word *left, Word *right) noexcept
    {
        Word saved[Count];
        std::memcpy(saved, left, sizeof(saved));
        std::memcpy(left, right, sizeof(saved));
        std::memcpy(right, saved, sizeof(saved));
    }

    void Exchange(size_t a, PackedTableau &other, size_t b) noexcept
    {
        if (words == 1)
            ExchangeWords<2>(&bits[2 * a], &other.bits[2 * b]);
        else
        {
            Word *left = &bits[WordOffset(a)], *right = &other.bits[other.WordOffset(b)];
            if (words % 2 != 0)
            {
                ExchangeWords<2>(left, right);
                left += 2;
                right += 2;
            }
            for (size_t pairs = words / 2; pairs != 0; --pairs, left += 4, right += 4)
                ExchangeWords<4>(left, right);
        }
        if (!hasWritableView && !other.hasWritableView)
        {
            std::swap(phases[a], other.phases[b]);
            return;
        }
        const auto aPhase = phases[a], bPhase = other.phases[b];
        phases[a] = bPhase & PhaseEncodingMask;
        other.phases[b] = aPhase & PhaseEncodingMask;
        if (aPhase & WritablePhaseFlag)
            phases[a] = uint8_t(WritablePhaseFlag + Storage(a).Sign(words));
        if (bPhase & WritablePhaseFlag)
            other.phases[b] = uint8_t(WritablePhaseFlag + other.Storage(b).Sign(words));
    }

    // XOR the two Pauli strings and return the parity mask for commuting left Z past right X.
    static Word XorProduct(Word *x, Word *z, const Word *rxWords, const Word *rzWords, size_t words) noexcept
    {
        Word parity = 0;
        size_t w = 0;
#if !defined(QCSIM_DISABLE_SIMD) && !defined(QCSIM_DISABLE_AVX2) && (defined(__AVX2__) || defined(_M_AVX2))
        __m256i accumulated = _mm256_setzero_si256();
        for (; w + 4 <= words; w += 4)
        {
            const auto lx = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(x + w));
            const auto lz = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(z + w));
            const auto rx = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(rxWords + w));
            const auto rz = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(rzWords + w));
            accumulated = _mm256_xor_si256(accumulated, _mm256_and_si256(lz, rx));
            _mm256_storeu_si256(reinterpret_cast<__m256i *>(x + w), _mm256_xor_si256(lx, rx));
            _mm256_storeu_si256(reinterpret_cast<__m256i *>(z + w), _mm256_xor_si256(lz, rz));
        }
        alignas(32) Word lanes[4];
        _mm256_store_si256(reinterpret_cast<__m256i *>(lanes), accumulated);
        parity = lanes[0] ^ lanes[1] ^ lanes[2] ^ lanes[3];
#endif
        for (; w < words; ++w)
        {
            parity ^= z[w] & rxWords[w];
            x[w] ^= rxWords[w];
            z[w] ^= rzWords[w];
        }
        return parity;
    }

    // Short rows have two adjacent, unpadded planes. Compute the phase before
    // XORing both planes as one fixed-size block.
    template <size_t Words>
    void MultiplyShortRow(size_t a, const PackedTableau &other, size_t b, unsigned phase) noexcept
    {
        Word *left = &bits[2 * Words * a];
        const Word *right = &other.bits[2 * Words * b];
        Word parity = 0;
        for (size_t w = 0; w < Words; ++w)
            parity ^= left[Words + w] & right[w];
        for (size_t w = 0; w < 2 * Words; ++w)
            left[w] ^= right[w];
        phases[a] = static_cast<uint8_t>(OrderedPhaseFlag + ((phase + 2 * Popcount(parity)) & 3U));
    }

    // Ordered multiplication needs one parity reduction: passing the left Z factors
    // through the right X factors contributes (-1)^(z_left . x_right).
    void MultiplyRow(size_t a, const PackedTableau &other, size_t b, unsigned extraPhase = 0) noexcept
    {
        // Exposed writable rows retain Hermitian signs and take the general path.
        if (words <= 3 && (phases[a] & other.phases[b] & OrderedPhaseFlag))
        {
            const unsigned phase = phases[a] + other.phases[b] + extraPhase;
            switch (words)
            {
            case 1:
                return MultiplyShortRow<1>(a, other, b, phase);
            case 2:
                return MultiplyShortRow<2>(a, other, b, phase);
            case 3:
                return MultiplyShortRow<3>(a, other, b, phase);
            }
        }
        auto left = Storage(a);
        const auto right = other.Storage(b);
        if (left.Writable())
        {
            EditRow(a).Multiply(other[b], extraPhase);
            return;
        }
        const unsigned phase = left.OrderedPhase(words) + right.OrderedPhase(words) + extraPhase;
        const Word parity = XorProduct(left.x, left.z, right.x, right.z, words);
        *left.phase = static_cast<uint8_t>(OrderedPhaseFlag + ((phase + 2 * Popcount(parity)) & 3U));
    }

    void Negate(size_t row) noexcept
    {
        phases[row] ^= (phases[row] & OrderedPhaseFlag) ? 2 : 1;
    }

    size_t rows = 0, qubits = 0, words = 0;
    // Shift the pivot column across cache sets when wide row strides are whole cache lines.
    size_t stride = 2 * words + (words >= 16 && words % CacheLineWords == 0);
    bool hasWritableView = false;
    std::unique_ptr<Word[]> bits;
    std::unique_ptr<uint8_t[]> phases;
};

// Measuring physical Z_q is random exactly when its image has an X part; the
// pivot is the image's lowest logical X bit.
template <bool C> bool FindPivot(const TableauRow<C> &row, size_t &pivot) noexcept
{
    for (size_t w = 0; w < row.Words(); ++w)
        if (row.X.words[w])
        {
            pivot = 64 * w + TrailingZero(row.X.words[w]);
            return true;
        }
    return false;
}

// Multiply the image of the physical one-qubit Pauli ('X', 'Y' or 'Z') on
// qubit q into result, using Y = i X Z.
inline void MultiplyImage(TableauRow<false> result, const PackedTableau &inverseX, const PackedTableau &inverseZ,
                          size_t q, char pauli) noexcept
{
    if (pauli != 'Z')
        result.Multiply(inverseX[q]);
    if (pauli != 'X')
        result.Multiply(inverseZ[q], pauli == 'Y' ? 1 : 0);
}

// The images form a signed symplectic basis exactly when they have the
// canonical Pauli commutation relations.
inline bool IsSymplectic(const PackedTableau &inverseX, const PackedTableau &inverseZ) noexcept
{
    const size_t n = inverseZ.size();
    for (size_t left = 0; left < n; ++left)
    {
        for (size_t right = left; right < n; ++right)
            if (inverseX[left].Anticommutes(inverseX[right]) || inverseZ[left].Anticommutes(inverseZ[right]))
                return false;
        for (size_t right = 0; right < n; ++right)
            if (inverseX[left].Anticommutes(inverseZ[right]) != (left == right))
                return false;
    }
    return true;
}

// Below 512 qubits a packed projection stays serial. Larger teams need a
// wider tableau to amortize the barrier on every random measurement.
inline int CollapseWorkers(size_t qubits, bool enableMultithreading) noexcept
{
#ifdef _OPENMP
    if (enableMultithreading && qubits >= 512)
    {
        const size_t wideTeam = std::max<size_t>(16, qubits / 1024);
        return static_cast<int>(std::min({qubits / 128, wideTeam, size_t(omp_get_max_threads())}));
    }
#else
    (void)qubits;
    (void)enableMultithreading;
#endif
    return 1;
}

// The inverse images x[q] = U^dagger X_q U and z[q] = U^dagger Z_q U of a
// Clifford map U. Appending G to U maps every image P to U^dagger G^dagger P G U,
// so each gate touches a constant number of rows. The map does not own storage;
// callers validate qubits and invalidate their own caches.
class InverseMap
{
  public:
    InverseMap(PackedTableau &inverseX, PackedTableau &inverseZ) noexcept : x(inverseX), z(inverseZ)
    {
        assert(x.size() == z.size());
    }

    void SetIdentity() noexcept
    {
        x.Clear();
        z.Clear();
        for (size_t q = 0; q < z.size(); ++q)
        {
            x.EditRow(q).X[q] = true;
            z.EditRow(q).Z[q] = true;
            if (!(x.phases[q] & WritablePhaseFlag))
                x.phases[q] = OrderedPhaseFlag;
            if (!(z.phases[q] & WritablePhaseFlag))
                z.phases[q] = OrderedPhaseFlag;
        }
    }

    void ApplyH(size_t q) noexcept
    {
        x.Exchange(q, z, q);
    }

    void ApplyS(size_t q) noexcept
    {
        x.MultiplyRow(q, z, q, 3);
    }

    void ApplySdg(size_t q) noexcept
    {
        x.MultiplyRow(q, z, q, 1);
    }

    void ApplyX(size_t q) noexcept
    {
        z.Negate(q);
    }

    void ApplyY(size_t q) noexcept
    {
        x.Negate(q);
        z.Negate(q);
    }

    void ApplyZ(size_t q) noexcept
    {
        x.Negate(q);
    }

    void ApplySx(size_t q) noexcept
    {
        z.MultiplyRow(q, x, q, 3);
    }

    void ApplySxDag(size_t q) noexcept
    {
        z.MultiplyRow(q, x, q, 1);
    }

    void ApplyK(size_t q) noexcept
    {
        z.MultiplyRow(q, x, q, 3);
        x.Negate(q);
    }

    void ApplyCX(size_t target, size_t control) noexcept
    {
        x.MultiplyRow(control, x, target);
        z.MultiplyRow(target, z, control);
    }

    void ApplyCY(size_t target, size_t control) noexcept
    {
        ApplySdg(target);
        ApplyCX(target, control);
        ApplyS(target);
    }

    void ApplyCZ(size_t target, size_t control) noexcept
    {
        x.MultiplyRow(target, z, control);
        x.MultiplyRow(control, z, target);
    }

    void ApplySwap(size_t a, size_t b) noexcept
    {
        x.SwapRows(a, b);
        z.SwapRows(a, b);
    }

    void ApplyISwap(size_t a, size_t b) noexcept
    {
        ApplyS(a);
        ApplyS(b);
        ApplyCZ(a, b);
        ApplySwap(a, b);
    }

    void ApplyISwapDag(size_t a, size_t b) noexcept
    {
        ApplySdg(a);
        ApplySdg(b);
        ApplyCZ(a, b);
        ApplySwap(a, b);
    }

    // One signed pi/2 rotation exp(-+i pi/4 P) about the one-qubit Pauli P
    // ('X', 'Y' or 'Z'), up to global phase. Images of the operators that
    // anticommute with P become i^e image(P) * row = i^(e+2) row * image(P),
    // with e = 1 for the rotation and e = 3 for its inverse. scratch holds
    // image(Y); the X and Z images are rows already.
    void ApplyQuarterTurn(size_t q, char axis, bool inverse, TableauRow<false> scratch) noexcept
    {
        const unsigned extraPhase = inverse ? 1 : 3;
        if (axis == 'X')
            z.MultiplyRow(q, x, q, extraPhase);
        else if (axis == 'Z')
            x.MultiplyRow(q, z, q, extraPhase);
        else
        {
            scratch.Clear();
            MultiplyImage(scratch, x, z, q, 'Y');
            x.EditRow(q).Multiply(scratch, extraPhase);
            z.EditRow(q).Multiply(scratch, extraPhase);
        }
    }

    // Rebase after a random measurement of physical Z_qubit, whose image has
    // logical X at pivot. Afterwards that image is logical Z_pivot and the
    // outcome is folded into the signs, so a zero logical input stays zero.
    // With outcome false this is the outcome-independent change of basis
    // used by frames that record outcomes in their component labels.
    // measured is scratch storage of the same width.
    void CollapseZ(size_t qubit, size_t pivot, bool outcome, TableauRow<false> measured, int workers) noexcept
    {
        // Fixed-width kernels reuse the measured image across unpadded rows.
        switch (z.words)
        {
        case 1:
            return CollapseShort<1>(qubit, pivot, outcome);
        case 2:
            return CollapseShort<2>(qubit, pivot, outcome);
        case 3:
            return CollapseShort<3>(qubit, pivot, outcome);
        case 4:
            return CollapseShort<4>(qubit, pivot, outcome);
        case 5:
            return CollapseShort<5>(qubit, pivot, outcome);
        case 6:
            return CollapseShort<6>(qubit, pivot, outcome);
        case 7:
            return CollapseShort<7>(qubit, pivot, outcome);
        case 8:
            // At 512 qubits CollapseWorkers can already select a parallel scan.
            if (workers <= 1)
                return CollapseShort<8>(qubit, pivot, outcome);
            break;
        }
        measured.CopyFrom(std::as_const(z)[qubit]);
        const size_t pivotWord = pivot / 64;
        const Word mask = Word(1) << (pivot % 64);
        const unsigned measuredPhase = z.Storage(qubit).OrderedPhase(z.words);
        const auto update = [&](PackedTableau &table, size_t q, bool anticommutes) {
            auto row = table.Storage(q);
            if (!((row.x[pivotWord] | row.z[pivotWord]) & mask) && !anticommutes)
                return;
            if (!(row.x[pivotWord] & mask))
            {
                // This slot has no Y at the pivot before or after the change.
                if (anticommutes)
                    row.x[pivotWord] |= mask;
                if (row.z[pivotWord] & mask)
                    row.z[pivotWord] &= ~mask;
                return;
            }
            const unsigned phase =
                row.OrderedPhase(table.words) + measuredPhase + 2 * unsigned(anticommutes != outcome);
            // The rebasing phase uses X_left . Z_measured. Exchanging the X and Z
            // arguments gives that parity and applies the same wordwise XOR.
            const Word parity =
                PackedTableau::XorProduct(row.z, row.x, measured.Z.words, measured.X.words, table.words);
            row.x[pivotWord] = (row.x[pivotWord] & ~mask) | (anticommutes ? mask : 0);
            row.z[pivotWord] |= mask;
            row.SetOrdered(phase + 2 * Popcount(parity), table.words);
        };
        const size_t n = z.size();
        const auto visit = [&](size_t begin, size_t end) {
            for (size_t q = begin; q < end; ++q)
                update(x, q, q == qubit);
            for (size_t q = begin; q < end; ++q)
                update(z, q, false);
        };
        if (workers <= 1)
        {
            visit(0, n);
            return;
        }
        // A worker walks adjacent rows from each slab. A block covers 64 phase bytes.
        constexpr int rowsPerBlock = 64;
#pragma omp parallel for num_threads(workers)
        for (long long first = 0; first < static_cast<long long>(n); first += rowsPerBlock)
        {
            const size_t begin = static_cast<size_t>(first);
            visit(begin, std::min(n, begin + rowsPerBlock));
        }
    }

  private:
    template <size_t W> void CollapseShort(size_t qubit, size_t pivot, bool outcome) noexcept
    {
        const auto measured = z.Storage(qubit);
        const unsigned measuredPhase = measured.OrderedPhase(W);
        std::array<Word, W> mx, mz;
        std::copy_n(measured.x, W, mx.begin());
        std::copy_n(measured.z, W, mz.begin());
        const size_t pivotWord = W == 1 ? 0 : pivot / 64;
        const Word mask = Word(1) << (pivot % 64);
        const auto project = [&](PackedTableau &table, bool imageX) {
            // These widths use two adjacent, unpadded planes per row.
            if constexpr (W > 4)
            {
                const auto update = [&](size_t q, Word *bits) {
                    const bool anticommutes = imageX && q == qubit;
                    if (!(bits[pivotWord] & mask))
                    {
                        bits[pivotWord] |= anticommutes ? mask : 0;
                        bits[W + pivotWord] &= ~mask;
                        return;
                    }
                    RowStorage row{bits, bits + W, &table.phases[q]};
                    const unsigned phase = row.OrderedPhase(W) + measuredPhase + 2 * unsigned(anticommutes != outcome);
                    // Reversing the planes accumulates old X & measured Z for the rebasing phase.
                    const Word overlap = PackedTableau::XorProduct(row.z, row.x, mz.data(), mx.data(), W);
                    row.x[pivotWord] = (row.x[pivotWord] & ~mask) | (anticommutes ? mask : 0);
                    row.z[pivotWord] |= mask;
                    row.SetOrdered(phase + 2 * Popcount(overlap), W);
                };
                // A sparse pivot can leave a group of rows untouched. The X image
                // of the measured qubit must still be updated when its pivot is clear.
                constexpr size_t group = 4;
                size_t q = 0;
                Word *bits = table.bits.get();
                for (; table.rows - q >= group; q += group, bits += 2 * W * group)
                {
                    Word active = 0;
                    for (size_t k = 0; k < group; ++k)
                        active |= bits[2 * W * k + pivotWord] | bits[2 * W * k + W + pivotWord];
                    if ((active & mask) || (imageX && q <= qubit && qubit < q + group))
                        for (size_t k = 0; k < group; ++k)
                            update(q + k, bits + 2 * W * k);
                }
                for (; q < table.rows; ++q, bits += 2 * W)
                    update(q, bits);
                return;
            }
            Word *bits = table.bits.get();
            for (size_t q = 0; q < table.rows; ++q, bits += 2 * W)
            {
                const bool anticommutes = imageX && q == qubit;
                if (!(bits[pivotWord] & mask))
                {
                    bits[pivotWord] |= anticommutes ? mask : 0;
                    bits[W + pivotWord] &= ~mask;
                    continue;
                }
                RowStorage row{bits, bits + W, &table.phases[q]};
                const unsigned phase = row.OrderedPhase(W) + measuredPhase + 2 * unsigned(anticommutes != outcome);
                Word overlap = 0;
                for (size_t w = 0; w < W; ++w)
                {
                    const Word rx = row.x[w];
                    overlap ^= rx & mz[w];
                    Word nx = rx ^ mx[w], nz = row.z[w] ^ mz[w];
                    if (w == pivotWord)
                    {
                        nx = (nx & ~mask) | (anticommutes ? mask : 0);
                        nz |= mask;
                    }
                    row.x[w] = nx;
                    row.z[w] = nz;
                }
                row.SetOrdered(phase + 2 * Popcount(overlap), W);
            }
        };
        project(x, true);
        project(z, false);
    }

    PackedTableau &x;
    PackedTableau &z;
};

} // namespace detail
} // namespace Clifford
} // namespace QC
