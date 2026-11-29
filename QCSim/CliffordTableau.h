#pragma once

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdint>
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
    const Pointer &words;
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

// A logical row keeps its slot when two Clifford images exchange places. Views reference
// its word pointers, so an ImageX/ImageZ view continues to follow the physical observable.
struct RowStorage
{
    Word *x = nullptr;
    Word *z = nullptr;
    // 0/1 is a Hermitian sign. 4..7 encode the exponent in i^e X^x Z^z.
    uint8_t *phase = nullptr;
    bool writableView = false;
    bool foreign = false;

    unsigned Ys(size_t words) const noexcept
    {
        unsigned count = 0;
        for (size_t w = 0; w < words; ++w)
            count += Popcount(x[w] & z[w]);
        return count;
    }

    bool Sign(size_t words) const noexcept
    {
        return *phase < 4 ? *phase != 0 : ((unsigned(*phase) - Ys(words)) & 2U) != 0;
    }

    unsigned OrderedPhase(size_t words) const noexcept
    {
        return *phase >= 4 ? *phase & 3U : (2U * *phase + Ys(words)) & 3U;
    }
};

template <bool Const> struct SignReference
{
    std::conditional_t<Const, const RowStorage *, RowStorage *> row;
    size_t words;

    operator bool() const noexcept
    {
        return row->Sign(words);
    }

    SignReference &operator=(bool sign) noexcept
    {
        static_assert(!Const, "Read-only row");
        *row->phase = sign;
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
            *row->phase ^= *row->phase >= 4 ? 2 : 1;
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
        for (size_t w = 0; w < Words(); ++w)
            if (X.words[w])
                return true;
        return false;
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

// The words occupy one slab per table. A pair of inverse tables can exchange rows across their two slabs.
class PackedTableau
{
  public:
    PackedTableau() = default;

    explicit PackedTableau(size_t rows) : PackedTableau(rows, rows)
    {
    }

    PackedTableau(size_t rows, size_t qubits) : PackedTableau(rows, qubits, true)
    {
    }

    PackedTableau(const PackedTableau &other) : PackedTableau(other.rows, other.qubits, false)
    {
        CopyFrom(other);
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
        if (this == &other)
            return;
        if (!permuted && !other.permuted && !hasWritableView)
        {
            if (rows)
                std::copy_n(other.bits.get(), SlabWords(), bits.get());
            return;
        }
        for (size_t r = 0; r < rows; ++r)
        {
            if (words)
                std::copy_n(other.slots[r].x, 2 * words, slots[r].x);
            *slots[r].phase = slots[r].writableView ? other.slots[r].Sign(words) : *other.slots[r].phase;
        }
    }

    // Preserve the physical layout of an inverse pair. Both slabs, including their phases,
    // can then be copied consecutively even after gates have permuted rows between them.
    static void CopyInversePair(PackedTableau &x, PackedTableau &z, const PackedTableau &fromX,
                                const PackedTableau &fromZ) noexcept
    {
        assert(x.HasSameShape(fromX) && z.HasSameShape(fromZ) && x.HasSameShape(z));
        if (&x == &fromX || x.empty())
            return;
        if (x.hasWritableView || z.hasWritableView || !x.CanPairWith(z) || !fromX.CanPairWith(fromZ))
        {
            x.CopyFrom(fromX);
            z.CopyFrom(fromZ);
            return;
        }
        if (fromX.partner)
        {
            x.partner = z.bits;
            z.partner = x.bits;
        }
        x.CopySlab(fromX, fromZ, z);
        z.CopySlab(fromZ, fromX, x);
    }

    static void CloneInversePair(PackedTableau &x, PackedTableau &z, const PackedTableau &fromX,
                                 const PackedTableau &fromZ)
    {
        PackedTableau newX(fromX.rows, fromX.qubits, false), newZ(fromZ.rows, fromZ.qubits, false);
        CopyInversePair(newX, newZ, fromX, fromZ);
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
        if (!permuted)
        {
            if (rows)
                std::fill_n(bits.get(), SlabWords(), Word(0));
            return;
        }
        for (auto &slot : slots)
        {
            if (words)
                std::fill_n(slot.x, 2 * words, Word(0));
            *slot.phase = 0;
        }
    }

    void swap(PackedTableau &other) noexcept
    {
        std::swap(rows, other.rows);
        std::swap(qubits, other.qubits);
        std::swap(words, other.words);
        std::swap(permuted, other.permuted);
        std::swap(hasWritableView, other.hasWritableView);
        std::swap(identity, other.identity);
        std::swap(revision, other.revision);
        std::swap(layout, other.layout);
        bits.swap(other.bits);
        partner.swap(other.partner);
        slots.swap(other.slots);
    }

    TableauRow<false> operator[](size_t row) noexcept
    {
        assert(row < rows);
        // A caller can retain and edit a word directly. Keep this logical row's address
        // and Hermitian sign stable even across subsequent Clifford gate operations.
        hasWritableView = slots[row].writableView = true;
        return EditRow(row);
    }

    TableauRow<true> operator[](size_t row) const noexcept
    {
        assert(row < rows);
        const auto &s = slots[row];
        return {{s.x, qubits}, {s.z, qubits}, {&s, words}};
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

    PackedTableau(size_t rows, size_t qubits, bool zero)
        : rows(rows), qubits(qubits), words(qubits / 64 + (qubits % 64 != 0))
    {
        const size_t maxWords = std::vector<Word>().max_size();
        const size_t phaseWords = rows / sizeof(Word) + (rows % sizeof(Word) != 0);
        if (words > maxWords / 2 || phaseWords > maxWords || (words && rows > (maxWords - phaseWords) / (2 * words)) ||
            (PadsRowGroups() && rows / RowsPerGroup > (maxWords - phaseWords - 2 * rows * words) / PaddingWords))
            throw std::length_error("Clifford tableau exceeds container capacity");
        slots.resize(rows);
        if (!rows)
            return;
        bits.reset(new Word[SlabWords()]);
        if (zero)
            std::fill_n(bits.get(), SlabWords(), Word(0));
        else
        {
            bits[SlabWords() - 1] = 0; // initialize unused bytes in the final phase word
            if (PadsRowGroups())
                for (size_t group = 1; group <= rows / RowsPerGroup; ++group)
                    std::fill_n(bits.get() + WordOffset(group * RowsPerGroup) - PaddingWords, PaddingWords, Word(0));
        }
        for (size_t r = 0; r < rows; ++r)
        {
            slots[r].x = words ? bits.get() + WordOffset(r) : nullptr;
            slots[r].z = words ? slots[r].x + words : nullptr;
            slots[r].phase = Phases() + r;
        }
    }

    // Scanning a pivot column in wide rows with an even cache-line stride repeatedly
    // hits the same cache sets. Offset each group by one line while preserving row alignment.
    static constexpr size_t RowsPerGroup = 4;
    static constexpr size_t PaddingWords = 64 / sizeof(Word);

    bool PadsRowGroups() const noexcept
    {
        return words >= 16 && words % PaddingWords == 0;
    }

    size_t WordOffset(size_t row) const noexcept
    {
        return 2 * row * words + (PadsRowGroups() ? row / RowsPerGroup * PaddingWords : 0);
    }

    size_t SlabWords() const noexcept
    {
        return WordOffset(rows) + rows / sizeof(Word) + (rows % sizeof(Word) != 0);
    }

    uint8_t *Phases() const noexcept
    {
        return reinterpret_cast<uint8_t *>(bits.get() + WordOffset(rows));
    }

    bool CanPairWith(const PackedTableau &other) const noexcept
    {
        return (!partner || partner == other.bits) && (!other.partner || other.partner == bits);
    }

    void CopySlab(const PackedTableau &from, const PackedTableau &fromPeer, const PackedTableau &peer) noexcept
    {
        std::copy_n(from.bits.get(), SlabWords(), bits.get());
        if (layout == from.layout)
            return;
        for (size_t r = 0; r < rows; ++r)
        {
            const auto &source = from.slots[r];
            auto &dest = slots[r];
            const auto &origin = source.foreign ? fromPeer : from;
            const auto &target = source.foreign ? peer : *this;
            dest.foreign = source.foreign;
            dest.x = words ? target.bits.get() + (source.x - origin.bits.get()) : nullptr;
            dest.z = words ? dest.x + words : nullptr;
            dest.phase = target.Phases() + (source.phase - origin.Phases());
        }
        permuted = from.permuted;
        layout = from.layout;
    }

    void ChangedLayout() noexcept
    {
        // Copies remember their source layout. Only a new permutation needs a fresh
        // generation; repeated snapshots then need just the two contiguous copies.
        if (!identity)
        {
            static std::atomic<uint64_t> nextIdentity{1};
            identity = nextIdentity.fetch_add(1, std::memory_order_relaxed);
        }
        layout = {identity, ++revision};
        permuted = true;
    }

    TableauRow<false> EditRow(size_t row) noexcept
    {
        auto &s = slots[row];
        if (*s.phase >= 4)
            *s.phase = s.Sign(words);
        return {{s.x, qubits}, {s.z, qubits}, {&s, words}};
    }

    void Exchange(size_t a, PackedTableau &other, size_t b) noexcept
    {
        auto &left = slots[a], &right = other.slots[b];
        if (words == 1)
        {
            std::swap(*left.x, *right.x);
            std::swap(*left.z, *right.z);
            std::swap(*left.phase, *right.phase);
            if (left.writableView)
                *left.phase = left.Sign(words);
            if (right.writableView)
                *right.phase = right.Sign(words);
            return;
        }
        if (left.writableView || right.writableView)
        {
            detail::SwapRows(EditRow(a), other.EditRow(b));
            return;
        }
        if (this != &other && partner != other.bits)
        {
            // Two inverse tables can exchange row pointers while each retains ownership
            // of both slabs. Unrelated or independently copied tables remain self-contained.
            if (partner || other.partner)
            {
                detail::SwapRows(EditRow(a), other.EditRow(b));
                return;
            }
            partner = other.bits;
            other.partner = bits;
        }
        std::swap(left.x, right.x);
        std::swap(left.z, right.z);
        std::swap(left.phase, right.phase);
        std::swap(left.foreign, right.foreign);
        if (this != &other)
        {
            left.foreign = !left.foreign;
            right.foreign = !right.foreign;
        }
        ChangedLayout();
        if (this != &other)
            other.ChangedLayout();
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

    // Ordered multiplication needs one parity reduction: passing the left Z factors
    // through the right X factors contributes (-1)^(z_left . x_right).
    void MultiplyRow(size_t a, const PackedTableau &other, size_t b, unsigned extraPhase = 0) noexcept
    {
        auto &left = slots[a];
        const auto &right = other.slots[b];
        if (left.writableView)
        {
            EditRow(a).Multiply(other[b], extraPhase);
            return;
        }
        const unsigned phase = left.OrderedPhase(words) + right.OrderedPhase(words) + extraPhase;
        if (words == 1)
        {
            const Word overlap = left.z[0] & right.x[0];
            left.x[0] ^= right.x[0];
            left.z[0] ^= right.z[0];
            *left.phase = static_cast<uint8_t>(4 + ((phase + 2 * Popcount(overlap)) & 3U));
            return;
        }
        const Word parity = XorProduct(left.x, left.z, right.x, right.z, words);
        *left.phase = static_cast<uint8_t>(4 + ((phase + 2 * Popcount(parity)) & 3U));
    }

    void Negate(size_t row) noexcept
    {
        auto &phase = *slots[row].phase;
        phase ^= phase >= 4 ? 2 : 1;
    }

    size_t rows = 0, qubits = 0, words = 0;
    bool permuted = false, hasWritableView = false;
    uint64_t identity = 0, revision = 0;
    std::pair<uint64_t, uint64_t> layout{};
    std::shared_ptr<Word[]> bits, partner;
    std::vector<RowStorage> slots;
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

// Packed rows need far less work than a bit-by-bit kernel. Keep at least 128
// rows per worker below the caller's OpenMP limit, and stay serial below 512.
inline int CollapseWorkers(size_t qubits, bool enableMultithreading) noexcept
{
#ifdef _OPENMP
    if (enableMultithreading && qubits >= 512)
        return static_cast<int>(std::min(qubits / 128, size_t(omp_get_max_threads())));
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
            if (!x.slots[q].writableView)
                *x.slots[q].phase = 4;
            if (!z.slots[q].writableView)
                *z.slots[q].phase = 4;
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
        measured.CopyFrom(std::as_const(z)[qubit]);
        unsigned measuredY = 0;
        for (size_t w = 0; w < measured.Words(); ++w)
            measuredY += Popcount(measured.X.words[w] & measured.Z.words[w]);
        const size_t pivotWord = pivot / 64;
        const Word mask = Word(1) << (pivot % 64);
        const unsigned measuredPhase = measuredY + 2 * unsigned(bool(measured.PhaseSign));
        const auto update = [&](PackedTableau &table, size_t q, bool anticommutes) {
            auto &row = table.slots[q];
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
            *row.phase = static_cast<uint8_t>(4 + ((phase + 2 * Popcount(parity)) & 3U));
            if (row.writableView)
                *row.phase = row.Sign(table.words);
        };
        const size_t n = z.size();
        if (workers <= 1)
        {
            for (size_t q = 0; q < n; ++q)
            {
                update(x, q, q == qubit);
                update(z, q, false);
            }
            return;
        }
#pragma omp parallel for num_threads(workers)
        for (long long q = 0; q < static_cast<long long>(n); ++q)
        {
            update(x, q, size_t(q) == qubit);
            update(z, q, false);
        }
    }

  private:
    PackedTableau &x;
    PackedTableau &z;
};

} // namespace detail
} // namespace Clifford
} // namespace QC
