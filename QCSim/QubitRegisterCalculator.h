#pragma once

#ifdef _WIN32
#include <windows.h>
#undef min
#undef max
#endif // _WIN32

#define _USE_MATH_DEFINES
#include <Eigen/Eigen>
#include <math.h>

#include <algorithm>
#include <chrono>
#include <complex>
#include <random>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>

#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#if !defined(QCSIM_DISABLE_SIMD) && (defined(__SSE2__) || defined(_M_X64) || defined(_M_AMD64))
#include <emmintrin.h>
#define QCSIM_SSE2 1
#endif

#if !defined(QCSIM_DISABLE_SIMD) && !defined(QCSIM_DISABLE_AVX2) && (defined(__AVX2__) || defined(_M_AVX2))
#include <immintrin.h>
#define QCSIM_AVX2 1
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include "BitOps.h"
#include "QuantumGate.h"
#include "StructuredGateOperations.h"

namespace QC
{

// Mixed-circuit measurements after SIMD favor serial execution below
// 14 qubits on both tested platforms. This default remains tunable.
inline constexpr size_t DefaultParallelMinBasisStates = 16384;

// Shared by calculator instantiations that use this cutoff. DensityMatrix has its own element cutoff.
inline std::atomic<size_t> &ParallelMinBasisStatesSetting()
{
    static std::atomic<size_t> value{DefaultParallelMinBasisStates};
    return value;
}

// The automatic team has one thread per this many basis states (density matrix elements).
inline constexpr size_t ParallelBasisStatesPerThread = 4096;

// 0 selects the automatic team size (see ParallelTeamSize), a positive value a fixed one.
inline std::atomic<int> &ParallelThreadsSetting()
{
    static std::atomic<int> value{0};
    return value;
}

#ifdef __linux__
// The CPUs allowed by the cgroup v2 CPU quotas (cpu.max) of this process and its ancestors, 0 if there is none.
// Containers limited with --cpus, or by Kubernetes CPU limits, otherwise see (and would use) every host CPU.
inline int CgroupCpuLimit()
{
    try
    {
        std::ifstream self("/proc/self/cgroup");
        std::string line, path;
        bool found = false;
        while (std::getline(self, line))
            if (line.rfind("0::", 0) == 0)
            {
                path = line.substr(3);
                found = true;
                break;
            }
        if (!found || path.empty() || path[0] != '/' || path.find("..") != std::string::npos)
            return 0;
        if (path == "/")
            path.clear();

        double limit = 0;
        for (;;)
        {
            std::ifstream max("/sys/fs/cgroup" + path + "/cpu.max");
            std::string quota;
            double period = 0;
            if (max >> quota >> period && quota != "max" && period > 0)
            {
                const double cpus = std::stod(quota) / period;
                if (cpus > 0 && (limit == 0 || cpus < limit))
                    limit = cpus;
            }
            if (path.empty())
                break;
            path.erase(path.find_last_of('/'));
        }
        return limit > 0 ? std::max(1, static_cast<int>(std::ceil(limit))) : 0;
    }
    catch (...)
    {
        return 0;
    }
}
#endif

// Logical processors available to this process, read once: the OpenMP processor count (which respects the
// affinity mask), reduced to the cgroup CPU quota on Linux.
inline int AvailableProcessors()
{
    static const int processors = [] {
#ifdef _OPENMP
        int count = omp_get_num_procs();
#else
        int count = static_cast<int>(std::thread::hardware_concurrency());
#endif
#ifdef __linux__
        const int quota = CgroupCpuLimit();
        if (quota > 0 && (count <= 0 || quota < count))
            count = quota;
#endif
        return std::max(count, 1);
    }();
    return processors;
}

// The OpenMP team for the parallel kernels of a register with this many basis states (density matrix elements),
// if it goes parallel at all (see SetParallelMinBasisStates). It depends only on the register size, so every kernel
// of a circuit uses the same team: changing the team size between regions was measured to be very costly with
// GCC's runtime. The automatic team has one thread per ParallelBasisStatesPerThread states (at least two), and at
// most half of the available processors. That leaves headroom: a team that, together with other busy threads,
// needs more CPUs than there are waits at every barrier for a descheduled thread, and was measured to become about
// a thousand times slower. Leaving out the second hardware thread of each core costs little, since large registers
// are limited by memory bandwidth. A fixed team (SetParallelThreads) replaces the automatic one. Either is bounded
// by omp_get_max_threads(), so OMP_NUM_THREADS and omp_set_num_threads still limit it. Calls from inside a parallel
// region run serially, to avoid oversubscription.
inline int ParallelTeamSize(size_t nrBasisStates)
{
#ifdef _OPENMP
    if (omp_in_parallel())
        return 1;
    int threads = ParallelThreadsSetting().load(std::memory_order_relaxed);
    if (threads <= 0)
    {
        const size_t wanted = std::max<size_t>(2, nrBasisStates / ParallelBasisStatesPerThread);
        const size_t limit = static_cast<size_t>(std::max(1, AvailableProcessors() / 2));
        threads = static_cast<int>(std::min(wanted, limit));
    }
    return std::max(1, std::min(threads, omp_get_max_threads()));
#else
    (void)nrBasisStates;
    return 1;
#endif
}

template <class VectorClass = Eigen::VectorXcd, class MatrixClass = Eigen::MatrixXcd> class QubitRegisterCalculator
{
  public:
    using GateClass = Gates::QuantumGateWithOp<MatrixClass>;

    QubitRegisterCalculator() = default;
    virtual ~QubitRegisterCalculator() = default;

    // No output register is required. The descriptor remains valid under
    // conjugation: all arithmetic coefficients come from the supplied matrix.
    static inline void ApplyGateInPlace(VectorClass &state, const MatrixClass &matrix,
                                        const Gates::GateStructure &structure, const std::array<size_t, 3> &bits,
                                        unsigned gateQubits, size_t count, bool parallel)
    {
        assert(gateQubits >= 1 && gateQubits <= 3 && structure.controls < gateQubits);
        if (parallel)
        {
            if (gateQubits == 1)
                DispatchGate<true, 1>(structure, state, matrix, bits, count);
            else if (gateQubits == 2)
                DispatchGate<true, 2>(structure, state, matrix, bits, count);
            else
                DispatchGate<true, 3>(structure, state, matrix, bits, count);
        }
        else
        {
            if (gateQubits == 1)
                DispatchGate<false, 1>(structure, state, matrix, bits, count);
            else if (gateQubits == 2)
                DispatchGate<false, 2>(structure, state, matrix, bits, count);
            else
                DispatchGate<false, 3>(structure, state, matrix, bits, count);
        }
    }

    using RotationCoefficients = std::vector<std::array<double, 2>>;

    // Prepare before either density-matrix pass: allocation and trigonometry
    // happen once, and the bra pass conjugates the coefficients as it reads them.
    static RotationCoefficients PrepareStructuredRotation(const Gates::StructuredGateView &gate)
    {
        RotationCoefficients coefficients(gate.angles.size());
        for (size_t i = 0; i < gate.angles.size(); ++i)
            detail::RotationHalfAngleCosSin(gate.angles[i], coefficients[i][0], coefficients[i][1]);
        return coefficients;
    }

    // The caller validates qubit ranges and table sizes once. The shift maps the
    // operation onto ket or bra bits of a flattened density matrix. The gate is
    // read through a view, so its tables may belong to the caller's caller.
    // With adjointTables the tables are those of the adjoint operation: a
    // diagonal is read conjugated and the angles of a multiplexer negated (the
    // matrix of a controlled operation is taken as given). Coefficients, when
    // supplied, are the half-angle cosines and sines of the angles as stored.
    static void ApplyStructuredGateInPlace(VectorClass &state, const Gates::StructuredGateView &gate, size_t count,
                                           bool parallel, size_t shift = 0, bool conjugate = false,
                                           const RotationCoefficients *coefficients = nullptr,
                                           bool adjointTables = false)
    {
        if (parallel)
            StructuredGateKernel<true>(state, gate, count, shift, conjugate, coefficients, adjointTables);
        else
            StructuredGateKernel<false>(state, gate, count, shift, conjugate, coefficients, adjointTables);
    }

    // A linear map on the amplitudes that differ only in up to four index bits, applied in place. Entry (r, c) of
    // the row-major matrix multiplies the amplitude with local index c into the one with local index r; bit b of a
    // local index is bits[b]. The matrix is used as given, so it need not be unitary, and only its nonzero entries
    // are visited: a sparse map costs what it contains. A density matrix applies the superoperator of a noise
    // channel this way, on two index bits per qubit, and such rows often hold a few real entries.
    template <unsigned Bits>
    static inline void ApplyLocalMap(VectorClass &state, const std::complex<double> *matrix,
                                     const std::array<size_t, Bits> &bits, size_t count, bool parallel)
    {
        if (parallel)
            LocalMap<Bits, true>(state, matrix, bits, count);
        else
            LocalMap<Bits, false>(state, matrix, bits, count);
    }

    // The reduced density matrix of up to three index bits, row-major: entry (r, c) is the sum over all other bits
    // of amplitude(r) * conj(amplitude(c)), where bit b of a local index is bits[b]. The state is only read.
    // Every probability a local operation needs follows from this one pass: for a Kraus operator E it is
    // tr(E rho E^dagger). Partial sums are taken over fixed blocks of indices and added in order, so the result
    // does not depend on the number of threads, and a branch drawn from it is the same on every run.
    // RealPartOnly omits the imaginary components when all Kraus operators are real.
    template <unsigned Bits, bool RealPartOnly = false>
    static inline std::array<std::complex<double>, (size_t{1} << (2 * Bits))> LocalDensityMatrix(
        const VectorClass &state, const std::array<size_t, Bits> &bits, size_t count, bool parallel)
    {
        return parallel ? LocalDensity<Bits, true, false, RealPartOnly>(state, bits, count)
                        : LocalDensity<Bits, false, false, RealPartOnly>(state, bits, count);
    }

    // When requested, return the populations together with a mask of the columns with at least
    // one nonzero amplitude. A positive amplitude magnitude can square to zero.
    template <unsigned Bits, bool TrackSupport = false>
    static inline auto LocalPopulations(const VectorClass &state, const std::array<size_t, Bits> &bits, size_t count,
                                        bool parallel)
    {
        return parallel ? LocalDensity<Bits, true, true, false, TrackSupport>(state, bits, count)
                        : LocalDensity<Bits, false, true, false, TrackSupport>(state, bits, count);
    }

    // A scaled unitary needs only the total input weight. Use contiguous
    // blocks in physical order, independent of both targets and team size.
    // The usual register stores adjacent real and imaginary doubles.
    static double StateSquaredNorm(const VectorClass &state, bool parallel)
    {
        const size_t count = static_cast<size_t>(state.size());
        size_t blockSize = 4096;
        if (count <= blockSize)
            return state.squaredNorm();
        while (count / blockSize > 4096)
            blockSize <<= 1;
        const size_t blocks = (count + blockSize - 1) / blockSize;
        Eigen::VectorXd sums(blocks);
        ForEachTile<true>(parallel ? TeamThreads(count) : 1, blocks, [&](size_t index) {
            const size_t start = index * blockSize;
            const size_t length = std::min(blockSize, count - start);
            if constexpr (Amplitudes::contiguous && std::is_same_v<typename VectorClass::Scalar, std::complex<double>>)
            {
                const auto *data = reinterpret_cast<const double *>(state.data() + start);
                sums[index] = Eigen::Map<const Eigen::VectorXd>(data, 2 * length).squaredNorm();
            }
            else
            {
                double sum = 0.;
                for (size_t i = start; i < start + length; ++i)
                    sum += std::norm(std::complex<double>(state(i)));
                sums[index] = sum;
            }
        });
        return sums.sum();
    }

    // Apply a dense map on up to three index bits and return the squared norm of the resulting state.
    // The map pass sums |amplitude|^2 in a fixed order independent of the thread count. If individual
    // squares may have underflowed and the output is occupied, recompute the norm in scaled blocks.
    template <unsigned Bits, bool PreserveBranchWeightOrder = false>
    static inline double ApplyLocalMapNorm(VectorClass &state, const std::complex<double> *matrix,
                                           const std::array<size_t, Bits> &bits, size_t count, bool parallel)
    {
        return parallel ? LocalMapNorm<Bits, true>(state, matrix, bits, count, PreserveBranchWeightOrder)
                        : LocalMapNorm<Bits, false>(state, matrix, bits, count, PreserveBranchWeightOrder);
    }

    // Compatibility entry points. The state is always updated in place.

    static inline void ApplyOneQubitGate(const GateClass &gate, VectorClass &registerStorage,
                                         const MatrixClass &gateMatrix, const size_t qubitBit,
                                         const size_t NrBasisStates)
    {
        DispatchGate<false, 1>(gate.getStructure(), registerStorage, gateMatrix, {qubitBit, 0, 0}, NrBasisStates);
    }

    static inline void ApplyOneQubitGateOmp(const GateClass &gate, VectorClass &registerStorage,
                                            const MatrixClass &gateMatrix, const size_t qubitBit,
                                            const size_t NrBasisStates)
    {
        DispatchGate<true, 1>(gate.getStructure(), registerStorage, gateMatrix, {qubitBit, 0, 0}, NrBasisStates);
    }

    static inline void ApplyTwoQubitsGate(const GateClass &gate, VectorClass &registerStorage,
                                          const MatrixClass &gateMatrix, const size_t qubitBit,
                                          const size_t ctrlQubitBit, const size_t NrBasisStates)
    {
        DispatchGate<false, 2>(gate.getStructure(), registerStorage, gateMatrix, {qubitBit, ctrlQubitBit, 0},
                               NrBasisStates);
    }

    static inline void ApplyTwoQubitsGateOmp(const GateClass &gate, VectorClass &registerStorage,
                                             const MatrixClass &gateMatrix, const size_t qubitBit,
                                             const size_t ctrlQubitBit, const size_t NrBasisStates)
    {
        DispatchGate<true, 2>(gate.getStructure(), registerStorage, gateMatrix, {qubitBit, ctrlQubitBit, 0},
                              NrBasisStates);
    }

    static inline void ApplyThreeQubitsGate(const GateClass &gate, VectorClass &registerStorage,
                                            const MatrixClass &gateMatrix, const size_t qubitBit,
                                            const size_t qubitBit2, const size_t ctrlQubitBit,
                                            const size_t NrBasisStates)
    {
        DispatchGate<false, 3>(gate.getStructure(), registerStorage, gateMatrix, {qubitBit, qubitBit2, ctrlQubitBit},
                               NrBasisStates);
    }

    static inline void ApplyThreeQubitsGateOmp(const GateClass &gate, VectorClass &registerStorage,
                                               const MatrixClass &gateMatrix, const size_t qubitBit,
                                               const size_t qubitBit2, const size_t ctrlQubitBit,
                                               const size_t NrBasisStates)
    {
        DispatchGate<true, 3>(gate.getStructure(), registerStorage, gateMatrix, {qubitBit, qubitBit2, ctrlQubitBit},
                              NrBasisStates);
    }

  private:
    // Deposit the compact index into the free bit positions. A tile covers the lowest run of free bits, so its
    // inner loop has indices with a constant stride: 1, or 2^k if the k lowest bits (qubit 0 upwards) are fixed.
    struct IndexPlan
    {
        size_t lowMasks[4]{};
        unsigned fixedBits = 0;
        unsigned strideShift = 0;
        size_t tileSize = 0;

        IndexPlan(size_t mask)
        {
            while ((mask >> strideShift) & 1)
                ++strideShift;
            const size_t higherFixed = mask >> strideShift;
            tileSize = higherFixed ? std::min<size_t>(higherFixed & (~higherFixed + 1), 1024) : 1024;
            while (mask)
            {
                const size_t bit = mask & (~mask + 1);
                if (fixedBits < 4)
                    lowMasks[fixedBits] = bit - 1;
                ++fixedBits;
                mask ^= bit;
            }
        }

        template <unsigned Bits> size_t Expand(size_t index) const
        {
            if constexpr (Bits > 0)
                index = (index & lowMasks[0]) | ((index & ~lowMasks[0]) << 1);
            if constexpr (Bits > 1)
                index = (index & lowMasks[1]) | ((index & ~lowMasks[1]) << 1);
            if constexpr (Bits > 2)
                index = (index & lowMasks[2]) | ((index & ~lowMasks[2]) << 1);
            if constexpr (Bits > 3)
                index = (index & lowMasks[3]) | ((index & ~lowMasks[3]) << 1);
            return index;
        }
    };

    // Direct access to the amplitudes; for a contiguous vector the stride is known at compile time. With GCC,
    // auto-vectorized loops that went through Eigen's operator() were measured to be up to 12 times slower.
    struct Amplitudes
    {
        using Scalar = typename VectorClass::Scalar;
        static constexpr bool contiguous = VectorClass::InnerStrideAtCompileTime == 1;

        explicit Amplitudes(VectorClass &vector) : data(vector.data()), stride(vector.innerStride())
        {
        }

        Scalar &operator()(size_t i) const
        {
            if constexpr (contiguous)
                return data[i];
            else
                return data[static_cast<Eigen::Index>(i) * stride];
        }

        Scalar *data;
        Eigen::Index stride;
    };

    // The same rule for every compiler and OpenMP runtime. Whether to go parallel at all, and the team size, are
    // decided per register, by its size (see GetParallelMinBasisStates and ParallelTeamSize), so a circuit never
    // alternates between serial and parallel kernels, nor changes the team size. Both were measured to be very
    // costly: changing the team size between regions made mixed circuits up to hundreds of times slower with
    // GCC's runtime, and serial kernels run while the team spin-waits are slowed down.
    // Pass the size of the whole register, not the number of items of a particular loop.
    static int TeamThreads(size_t nrBasisStates)
    {
        return ParallelTeamSize(nrBasisStates);
    }

    template <bool Parallel, class Function>
    static inline void ForEachTile(int threads, size_t tiles, const Function &function)
    {
        if constexpr (Parallel)
        {
            if (threads > 1)
            {
#pragma omp parallel for schedule(static) num_threads(threads)
                for (long long tile = 0; tile < static_cast<long long>(tiles); ++tile)
                    function(static_cast<size_t>(tile));
                return;
            }
        }
        for (size_t tile = 0; tile < tiles; ++tile)
            function(tile);
    }

    template <bool Parallel, unsigned Bits, class Function>
    static inline void RunSelected(const IndexPlan &plan, size_t count, size_t oneMask, const Function &function)
    {
        const size_t active = count >> Bits;
        size_t tileSize = std::min(plan.tileSize, active);
        const int threads = Parallel ? TeamThreads(count) : 1;
        if (threads > 1)
            while (tileSize > 1 && active / tileSize < static_cast<size_t>(threads) * 4)
                tileSize >>= 1;
        if (tileSize == 1)
            ForEachTile<Parallel>(threads, active,
                                  [&](size_t i) { function(plan.template Expand<Bits>(i) | oneMask); });
        else if (plan.strideShift == 0)
            ForEachTile<Parallel>(threads, active / tileSize, [&](size_t tile) {
                const size_t base = plan.template Expand<Bits>(tile * tileSize) | oneMask;
                for (size_t i = 0; i < tileSize; ++i)
                    function(base + i);
            });
        else
            ForEachTile<Parallel>(threads, active / tileSize, [&](size_t tile) {
                const size_t base = plan.template Expand<Bits>(tile * tileSize) | oneMask;
                const unsigned shift = plan.strideShift;
                for (size_t i = 0; i < tileSize; ++i)
                    function(base + (i << shift));
            });
    }

    template <bool Parallel, class Function>
    static inline void ForEachSelected(size_t count, size_t zeroMask, size_t oneMask, const Function &function)
    {
        const IndexPlan plan(zeroMask | oneMask);
        switch (plan.fixedBits)
        {
        case 0:
            RunSelected<Parallel, 0>(plan, count, oneMask, function);
            break;
        case 1:
            RunSelected<Parallel, 1>(plan, count, oneMask, function);
            break;
        case 2:
            RunSelected<Parallel, 2>(plan, count, oneMask, function);
            break;
        case 3:
            RunSelected<Parallel, 3>(plan, count, oneMask, function);
            break;
        case 4:
            RunSelected<Parallel, 4>(plan, count, oneMask, function);
            break;
        default: {
            // Preserve the unrolled common kernels above. Arbitrary control sets
            // deposit only once per tile, then walk its contiguous/strided run.
            std::array<size_t, std::numeric_limits<size_t>::digits> masks;
            size_t mask = zeroMask | oneMask;
            unsigned bits = 0;
            while (mask)
            {
                const size_t bit = mask & (~mask + 1);
                masks[bits++] = bit - 1;
                mask ^= bit;
            }
            const size_t active = count >> bits;
            size_t tileSize = std::min(plan.tileSize, active);
            const int threads = Parallel ? TeamThreads(count) : 1;
            while (tileSize > 1 && active / tileSize < static_cast<size_t>(threads) * 4)
                tileSize >>= 1;
            ForEachTile<Parallel>(threads, active / tileSize, [&](size_t tile) {
                size_t base = tile * tileSize;
                for (unsigned k = 0; k < bits; ++k)
                    base = (base & masks[k]) | ((base & ~masks[k]) << 1);
                base |= oneMask;
                for (size_t i = 0; i < tileSize; ++i)
                    function(base + (i << plan.strideShift));
            });
            break;
        }
        }
    }

    // `skippedQubit` leaves one entry of `qubits` out of the selector: the caller handles the
    // table bit of a qubit that sits below the dropped low bits itself.
    template <bool Parallel, class Function>
    static void ForEachStructuredIndex(size_t entries, size_t work, const std::vector<size_t> &qubits, size_t shift,
                                       size_t omittedBit, const Function &function, unsigned droppedLowBits = 0,
                                       size_t skippedQubit = std::numeric_limits<size_t>::max())
    {
        std::array<size_t, std::numeric_limits<size_t>::digits> toggles{};
        for (size_t k = 0; k < qubits.size(); ++k)
        {
            if (k == skippedQubit)
                continue;
            size_t bit = qubits[k] + shift;
            if (bit > omittedBit)
                --bit;
            bit -= droppedLowBits;
            toggles[bit] = size_t{1} << k;
        }
        for (size_t bit = 1; bit < toggles.size(); ++bit)
            toggles[bit] ^= toggles[bit - 1];
        constexpr size_t tileSize = 1024;
        ForEachTile<Parallel>(Parallel ? TeamThreads(work) : 1, (entries + tileSize - 1) / tileSize, [&](size_t tile) {
            const size_t begin = tile * tileSize, end = std::min(begin + tileSize, entries);
            size_t selector = 0;
            for (size_t k = 0; k < qubits.size(); ++k)
            {
                if (k == skippedQubit)
                    continue;
                size_t bit = qubits[k] + shift;
                if (bit > omittedBit)
                    --bit;
                bit -= droppedLowBits;
                selector |= ((begin >> bit) & 1) << k;
            }
            for (size_t i = begin; i < end; ++i)
            {
                function(i, selector);
                // Advancing a binary counter flips its trailing ones and the
                // following zero. One bit scan selects their precomputed XOR,
                // independent of the control count.
                const unsigned bit = Clifford::detail::TrailingZero(i + 1);
                selector ^= toggles[bit];
            }
        });
    }

    // Whether a diagonal should go through BlockedDiagonal: its table is large and the plain
    // traversal, which walks the state in order, would read it at scattered places. What
    // decides is where the lowest ten state bits, the ones that change fastest, point in the
    // table: `scattered` of them select a table bit above the eighth, that is, another page of
    // the table for each of their values. Measured on 18 to 24 qubits: with eight or more such
    // bits the plain traversal is 2 to 5 times slower than the blocked one as soon as the table
    // exceeds the private caches (2^18 entries for one thread, 2^20 when the threads share the
    // work); with five or more, 1.3 to 2 times from 2^22 entries on. Below that, and whenever
    // the low state bits mostly stay within a page or do not select factors at all (a table on
    // high qubits, taken in runs), the plain traversal is the faster one.
    static bool PrefersBlockedDiagonal(const std::vector<size_t> &qubits, size_t shift, size_t entries, bool shared)
    {
        if (entries < (size_t{1} << (shared ? 20 : 18)) || std::is_sorted(qubits.begin(), qubits.end()))
            return false;
        unsigned scattered = 0, selecting = 0;
        for (size_t k = 0; k < qubits.size(); ++k)
            if (qubits[k] + shift < 10)
            {
                ++selecting;
                scattered += k >= 8;
            }
        return scattered >= 8 || (scattered >= 5 && selecting >= 8 && entries >= (size_t{1} << 22));
    }

    // The amplitudes of a run of the state and the entries of a run of the table in
    // BlockedDiagonal, as powers of two: a buffer of about 260 KB.
    static constexpr unsigned blockedDiagonalBlockBits = 8;
    static constexpr unsigned blockedDiagonalTableBits = 6;

    // A diagonal with a large table whose bits are not in the order of the state bits. Walking
    // the state in order reads such a table at scattered places, almost every factor a cache
    // and TLB miss; reading it along its own order instead scatters the amplitudes. Both are
    // avoided by going through a small buffer, as blocked bit-reversal copies do.
    //
    // The state bits are split in three: the lowest ones (a run of consecutive amplitudes), the
    // ones that select the lowest table bits above those (a run of consecutive table entries),
    // and the rest. For every value of the rest, the factors form a rectangle: its rows are
    // runs of the state and its columns are runs of the table. The rectangle is first filled
    // column by column, reading the table in order, then applied row by row, writing the state
    // in order. Its rows are one cache line longer than a power of two, so that the entries of
    // a column do not compete for the same cache set, which is what makes a direct walk over
    // power-of-two strides slow.
    template <bool Parallel>
    static EIGEN_DONT_INLINE void BlockedDiagonal(const Amplitudes &state, const std::complex<double> *values,
                                                  const std::vector<size_t> &qubits, size_t shift, size_t count,
                                                  bool conjugated)
    {
        using Complex = std::complex<double>;
        constexpr size_t digits = std::numeric_limits<size_t>::digits;
        const unsigned nrBits = static_cast<unsigned>(Clifford::detail::TrailingZero(count));
        const unsigned blockBits = std::min(nrBits, blockedDiagonalBlockBits);
        const size_t blockSize = size_t{1} << blockBits;
        // The table bit that every state bit selects; none for a state bit outside the table.
        std::array<size_t, digits> weight{};
        for (size_t k = 0; k < qubits.size(); ++k)
            weight[qubits[k] + shift] = size_t{1} << k;
        // The table offset of every position in a run of the state.
        std::vector<size_t> low(blockSize, 0);
        for (size_t j = 1; j < blockSize; ++j)
            low[j] = low[j & (j - 1)] | weight[Clifford::detail::TrailingZero(j)];
        // The state bits above a run, by growing table bit; bits outside the table first.
        const unsigned upperBits = nrBits - blockBits;
        std::array<unsigned, digits> order{};
        for (unsigned m = 0; m < upperBits; ++m)
            order[m] = blockBits + m;
        std::stable_sort(order.begin(), order.begin() + upperBits,
                         [&](unsigned a, unsigned b) { return weight[a] < weight[b]; });
        unsigned outside = 0;
        while (outside < upperBits && weight[order[outside]] == 0)
            ++outside;
        // The rows of the rectangle: the table bits that follow, at most tableBits of them.
        const unsigned rowBits = std::min(upperBits - outside, blockedDiagonalTableBits);
        const size_t rows = size_t{1} << rowBits;
        std::vector<size_t> rowState(rows, 0), rowTable(rows, 0);
        for (size_t r = 1; r < rows; ++r)
        {
            const unsigned bit = order[outside + Clifford::detail::TrailingZero(r)];
            rowState[r] = rowState[r & (r - 1)] | (size_t{1} << bit);
            rowTable[r] = rowTable[r & (r - 1)] | weight[bit];
        }
        // The other state bits form the counter of the rectangles: first the bits outside the
        // table, for which the rectangle does not change, then the higher table bits.
        std::array<unsigned, digits> outer{};
        unsigned outerBits = 0;
        for (unsigned m = 0; m < upperBits; ++m)
            if (m < outside || m >= outside + rowBits)
                outer[outerBits++] = order[m];
        // Advancing the counter flips its trailing ones and the zero above them; the state
        // offset and the table base change by the XOR of what those bits stand for.
        std::array<size_t, digits + 1> stateToggle{}, baseToggle{};
        size_t stateMask = 0, baseMask = 0;
        for (unsigned m = 0; m < outerBits; ++m)
        {
            stateMask ^= size_t{1} << outer[m];
            baseMask ^= weight[outer[m]];
            stateToggle[m] = stateMask;
            baseToggle[m] = baseMask;
        }
        const size_t rectangles = size_t{1} << outerBits;
        const int threads = Parallel ? TeamThreads(count) : 1;
        // Every tile fills its own buffer, so there are only as many tiles as a balanced
        // schedule needs.
        size_t tileSize = rectangles;
        while (tileSize > 1 && rectangles / tileSize < static_cast<size_t>(threads) * 2)
            tileSize >>= 1;
        // One cache line (four entries) more than a run of the state per row.
        const size_t stride = blockSize + 4;
        ForEachTile<Parallel>(threads, rectangles / tileSize, [&](size_t tile) {
            // Not initialized: every entry is written before it is read.
            const std::unique_ptr<double[]> buffer(new double[2 * rows * stride]);
            Complex *const factors = reinterpret_cast<Complex *>(buffer.get());
            const size_t first = tile * tileSize;
            size_t offset = 0, base = 0;
            for (unsigned m = 0; m < outerBits; ++m)
                if ((first >> m) & 1)
                {
                    offset |= size_t{1} << outer[m];
                    base |= weight[outer[m]];
                }
            bool fill = true;
            for (size_t c = first; c < first + tileSize; ++c)
            {
                if (fill)
                {
                    const Complex *const table = values + base;
                    for (size_t j = 0; j < blockSize; ++j)
                    {
                        const Complex *const column = table + low[j];
                        if (conjugated)
                            for (size_t r = 0; r < rows; ++r)
                                factors[r * stride + j] = std::conj(column[rowTable[r]]);
                        else
                            for (size_t r = 0; r < rows; ++r)
                                factors[r * stride + j] = column[rowTable[r]];
                    }
                }
                for (size_t r = 0; r < rows; ++r)
                {
                    const size_t begin = offset | rowState[r];
                    const Complex *const row = factors + r * stride;
                    bool done = false;
#ifdef QCSIM_AVX2
                    if constexpr (Amplitudes::contiguous && std::is_same_v<typename Amplitudes::Scalar, Complex>)
                    {
                        if (blockSize >= 2)
                        {
                            double *const p = reinterpret_cast<double *>(&state(begin));
                            const double *const f = reinterpret_cast<const double *>(row);
                            const __m128d one = _mm_set_pd(0., 1.);
                            for (size_t j = 0; j < 2 * blockSize; j += 4)
                            {
                                const __m128d even = _mm_loadu_pd(f + j), odd = _mm_loadu_pd(f + j + 2);
                                if (_mm_movemask_pd(_mm_and_pd(_mm_cmpeq_pd(even, one), _mm_cmpeq_pd(odd, one))) == 3)
                                    continue;
                                const WideCoefficient wide(even, odd);
                                _mm256_storeu_pd(p + j, wide.Multiply(_mm256_loadu_pd(p + j)));
                            }
                            done = true;
                        }
                    }
#endif
                    if (!done)
                        for (size_t j = 0; j < blockSize; ++j)
                            if (row[j] != Complex(1.))
                                state(begin + j) *= row[j];
                }
                const unsigned zero = static_cast<unsigned>(Clifford::detail::TrailingZero(c + 1));
                offset ^= stateToggle[zero];
                fill = baseToggle[zero] != 0;
                base ^= baseToggle[zero];
            }
        });
    }

    // The traversals of a diagonal. Conjugated reads every factor conjugated as it is
    // loaded, so the bra side of a density matrix and the adjoint of a compact gate use
    // the table they were given.
    template <bool Parallel, bool Conjugated>
    static EIGEN_STRONG_INLINE void DiagonalKernel(const Amplitudes &state, const std::complex<double> *values,
                                                   const std::vector<size_t> &qubits, size_t entries, size_t shift,
                                                   size_t count)
    {
        using Complex = std::complex<double>;
        if (PrefersBlockedDiagonal(qubits, shift, entries, Parallel && TeamThreads(count) > 1))
        {
            BlockedDiagonal<Parallel>(state, values, qubits, shift, count, Conjugated);
            return;
        }
        // Below the lowest table qubit the factor does not change: a run of consecutive
        // amplitudes shares it. Scale whole runs, and skip those whose factor is one; the
        // run stays short enough to leave the tiles of the parallel loop fine-grained.
        unsigned runBits = std::numeric_limits<size_t>::digits;
        for (size_t q : qubits)
            runBits = std::min<unsigned>(runBits, static_cast<unsigned>(q + shift));
        if (qubits.empty())
            runBits = 0;
        runBits = std::min(runBits, 6u);
        const size_t finest = size_t{4096} * static_cast<size_t>(Parallel ? TeamThreads(count) : 1);
        while (runBits > 0 && (count >> runBits) < finest)
            --runBits;
        if (runBits > 0)
        {
            const size_t run = size_t{1} << runBits;
            ForEachStructuredIndex<Parallel>(
                count >> runBits, count, qubits, shift, std::numeric_limits<size_t>::max(),
                [&](size_t block, size_t selector) {
                    const size_t begin = block << runBits;
#ifdef QCSIM_AVX2
                    if constexpr (Amplitudes::contiguous && std::is_same_v<typename Amplitudes::Scalar, Complex>)
                    {
                        // The factor stays packed, and "it is one" is one packed comparison
                        // and one branch (see the pair loop below).
                        __m128d factor = _mm_loadu_pd(reinterpret_cast<const double *>(values + selector));
                        if constexpr (Conjugated)
                            factor = _mm_xor_pd(factor, _mm_set_pd(-0., 0.));
                        if (_mm_movemask_pd(_mm_cmpeq_pd(factor, _mm_set_pd(0., 1.))) == 3)
                            return;
                        const WideCoefficient wide(factor, factor);
                        double *const p = reinterpret_cast<double *>(&state(begin));
                        for (size_t j = 0; j < 2 * run; j += 4)
                            _mm256_storeu_pd(p + j, wide.Multiply(_mm256_loadu_pd(p + j)));
                        return;
                    }
#endif
                    const Complex value = Conjugated ? std::conj(values[selector]) : values[selector];
                    if (value == Complex(1.))
                        return;
                    for (size_t j = 0; j < run; ++j)
                        state(begin + j) *= value;
                },
                runBits);
            return;
        }
        // A table qubit at bit zero: two neighbours differ in that table bit only, so the
        // counter advances once per pair and the pair takes its two factors together.
        size_t lowest = 0;
        while (lowest < qubits.size() && qubits[lowest] + shift != 0)
            ++lowest;
        if (lowest < qubits.size() && count >= 4)
        {
            const size_t other = size_t{1} << lowest;
            ForEachStructuredIndex<Parallel>(
                count / 2, count, qubits, shift, std::numeric_limits<size_t>::max(),
                [&](size_t pair, size_t selector) {
#ifdef QCSIM_AVX2
                    if constexpr (Amplitudes::contiguous && std::is_same_v<typename Amplitudes::Scalar, Complex>)
                    {
                        // The two factors stay packed from the table to the product. "Both are one"
                        // is one packed comparison and one branch: written as four scalar
                        // comparisons it can be compiled into a chain of flag moves that every
                        // pair pays in full.
                        __m128d first = _mm_loadu_pd(reinterpret_cast<const double *>(values + selector));
                        __m128d second = _mm_loadu_pd(reinterpret_cast<const double *>(values + (selector | other)));
                        if constexpr (Conjugated)
                        {
                            first = _mm_xor_pd(first, _mm_set_pd(-0., 0.));
                            second = _mm_xor_pd(second, _mm_set_pd(-0., 0.));
                        }
                        const __m128d one = _mm_set_pd(0., 1.);
                        if (_mm_movemask_pd(_mm_and_pd(_mm_cmpeq_pd(first, one), _mm_cmpeq_pd(second, one))) == 3)
                            return;
                        const WideCoefficient wide(first, second);
                        double *const p = reinterpret_cast<double *>(&state(2 * pair));
                        _mm256_storeu_pd(p, wide.Multiply(_mm256_loadu_pd(p)));
                        return;
                    }
#endif
                    const Complex even = Conjugated ? std::conj(values[selector]) : values[selector];
                    const Complex odd = Conjugated ? std::conj(values[selector | other]) : values[selector | other];
                    if (even == Complex(1.) && odd == Complex(1.))
                        return;
                    state(2 * pair) *= even;
                    state(2 * pair + 1) *= odd;
                },
                1, lowest);
            return;
        }
        ForEachStructuredIndex<Parallel>(
            count, count, qubits, shift, std::numeric_limits<size_t>::max(), [&](size_t i, size_t selector) {
                const Complex value = Conjugated ? std::conj(values[selector]) : values[selector];
                if (value != Complex(1.))
                    state(i) *= value;
            });
    }

    template <bool Parallel>
    static EIGEN_DONT_INLINE void ConjugatedDiagonalKernel(const Amplitudes &state, const std::complex<double> *values,
                                                           const std::vector<size_t> &qubits, size_t entries,
                                                           size_t shift, size_t count)
    {
        DiagonalKernel<Parallel, true>(state, values, qubits, entries, shift, count);
    }

    template <bool Parallel>
    static void StructuredGateKernel(VectorClass &vector, const Gates::StructuredGateView &gate, size_t count,
                                     size_t shift, bool conjugate, const RotationCoefficients *prepared,
                                     bool adjointTables)
    {
        using Complex = std::complex<double>;
        using Kind = Gates::StructuredGate::Kind;
        const Amplitudes state(vector);
        size_t controls = 0;
        for (size_t q : gate.qubits)
            controls |= size_t{1} << (q + shift);
        if (gate.kind == Kind::Controlled)
        {
            size_t ones = 0;
            for (size_t k = 0; k < gate.qubits.size(); ++k)
                if ((gate.controlState >> k) & 1)
                    ones |= size_t{1} << (gate.qubits[k] + shift);

            struct SmallOperator
            {
                std::array<Complex, 4> values;

                Complex operator()(size_t row, size_t col) const
                {
                    return values[2 * row + col];
                }
            } matrix{gate.matrix};

            if (conjugate)
                for (auto &value : matrix.values)
                    value = std::conj(value);
            ApplySingleTargetGate<Parallel>(state, matrix, size_t{1} << (gate.target + shift), {controls ^ ones, ones},
                                            count, 0,
                                            matrix.values[1] == Complex(0.) && matrix.values[2] == Complex(0.),
                                            matrix.values[0] == Complex(0.) && matrix.values[3] == Complex(0.));
            return;
        }

        if (gate.kind == Kind::Diagonal)
        {
            // Conjugated for the bra side of a density matrix, or as the adjoint of the
            // operation that owns the table; both at once leave it as it is.
            if (conjugate != adjointTables)
                ConjugatedDiagonalKernel<Parallel>(state, gate.diagonal.data(), gate.qubits, gate.diagonal.size(),
                                                   shift, count);
            else
                DiagonalKernel<Parallel, false>(state, gate.diagonal.data(), gate.qubits, gate.diagonal.size(), shift,
                                                count);
            return;
        }

        // One sine/cosine pair per selector, never per state amplitude. Every
        // amplitude pair is touched once regardless of the number of controls.
        RotationCoefficients localCoefficients;
        if (!prepared)
        {
            localCoefficients = PrepareStructuredRotation(gate);
            prepared = &localCoefficients;
        }
        const RotationCoefficients &coefficients = *prepared;
        assert(coefficients.size() == gate.angles.size());
        // Conjugation leaves a real Y rotation alone; the adjoint negates every angle.
        const double sineSign =
            (conjugate && gate.axis != Gates::RotationAxis::Y ? -1. : 1.) * (adjointTables ? -1. : 1.);
        const size_t target = size_t{1} << (gate.target + shift);
#ifdef QCSIM_AVX2
        if constexpr (Amplitudes::contiguous && std::is_same_v<typename Amplitudes::Scalar, Complex>)
        {
            if (target > 1 && !(controls & 1) && count >= 256)
            {
                // Bit zero is free: two adjacent complex amplitudes share the
                // selector on each side of the target. Drop that batching bit
                // from the selector counter and process both pairs together.
                const auto wideRotate = [&](auto axis) {
                    ForEachStructuredIndex<Parallel>(
                        count / 4, count, gate.qubits, shift, gate.target + shift,
                        [&](size_t pair, size_t selector) {
                            const size_t i = pair * 2;
                            const size_t low = (i & (target - 1)) | ((i & ~(target - 1)) << 1);
                            double *const p = reinterpret_cast<double *>(&state(low));
                            double *const q = reinterpret_cast<double *>(&state(low | target));
                            const __m256d x = _mm256_loadu_pd(p), y = _mm256_loadu_pd(q);
                            const __m256d c = _mm256_set1_pd(coefficients[selector][0]);
                            const double sine = sineSign * coefficients[selector][1];
                            if constexpr (decltype(axis)::value == Gates::RotationAxis::Y)
                            {
                                const __m256d s = _mm256_set1_pd(sine);
                                _mm256_storeu_pd(p, _mm256_sub_pd(_mm256_mul_pd(c, x), _mm256_mul_pd(s, y)));
                                _mm256_storeu_pd(q, _mm256_add_pd(_mm256_mul_pd(s, x), _mm256_mul_pd(c, y)));
                            }
                            else
                            {
                                const __m256d s = _mm256_set_pd(-sine, sine, -sine, sine);
                                if constexpr (decltype(axis)::value == Gates::RotationAxis::X)
                                {
                                    _mm256_storeu_pd(p, _mm256_add_pd(_mm256_mul_pd(c, x),
                                                                      _mm256_mul_pd(s, _mm256_permute_pd(y, 5))));
                                    _mm256_storeu_pd(q, _mm256_add_pd(_mm256_mul_pd(s, _mm256_permute_pd(x, 5)),
                                                                      _mm256_mul_pd(c, y)));
                                }
                                else
                                {
                                    _mm256_storeu_pd(p, _mm256_add_pd(_mm256_mul_pd(c, x),
                                                                      _mm256_mul_pd(s, _mm256_permute_pd(x, 5))));
                                    _mm256_storeu_pd(q, _mm256_sub_pd(_mm256_mul_pd(c, y),
                                                                      _mm256_mul_pd(s, _mm256_permute_pd(y, 5))));
                                }
                            }
                        },
                        1);
                };
                if (gate.axis == Gates::RotationAxis::X)
                    wideRotate(std::integral_constant<Gates::RotationAxis, Gates::RotationAxis::X>{});
                else if (gate.axis == Gates::RotationAxis::Y)
                    wideRotate(std::integral_constant<Gates::RotationAxis, Gates::RotationAxis::Y>{});
                else
                    wideRotate(std::integral_constant<Gates::RotationAxis, Gates::RotationAxis::Z>{});
                return;
            }
        }
#endif
        const auto rotate = [&](auto axis) {
            ForEachStructuredIndex<Parallel>(
                count / 2, count, gate.qubits, shift, gate.target + shift, [&](size_t i, size_t selector) {
                    const size_t low = (i & (target - 1)) | ((i & ~(target - 1)) << 1), high = low | target;
                    const double c = coefficients[selector][0], s = sineSign * coefficients[selector][1];
                    const Complex a = state(low), b = state(high);
                    if constexpr (decltype(axis)::value == Gates::RotationAxis::Z)
                    {
                        state(low) = Complex(c, -s) * a;
                        state(high) = Complex(c, s) * b;
                    }
                    else if constexpr (decltype(axis)::value == Gates::RotationAxis::X)
                    {
                        state(low) = c * a + Complex(s * b.imag(), -s * b.real());
                        state(high) = Complex(s * a.imag(), -s * a.real()) + c * b;
                    }
                    else
                    {
                        state(low) = c * a - s * b;
                        state(high) = s * a + c * b;
                    }
                });
        };
        if (gate.axis == Gates::RotationAxis::X)
            rotate(std::integral_constant<Gates::RotationAxis, Gates::RotationAxis::X>{});
        else if (gate.axis == Gates::RotationAxis::Y)
            rotate(std::integral_constant<Gates::RotationAxis, Gates::RotationAxis::Y>{});
        else
            rotate(std::integral_constant<Gates::RotationAxis, Gates::RotationAxis::Z>{});
    }

    template <bool Parallel>
    static inline void ScaleSelected(const Amplitudes &state, size_t count, size_t zeroMask, size_t oneMask,
                                     const std::complex<double> &value)
    {
        if (value == std::complex<double>(1., 0.))
            return;
        if (value == std::complex<double>(-1., 0.))
            ForEachSelected<Parallel>(count, zeroMask, oneMask, [&](size_t i) { state(i) = -state(i); });
        else if (value == std::complex<double>(0., 1.))
            ForEachSelected<Parallel>(count, zeroMask, oneMask, [&](size_t i) {
                const auto x = state(i);
                state(i) = std::complex<double>(-x.imag(), x.real());
            });
        else if (value == std::complex<double>(0., -1.))
            ForEachSelected<Parallel>(count, zeroMask, oneMask, [&](size_t i) {
                const auto x = state(i);
                state(i) = std::complex<double>(x.imag(), -x.real());
            });
        else
            ForEachSelected<Parallel>(count, zeroMask, oneMask, [&](size_t i) { state(i) *= value; });
    }

#ifdef QCSIM_SSE2
    // OR-ing the original component bits preserves subnormal support even when their squares round
    // to zero. Discard the sign bits so that both signed zeros count as empty.
    static inline bool HasNonzeroComponent(__m128d components)
    {
        const __m128i magnitude = _mm_slli_epi64(_mm_castpd_si128(components), 1);
        return _mm_movemask_epi8(_mm_cmpeq_epi8(magnitude, _mm_setzero_si128())) != 0xffff;
    }
#ifdef QCSIM_AVX2
    static inline bool HasNonzeroComponent(__m256d components)
    {
        const __m256i magnitude = _mm256_slli_epi64(_mm256_castpd_si256(components), 1);
        return !_mm256_testz_si256(magnitude, magnitude);
    }
#endif

    // Complex coefficient times amplitude v = [re, im], with the coefficient prepared once as
    // re = [cr, cr] and im = [-ci, ci]: [cr * vr - ci * vi, cr * vi + ci * vr].
    static inline __m128d MultiplyByCoefficient(__m128d re, __m128d im, __m128d v)
    {
        return _mm_add_pd(_mm_mul_pd(re, v), _mm_mul_pd(im, _mm_shuffle_pd(v, v, 1)));
    }
#endif

    struct ControlMasks
    {
        size_t zeros = 0, ones = 0;
    };

#ifdef QCSIM_AVX2
    struct WideCoefficient
    {
        __m256d re, im;

        WideCoefficient(const std::complex<double> &first, const std::complex<double> &second)
            : re(_mm256_set_pd(second.real(), second.real(), first.real(), first.real())),
              im(_mm256_set_pd(second.imag(), -second.imag(), first.imag(), -first.imag()))
        {
        }

        // The same from the two numbers as packed (real, imaginary) pairs.
        WideCoefficient(__m128d first, __m128d second)
        {
            const __m256d both = _mm256_insertf128_pd(_mm256_castpd128_pd256(first), second, 1);
            re = _mm256_movedup_pd(both);
            im = _mm256_xor_pd(_mm256_permute_pd(both, 0xF), _mm256_set_pd(0., -0., 0., -0.));
        }

        __m256d Multiply(__m256d v) const
        {
            return _mm256_add_pd(_mm256_mul_pd(re, v), _mm256_mul_pd(im, _mm256_permute_pd(v, 5)));
        }
    };

    // A diagonal gate with neither entry equal to one, two amplitudes per vector: the pair
    // itself when the target is bit zero, otherwise two neighbours of each half.
    template <bool Parallel>
    static inline bool TryWideDiagonalGate(const Amplitudes &state, size_t count, size_t target, ControlMasks controls,
                                           const std::complex<double> &a, const std::complex<double> &d)
    {
        if (target != 1 && ((controls.zeros | controls.ones) & 1))
            return false;
        if (target == 1)
        {
            const WideCoefficient both(a, d);
            ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                double *const p = reinterpret_cast<double *>(&state(i));
                _mm256_storeu_pd(p, both.Multiply(_mm256_loadu_pd(p)));
            });
        }
        else
        {
            const WideCoefficient av(a, a), dv(d, d);
            ForEachSelected<Parallel>(count, target | controls.zeros | 1, controls.ones, [&](size_t i) {
                double *const p = reinterpret_cast<double *>(&state(i));
                double *const q = reinterpret_cast<double *>(&state(i | target));
                _mm256_storeu_pd(p, av.Multiply(_mm256_loadu_pd(p)));
                _mm256_storeu_pd(q, dv.Multiply(_mm256_loadu_pd(q)));
            });
        }
        return true;
    }

    template <bool Parallel>
    static inline bool TryWideDenseGate(const Amplitudes &state, size_t count, size_t target, ControlMasks controls,
                                        const std::complex<double> &a, const std::complex<double> &b,
                                        const std::complex<double> &c, const std::complex<double> &d, bool hadamard)
    {
        const size_t mask = controls.zeros | controls.ones;
        // For a higher target, two consecutive pairs can share a vector only
        // when bit zero is free. The selected-index iterator supports all
        // other controls, including its general plan for more than four bits.
        if (target != 1 && (mask & 1))
            return false;
        if (hadamard)
        {
            const __m256d scale = _mm256_set1_pd(a.real());
            if (target == 1)
            {
                const __m256d upperSign = _mm256_set_pd(-0., -0., 0., 0.);
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    double *const p = reinterpret_cast<double *>(&state(i));
                    const __m256d v = _mm256_loadu_pd(p), swap = _mm256_permute2f128_pd(v, v, 1);
                    _mm256_storeu_pd(p, _mm256_mul_pd(_mm256_add_pd(_mm256_xor_pd(v, upperSign), swap), scale));
                });
            }
            else
                ForEachSelected<Parallel>(count, target | controls.zeros | 1, controls.ones, [&](size_t i) {
                    double *const p = reinterpret_cast<double *>(&state(i)), *const q = reinterpret_cast<double *>(
                                                                                 &state(i | target));
                    const __m256d x = _mm256_loadu_pd(p), y = _mm256_loadu_pd(q);
                    _mm256_storeu_pd(p, _mm256_mul_pd(_mm256_add_pd(x, y), scale));
                    _mm256_storeu_pd(q, _mm256_mul_pd(_mm256_sub_pd(x, y), scale));
                });
        }
        else if (target == 1)
        {
            const WideCoefficient direct(a, d), swapped(b, c);
            ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                double *const p = reinterpret_cast<double *>(&state(i));
                const __m256d v = _mm256_loadu_pd(p);
                _mm256_storeu_pd(p,
                                 _mm256_add_pd(direct.Multiply(v), swapped.Multiply(_mm256_permute2f128_pd(v, v, 1))));
            });
        }
        else
        {
            const WideCoefficient av(a, a), bv(b, b), cv(c, c), dv(d, d);
            ForEachSelected<Parallel>(count, target | controls.zeros | 1, controls.ones, [&](size_t i) {
                double *const p = reinterpret_cast<double *>(&state(i)), *const q = reinterpret_cast<double *>(
                                                                             &state(i | target));
                const __m256d x = _mm256_loadu_pd(p), y = _mm256_loadu_pd(q);
                _mm256_storeu_pd(p, _mm256_add_pd(av.Multiply(x), bv.Multiply(y)));
                _mm256_storeu_pd(q, _mm256_add_pd(cv.Multiply(x), dv.Multiply(y)));
            });
        }
        return true;
    }
#endif

    // A diagonal gate with neither entry equal to one: walk the pairs, each half with its own
    // coefficient, instead of choosing the coefficient per amplitude. Kept out of line: inside
    // ApplySingleTargetGate its loops changed how the compiler laid out the neighbouring
    // kernels, which cost the short loops of small registers a quarter of their speed.
    template <bool Parallel>
    static EIGEN_DONT_INLINE void ScaleBothHalves(const Amplitudes &state, size_t count, size_t target,
                                                  ControlMasks controls, const std::complex<double> &a,
                                                  const std::complex<double> &d)
    {
#ifdef QCSIM_AVX2
        if constexpr (Amplitudes::contiguous && std::is_same_v<typename Amplitudes::Scalar, std::complex<double>>)
            if (count >= 256 && TryWideDiagonalGate<Parallel>(state, count, target, controls, a, d))
                return;
#endif
#ifdef QCSIM_SSE2
        const __m128d aRe = _mm_set1_pd(a.real()), aIm = _mm_set_pd(a.imag(), -a.imag());
        const __m128d dRe = _mm_set1_pd(d.real()), dIm = _mm_set_pd(d.imag(), -d.imag());
        ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
            double *const p = reinterpret_cast<double *>(&state(i));
            double *const q = reinterpret_cast<double *>(&state(i | target));
            _mm_storeu_pd(p, MultiplyByCoefficient(aRe, aIm, _mm_loadu_pd(p)));
            _mm_storeu_pd(q, MultiplyByCoefficient(dRe, dIm, _mm_loadu_pd(q)));
        });
#else
        ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
            state(i) *= a;
            state(i | target) *= d;
        });
#endif
    }

    template <bool Parallel, class Operator>
    static inline void ApplySingleTargetGate(const Amplitudes &state, const Operator &matrix, size_t target,
                                             ControlMasks controls, size_t count, size_t offset, bool diagonal,
                                             bool antidiagonal)
    {
        if (diagonal)
        {
            const auto a = matrix(offset, offset), d = matrix(offset + 1, offset + 1);
            if (a == std::complex<double>(1., 0.))
                ScaleSelected<Parallel>(state, count, controls.zeros, controls.ones | target, d);
            else if (d == std::complex<double>(1., 0.))
                ScaleSelected<Parallel>(state, count, target | controls.zeros, controls.ones, a);
            else
                ScaleBothHalves<Parallel>(state, count, target, controls, a, d);
        }
        else if (antidiagonal)
        {
            const auto b = matrix(offset, offset + 1), c = matrix(offset + 1, offset);
            if (b == std::complex<double>(1., 0.) && c == b)
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones,
                                          [&](size_t i) { std::swap(state(i), state(i | target)); });
            else if (b == std::complex<double>(0., -1.) && c == -b)
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    const auto x = state(i), y = state(i | target);
                    state(i) = std::complex<double>(y.imag(), -y.real());
                    state(i | target) = std::complex<double>(-x.imag(), x.real());
                });
            else if (b == std::complex<double>(0., 1.) && c == -b)
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    const auto x = state(i), y = state(i | target);
                    state(i) = std::complex<double>(-y.imag(), y.real());
                    state(i | target) = std::complex<double>(x.imag(), -x.real());
                });
            else
            {
#ifdef QCSIM_SSE2
                // Whole 16 byte loads and stores, as in the Hadamard kernel below: GCC's code for this loop
                // stalled on reassembling the complex values, 7 times slower than with MSVC.
                const __m128d bRe = _mm_set1_pd(b.real()), bIm = _mm_set_pd(b.imag(), -b.imag());
                const __m128d cRe = _mm_set1_pd(c.real()), cIm = _mm_set_pd(c.imag(), -c.imag());
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    double *const p = reinterpret_cast<double *>(&state(i));
                    double *const q = reinterpret_cast<double *>(&state(i | target));
                    const __m128d x = _mm_loadu_pd(p), y = _mm_loadu_pd(q);
                    _mm_storeu_pd(p, MultiplyByCoefficient(bRe, bIm, y));
                    _mm_storeu_pd(q, MultiplyByCoefficient(cRe, cIm, x));
                });
#else
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    const auto x = state(i), y = state(i | target);
                    state(i) = b * y;
                    state(i | target) = c * x;
                });
#endif
            }
        }
        else
        {
            const auto a = matrix(offset, offset), b = matrix(offset, offset + 1);
            const auto c = matrix(offset + 1, offset), d = matrix(offset + 1, offset + 1);
            const bool hadamard = a.imag() == 0. && a == b && a == c && d == -a;
#ifdef QCSIM_AVX2
            if constexpr (Amplitudes::contiguous && std::is_same_v<typename Amplitudes::Scalar, std::complex<double>>)
                if (count >= 256 && TryWideDenseGate<Parallel>(state, count, target, controls, a, b, c, d, hadamard))
                    return;
#endif
            if (hadamard)
            {
                const double scale = a.real();
#ifdef QCSIM_SSE2
                // Each amplitude is loaded and stored as one 16 byte unit. Otherwise GCC assembles the values from
                // two 8 byte stack stores and a 16 byte reload, which cannot be forwarded: 2.5 times slower.
                const __m128d s = _mm_set1_pd(scale);
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    double *const p = reinterpret_cast<double *>(&state(i));
                    double *const q = reinterpret_cast<double *>(&state(i | target));
                    const __m128d x = _mm_loadu_pd(p), y = _mm_loadu_pd(q);
                    _mm_storeu_pd(p, _mm_mul_pd(_mm_add_pd(x, y), s));
                    _mm_storeu_pd(q, _mm_mul_pd(_mm_sub_pd(x, y), s));
                });
#else
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    const auto x = state(i), y = state(i | target);
                    state(i) = (x + y) * scale;
                    state(i | target) = (x - y) * scale;
                });
#endif
            }
            else
            {
#ifdef QCSIM_SSE2
                const __m128d aRe = _mm_set1_pd(a.real()), aIm = _mm_set_pd(a.imag(), -a.imag());
                const __m128d bRe = _mm_set1_pd(b.real()), bIm = _mm_set_pd(b.imag(), -b.imag());
                const __m128d cRe = _mm_set1_pd(c.real()), cIm = _mm_set_pd(c.imag(), -c.imag());
                const __m128d dRe = _mm_set1_pd(d.real()), dIm = _mm_set_pd(d.imag(), -d.imag());
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    double *const p = reinterpret_cast<double *>(&state(i));
                    double *const q = reinterpret_cast<double *>(&state(i | target));
                    const __m128d x = _mm_loadu_pd(p), y = _mm_loadu_pd(q);
                    _mm_storeu_pd(p,
                                  _mm_add_pd(MultiplyByCoefficient(aRe, aIm, x), MultiplyByCoefficient(bRe, bIm, y)));
                    _mm_storeu_pd(q,
                                  _mm_add_pd(MultiplyByCoefficient(cRe, cIm, x), MultiplyByCoefficient(dRe, dIm, y)));
                });
#else
                ForEachSelected<Parallel>(count, target | controls.zeros, controls.ones, [&](size_t i) {
                    const auto x = state(i), y = state(i | target);
                    state(i) = a * x + b * y;
                    state(i | target) = c * x + d * y;
                });
#endif
            }
        }
    }

    template <bool Parallel>
    static inline void ApplySwapPairs(const Amplitudes &state, size_t first, size_t second, ControlMasks controls,
                                      size_t count, const std::complex<double> &phase)
    {
        const size_t flip = first | second;
        if (phase == std::complex<double>(1., 0.))
            ForEachSelected<Parallel>(count, first | controls.zeros, second | controls.ones,
                                      [&](size_t i) { std::swap(state(i), state(i ^ flip)); });
        else if (phase == std::complex<double>(0., 1.))
            ForEachSelected<Parallel>(count, first | controls.zeros, second | controls.ones, [&](size_t i) {
                const auto x = state(i), y = state(i ^ flip);
                state(i) = std::complex<double>(-y.imag(), y.real());
                state(i ^ flip) = std::complex<double>(-x.imag(), x.real());
            });
        else
            ForEachSelected<Parallel>(count, first | controls.zeros, second | controls.ones, [&](size_t i) {
                const auto x = state(i), y = state(i ^ flip);
                state(i) = std::complex<double>(y.imag(), -y.real());
                state(i ^ flip) = std::complex<double>(x.imag(), -x.real());
            });
    }

#ifdef QCSIM_AVX2
    // acc + a * b, lane by lane.
    static inline __m256d MultiplyAdd(__m256d a, __m256d b, __m256d acc)
    {
#ifdef __FMA__
        return _mm256_fmadd_pd(a, b, acc);
#else
        return _mm256_add_pd(acc, _mm256_mul_pd(a, b));
#endif
    }

    // acc += coefficient * v for two complex amplitudes per vector, with swapped = [im, re] of each.
    static inline __m256d AddProduct(__m256d acc, __m256d re, __m256d im, __m256d v, __m256d swapped)
    {
#ifdef __FMA__
        return _mm256_fmadd_pd(im, swapped, _mm256_fmadd_pd(re, v, acc));
#else
        return _mm256_add_pd(acc, _mm256_add_pd(_mm256_mul_pd(re, v), _mm256_mul_pd(im, swapped)));
#endif
    }

    // Dense blocks with 256 bit vectors. Without a target on qubit 0, the amplitudes of two consecutive blocks are
    // adjacent, so each vector holds one amplitude of each (the index plan then also fixes bit 0). With a target
    // on qubit 0, a vector holds the two amplitudes of one block that differ in that target. A control on qubit 0
    // leaves no adjacent pair: the caller uses the 128 bit kernel.
    template <unsigned Bits, bool Parallel>
    static inline bool TryWideDenseBlocks(const Amplitudes &state, const std::complex<double> *coefficients,
                                          const std::array<size_t, size_t{1} << Bits> &offsets, size_t targets,
                                          ControlMasks controls, size_t count)
    {
        constexpr size_t dimension = size_t{1} << Bits;
        if ((controls.zeros | controls.ones) & 1)
            return false;
        if (!(targets & 1))
        {
            if (count < 2 * dimension)
                return false;
            alignas(32) __m256d re[dimension * dimension], im[dimension * dimension];
            bool real = true;
            for (size_t i = 0; i < dimension * dimension; ++i)
            {
                re[i] = _mm256_set1_pd(coefficients[i].real());
                im[i] = _mm256_set_pd(coefficients[i].imag(), -coefficients[i].imag(), coefficients[i].imag(),
                                      -coefficients[i].imag());
                real &= coefficients[i].imag() == 0.;
            }
            // Adjacent blocks share a vector. A real matrix scales both components of each complex input by
            // the same coefficient. Keep the column order and multiply-add rounding of the complex kernel.
            if (real)
            {
                ForEachSelected<Parallel>(count, targets | controls.zeros | 1, controls.ones, [&](size_t base) {
                    constexpr size_t dim = size_t{1} << Bits;
                    __m256d v[dim];
                    for (size_t c = 0; c < dim; ++c)
                        v[c] = _mm256_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                    for (size_t r = 0; r < dim; ++r)
                    {
                        __m256d acc = _mm256_setzero_pd();
                        for (size_t c = 0; c < dim; ++c)
                            acc = MultiplyAdd(re[r * dim + c], v[c], acc);
                        _mm256_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                    }
                });
                return true;
            }
            ForEachSelected<Parallel>(count, targets | controls.zeros | 1, controls.ones, [&](size_t base) {
                constexpr size_t dim = size_t{1} << Bits;
                __m256d v[dim], swapped[dim];
                for (size_t c = 0; c < dim; ++c)
                {
                    v[c] = _mm256_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                    swapped[c] = _mm256_permute_pd(v[c], 5);
                }
                for (size_t r = 0; r < dim; ++r)
                {
                    __m256d acc = _mm256_setzero_pd();
                    for (size_t c = 0; c < dim; ++c)
                        acc = AddProduct(acc, re[r * dim + c], im[r * dim + c], v[c], swapped[c]);
                    _mm256_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                }
            });
            return true;
        }

        if (std::all_of(coefficients, coefficients + dimension * dimension,
                        [](const auto &value) { return value.imag() == 0.; }))
            ApplyOrderedDenseBlocks<Bits, Parallel, true>(state, coefficients, offsets, targets, controls, count);
        else
            ApplyOrderedDenseBlocks<Bits, Parallel, false>(state, coefficients, offsets, targets, controls, count);
        return true;
    }

    template <bool Real, size_t Dim>
    static EIGEN_STRONG_INLINE void PreparePairedDenseRows(const std::complex<double> *matrix,
                                                           const std::array<size_t, Dim> &offsets,
                                                           std::array<size_t, Dim / 2> &outputOffsets,
                                                           __m256d (&re)[Dim / 2][Dim], __m256d (&im)[Dim / 2][Dim])
    {
        size_t lowBit = 1;
        while (!(offsets[lowBit] & 1))
            lowBit <<= 1;
        const size_t lowMask = lowBit - 1;
        for (size_t pair = 0; pair < Dim / 2; ++pair)
        {
            // Insert a zero at the logical index bit that represents physical qubit zero.
            const size_t row = (pair & lowMask) | ((pair & ~lowMask) << 1);
            outputOffsets[pair] = offsets[row];
            for (size_t col = 0; col < Dim; ++col)
            {
                const auto a = matrix[row * Dim + col], b = matrix[(row | lowBit) * Dim + col];
                re[pair][col] = _mm256_set_pd(b.real(), b.real(), a.real(), a.real());
                if constexpr (!Real)
                    im[pair][col] = _mm256_set_pd(b.imag(), -b.imag(), a.imag(), -a.imag());
            }
        }
    }

    // With index bit zero targeted, two consecutive outputs share an AVX register.
    // Broadcast each input to both halves so both rows sum columns in matrix order.
    // Reordering a row can erase a small residual or overflow an otherwise finite sum.
    template <unsigned Bits, bool Parallel, bool Real>
    static EIGEN_DONT_INLINE void ApplyOrderedDenseBlocks(const Amplitudes &state, const std::complex<double> *matrix,
                                                          const std::array<size_t, size_t{1} << Bits> &offsets,
                                                          size_t targets, ControlMasks controls, size_t count)
    {
        constexpr size_t dim = size_t{1} << Bits;
        std::array<size_t, dim / 2> outputOffsets;
        __m256d re[dim / 2][dim], im[dim / 2][dim];
        PreparePairedDenseRows<Real>(matrix, offsets, outputOffsets, re, im);
        ForEachSelected<Parallel>(count, targets | controls.zeros, controls.ones, [&](size_t base) {
            constexpr size_t size = size_t{1} << Bits;
            __m256d input[size], swapped[size];
            for (size_t col = 0; col < size; ++col)
            {
                input[col] = _mm256_broadcast_pd(reinterpret_cast<const __m128d *>(&state(base | offsets[col])));
                if constexpr (!Real)
                    swapped[col] = _mm256_permute_pd(input[col], 5);
            }
            for (size_t pair = 0; pair < size / 2; ++pair)
            {
                __m256d sum = _mm256_setzero_pd();
                for (size_t col = 0; col < size; ++col)
                {
                    __m256d term = _mm256_mul_pd(re[pair][col], input[col]);
                    if constexpr (!Real)
                        term = _mm256_add_pd(term, _mm256_mul_pd(im[pair][col], swapped[col]));
                    sum = _mm256_add_pd(sum, term);
                }
                _mm256_storeu_pd(reinterpret_cast<double *>(&state(base | outputOffsets[pair])), sum);
            }
        });
    }
#endif

    // Save every input in a coupled block before any output is written.
    // Matrix entries are copied once per gate, outside the amplitude loop.
    template <unsigned Bits, bool Parallel, class Operator>
    static inline void ApplyDenseGate(const Amplitudes &state, const Operator &matrix,
                                      const std::array<size_t, 3> &bits, ControlMasks controls, size_t count,
                                      size_t offset)
    {
        constexpr size_t dimension = size_t{1} << Bits;
        using Scalar = typename MatrixClass::Scalar;
        std::array<size_t, dimension> offsets{};
        std::array<Scalar, dimension * dimension> coefficients;
        size_t targets = 0;
        for (unsigned b = 0; b < Bits; ++b)
            targets |= bits[b];
        for (size_t r = 0; r < dimension; ++r)
        {
            for (unsigned b = 0; b < Bits; ++b)
                if (r & (size_t{1} << b))
                    offsets[r] |= bits[b];
            for (size_t c = 0; c < dimension; ++c)
                coefficients[r * dimension + c] = matrix(offset + r, offset + c);
        }
#ifdef QCSIM_SSE2
        // Plain std::complex arithmetic keeps this loop scalar (each product also carries a NaN check), about
        // three times slower per multiplication than the single target kernels.
        if constexpr (std::is_same_v<Scalar, std::complex<double>>)
        {
#ifdef QCSIM_AVX2
            if constexpr (Amplitudes::contiguous)
                if (TryWideDenseBlocks<Bits, Parallel>(state, coefficients.data(), offsets, targets, controls, count))
                    return;
#endif
            __m128d re[dimension * dimension], im[dimension * dimension];
            for (size_t i = 0; i < dimension * dimension; ++i)
            {
                re[i] = _mm_set1_pd(coefficients[i].real());
                im[i] = _mm_set_pd(coefficients[i].imag(), -coefficients[i].imag());
            }
            ForEachSelected<Parallel>(count, targets | controls.zeros, controls.ones, [&](size_t base) {
                constexpr size_t dim = size_t{1} << Bits;
                __m128d v[dim], swapped[dim];
                for (size_t c = 0; c < dim; ++c)
                {
                    v[c] = _mm_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                    swapped[c] = _mm_shuffle_pd(v[c], v[c], 1);
                }
                for (size_t r = 0; r < dim; ++r)
                {
                    __m128d acc = _mm_setzero_pd();
                    for (size_t c = 0; c < dim; ++c)
                        acc = _mm_add_pd(acc, _mm_add_pd(_mm_mul_pd(re[r * dim + c], v[c]),
                                                         _mm_mul_pd(im[r * dim + c], swapped[c])));
                    _mm_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                }
            });
            return;
        }
#endif
        ForEachSelected<Parallel>(count, targets | controls.zeros, controls.ones, [&](size_t base) {
            constexpr size_t blockSize = size_t{1} << Bits;
            std::array<Scalar, blockSize> original;
            for (size_t c = 0; c < blockSize; ++c)
                original[c] = state(base | offsets[c]);
            for (size_t r = 0; r < blockSize; ++r)
            {
                Scalar value = coefficients[r * blockSize] * original[0];
                for (size_t c = 1; c < blockSize; ++c)
                    value += coefficients[r * blockSize + c] * original[c];
                state(base | offsets[r]) = value;
            }
        });
    }

#ifdef QCSIM_AVX2
    static constexpr size_t ThreeQubitDensityTileSize = 64;

    // Form the complex 8x8 Gram matrix in 2x2 pieces. Each pair of columns fits in one AVX register.
    // Packing 64 groups at a time lets the dot products reuse the same amplitudes in L1 while keeping
    // their running sums in registers. Separate real and imaginary products retain the reduction order.
    template <bool SeparatePairs>
    static EIGEN_DONT_INLINE void ThreeQubitDensityBlock(const std::complex<double> *data,
                                                         const std::array<size_t, 8> &offsets, const IndexPlan &plan,
                                                         size_t begin, size_t end, std::array<double, 128> &sums)
    {
        constexpr size_t tileSize = ThreeQubitDensityTileSize;
        // When physical bit zero is free, the existing AVX reduction sums even and odd groups separately.
        constexpr size_t parts = SeparatePairs ? 2 : 1;

        // The two vectors hold one row component times [Re(c), Im(c), Re(c+1), Im(c+1)].
        struct Products
        {
            __m256d rowReal, rowImag;
        };

        Products products[parts][8][4]{};
        alignas(32) std::complex<double> panel[tileSize][8];
        for (size_t tile = begin; tile < end; tile += tileSize)
        {
            for (size_t j = 0; j < tileSize; ++j)
            {
                const size_t base = plan.template Expand<3>(tile + j);
                for (size_t c = 0; c < 8; ++c)
                    panel[j][c] = data[base | offsets[c]];
            }
            for (size_t c = 0; c < 8; c += 2)
                for (size_t r = c; r < 8; r += 2)
                    for (size_t part = 0; part < parts; ++part)
                    {
                        auto &first = products[part][r][c / 2];
                        auto &second = products[part][r + 1][c / 2];
                        auto a = first, b = second;
                        for (size_t j = part; j < tileSize; j += parts)
                        {
                            const auto columns = _mm256_load_pd(reinterpret_cast<const double *>(&panel[j][c]));
                            const auto add = [&](double component, __m256d acc) {
                                const auto x = _mm256_set1_pd(component);
                                if constexpr (SeparatePairs)
                                    return MultiplyAdd(x, columns, acc);
                                return _mm256_add_pd(acc, _mm256_mul_pd(x, columns));
                            };
                            a.rowReal = add(panel[j][r].real(), a.rowReal);
                            a.rowImag = add(panel[j][r].imag(), a.rowImag);
                            b.rowReal = add(panel[j][r + 1].real(), b.rowReal);
                            b.rowImag = add(panel[j][r + 1].imag(), b.rowImag);
                        }
                        first = a;
                        second = b;
                    }
        }
        for (size_t r = 0; r < 8; ++r)
            for (size_t c = 0; c <= r; c += 2)
                for (size_t part = 0; part < parts; ++part)
                {
                    alignas(32) double re[4], im[4];
                    _mm256_store_pd(re, products[part][r][c / 2].rowReal);
                    _mm256_store_pd(im, products[part][r][c / 2].rowImag);
                    for (size_t k = 0; k < 2 && c + k <= r; ++k)
                    {
                        const size_t idx = 2 * (8 * r + c + k);
                        sums[idx] += re[2 * k] + im[2 * k + 1];
                        if (r != c + k)
                            sums[idx + 1] += im[2 * k] - re[2 * k + 1];
                    }
                }
    }
#endif

    // Only the lower triangle is accumulated; for populations only its real diagonal is needed.
    template <unsigned Bits, bool Parallel, bool PopulationsOnly = false, bool RealPartOnly = false,
              bool TrackSupport = false>
    static inline auto LocalDensity(const VectorClass &vector, const std::array<size_t, Bits> &bits, size_t count)
    {
        static_assert(Bits >= 1 && Bits <= 3, "A local density matrix covers one to three index bits");
        static_assert(!TrackSupport || PopulationsOnly, "Column support is accumulated with populations");
        constexpr size_t dimension = size_t{1} << Bits;
        std::array<size_t, dimension> offsets{};
        size_t targets = 0;
        for (unsigned b = 0; b < Bits; ++b)
            targets |= bits[b];
        for (size_t r = 0; r < dimension; ++r)
            for (unsigned b = 0; b < Bits; ++b)
                if (r & (size_t{1} << b))
                    offsets[r] |= bits[b];

        const IndexPlan plan(targets);
        const size_t active = count >> Bits;
        size_t blockSize = std::min<size_t>(active, 4096);
        while (active / blockSize > 4096)
            blockSize <<= 1;
        const size_t blocks = active / blockSize;
        constexpr size_t components = RealPartOnly ? 1 : 2;
        using Sums = std::array<double, PopulationsOnly ? (TrackSupport ? 2 * dimension : dimension)
                                                        : components * dimension * dimension>;
        Sums single{};
        std::vector<Sums> several(blocks > 1 ? blocks : 0);
        auto *const partial = blocks > 1 ? several.data() : &single;
        const auto *const data = vector.data();
        const Eigen::Index stride = vector.innerStride();
        // With an amplitude as [re, im] in a vector register, a[r] * a[c] holds the two terms of the real part of
        // a[r] conj(a[c]) and a[r] * [im, re](a[c]) the two of its imaginary part, one lane to be subtracted from
        // the other. Each entry of the triangle then costs two products per amplitude, or two per pair of
        // amplitudes where the same amplitude of two consecutive blocks is adjacent (no target on index bit 0).
        const size_t run = std::min(plan.tileSize, blockSize);
        ForEachTile<Parallel>(Parallel ? TeamThreads(count) : 1, blocks, [&](size_t block) {
#ifdef QCSIM_AVX2
            if constexpr (Bits == 3 && !PopulationsOnly && !RealPartOnly && Amplitudes::contiguous &&
                          std::is_same_v<typename VectorClass::Scalar, std::complex<double>>)
                if (blockSize % ThreeQubitDensityTileSize == 0)
                {
                    const size_t begin = block * blockSize, end = begin + blockSize;
                    if (plan.strideShift == 0)
                        ThreeQubitDensityBlock<true>(data, offsets, plan, begin, end, partial[block]);
                    else
                        ThreeQubitDensityBlock<false>(data, offsets, plan, begin, end, partial[block]);
                    return;
                }
#endif
            constexpr size_t dim = size_t{1} << Bits;
            constexpr bool complexOffDiagonal = !PopulationsOnly && !RealPartOnly;
            Sums sums{};
#ifdef QCSIM_SSE2
            if constexpr (std::is_same_v<typename VectorClass::Scalar, std::complex<double>>)
            {
                constexpr size_t entries = PopulationsOnly ? dim : dim * (dim + 1) / 2;
#ifdef QCSIM_AVX2
                if (Amplitudes::contiguous && plan.strideShift == 0 && run >= 2)
                {
                    __m256d accRe[entries], accIm[entries];
                    for (size_t p = 0; p < entries; ++p)
                        accRe[p] = accIm[p] = _mm256_setzero_pd();
                    for (size_t i = block * blockSize; i < (block + 1) * blockSize; i += run)
                    {
                        const size_t first = plan.template Expand<Bits>(i);
                        for (size_t k = 0; k < run; k += 2)
                        {
                            __m256d v[dim], swapped[dim];
                            for (size_t r = 0; r < dim; ++r)
                            {
                                v[r] =
                                    _mm256_loadu_pd(reinterpret_cast<const double *>(&data[(first + k) | offsets[r]]));
                                if constexpr (TrackSupport)
                                    accIm[r] = _mm256_or_pd(accIm[r], v[r]);
                                if constexpr (complexOffDiagonal)
                                    swapped[r] = _mm256_permute_pd(v[r], 5);
                            }
                            size_t p = 0;
                            for (size_t r = 0; r < dim; ++r)
                                for (size_t c = PopulationsOnly ? r : 0; c <= r; ++c, ++p)
                                {
                                    accRe[p] = MultiplyAdd(v[r], v[c], accRe[p]);
                                    if constexpr (complexOffDiagonal)
                                        if (c != r)
                                            accIm[p] = MultiplyAdd(v[r], swapped[c], accIm[p]);
                                }
                        }
                    }
                    size_t p = 0;
                    for (size_t r = 0; r < dim; ++r)
                        for (size_t c = PopulationsOnly ? r : 0; c <= r; ++c, ++p)
                        {
                            alignas(32) double re[4], im[4];
                            _mm256_store_pd(re, accRe[p]);
                            const size_t index = PopulationsOnly ? r : components * (r * dim + c);
                            sums[index] = (re[0] + re[1]) + (re[2] + re[3]);
                            if constexpr (TrackSupport)
                                sums[dim + r] = HasNonzeroComponent(accIm[r]);
                            if constexpr (complexOffDiagonal)
                            {
                                _mm256_store_pd(im, accIm[p]);
                                sums[index + 1] = (im[1] - im[0]) + (im[3] - im[2]);
                            }
                        }
                }
                else
#endif
                {
                    __m128d accRe[entries], accIm[entries];
                    for (size_t p = 0; p < entries; ++p)
                        accRe[p] = accIm[p] = _mm_setzero_pd();
                    for (size_t i = block * blockSize; i < (block + 1) * blockSize; ++i)
                    {
                        const size_t base = plan.template Expand<Bits>(i);
                        __m128d v[dim], swapped[dim];
                        for (size_t r = 0; r < dim; ++r)
                        {
                            v[r] = _mm_loadu_pd(reinterpret_cast<const double *>(
                                &data[static_cast<Eigen::Index>(base | offsets[r]) * stride]));
                            if constexpr (TrackSupport)
                                accIm[r] = _mm_or_pd(accIm[r], v[r]);
                            if constexpr (complexOffDiagonal)
                                swapped[r] = _mm_shuffle_pd(v[r], v[r], 1);
                        }
                        size_t p = 0;
                        for (size_t r = 0; r < dim; ++r)
                            for (size_t c = PopulationsOnly ? r : 0; c <= r; ++c, ++p)
                            {
                                accRe[p] = _mm_add_pd(accRe[p], _mm_mul_pd(v[r], v[c]));
                                if constexpr (complexOffDiagonal)
                                    if (c != r)
                                        accIm[p] = _mm_add_pd(accIm[p], _mm_mul_pd(v[r], swapped[c]));
                            }
                    }
                    size_t p = 0;
                    for (size_t r = 0; r < dim; ++r)
                        for (size_t c = PopulationsOnly ? r : 0; c <= r; ++c, ++p)
                        {
                            double re[2], im[2];
                            _mm_storeu_pd(re, accRe[p]);
                            const size_t index = PopulationsOnly ? r : components * (r * dim + c);
                            sums[index] = re[0] + re[1];
                            if constexpr (TrackSupport)
                                sums[dim + r] = HasNonzeroComponent(accIm[r]);
                            if constexpr (complexOffDiagonal)
                            {
                                _mm_storeu_pd(im, accIm[p]);
                                sums[index + 1] = im[1] - im[0];
                            }
                        }
                }
                partial[block] = sums;
                return;
            }
#endif
            for (size_t i = block * blockSize; i < (block + 1) * blockSize; ++i)
            {
                const size_t base = plan.template Expand<Bits>(i);
                double re[dim], im[dim];
                for (size_t r = 0; r < dim; ++r)
                {
                    const auto &amplitude = data[static_cast<Eigen::Index>(base | offsets[r]) * stride];
                    re[r] = amplitude.real();
                    im[r] = amplitude.imag();
                    if constexpr (TrackSupport)
                        if (re[r] != 0. || im[r] != 0.)
                            sums[dim + r] = 1.;
                }
                for (size_t r = 0; r < dim; ++r)
                    for (size_t c = PopulationsOnly ? r : 0; c <= r; ++c)
                    {
                        const size_t index = PopulationsOnly ? r : components * (r * dim + c);
                        sums[index] += re[r] * re[c] + im[r] * im[c];
                        if constexpr (complexOffDiagonal)
                            sums[index + 1] += im[r] * re[c] - re[r] * im[c];
                    }
            }
            partial[block] = sums;
        });

        Sums total{};
        for (size_t block = 0; block < blocks; ++block)
            for (size_t k = 0; k < total.size(); ++k)
                total[k] += partial[block][k];
        if constexpr (TrackSupport)
        {
            std::array<double, dimension> populations;
            std::copy_n(total.begin(), dimension, populations.begin());
            unsigned support = 0;
            for (size_t c = 0; c < dimension; ++c)
                if (total[dimension + c] != 0.)
                    support |= 1u << c;
            return std::make_pair(populations, support);
        }
        else if constexpr (PopulationsOnly)
            return total;
        else
        {
            std::array<std::complex<double>, dimension * dimension> rho{};
            for (size_t r = 0; r < dimension; ++r)
                for (size_t c = 0; c <= r; ++c)
                {
                    const size_t index = components * (r * dimension + c);
                    const std::complex<double> value(total[index], RealPartOnly ? 0. : total[index + 1]);
                    rho[r * dimension + c] = value;
                    rho[c * dimension + r] = std::conj(value);
                }
            return rho;
        }
    }

    // ApplyLocalMap. Every input of a block is read before any output is written. The nonzero entries of each row
    // are listed once, outside the amplitude loop; a map with only real entries skips the imaginary products.
    template <unsigned Bits, bool Parallel>
    static inline void LocalMap(VectorClass &vector, const std::complex<double> *matrix,
                                const std::array<size_t, Bits> &bits, size_t count)
    {
        static_assert(Bits >= 1 && Bits <= 4, "A local map acts on one to four index bits");
        constexpr size_t dimension = size_t{1} << Bits;
        using Scalar = typename VectorClass::Scalar;

        std::array<size_t, dimension> offsets{};
        size_t targets = 0;
        for (unsigned b = 0; b < Bits; ++b)
            targets |= bits[b];
        for (size_t r = 0; r < dimension; ++r)
            for (unsigned b = 0; b < Bits; ++b)
                if (r & (size_t{1} << b))
                    offsets[r] |= bits[b];

        std::array<std::array<unsigned char, dimension>, dimension> sources;
        std::array<std::array<std::complex<double>, dimension>, dimension> values;
        std::array<unsigned, dimension> counts{};
        bool real = true, identity = true;
        for (size_t r = 0; r < dimension; ++r)
            for (size_t c = 0; c < dimension; ++c)
            {
                const std::complex<double> value = matrix[r * dimension + c];
                identity = identity && value == std::complex<double>(r == c ? 1. : 0., 0.);
                if (value == std::complex<double>(0., 0.))
                    continue;
                real = real && value.imag() == 0.;
                sources[r][counts[r]] = static_cast<unsigned char>(c);
                values[r][counts[r]++] = value;
            }
        if (identity)
            return;

        const Amplitudes state(vector);
#ifdef QCSIM_SSE2
        if constexpr (std::is_same_v<Scalar, std::complex<double>>)
        {
#ifdef QCSIM_AVX2
            // Without a target on index bit 0 the same amplitude of two consecutive blocks is adjacent, so one
            // 256 bit vector holds both and each block pair costs what a single block does.
            if constexpr (Amplitudes::contiguous)
            {
                // A fully populated map has the same dot products as a dense gate. Fixed column
                // indices let the compiler unroll them; maps with any exact zeros keep the sparse kernel.
                if constexpr (Bits >= 2)
                    if (std::all_of(counts.begin(), counts.end(), [](unsigned n) { return n == (1U << Bits); }) &&
                        TryWideDenseBlocks<Bits, Parallel>(state, matrix, offsets, targets, {}, count))
                        return;
                const IndexPlan plan(targets);
                const size_t active = count >> Bits;
                size_t tileSize = std::min(plan.tileSize, active);
                const int threads = Parallel ? TeamThreads(count) : 1;
                if (threads > 1)
                    while (tileSize > 2 && active / tileSize < static_cast<size_t>(threads) * 4)
                        tileSize >>= 1;
                if (plan.strideShift == 0 && tileSize >= 2)
                {
                    alignas(32) __m256d re[dimension][dimension], im[dimension][dimension];
                    for (size_t r = 0; r < dimension; ++r)
                        for (unsigned k = 0; k < counts[r]; ++k)
                        {
                            re[r][k] = _mm256_set1_pd(values[r][k].real());
                            im[r][k] = _mm256_set_pd(values[r][k].imag(), -values[r][k].imag(), values[r][k].imag(),
                                                     -values[r][k].imag());
                        }
                    const auto run = [&](const auto &block) {
                        ForEachTile<Parallel>(threads, active / tileSize, [&](size_t tile) {
                            const size_t first = plan.template Expand<Bits>(tile * tileSize);
                            for (size_t i = 0; i < tileSize; i += 2)
                                block(first + i);
                        });
                    };
                    if (real)
                        run([&](size_t base) {
                            constexpr size_t dim = size_t{1} << Bits;
                            __m256d v[dim];
                            for (size_t c = 0; c < dim; ++c)
                                v[c] = _mm256_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                            for (size_t r = 0; r < dim; ++r)
                            {
                                __m256d acc = _mm256_setzero_pd();
                                for (unsigned k = 0; k < counts[r]; ++k)
                                    acc = _mm256_add_pd(acc, _mm256_mul_pd(re[r][k], v[sources[r][k]]));
                                _mm256_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                            }
                        });
                    else
                        run([&](size_t base) {
                            constexpr size_t dim = size_t{1} << Bits;
                            __m256d v[dim], swapped[dim];
                            for (size_t c = 0; c < dim; ++c)
                            {
                                v[c] = _mm256_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                                swapped[c] = _mm256_permute_pd(v[c], 5);
                            }
                            for (size_t r = 0; r < dim; ++r)
                            {
                                __m256d acc = _mm256_setzero_pd();
                                for (unsigned k = 0; k < counts[r]; ++k)
                                    acc = AddProduct(acc, re[r][k], im[r][k], v[sources[r][k]], swapped[sources[r][k]]);
                                _mm256_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                            }
                        });
                    return;
                }
            }
#endif
            __m128d re[dimension][dimension], im[dimension][dimension];
            for (size_t r = 0; r < dimension; ++r)
                for (unsigned k = 0; k < counts[r]; ++k)
                {
                    re[r][k] = _mm_set1_pd(values[r][k].real());
                    im[r][k] = _mm_set_pd(values[r][k].imag(), -values[r][k].imag());
                }
            if (real)
                ForEachSelected<Parallel>(count, targets, 0, [&](size_t base) {
                    constexpr size_t dim = size_t{1} << Bits;
                    __m128d v[dim];
                    for (size_t c = 0; c < dim; ++c)
                        v[c] = _mm_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                    for (size_t r = 0; r < dim; ++r)
                    {
                        __m128d acc = _mm_setzero_pd();
                        for (unsigned k = 0; k < counts[r]; ++k)
                            acc = _mm_add_pd(acc, _mm_mul_pd(re[r][k], v[sources[r][k]]));
                        _mm_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                    }
                });
            else
                ForEachSelected<Parallel>(count, targets, 0, [&](size_t base) {
                    constexpr size_t dim = size_t{1} << Bits;
                    __m128d v[dim];
                    for (size_t c = 0; c < dim; ++c)
                        v[c] = _mm_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                    for (size_t r = 0; r < dim; ++r)
                    {
                        __m128d acc = _mm_setzero_pd();
                        for (unsigned k = 0; k < counts[r]; ++k)
                            acc = _mm_add_pd(acc, MultiplyByCoefficient(re[r][k], im[r][k], v[sources[r][k]]));
                        _mm_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                    }
                });
            return;
        }
#endif
        // Portable form: explicit real and imaginary parts, which compilers vectorize and which carries no
        // library complex-multiplication checks.
        ForEachSelected<Parallel>(count, targets, 0, [&](size_t base) {
            constexpr size_t blockSize = size_t{1} << Bits;
            std::array<Scalar, blockSize> input;
            for (size_t c = 0; c < blockSize; ++c)
                input[c] = state(base | offsets[c]);
            for (size_t r = 0; r < blockSize; ++r)
            {
                auto sumRe = input[0].real() * 0, sumIm = sumRe;
                for (unsigned k = 0; k < counts[r]; ++k)
                {
                    const Scalar x = input[sources[r][k]];
                    const auto cr = static_cast<decltype(sumRe)>(values[r][k].real());
                    const auto ci = static_cast<decltype(sumRe)>(values[r][k].imag());
                    sumRe += cr * x.real() - ci * x.imag();
                    sumIm += cr * x.imag() + ci * x.real();
                }
                state(base | offsets[r]) = Scalar(sumRe, sumIm);
            }
        });
    }

    struct MapNormBlock
    {
        double norm;
        bool occupied;
    };

#ifdef QCSIM_SSE2
    // Separate SSE2 loops keep MSVC from slowing down the complex dot product when a real map is specialized.
    template <unsigned Bits, bool Parallel>
    static void RealLocalMapNormBlocks(const Amplitudes &state, const std::complex<double> *matrix,
                                       const std::array<size_t, size_t{1} << Bits> &offsets, const IndexPlan &plan,
                                       size_t blockSize, size_t blocks, int threads, MapNormBlock *partial)
    {
        constexpr size_t dimension = size_t{1} << Bits;
        __m128d re[dimension][dimension];
        for (size_t r = 0; r < dimension; ++r)
            for (size_t c = 0; c < dimension; ++c)
                re[r][c] = _mm_set1_pd(matrix[r * dimension + c].real());
        ForEachTile<Parallel>(threads, blocks, [&](size_t block) {
            constexpr size_t dim = size_t{1} << Bits;
            __m128d norm = _mm_setzero_pd();
            __m128d components = _mm_setzero_pd();
            for (size_t i = block * blockSize; i < (block + 1) * blockSize; ++i)
            {
                const size_t base = plan.template Expand<Bits>(i);
                __m128d v[dim];
                for (size_t c = 0; c < dim; ++c)
                    v[c] = _mm_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                for (size_t r = 0; r < dim; ++r)
                {
                    __m128d acc = _mm_setzero_pd();
                    for (size_t c = 0; c < dim; ++c)
                        acc = _mm_add_pd(acc, _mm_mul_pd(re[r][c], v[c]));
                    _mm_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                    norm = _mm_add_pd(norm, _mm_mul_pd(acc, acc));
                    components = _mm_or_pd(components, acc);
                }
            }
            double lanes[2];
            _mm_storeu_pd(lanes, norm);
            partial[block] = {lanes[0] + lanes[1], HasNonzeroComponent(components)};
        });
    }
#endif

#ifdef QCSIM_AVX2
    template <unsigned Bits, bool Parallel, bool Real>
    static EIGEN_DONT_INLINE void PairedLocalMapNormBlocks(const Amplitudes &state, const std::complex<double> *matrix,
                                                           const std::array<size_t, size_t{1} << Bits> &offsets,
                                                           const IndexPlan &plan, size_t blockSize, size_t blocks,
                                                           int threads, MapNormBlock *partial)
    {
        constexpr size_t dim = size_t{1} << Bits;
        std::array<size_t, dim / 2> outputOffsets;
        __m256d re[dim / 2][dim], im[dim / 2][dim];
        PreparePairedDenseRows<Real>(matrix, offsets, outputOffsets, re, im);
        ForEachTile<Parallel>(threads, blocks, [&](size_t block) {
            __m256d norm = _mm256_setzero_pd(), components = _mm256_setzero_pd();
            for (size_t i = block * blockSize; i < (block + 1) * blockSize; ++i)
            {
                const size_t base = plan.template Expand<Bits>(i);
                constexpr size_t size = size_t{1} << Bits;
                __m256d input[size], swapped[size];
                for (size_t col = 0; col < size; ++col)
                {
                    input[col] = _mm256_broadcast_pd(reinterpret_cast<const __m128d *>(&state(base | offsets[col])));
                    if constexpr (!Real)
                        swapped[col] = _mm256_permute_pd(input[col], 5);
                }
                for (size_t pair = 0; pair < size / 2; ++pair)
                {
                    __m256d sum = _mm256_setzero_pd();
                    for (size_t col = 0; col < size; ++col)
                    {
                        __m256d term = _mm256_mul_pd(re[pair][col], input[col]);
                        if constexpr (!Real)
                        {
#if defined(__FMA__) && defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 12
                            // The SSE2 dot rounds the real product before adding the imaginary product.
                            // Contracting the other product can turn a finite cancellation into an infinity.
                            term = __builtin_assoc_barrier(term);
#endif
                            term = _mm256_add_pd(term, _mm256_mul_pd(im[pair][col], swapped[col]));
                        }
                        sum = _mm256_add_pd(sum, term);
                    }
                    _mm256_storeu_pd(reinterpret_cast<double *>(&state(base | outputOffsets[pair])), sum);
                    norm = _mm256_add_pd(norm, _mm256_mul_pd(sum, sum));
                    components = _mm256_or_pd(components, sum);
                }
            }
            alignas(32) double lanes[4];
            _mm256_store_pd(lanes, norm);
            partial[block] = {(lanes[0] + lanes[1]) + (lanes[2] + lanes[3]), HasNonzeroComponent(components)};
        });
    }
#endif

    // Recover a small positive norm using a fixed physical order even when individual squares underflow.
    template <bool Parallel>
    static EIGEN_DONT_INLINE double SmallMapSquaredNorm(const Amplitudes &state, size_t count, size_t blocks,
                                                        int threads, MapNormBlock *partial)
    {
        const size_t elementsPerBlock = count / blocks;
        ForEachTile<Parallel>(threads, blocks, [&](size_t block) {
            const size_t begin = block * elementsPerBlock;
            const size_t end = block + 1 == blocks ? count : begin + elementsPerBlock;
            double scaled = 0.;
            for (size_t i = begin; i < end; ++i)
            {
                const auto amplitude = state(i);
                const double re = static_cast<double>(amplitude.real()) * 0x1p512;
                const double im = static_cast<double>(amplitude.imag()) * 0x1p512;
                scaled += re * re + im * im;
            }
            partial[block].norm = scaled;
        });
        return std::ldexp(
            std::accumulate(partial, partial + blocks, 0., [](double s, const MapNormBlock &b) { return s + b.norm; }),
            -1024);
    }

    // ApplyLocalMapNorm. Dense: the product of the gates and operators of a block has no structure to use. Every
    // input of a block of amplitudes is read before any output is written.
    template <unsigned Bits, bool Parallel>
    static inline double LocalMapNorm(VectorClass &vector, const std::complex<double> *matrix,
                                      const std::array<size_t, Bits> &bits, size_t count,
                                      [[maybe_unused]] bool preserveBranchWeightOrder)
    {
        static_assert(Bits >= 1 && Bits <= 3, "A local map with its norm acts on one to three index bits");
        constexpr size_t dimension = size_t{1} << Bits;
        using Scalar = typename VectorClass::Scalar;

        std::array<size_t, dimension> offsets{};
        size_t targets = 0;
        for (unsigned b = 0; b < Bits; ++b)
            targets |= bits[b];
        for (size_t r = 0; r < dimension; ++r)
            for (unsigned b = 0; b < Bits; ++b)
                if (r & (size_t{1} << b))
                    offsets[r] |= bits[b];

        const IndexPlan plan(targets);
        const size_t active = count >> Bits;
        // The blocks whose partial sums are added in order: set by the size of the state alone.
        size_t blockSize = std::min<size_t>(active, 4096);
        while (active / blockSize > 4096)
            blockSize <<= 1;
        const size_t blocks = active / blockSize;
        MapNormBlock single{};
        std::vector<MapNormBlock> several(blocks > 1 ? blocks : 0);
        MapNormBlock *const partial = blocks > 1 ? several.data() : &single;
        const int threads = Parallel ? TeamThreads(count) : 1;
        const Amplitudes state(vector);
        const auto total = [&] {
            const double sum = std::accumulate(partial, partial + blocks, 0.,
                                               [](double s, const MapNormBlock &b) { return s + b.norm; });
            if (sum < std::numeric_limits<double>::min() * static_cast<double>(count))
            {
                if (sum == 0. &&
                    std::none_of(partial, partial + blocks, [](const MapNormBlock &b) { return b.occupied; }))
                    return 0.;
                return SmallMapSquaredNorm<Parallel>(state, count, blocks, threads, partial);
            }
            return sum;
        };
#ifdef QCSIM_SSE2
        if constexpr (std::is_same_v<Scalar, std::complex<double>>)
        {
#ifdef QCSIM_AVX2
            // Pick the arithmetic once per map and keep the same norm reduction for both coefficient types.
            const auto applyBlocks = [&](bool real, const auto &apply) {
                if (real)
                    ForEachTile<Parallel>(threads, blocks, [&](size_t block) { apply(std::true_type{}, block); });
                else
                    ForEachTile<Parallel>(threads, blocks, [&](size_t block) { apply(std::false_type{}, block); });
            };
            if constexpr (Amplitudes::contiguous)
            {
                // Exceptional Kraus weights use the original two-lane accumulation at sampling boundaries.
                if ((targets & 1) && !preserveBranchWeightOrder)
                {
                    if (std::all_of(matrix, matrix + dimension * dimension,
                                    [](auto value) { return value.imag() == 0.; }))
                    {
                        PairedLocalMapNormBlocks<Bits, Parallel, true>(state, matrix, offsets, plan, blockSize, blocks,
                                                                       threads, partial);
                        return total();
                    }
                    // Retain the SSE2 complex dot when the compiler may reassociate these products.
#if !defined(_M_FP_CONTRACT) && !defined(_M_FP_FAST) && !defined(__FAST_MATH__) &&                                     \
    !(defined(_MSC_VER) && defined(__clang__)) &&                                                                      \
    (!defined(__FMA__) || (defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 12))
                    PairedLocalMapNormBlocks<Bits, Parallel, false>(state, matrix, offsets, plan, blockSize, blocks,
                                                                    threads, partial);
                    return total();
#endif
                }
                // With bit 0 free, consecutive groups supply adjacent inputs. Each input column
                // contributes to all rows before advancing to the next column in the matrix.
                const size_t run = std::min(plan.tileSize, blockSize);
                if (plan.strideShift == 0 && run >= 2)
                {
                    alignas(32) __m256d re[dimension][dimension], im[dimension][dimension];
                    bool real = true;
                    for (size_t r = 0; r < dimension; ++r)
                        for (size_t c = 0; c < dimension; ++c)
                        {
                            const std::complex<double> value = matrix[r * dimension + c];
                            re[c][r] = _mm256_set1_pd(value.real());
                            im[c][r] = _mm256_set_pd(value.imag(), -value.imag(), value.imag(), -value.imag());
                            real &= value.imag() == 0.;
                        }
                    applyBlocks(real, [&](auto realCoefficients, size_t block) {
                        constexpr size_t dim = size_t{1} << Bits;
                        __m256d norm = _mm256_setzero_pd();
                        __m256d components = _mm256_setzero_pd();
                        for (size_t i = block * blockSize; i < (block + 1) * blockSize; i += run)
                        {
                            const size_t first = plan.template Expand<Bits>(i);
                            std::array<Scalar *, dim> columns;
                            for (size_t c = 0; c < dim; ++c)
                                columns[c] = &state(first | offsets[c]);
                            // Four complex rows fit eight independent sums for two AVX vectors. Reuse each
                            // coefficient across both, then accumulate their norms in the original order.
                            if constexpr (Bits == 2 && !decltype(realCoefficients)::value)
                            {
                                if (run % 4 == 0)
                                {
                                    for (size_t k = 0; k < run; k += 4)
                                    {
                                        __m256d acc[2][dim]{};
                                        for (size_t c = 0; c < dim; ++c)
                                        {
                                            const __m256d x =
                                                _mm256_loadu_pd(reinterpret_cast<const double *>(columns[c] + k));
                                            const __m256d y =
                                                _mm256_loadu_pd(reinterpret_cast<const double *>(columns[c] + k + 2));
                                            const __m256d sx = _mm256_permute_pd(x, 5);
                                            const __m256d sy = _mm256_permute_pd(y, 5);
                                            for (size_t r = 0; r < dim; ++r)
                                            {
                                                const __m256d cr = re[c][r], ci = im[c][r];
                                                acc[0][r] = AddProduct(acc[0][r], cr, ci, x, sx);
                                                acc[1][r] = AddProduct(acc[1][r], cr, ci, y, sy);
                                            }
                                        }
                                        for (size_t j = 0; j < 2; ++j)
                                            for (size_t r = 0; r < dim; ++r)
                                            {
                                                const __m256d v = acc[j][r];
                                                _mm256_storeu_pd(reinterpret_cast<double *>(columns[r] + k + 2 * j), v);
                                                norm = _mm256_add_pd(norm, _mm256_mul_pd(v, v));
                                                components = _mm256_or_pd(components, v);
                                            }
                                    }
                                    continue;
                                }
                            }
                            for (size_t k = 0; k < run; k += 2)
                            {
                                __m256d acc[dim];
                                for (size_t r = 0; r < dim; ++r)
                                    acc[r] = _mm256_setzero_pd();
                                for (size_t c = 0; c < dim; ++c)
                                {
                                    const __m256d v = _mm256_loadu_pd(reinterpret_cast<const double *>(columns[c] + k));
                                    if constexpr (decltype(realCoefficients)::value)
                                        for (size_t r = 0; r < dim; ++r)
                                            acc[r] = MultiplyAdd(re[c][r], v, acc[r]);
                                    else
                                    {
                                        const __m256d swapped = _mm256_permute_pd(v, 5);
                                        for (size_t r = 0; r < dim; ++r)
                                            acc[r] = AddProduct(acc[r], re[c][r], im[c][r], v, swapped);
                                    }
                                }
                                for (size_t r = 0; r < dim; ++r)
                                {
                                    _mm256_storeu_pd(reinterpret_cast<double *>(columns[r] + k), acc[r]);
                                    norm = _mm256_add_pd(norm, _mm256_mul_pd(acc[r], acc[r]));
                                    components = _mm256_or_pd(components, acc[r]);
                                }
                            }
                        }
                        alignas(32) double lanes[4];
                        _mm256_store_pd(lanes, norm);
                        partial[block] = {(lanes[0] + lanes[1]) + (lanes[2] + lanes[3]),
                                          HasNonzeroComponent(components)};
                    });
                    return total();
                }
            }
#endif
            if (std::all_of(matrix, matrix + dimension * dimension,
                            [](std::complex<double> value) { return value.imag() == 0.; }))
            {
                RealLocalMapNormBlocks<Bits, Parallel>(state, matrix, offsets, plan, blockSize, blocks, threads,
                                                       partial);
                return total();
            }
            __m128d re[dimension][dimension], im[dimension][dimension];
            for (size_t r = 0; r < dimension; ++r)
                for (size_t c = 0; c < dimension; ++c)
                {
                    const std::complex<double> value = matrix[r * dimension + c];
                    re[r][c] = _mm_set1_pd(value.real());
                    im[r][c] = _mm_set_pd(value.imag(), -value.imag());
                }
            ForEachTile<Parallel>(threads, blocks, [&](size_t block) {
                constexpr size_t dim = size_t{1} << Bits;
                __m128d norm = _mm_setzero_pd();
                __m128d components = _mm_setzero_pd();
                for (size_t i = block * blockSize; i < (block + 1) * blockSize; ++i)
                {
                    const size_t base = plan.template Expand<Bits>(i);
                    __m128d v[dim];
                    for (size_t c = 0; c < dim; ++c)
                        v[c] = _mm_loadu_pd(reinterpret_cast<const double *>(&state(base | offsets[c])));
                    for (size_t r = 0; r < dim; ++r)
                    {
                        __m128d acc = _mm_setzero_pd();
                        for (size_t c = 0; c < dim; ++c)
                            acc = _mm_add_pd(acc, MultiplyByCoefficient(re[r][c], im[r][c], v[c]));
                        _mm_storeu_pd(reinterpret_cast<double *>(&state(base | offsets[r])), acc);
                        norm = _mm_add_pd(norm, _mm_mul_pd(acc, acc));
                        components = _mm_or_pd(components, acc);
                    }
                }
                double lanes[2];
                _mm_storeu_pd(lanes, norm);
                partial[block] = {lanes[0] + lanes[1], HasNonzeroComponent(components)};
            });
            return total();
        }
#endif
        // Portable form, with explicit real and imaginary parts.
        ForEachTile<Parallel>(threads, blocks, [&](size_t block) {
            constexpr size_t dim = size_t{1} << Bits;
            double norm = 0.;
            bool any = false;
            for (size_t i = block * blockSize; i < (block + 1) * blockSize; ++i)
            {
                const size_t base = plan.template Expand<Bits>(i);
                std::array<Scalar, dim> input;
                for (size_t c = 0; c < dim; ++c)
                    input[c] = state(base | offsets[c]);
                for (size_t r = 0; r < dim; ++r)
                {
                    auto sumRe = input[0].real() * 0, sumIm = sumRe;
                    for (size_t c = 0; c < dim; ++c)
                    {
                        const Scalar x = input[c];
                        const auto cr = static_cast<decltype(sumRe)>(matrix[r * dim + c].real());
                        const auto ci = static_cast<decltype(sumRe)>(matrix[r * dim + c].imag());
                        sumRe += cr * x.real() - ci * x.imag();
                        sumIm += cr * x.imag() + ci * x.real();
                    }
                    state(base | offsets[r]) = Scalar(sumRe, sumIm);
                    norm += static_cast<double>(sumRe) * static_cast<double>(sumRe) +
                            static_cast<double>(sumIm) * static_cast<double>(sumIm);
                    any |= sumRe != 0. || sumIm != 0.;
                }
            }
            partial[block] = {norm, any};
        });
        return total();
    }

    // Multiplies each control-selected amplitude by its diagonal entry in a single pass, unless scaling only the
    // entries that differ from one, each in its own pass, touches fewer cache lines. A 64 byte cache line holds
    // 4 amplitudes, so a target on qubit 0 or 1 does not reduce the lines a pass touches. With all targets on
    // qubit 2 or above the passes never touch more lines than a single pass, and their contiguous loops are faster.
    template <unsigned Bits, bool Parallel, class Operator>
    static inline void ApplyDiagonalGate(const Amplitudes &state, const Operator &matrix,
                                         const std::array<size_t, 3> &bits, ControlMasks controls, size_t count,
                                         size_t offset)
    {
        constexpr size_t dimension = size_t{1} << Bits;
        using Scalar = typename MatrixClass::Scalar;
        std::array<Scalar, dimension> diagonal;
        size_t targets = 0;
        size_t notOne = 0;
        unsigned lineBits = 0;
        for (unsigned b = 0; b < Bits; ++b)
        {
            targets |= bits[b];
            if (bits[b] >= 4)
                ++lineBits;
        }
        for (size_t row = 0; row < dimension; ++row)
        {
            diagonal[row] = matrix(offset + row, offset + row);
            if (diagonal[row] != Scalar(1.))
                ++notOne;
        }

        if (lineBits == Bits || notOne < (size_t{1} << lineBits))
        {
            for (size_t row = 0; row < dimension; ++row)
            {
                size_t selected = 0;
                for (unsigned b = 0; b < Bits; ++b)
                    if (row & (size_t{1} << b))
                        selected |= bits[b];
                ScaleSelected<Parallel>(state, count, (targets ^ selected) | controls.zeros, controls.ones | selected,
                                        diagonal[row]);
            }
            return;
        }

        ForEachSelected<Parallel>(count, controls.zeros, controls.ones, [&](size_t i) {
            size_t local = 0;
            for (unsigned b = 0; b < Bits; ++b)
                if (i & bits[b])
                    local |= size_t{1} << b;
            state(i) *= diagonal[local];
        });
    }

    // Only the active block is mapped; coefficients are still loaded outside
    // the amplitude loops, from the supplied (possibly conjugated) matrix.
    struct ActiveMatrix
    {
        const MatrixClass &matrix;
        std::array<size_t, 8> indices{};

        auto operator()(size_t row, size_t col) const
        {
            return matrix(indices[row], indices[col]);
        }
    };

    template <unsigned Bits, bool Parallel>
    static inline void ApplyPermutationGate(const Amplitudes &state, const ActiveMatrix &matrix,
                                            const Gates::GateStructure &structure, const std::array<size_t, 3> &bits,
                                            ControlMasks controls, size_t count)
    {
        constexpr size_t dimension = size_t{1} << Bits;
        using Scalar = typename MatrixClass::Scalar;
        std::array<size_t, dimension> offsets{}, outputs{}, sources{};
        std::array<Scalar, dimension> coefficients;
        size_t targets = 0, changed = 0;
        bool allOne = true;
        for (unsigned b = 0; b < Bits; ++b)
            targets |= bits[b];
        for (size_t row = 0; row < dimension; ++row)
            for (unsigned b = 0; b < Bits; ++b)
                if (row & (size_t{1} << b))
                    offsets[row] |= bits[b];
        for (unsigned row = 0; row < dimension; ++row)
        {
            const unsigned source = structure.kind == Gates::GateStructure::Kind::Antidiagonal
                                        ? unsigned(dimension - 1 - row)
                                        : structure.Source(row);
            const Scalar coefficient = matrix(row, source);
            if (row == source && coefficient == Scalar(1.))
                continue;
            outputs[changed] = offsets[row];
            sources[changed] = offsets[source];
            coefficients[changed++] = coefficient;
            allOne = allOne && coefficient == Scalar(1.);
        }
        if (changed == 0)
            return;
        if (allOne)
        {
            ForEachSelected<Parallel>(count, targets | controls.zeros, controls.ones, [&](size_t base) {
                std::array<Scalar, size_t{1} << Bits> original;
                for (size_t r = 0; r < changed; ++r)
                    original[r] = state(base | sources[r]);
                for (size_t r = 0; r < changed; ++r)
                    state(base | outputs[r]) = original[r];
            });
            return;
        }
#ifdef QCSIM_SSE2
        __m128d re[dimension], im[dimension];
        for (size_t r = 0; r < changed; ++r)
        {
            re[r] = _mm_set1_pd(coefficients[r].real());
            im[r] = _mm_set_pd(coefficients[r].imag(), -coefficients[r].imag());
        }
        ForEachSelected<Parallel>(count, targets | controls.zeros, controls.ones, [&](size_t base) {
            __m128d original[size_t{1} << Bits];
            for (size_t r = 0; r < changed; ++r)
                original[r] = _mm_loadu_pd(reinterpret_cast<const double *>(&state(base | sources[r])));
            for (size_t r = 0; r < changed; ++r)
                _mm_storeu_pd(reinterpret_cast<double *>(&state(base | outputs[r])),
                              MultiplyByCoefficient(re[r], im[r], original[r]));
        });
#else
        ForEachSelected<Parallel>(count, targets | controls.zeros, controls.ones, [&](size_t base) {
            std::array<Scalar, size_t{1} << Bits> original;
            for (size_t r = 0; r < changed; ++r)
                original[r] = state(base | sources[r]);
            for (size_t r = 0; r < changed; ++r)
                state(base | outputs[r]) = coefficients[r] * original[r];
        });
#endif
    }

    template <bool Parallel, unsigned GateQubits>
    static inline void DispatchGate(const Gates::GateStructure &structure, VectorClass &vector,
                                    const MatrixClass &matrix, const std::array<size_t, 3> &bits, size_t count)
    {
        using Kind = Gates::GateStructure::Kind;
        const Amplitudes state(vector);
        if constexpr (GateQubits == 1)
        {
            ApplySingleTargetGate<Parallel>(state, matrix, bits[0], {}, count, 0, structure.kind == Kind::Diagonal,
                                            structure.kind == Kind::Antidiagonal);
            return;
        }
        const unsigned activeBits = GateQubits - structure.controls;
        ControlMasks controls;
        std::array<size_t, 3> targets{};
        unsigned targetIndex = 0;
        for (unsigned b = 0; b < GateQubits; ++b)
            if (structure.controlMask & (1u << b))
            {
                if (structure.controlValue & (1u << b))
                    controls.ones |= bits[b];
                else
                    controls.zeros |= bits[b];
            }
            else
                targets[targetIndex++] = bits[b];
        ActiveMatrix active{matrix};
        if (activeBits == 1)
        {
            active.indices[0] = structure.controlValue;
            active.indices[1] = structure.controlValue | (((1u << GateQubits) - 1) ^ structure.controlMask);
            ApplySingleTargetGate<Parallel>(state, active, targets[0], controls, count, 0,
                                            structure.kind == Kind::Diagonal, structure.kind == Kind::Antidiagonal);
            return;
        }
        unsigned index = 0;
        for (unsigned i = 0; i < (1u << GateQubits); ++i)
            if ((i & structure.controlMask) == structure.controlValue)
                active.indices[index++] = i;
        if (structure.kind == Kind::Swap || structure.kind == Kind::ISwap || structure.kind == Kind::ISwapDag)
            ApplySwapPairs<Parallel>(state, targets[0], targets[1], controls, count, active(1, 2));
        else if (structure.kind == Kind::Diagonal)
        {
            if (activeBits == 2)
                ApplyDiagonalGate<2, Parallel>(state, active, targets, controls, count, 0);
            else
                ApplyDiagonalGate<3, Parallel>(state, active, targets, controls, count, 0);
        }
        else if (structure.kind == Kind::Antidiagonal || structure.kind == Kind::Permutation)
        {
            if (activeBits == 2)
                ApplyPermutationGate<2, Parallel>(state, active, structure, targets, controls, count);
            else
                ApplyPermutationGate<3, Parallel>(state, active, structure, targets, controls, count);
        }
        else if (activeBits == 2)
            ApplyDenseGate<2, Parallel>(state, active, targets, controls, count, 0);
        else
            ApplyDenseGate<3, Parallel>(state, active, targets, controls, count, 0);
    }

    // Measurements. The measured qubits firstQubit..secondQubit are contiguous, so the states with a given outcome
    // form runs of 2^firstQubit contiguous amplitudes, one run in each block of 2^(secondQubit + 1) amplitudes.

    template <bool Parallel, class Function> static inline double Sum(int threads, size_t count, const Function &term)
    {
        double sum = 0;
        if constexpr (Parallel)
        {
            if (threads > 1)
            {
#pragma omp parallel for reduction(+ : sum) schedule(static) num_threads(threads)
                for (long long k = 0; k < static_cast<long long>(count); ++k)
                    sum += term(static_cast<size_t>(k));
                return sum;
            }
        }
        for (size_t k = 0; k < count; ++k)
            sum += term(k);
        return sum;
    }

    // Returns the first state for which the cumulative probability reaches prob, as a sequential scan does.
    // The parallel version sums fixed size chunks first (independent of the number of threads), then scans
    // only the chunk where prob is reached. Their results differ only if prob is within rounding of a boundary.
    template <bool Parallel>
    static inline size_t FindSampledState(size_t count, const VectorClass &state, double prob, size_t notFound)
    {
        constexpr size_t chunkSize = 4096;
        double accum = 0;

        if constexpr (Parallel)
        {
            const size_t chunks = count / chunkSize;
            const int threads = TeamThreads(count);
            if (chunks > 1 && count % chunkSize == 0 && threads > 1)
            {
                // Concentrated states (in particular |0>) should not pay for a
                // complete scan or a team launch. Continue the first chunk after
                // this prefix, without counting its probability twice.
                constexpr size_t prefixSize = 128;
                for (size_t i = 0; i < prefixSize; ++i)
                {
                    accum += std::norm(state(i));
                    if (prob <= accum)
                        return i;
                }
                std::vector<double> chunkSums(chunks);
                ForEachTile<true>(threads, chunks, [&](size_t chunk) {
                    double sum = 0;
                    for (size_t i = chunk ? chunk * chunkSize : prefixSize; i < (chunk + 1) * chunkSize; ++i)
                        sum += std::norm(state(i));
                    chunkSums[chunk] = sum;
                });

                for (size_t chunk = 0; chunk < chunks; ++chunk)
                {
                    if (prob <= accum + chunkSums[chunk])
                    {
                        for (size_t i = chunk ? chunk * chunkSize : prefixSize; i < (chunk + 1) * chunkSize; ++i)
                        {
                            accum += std::norm(state(i));
                            if (prob <= accum)
                                return i;
                        }
                    }
                    else
                        accum += chunkSums[chunk];
                }

                return notFound;
            }
        }

        for (size_t i = 0; i < count; ++i)
        {
            accum += std::norm(state(i));
            if (prob <= accum)
                return i;
        }

        return notFound;
    }

    template <bool Parallel>
    static inline double OutcomeProbability(size_t count, const VectorClass &state, size_t firstQubit,
                                            size_t secondQubit, size_t outcome)
    {
        const size_t lowMask = (size_t{1} << firstQubit) - 1;
        const size_t selected = outcome << firstQubit;
        const size_t shift = secondQubit + 1 - firstQubit;

        return Sum<Parallel>(Parallel ? TeamThreads(count) : 1, count >> shift, [&](size_t k) {
            return std::norm(state(((k & ~lowMask) << shift) | selected | (k & lowMask)));
        });
    }

    template <bool Parallel>
    static inline void Collapse(size_t count, VectorClass &state, size_t measuredMask, size_t selected, double norm)
    {
        const size_t tileSize = std::min<size_t>(count, 1024);
        ForEachTile<Parallel>(Parallel ? TeamThreads(count) : 1, count / tileSize, [&](size_t tile) {
            for (size_t i = tile * tileSize; i < (tile + 1) * tileSize; ++i)
                state(i) = (i & measuredMask) == selected ? state(i) * norm : std::complex<double>(0., 0.);
        });
    }

    static inline size_t MeasuredMask(size_t firstQubit, size_t secondQubit)
    {
        return ((size_t{1} << (secondQubit + 1)) - 1) & ~((size_t{1} << firstQubit) - 1);
    }

    template <bool Parallel>
    static inline size_t MeasureRange(size_t count, VectorClass &state, size_t firstQubit, size_t secondQubit,
                                      double prob)
    {
        const size_t measuredMask = MeasuredMask(firstQubit, secondQubit);
        const size_t outcome = (FindSampledState<Parallel>(count, state, prob, 0) & measuredMask) >> firstQubit;
        const double norm = 1. / sqrt(OutcomeProbability<Parallel>(count, state, firstQubit, secondQubit, outcome));
        Collapse<Parallel>(count, state, measuredMask, outcome << firstQubit, norm);

        return outcome;
    }

  public:
    //*****************************************************************************************************************************************************************************************
    //
    //  Measurements
    //
    //*****************************************************************************************************************************************************************************************

    static inline size_t MeasureQubit(size_t NrBasisStates, VectorClass &registerStorage, size_t qubit,
                                      const double prob)
    {
        return MeasureRange<false>(NrBasisStates, registerStorage, qubit, qubit, prob);
    }

    static inline size_t MeasureQubitOmp(size_t NrBasisStates, VectorClass &registerStorage, size_t qubit,
                                         const double prob)
    {
        return MeasureRange<true>(NrBasisStates, registerStorage, qubit, qubit, prob);
    }

    static inline size_t MeasureQubitNoCollapse(size_t NrBasisStates, VectorClass &registerStorage, size_t qubit,
                                                const double prob)
    {
        return (FindSampledState<false>(NrBasisStates, registerStorage, prob, 0) >> qubit) & 1;
    }

    static inline double GetQubitProbability(size_t NrBasisStates, const VectorClass &registerStorage, size_t qubit)
    {
        return OutcomeProbability<false>(NrBasisStates, registerStorage, qubit, qubit, 1);
    }

    static inline double GetQubitProbabilityOmp(size_t NrBasisStates, const VectorClass &registerStorage, size_t qubit)
    {
        return OutcomeProbability<true>(NrBasisStates, registerStorage, qubit, qubit, 1);
    }

    static inline size_t Measure(size_t NrBasisStates, VectorClass &registerStorage, size_t firstQubit,
                                 size_t secondQubit, const double prob)
    {
        return MeasureRange<false>(NrBasisStates, registerStorage, firstQubit, secondQubit, prob);
    }

    static inline size_t MeasureOmp(size_t NrBasisStates, VectorClass &registerStorage, size_t firstQubit,
                                    size_t secondQubit, const double prob)
    {
        return MeasureRange<true>(NrBasisStates, registerStorage, firstQubit, secondQubit, prob);
    }

    static inline size_t MeasureNoCollapse(size_t NrBasisStates, VectorClass &registerStorage, size_t firstQubit,
                                           size_t secondQubit, const double prob)
    {
        return (FindSampledState<false>(NrBasisStates, registerStorage, prob, 0) &
                MeasuredMask(firstQubit, secondQubit)) >>
               firstQubit;
    }

    // The basis state selected by prob (the first one where the cumulative probability reaches it), without collapsing.
    static inline size_t SampleBasisState(size_t NrBasisStates, const VectorClass &registerStorage, const double prob,
                                          size_t notFound, bool parallel)
    {
        if (parallel)
            return FindSampledState<true>(NrBasisStates, registerStorage, prob, notFound);

        return FindSampledState<false>(NrBasisStates, registerStorage, prob, notFound);
    }

    // <psi|P|psi> for a Pauli string P in a single read-only pass, without copying the state.
    // X and Y qubits are set in xMask, Z and Y qubits in zMask. Since Y = -i * Z * X:
    // (P psi)(i) = (-i)^nrY * (-1)^parity(i & zMask) * psi(i ^ xMask)
    static inline std::complex<double> PauliExpectationValue(size_t NrBasisStates, const VectorClass &registerStorage,
                                                             size_t xMask, size_t zMask, size_t nrY, bool parallel)
    {
        static const std::complex<double> minusIPowers[4] = {{1., 0.}, {0., -1.}, {-1., 0.}, {0., 1.}};
        const auto phase = minusIPowers[nrY & 3];
        const int threads = parallel ? TeamThreads(NrBasisStates) : 1;
        const auto sum = [&](size_t count, const auto &term) {
            return parallel ? Sum<true>(threads, count, term) : Sum<false>(1, count, term);
        };
        if (xMask == 0)
        {
            const double value = sum(NrBasisStates, [&](size_t i) {
                const double norm = std::norm(registerStorage(i));
                return OddParity(i & zMask) ? -norm : norm;
            });
            return phase * value;
        }

        // Each pair i,j=i^xMask contributes t+conj(t), or t-conj(t).
        // Enumerate just the member with one selected X/Y bit clear. This
        // halves amplitude loads and needs only one real-valued reduction.
        const size_t lowMask = (xMask & (~xMask + 1)) - 1;
        const auto pairs = [&](auto imaginary) {
            return sum(NrBasisStates / 2, [&](size_t k) {
                const size_t i = (k & lowMask) | ((k & ~lowMask) << 1);
                const auto x = registerStorage(i), y = registerStorage(i ^ xMask);
                double value;
                if constexpr (decltype(imaginary)::value)
                    value = 2. * (x.real() * y.imag() - x.imag() * y.real());
                else
                    value = 2. * (x.real() * y.real() + x.imag() * y.imag());
                return OddParity(i & zMask) ? -value : value;
            });
        };
        if (OddParity(xMask & zMask))
            return phase * std::complex<double>(0., pairs(std::true_type{}));
        return phase * pairs(std::false_type{});
    }

    static int GetNumberOfThreads()
    {
        const size_t threads = std::thread::hardware_concurrency();
        return static_cast<int>(threads ? threads : GetCpuInfoNrThreads());
    }

    void SetMultithreading(bool enable = true)
    {
        enableMultithreading = enable;
    }

    bool GetMultithreading() const
    {
        return enableMultithreading;
    }

    // With multithreading enabled, statevector registers with at least this many basis states run their gates
    // and measurements with an OpenMP team (see SetParallelThreads); smaller ones run serially. The default is
    // 16,384 states. This process-wide setting does not affect DensityMatrix. Use
    // DensityMatrix<>::SetParallelMinElements for density execution; its default is 65,536 total matrix elements
    // (8 qubits). Simulators running concurrently on several threads should have multithreading disabled instead.
    static void SetParallelMinBasisStates(size_t nrBasisStates)
    {
        ParallelMinBasisStatesSetting().store(nrBasisStates, std::memory_order_relaxed);
    }

    static size_t GetParallelMinBasisStates()
    {
        return ParallelMinBasisStatesSetting().load(std::memory_order_relaxed);
    }

    // The team size of parallel kernels, process-wide, for statevector and density matrix registers alike.
    // 0, the default, scales the team with the register size: one thread per 8,192 basis states (density matrix
    // elements), at least two, at most half of the available processors (the logical CPUs allowed by the affinity
    // mask and, on Linux, by the cgroup CPU quota). A positive value uses that many threads for every register
    // that goes parallel. Either is bounded by omp_get_max_threads(). Setting omp_get_num_procs() uses every
    // logical CPU, but such a team becomes about a thousand times slower whenever another busy thread competes
    // for a CPU, so it suits only dedicated machines.
    static void SetParallelThreads(int threads)
    {
        ParallelThreadsSetting().store(std::max(threads, 0), std::memory_order_relaxed);
    }

    static int GetParallelThreads()
    {
        return ParallelThreadsSetting().load(std::memory_order_relaxed);
    }

    // The team that parallel kernels on a register of this size would use, if called from this thread.
    static int GetParallelTeamSize(size_t nrBasisStates)
    {
        return ParallelTeamSize(nrBasisStates);
    }

  private:
    static inline bool OddParity(uint64_t v)
    {
        v ^= v >> 32;
        v ^= v >> 16;
        v ^= v >> 8;
        v ^= v >> 4;
        v ^= v >> 2;
        v ^= v >> 1;

        return (v & 1) != 0;
    }

    static size_t GetCpuInfoNrThreads()
    {
#ifdef _WIN32
        SYSTEM_INFO sysinfo;
        GetSystemInfo(&sysinfo);
        return sysinfo.dwNumberOfProcessors;
#else
        std::ifstream cpuinfo("/proc/cpuinfo");

        return std::count(std::istream_iterator<std::string>(cpuinfo), std::istream_iterator<std::string>(),
                          std::string("processor"));
#endif
    }

    bool enableMultithreading = true;
};

} // namespace QC
