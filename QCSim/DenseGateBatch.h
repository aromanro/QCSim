#pragma once

#include "QubitRegisterCalculator.h"

#include <memory>

namespace QC
{
namespace detail
{

// Apply several independent-index gate passes while each tile is in a worker's cache. The low six index
// bits always stay together, so packing an arbitrary set of target bits copies runs of at least 1 KiB.
template <class MatrixClass> class DenseGateBatch
{
    using Scalar = typename MatrixClass::Scalar;
    using Vector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    using View = Eigen::Map<Vector>;
    using Calculator = QubitRegisterCalculator<View, MatrixClass>;
    static constexpr unsigned TileBits = 14;
    static constexpr size_t TileSize = size_t{1} << TileBits;
    static constexpr size_t LowBits = 63;
    static constexpr size_t MaxOperations = 128;

    struct Operation
    {
        MatrixClass matrix;
        Gates::GateStructure structure;
        std::array<size_t, 3> gateBits{};
        unsigned arity = 0;
        std::vector<std::complex<double>> map;
        std::array<size_t, 4> mapBits{};
        std::unique_ptr<Gates::StructuredGate> diagonal;

        void Apply(View &state, bool parallel) const
        {
            const size_t stateSize = static_cast<size_t>(state.size());
            if (diagonal)
                Calculator::ApplyStructuredGateInPlace(state, *diagonal, stateSize, parallel);
            else if (map.empty())
                Calculator::ApplyGateInPlace(state, matrix, structure, gateBits, arity, stateSize, parallel);
            else if (arity == 1)
                Calculator::template ApplyLocalMap<2>(state, map.data(), {mapBits[0], mapBits[1]}, stateSize, parallel);
            else
                Calculator::template ApplyLocalMap<4>(state, map.data(), mapBits, stateSize, parallel);
        }
    };

  public:
    static bool Enabled(size_t count, size_t operations, bool parallel)
    {
        // Below the last-level cache crossover, or on one worker, packing can cost more than it saves.
        return operations >= 4 && count >= (size_t{1} << 22) && parallel && ParallelTeamSize(count) > 1;
    }

    DenseGateBatch(Scalar *stateData, size_t stateSize)
        : data(stateData), count(stateSize), threads(ParallelTeamSize(stateSize)), workspace(TileSize * threads)
    {
        operations.reserve(MaxOperations);
    }

    void AddGate(MatrixClass matrix, const Gates::GateStructure &structure, const std::array<size_t, 3> &bits,
                 unsigned arity)
    {
        if (structure.kind == Gates::GateStructure::Kind::Diagonal && (matrix.diagonal().array() == Scalar(1.)).all())
            return;
        auto &operation = Append(bits[0] | bits[1] | bits[2]);
        operation.matrix = std::move(matrix);
        operation.structure = structure;
        operation.gateBits = bits;
        operation.arity = arity;
    }

    void AddMap(std::vector<std::complex<double>> coefficients, const std::array<size_t, 4> &bits, unsigned arity)
    {
        const size_t dimension = size_t{1} << (2 * arity);
        bool identity = true;
        for (size_t i = 0; i < coefficients.size() && identity; ++i)
            identity = coefficients[i] == std::complex<double>(i / dimension == i % dimension ? 1. : 0.);
        if (identity)
            return;
        auto &operation = Append(bits[0] | bits[1] | bits[2] | bits[3]);
        operation.map = std::move(coefficients);
        operation.mapBits = bits;
        operation.arity = arity;
    }

    void AddDiagonal(std::unique_ptr<Gates::StructuredGate> diagonal)
    {
        if (std::all_of(diagonal->diagonal.begin(), diagonal->diagonal.end(),
                        [](auto value) { return value == std::complex<double>(1.); }))
            return;
        size_t mask = 0;
        for (size_t qubit : diagonal->qubits)
            mask |= size_t{1} << qubit;
        Append(mask).diagonal = std::move(diagonal);
    }

    // Explicit flushes preserve partial execution up to an invalid gate, and handle operations
    // whose specialised kernels cannot be restricted to a tile (e.g. a compact diagonal table).
    void Flush()
    {
        if (operations.empty())
            return;
        if (operations.size() < 3)
        {
            View state(data, count);
            for (const auto &operation : operations)
                operation.Apply(state, true);
        }
        else
            ApplyTiles();
        operations.clear();
        tileMask = LowBits;
    }

  private:
    Operation &Append(size_t targets)
    {
        if (Clifford::detail::Popcount(tileMask | targets) > TileBits || operations.size() == MaxOperations)
            Flush();
        tileMask |= targets;
        operations.emplace_back();
        return operations.back();
    }

    static constexpr size_t LowestSetBit(size_t bits)
    {
        return bits & ~(bits - 1);
    }

    static size_t Expand(size_t index, size_t mask)
    {
        size_t offset = 0;
        for (; index; index >>= 1, mask &= mask - 1)
            if (index & 1)
                offset |= LowestSetBit(mask);
        return offset;
    }

    void ApplyTiles()
    {
        size_t mask = tileMask;
        size_t outside = (count - 1) ^ mask;
        for (unsigned bits = Clifford::detail::Popcount(mask); bits < TileBits; ++bits)
        {
            mask |= LowestSetBit(outside);
            outside &= outside - 1;
        }
        const size_t run = (mask + 1) & ~mask;
        const bool contiguous = run == TileSize;
        const size_t runs = TileSize / run;
        std::array<size_t, TileSize / (LowBits + 1)> offsets;
        for (size_t i = 0; i < runs; ++i)
            offsets[i] = Expand(i * run, mask);

        for (auto &operation : operations)
        {
            auto remap = [&](size_t &bit) {
                if (bit)
                    bit = size_t{1} << Clifford::detail::Popcount(mask & (bit - 1));
            };
            for (auto &bit : operation.gateBits)
                remap(bit);
            for (auto &bit : operation.mapBits)
                remap(bit);
            if (operation.diagonal)
                for (auto &qubit : operation.diagonal->qubits)
                    qubit = Clifford::detail::Popcount(mask & ((size_t{1} << qubit) - 1));
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
        for (long long tile = 0; tile < static_cast<long long>(count / TileSize); ++tile)
        {
            Scalar *const base = data + Expand(static_cast<size_t>(tile), outside);
            size_t worker = 0;
#ifdef _OPENMP
            worker = static_cast<size_t>(omp_get_thread_num());
#endif
            View local(contiguous ? base : workspace.data() + worker * TileSize, TileSize);
            if (!contiguous)
                for (size_t i = 0; i < runs; ++i)
                    std::copy_n(base + offsets[i], run, local.data() + i * run);
            for (const auto &operation : operations)
                operation.Apply(local, false);
            if (!contiguous)
                for (size_t i = 0; i < runs; ++i)
                    std::copy_n(local.data() + i * run, run, base + offsets[i]);
        }
    }

    Scalar *data;
    size_t count;
    int threads;
    size_t tileMask = LowBits;
    std::vector<Operation> operations;
    Vector workspace;
};

} // namespace detail
} // namespace QC
