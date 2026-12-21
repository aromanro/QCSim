#pragma once

#include "QubitRegister.h"
#include "QubitRegisterCalculator.h"
#include "SimpleGates.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cctype>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <variant>
#include <vector>

// A density-matrix quantum computing simulator.
//
// The state is an owning 2^n x 2^n matrix. A zero-copy, contiguous vector view lets the
// statevector kernels act on all its entries at once: U on the ket bits and conjugate(U)
// on the bra bits. For column-major storage the ket bits are low and the bra bits high;
// row-major storage reverses those roles. No full-register operator is constructed.
//
// Qubits are numbered from right to left, starting with zero (same convention as QubitRegister).

namespace QC
{

inline constexpr size_t DefaultDensityParallelMinElements = 65536;

inline std::atomic<size_t> &DensityParallelMinElementsSetting()
{
    static std::atomic<size_t> value{DefaultDensityParallelMinElements};
    return value;
}

template <class VectorClass = Eigen::VectorXcd, class MatrixClass = Eigen::MatrixXcd>
class DensityMatrix : public StructuredGateOperations<DensityMatrix<VectorClass, MatrixClass>, MatrixClass>
{
  public:
    using GateClass = Gates::QuantumGateWithOp<MatrixClass>;
    using Scalar = typename MatrixClass::Scalar;
    using FlatVector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
    using FlatView = Eigen::Map<FlatVector>;
    using FlatCalculator = QubitRegisterCalculator<FlatView, MatrixClass>;

    // A one- or two-qubit local channel with the same indexing as ApplySuperoperator.
    struct AppliedSuperoperator
    {
        MatrixClass matrix;
        size_t qubit;
        size_t secondQubit = 0;
    };

    using Operation = std::variant<Gates::AppliedGate<MatrixClass>, AppliedSuperoperator>;

    // An immutable probability snapshot. It stays valid after the simulator changes;
    // callers explicitly prepare a new snapshot when they want the new distribution.
    class PreparedSampler
    {
        friend class DensityMatrix;

      public:
        // Empty snapshots can be stored before preparation. Moving to a distinct snapshot
        // leaves its source empty, independently of vector move semantics; self-move is a no-op.
        PreparedSampler() noexcept = default;
        PreparedSampler(const PreparedSampler &) = default;

        PreparedSampler(PreparedSampler &&other) noexcept
        {
            Swap(other);
        }

        PreparedSampler &operator=(const PreparedSampler &other)
        {
            PreparedSampler copy(other);
            Swap(copy);
            return *this;
        }

        PreparedSampler &operator=(PreparedSampler &&other) noexcept
        {
            if (this != &other)
            {
                PreparedSampler moved(std::move(other));
                Swap(moved);
            }
            return *this;
        }

        bool isValid() const noexcept
        {
            return sourceBasisStates != 0;
        }

        bool isFullRegister() const noexcept
        {
            return isValid() && getNrOutcomes() == sourceBasisStates;
        }

        size_t getNrOutcomes() const noexcept
        {
            return cumulativeProbabilities.size();
        }

        // Returned outcome bit k corresponds to register qubit getFirstQubit() + k.
        size_t getFirstQubit() const noexcept
        {
            return firstQubit;
        }

        size_t getNrQubits() const noexcept
        {
            return nrQubits;
        }

      private:
        PreparedSampler(size_t basisStates, size_t first, size_t width, std::vector<double> &&cumulative, double mass)
            : sourceBasisStates(basisStates), firstQubit(first), nrQubits(width),
              cumulativeProbabilities(std::move(cumulative)), total(mass)
        {
        }

        void Swap(PreparedSampler &other) noexcept
        {
            std::swap(sourceBasisStates, other.sourceBasisStates);
            std::swap(firstQubit, other.firstQubit);
            std::swap(nrQubits, other.nrQubits);
            cumulativeProbabilities.swap(other.cumulativeProbabilities);
            std::swap(total, other.total);
        }

        size_t sourceBasisStates = 0;
        size_t firstQubit = 0;
        size_t nrQubits = 0;
        std::vector<double> cumulativeProbabilities;
        double total = 0.;
    };

    // Legacy public aliases retained for source compatibility; execution now uses FlatView.
    using ColXpr = decltype(std::declval<MatrixClass &>().col(0));
    using RowXpr = decltype(std::declval<MatrixClass &>().row(0));

    using ColCalculator = QubitRegisterCalculator<ColXpr, MatrixClass>;
    using RowCalculator = QubitRegisterCalculator<RowXpr, MatrixClass>;

    DensityMatrix(size_t N = 3, unsigned int addseed = 0)
        : NrQubits(N), NrBasisStates(CheckedBasisStateCount(N)), rho(MatrixClass::Zero(NrBasisStates, NrBasisStates)),
          uniformZeroOne(0, 1)
    {
        if (addseed == 0)
        {
            std::random_device rdl;
            addseed = rdl();
        }

        const uint64_t timeSeed = std::chrono::high_resolution_clock::now().time_since_epoch().count() + addseed;
        std::seed_seq seed{uint32_t(timeSeed & 0xffffffff), uint32_t(timeSeed >> 32)};
        rng.seed(seed);

        rho(0, 0) = 1.; // |0...0><0...0|
    }

    // Seeds the engine with the value itself. A std::seed_seq costs about ten
    // microseconds per call, too much for callers that reseed for every shot.
    void SetSeed(uint64_t theSeed)
    {
        rng.seed(theSeed);
    }

    size_t getNrQubits() const
    {
        return NrQubits;
    }

    size_t getNrBasisStates() const
    {
        return NrBasisStates;
    }

    void SetMultithreading(bool enable = true)
    {
        enableMultithreading = enable;
    }

    bool GetMultithreading() const
    {
        return enableMultithreading;
    }

    // Independent of SetParallelMinBasisStates: density work is measured in total matrix elements.
    // The default is 65,536 elements (8 qubits), rather than the former 16,384-element row/column cutoff.
    static void SetParallelMinElements(size_t count)
    {
        DensityParallelMinElementsSetting().store(count, std::memory_order_relaxed);
    }

    static size_t GetParallelMinElements()
    {
        return DensityParallelMinElementsSetting().load(std::memory_order_relaxed);
    }

    // The team size of parallel kernels, shared with statevector registers (see
    // QubitRegisterCalculator::SetParallelThreads). 0, the default, scales it with the number of matrix elements.
    static void SetParallelThreads(int threads)
    {
        ParallelThreadsSetting().store(std::max(threads, 0), std::memory_order_relaxed);
    }

    static int GetParallelThreads()
    {
        return ParallelThreadsSetting().load(std::memory_order_relaxed);
    }

    // Allows simulations and statistical tests to be reproduced exactly.
    void SetRandomSeed(uint64_t seed)
    {
        rng.seed(seed);
    }

    const MatrixClass &getDensityMatrix() const
    {
        return rho;
    }

    void Clear()
    {
        rho.setZero();
    }

    void setToBasisState(size_t State)
    {
        if (State >= NrBasisStates)
            throw std::invalid_argument("Basis state is outside the register");

        rho.setZero();
        rho(State, State) = 1.;
    }

    void setToBasisState(const std::vector<bool> &State)
    {
        if (State.size() > NrQubits)
            throw std::invalid_argument("Basis state has more bits than the register");

        size_t stateIndex = 0;
        for (size_t i = 0; i < State.size(); ++i)
            if (State[i])
                stateIndex |= (1ULL << i);

        setToBasisState(stateIndex);
    }

    void Reset()
    {
        setToBasisState(0);
    }

    void SaveState()
    {
        savedStateStorage = rho;
    }

    void RestoreState()
    {
        if (savedStateStorage.size() == 0)
            return;

        rho = savedStateStorage;
    }

    void RestoreStateDestructive()
    {
        if (savedStateStorage.size() == 0)
            return;

        rho.swap(savedStateStorage);
        savedStateStorage.resize(0, 0);
    }

    std::unique_ptr<DensityMatrix<VectorClass, MatrixClass>> Clone() const
    {
        return std::make_unique<DensityMatrix<VectorClass, MatrixClass>>(*this);
    }

    // Initialize rho = |psi><psi| from a statevector, normalizing any finite non-zero input.
    // This is very convenient for comparing against the statevector simulator.
    void setFromStatevector(const VectorClass &psi)
    {
        if (psi.size() < 0 || static_cast<size_t>(psi.size()) != NrBasisStates)
            throw std::invalid_argument("Statevector dimension does not match the register");
        if (!psi.allFinite())
            throw std::invalid_argument("Statevector contains a non-finite value");

        const double normSquared = psi.squaredNorm();
        if (!std::isfinite(normSquared) || normSquared <= 1E-20)
            throw std::invalid_argument("Statevector must have a finite non-zero norm");

        rho = (psi * psi.adjoint()) / normSquared;
    }

    // set the whole density matrix directly (the caller is responsible for it being a valid state:
    // Hermitian, positive semidefinite and unit trace)
    void setDensityMatrix(const MatrixClass &newRho)
    {
        if (newRho.rows() < 0 || newRho.cols() < 0 || static_cast<size_t>(newRho.rows()) != NrBasisStates ||
            static_cast<size_t>(newRho.cols()) != NrBasisStates)
            throw std::invalid_argument("Density matrix dimensions do not match the register");

        rho = newRho;
    }

    // set the state to a classical mixture of computational basis states: rho = sum_k p_k |s_k><s_k|
    // the weights are normalized to sum to 1 (negative or zero weights are ignored)
    void setToMixtureOfBasisStates(const std::vector<std::pair<size_t, double>> &mixture)
    {
        double total = 0.;
        for (const auto &[state, weight] : mixture)
        {
            if (!std::isfinite(weight))
                throw std::invalid_argument("Mixture weights must be finite");
            if (weight > 0. && state < NrBasisStates)
                total += weight;
        }

        if (!std::isfinite(total) || total <= 0.)
            throw std::invalid_argument("Mixture must contain at least one valid positive weight");

        rho.setZero();

        for (const auto &[state, weight] : mixture)
            if (weight > 0. && state < NrBasisStates)
                rho(static_cast<Eigen::Index>(state), static_cast<Eigen::Index>(state)) += weight / total;
    }

    void setToMixtureOfBasisStates(std::initializer_list<std::pair<size_t, double>> mixture)
    {
        setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>(mixture));
    }

    void setToMixtureOfBasisStates(const std::vector<std::pair<std::vector<bool>, double>> &mixture)
    {
        std::vector<std::pair<size_t, double>> integerMixture;
        integerMixture.reserve(mixture.size());

        for (const auto &[bits, weight] : mixture)
        {
            if (!std::isfinite(weight))
                throw std::invalid_argument("Mixture weights must be finite");
            if (weight <= 0. || bits.size() > NrQubits)
                continue;

            size_t stateIndex = 0;
            for (size_t i = 0; i < bits.size(); ++i)
                if (bits[i])
                    stateIndex |= (1ULL << i);

            integerMixture.emplace_back(stateIndex, weight);
        }

        setToMixtureOfBasisStates(integerMixture);
    }

    // rho' = U rho U^dagger
    void ApplyGate(const GateClass &gate, size_t qubit, size_t controllingQubit1 = 0, size_t controllingQubit2 = 0)
    {
        const size_t gateQubits = ValidateGateAndQubits(gate, qubit, controllingQubit1, controllingQubit2);
        const MatrixClass &U = gate.getRawOperatorMatrix();
        const auto structure = gate.getStructure();
        if (structure.kind == Gates::GateStructure::Kind::Diagonal)
        {
            const std::array<size_t, 3> qubits{qubit, controllingQubit1, controllingQubit2};
            // The product of two diagonal entries can overflow or underflow before
            // it reaches rho. The structured kernel keeps their exponents separate.
            if (HasExtremeDiagonal(U))
            {
                Gates::StructuredGate diagonal;
                diagonal.qubits.assign(qubits.begin(), qubits.begin() + gateQubits);
                for (Eigen::Index i = 0; i < U.rows(); ++i)
                    diagonal.diagonal.push_back(U(i, i));
                ApplyStructuredGateImpl(diagonal, true);
            }
            else if (gateQubits == 1)
                ApplyDensityDiagonal<1>(U, qubits);
            else if (gateQubits == 2)
                ApplyDensityDiagonal<2>(U, qubits);
            else
                ApplyDensityDiagonal<3>(U, qubits);
            return;
        }
        if (UseOneQubitSuperoperator(gateQubits, structure) && ApplyOneQubitGateSuperoperator(U, qubit))
            return;
        const MatrixClass Uconj = U.conjugate(); // only the small operator
        ApplyGateToBuffer(U, structure, gateQubits, qubit, controllingQubit1, controllingQubit2, true);
        ApplyGateToBuffer(Uconj, structure, gateQubits, qubit, controllingQubit1, controllingQubit2, false);
    }

    // From this many qubits on, a one-qubit gate that is not diagonal is applied to rho as its 4x4
    // superoperator U (x) conj(U), in one pass over the matrix, instead of U on the ket bits and conj(U)
    // on the bra bits in two. A dense gate does the same arithmetic per entry either way, so the single
    // pass wins once rho no longer fits in the caches (1.5-1.9x from 11 qubits, 0.8-1.05x below). An
    // antidiagonal gate (X, Y) has one entry per superoperator row, and the single pass wins from five
    // qubits (1.1-1.5x, about 2x from 11). Two-qubit gates keep their structured passes: a dense 16x16
    // map doubles the arithmetic and was 2-4x slower, a CX gains about 10% only from 11 qubits.
    // QCSIM_DM_ONE_QUBIT_SUPEROPERATOR_QUBITS sets both thresholds, so the tests can run every gate this way.
#ifdef QCSIM_DM_ONE_QUBIT_SUPEROPERATOR_QUBITS
    static constexpr size_t OneQubitSuperoperatorQubits = QCSIM_DM_ONE_QUBIT_SUPEROPERATOR_QUBITS;
    static constexpr size_t AntidiagonalSuperoperatorQubits = QCSIM_DM_ONE_QUBIT_SUPEROPERATOR_QUBITS;
#else
    static constexpr size_t OneQubitSuperoperatorQubits = 11;
    static constexpr size_t AntidiagonalSuperoperatorQubits = 5;
#endif

    void ApplyGate(const Gates::AppliedGate<MatrixClass> &gate)
    {
        if (const auto *payload = gate.getCompactPayload())
        {
            // As in the statevector register: the shared tables under the gate's
            // own qubits, validated when the gate was made, with the cosines and
            // sines of a multiplexer kept with the tables.
            const bool multiplexed = payload->OperationKind() == Gates::StructuredGate::Kind::MultiplexedRotation;
            ApplyStructuredGateImpl(payload->View(), true, payload->conjugated,
                                    multiplexed ? payload->Coefficients(true) : nullptr);
        }
        else if (const auto *compact = gate.getStructuredGate())
            ApplyStructuredGateImpl(*compact, false);
        else
            ApplyGate(gate, gate.getQubit1(), gate.getQubit2(), gate.getQubit3());
    }

    void ApplyGates(const std::vector<Gates::AppliedGate<MatrixClass>> &gates)
    {
        ApplyBatch(gates);
    }

    // Measurements, observations and conditionals are performed between synchronous batches.
    void ApplyOperations(const std::vector<Operation> &operations)
    {
        ApplyBatch(operations);
    }

    void ApplyStructuredGate(const Gates::StructuredGate &gate)
    {
        ApplyStructuredGateImpl(gate, false);
    }

    // The same for an operation whose tables stay with the caller.
    void ApplyStructuredGateView(const Gates::StructuredGateView &gate)
    {
        ApplyStructuredGateImpl(gate, false);
    }

  private:
    static bool ExtremeDiagonalFactor(Scalar value)
    {
        const double magnitude = std::max(std::abs(value.real()), std::abs(value.imag()));
        return magnitude > 1E150 || (magnitude > 0. && magnitude < 1E-150);
    }

    static bool HasExtremeDiagonal(const MatrixClass &matrix)
    {
        for (Eigen::Index i = 0; i < matrix.rows(); ++i)
            if (ExtremeDiagonalFactor(matrix(i, i)))
                return true;
        return false;
    }

    void ApplyStructuredGateImpl(const Gates::StructuredGateView &gate, bool tablesValidated,
                                 bool adjointTables = false,
                                 const Gates::StructuredRotationCoefficients *cached = nullptr)
    {
        if (tablesValidated)
            gate.ValidateQubits(NrQubits);
        else
            gate.Validate(NrQubits);
        if (gate.kind == Gates::StructuredGate::Kind::Diagonal)
        {
            const size_t changedValues = static_cast<size_t>(std::count_if(
                gate.diagonal.begin(), gate.diagonal.end(), [](Scalar value) { return value != Scalar(1.); }));
            if (!changedValues)
                return;
            // O(2^n) factors, instead of a 4^k diagonal superoperator. Their
            // products are applied in one contiguous pass through rho.
            std::vector<Scalar> factors(NrBasisStates);
            const bool extremeFactors = std::any_of(gate.diagonal.begin(), gate.diagonal.end(), ExtremeDiagonalFactor);
            std::array<size_t, std::numeric_limits<size_t>::digits> toggles{};
            for (size_t k = 0; k < gate.qubits.size(); ++k)
                toggles[gate.qubits[k]] = size_t{1} << k;
            for (size_t bit = 1; bit < NrQubits; ++bit)
                toggles[bit] ^= toggles[bit - 1];
            size_t selector = 0;
            factors[0] = gate.diagonal[0];
            for (size_t i = 1; i < NrBasisStates; ++i)
            {
                selector ^= toggles[Clifford::detail::TrailingZero(i)];
                factors[i] = gate.diagonal[selector];
            }
            // The tables of the adjoint operation: the conjugate factors.
            if (adjointTables)
                for (auto &factor : factors)
                    factor = std::conj(factor);
            // Keep exact identity skipping for sparse phase tables. A dense,
            // ordinary-scale table can use contiguous Eigen packet arithmetic;
            // extreme scales retain the guarded exponent path below.
            const bool denseFactors = !extremeFactors && changedValues > gate.diagonal.size() / 2;
            Scalar *const data = rho.data();
            if (denseFactors)
            {
                ForEachRange(NrBasisStates, static_cast<size_t>(rho.size()), [&](size_t begin, size_t end) {
                    for (size_t outer = begin; outer < end; ++outer)
                    {
                        const Scalar outerFactor = MatrixClass::IsRowMajor ? factors[outer] : std::conj(factors[outer]);
                        using Array = Eigen::Array<Scalar, Eigen::Dynamic, 1>;
                        Eigen::Map<Array> entries(data + outer * NrBasisStates, NrBasisStates);
                        const Eigen::Map<const Array> inner(factors.data(), NrBasisStates);
                        if constexpr (MatrixClass::IsRowMajor)
                            entries *= outerFactor * inner.conjugate();
                        else
                            entries *= outerFactor * inner;
                    }
                });
                return;
            }
            if (!extremeFactors)
            {
                // For identity-heavy tables the changed ket/bra rows form a
                // sparse union. In a row with factor one, only its changed
                // columns need arithmetic or memory traffic.
                std::vector<size_t> changed;
                changed.reserve(changedValues * (NrBasisStates / gate.diagonal.size()));
                for (size_t i = 0; i < NrBasisStates; ++i)
                    if (factors[i] != Scalar(1.))
                        changed.push_back(i);
                ForEachRange(NrBasisStates, static_cast<size_t>(rho.size()), [&](size_t begin, size_t end) {
                    for (size_t outer = begin; outer < end; ++outer)
                    {
                        const Scalar outerFactor = MatrixClass::IsRowMajor ? factors[outer] : std::conj(factors[outer]);
                        if (outerFactor == Scalar(1.))
                        {
                            for (size_t inner : changed)
                            {
                                const Scalar factor = outerFactor * (MatrixClass::IsRowMajor ? std::conj(factors[inner])
                                                                                             : factors[inner]);
                                data[outer * NrBasisStates + inner] *= factor;
                            }
                        }
                        else
                            for (size_t inner = 0; inner < NrBasisStates; ++inner)
                            {
                                const Scalar factor = outerFactor * (MatrixClass::IsRowMajor ? std::conj(factors[inner])
                                                                                             : factors[inner]);
                                if (factor != Scalar(1.))
                                    data[outer * NrBasisStates + inner] *= factor;
                            }
                    }
                });
                return;
            }
            ForEachRange(NrBasisStates, static_cast<size_t>(rho.size()), [&](size_t begin, size_t end) {
                for (size_t outer = begin; outer < end; ++outer)
                {
                    const Scalar outerFactor = MatrixClass::IsRowMajor ? factors[outer] : std::conj(factors[outer]);
                    for (size_t inner = 0; inner < NrBasisStates; ++inner)
                    {
                        const Scalar innerFactor = MatrixClass::IsRowMajor ? std::conj(factors[inner]) : factors[inner];
                        const Scalar factor = outerFactor * innerFactor;
                        const double magnitude = std::max(std::abs(factor.real()), std::abs(factor.imag()));
                        if ((!std::isfinite(magnitude) || magnitude < std::numeric_limits<double>::min()) &&
                            outerFactor != Scalar(0.) && innerFactor != Scalar(0.))
                        {
                            // The combined factor may overflow/underflow even when
                            // its product with this density entry is representable.
                            // Keep common binary scales separate on this rare path.
                            auto &entry = data[outer * NrBasisStates + inner];
                            const auto split = [](Scalar value, int &exponent) {
                                std::frexp(std::max(std::abs(value.real()), std::abs(value.imag())), &exponent);
                                return Scalar(std::ldexp(value.real(), -exponent), std::ldexp(value.imag(), -exponent));
                            };
                            int a = 0, b = 0, c = 0;
                            const Scalar left = split(outerFactor, a), right = split(innerFactor, b),
                                         value = split(entry, c);
                            const Scalar product = left * right * value;
                            entry =
                                Scalar(std::ldexp(product.real(), a + b + c), std::ldexp(product.imag(), a + b + c));
                            continue;
                        }
                        if (factor != Scalar(1.))
                            data[outer * NrBasisStates + inner] *= factor;
                    }
                }
            });
            return;
        }
        typename FlatCalculator::RotationCoefficients coefficients;
        const typename FlatCalculator::RotationCoefficients *prepared = nullptr;
        if (gate.kind == Gates::StructuredGate::Kind::MultiplexedRotation)
        {
            if (cached)
                prepared = cached;
            else
            {
                coefficients = FlatCalculator::PrepareStructuredRotation(gate);
                prepared = &coefficients;
            }
        }
        FlatView state(rho.data(), rho.size());
        const size_t count = static_cast<size_t>(rho.size());
        FlatCalculator::ApplyStructuredGateInPlace(state, gate, count, UseParallel(count),
                                                   MatrixClass::IsRowMajor ? NrQubits : 0, false, prepared,
                                                   adjointTables);
        FlatCalculator::ApplyStructuredGateInPlace(state, gate, count, UseParallel(count),
                                                   MatrixClass::IsRowMajor ? 0 : NrQubits, true, prepared,
                                                   adjointTables);
    }

  public:
    // Generic completely positive trace preserving channel: rho' = sum_k E_k rho E_k^dagger.
    // The completeness relation sum_k E_k^dagger E_k = I is validated before changing the state.
    // For a 2x2, 4x4 or 8x8 operator, qubit is its low index bit. Three-qubit channels
    // require all three targets. A unitary gate is the case of a single Kraus operator E_0 = U.
    void ApplyChannel(const std::vector<MatrixClass> &kraus, size_t qubit, size_t controllingQubit1 = 0)
    {
        if (!kraus.empty() && kraus.front().rows() == 8 && kraus.front().cols() == 8)
            throw std::invalid_argument("An 8x8 Kraus operator requires three target qubits");
        if (!kraus.empty() && kraus.front().rows() == 2)
            ApplyChannelImpl<1>(kraus, {qubit, 0, 0});
        else
            ApplyChannelImpl<2>(kraus, {qubit, controllingQubit1, 0});
    }

    void ApplyChannel(const std::vector<MatrixClass> &kraus, size_t qubit, size_t qubit2, size_t qubit3)
    {
        ApplyChannelImpl<3>(kraus, {qubit, qubit2, qubit3});
    }

  private:
    template <unsigned Qubits>
    void ApplyChannelImpl(const std::vector<MatrixClass> &kraus, const std::array<size_t, 3> &qubits)
    {
        if (kraus.empty())
            throw std::invalid_argument("A channel must contain at least one Kraus operator");

        constexpr size_t operatorDimension = size_t{1} << Qubits;
        std::array<Scalar, operatorDimension * operatorDimension> completeness{};
        for (const auto &E : kraus)
        {
            if (E.rows() != operatorDimension || E.cols() != operatorDimension)
                throw std::invalid_argument("All Kraus operator dimensions must match the channel targets");

            if (!E.allFinite())
                throw std::invalid_argument("Kraus operators must contain only finite values");

            for (size_t r = 0; r < operatorDimension; ++r)
                for (size_t c = 0; c < operatorDimension; ++c)
                    for (size_t k = 0; k < operatorDimension; ++k)
                        completeness[r * operatorDimension + c] += std::conj(E(k, r)) * E(k, c);
        }

        ValidateQubits(Qubits, qubits[0], qubits[1], qubits[2]);

        double errorSquared = 0.;
        for (size_t r = 0; r < operatorDimension; ++r)
            for (size_t c = 0; c < operatorDimension; ++c)
                errorSquared += std::norm(completeness[r * operatorDimension + c] - Scalar(r == c ? 1. : 0.));
        const double completenessTolerance = 1E-10 * operatorDimension;
        if (!std::isfinite(errorSquared) || errorSquared > completenessTolerance * completenessTolerance)
            throw std::invalid_argument("Kraus operators do not define a trace-preserving channel");

        if constexpr (Qubits < 3)
            ApplyLocalChannel<Qubits>(kraus, {qubits[0], qubits[1]});
        else if (kraus.size() == 1)
            ApplyGate(Gates::AppliedGate<MatrixClass>(kraus.front(), qubits[0], qubits[1], qubits[2]));
        else
            ApplyThreeQubitChannel(kraus, qubits);
    }

  public:
    // A channel in superoperator form, applied in one pass: every local density block, indexed
    // row + d * column with d = 2 (one qubit) or 4 (two qubits, `qubit` the low bit of row and of
    // column), is multiplied by the 4x4 or 16x16 matrix. For Kraus operators E_k the matrix is
    // sum_k conj(E_k) (x) E_k, and channels applied one after another multiply, later ones on the
    // left.
    //
    // The matrix is trusted: only its shape and finiteness are checked. This is the entry point
    // for a channel that was validated when it was built, or for several operations fused into
    // one map; ApplyChannel is the one that validates Kraus operators.
    void ApplySuperoperator(const MatrixClass &superoperator, size_t qubit, size_t controllingQubit1 = 0)
    {
        const size_t gateQubits = ValidateSuperoperator(superoperator, qubit, controllingQubit1);
        const size_t blockSize = static_cast<size_t>(superoperator.rows());
        std::array<std::complex<double>, 256> coefficients{};
        for (size_t output = 0; output < blockSize; ++output)
            for (size_t input = 0; input < blockSize; ++input)
                coefficients[output * blockSize + input] =
                    superoperator(static_cast<Eigen::Index>(output), static_cast<Eigen::Index>(input));
        if (gateQubits == 1)
            ApplyLocalSuperoperator<1>(coefficients.data(), {qubit, 0});
        else
            ApplyLocalSuperoperator<2>(coefficients.data(), {qubit, controllingQubit1});
    }

    // ---- predefined single qubit noise channels ----

    // bit flip: rho' = (1 - p) rho + p X rho X
    void ApplyBitFlipNoise(size_t qubit, double p)
    {
        ValidateProbability(p, "Bit-flip probability");
        ValidateQubit(qubit);
        if (p == 0.)
            return;
        ForEachLocalBlock<1>({qubit, 0}, [&](Scalar *base, const auto &o) {
            if (p == 1.)
            {
                std::swap(base[o[0]], base[o[3]]);
                std::swap(base[o[1]], base[o[2]]);
                return;
            }
            const auto a = base[o[0]], b = base[o[1]], c = base[o[2]], d = base[o[3]];
            base[o[0]] = (1. - p) * a + p * d;
            base[o[3]] = (1. - p) * d + p * a;
            base[o[1]] = (1. - p) * b + p * c;
            base[o[2]] = (1. - p) * c + p * b;
        });
    }

    // phase flip: rho' = (1 - p) rho + p Z rho Z
    void ApplyPhaseFlipNoise(size_t qubit, double p)
    {
        ValidateProbability(p, "Phase-flip probability");
        ValidateQubit(qubit);
        ScaleCoherences(qubit, 1. - 2. * p);
    }

    // depolarizing: rho' = (1 - p) rho + p/3 (X rho X + Y rho Y + Z rho Z)
    void ApplyDepolarizingNoise(size_t qubit, double p)
    {
        ValidateProbability(p, "Depolarizing probability");
        ValidateQubit(qubit);
        if (p == 0.)
            return;
        const double transfer = 2. * p / 3.;
        const double coherence = 1. - 4. * p / 3.;
        ForEachLocalBlock<1>({qubit, 0}, [&](Scalar *base, const auto &o) {
            const auto a = base[o[0]], d = base[o[3]];
            base[o[0]] = (1. - transfer) * a + transfer * d;
            base[o[3]] = (1. - transfer) * d + transfer * a;
            base[o[1]] *= coherence;
            base[o[2]] *= coherence;
        });
    }

    // amplitude damping (|1> -> |0> relaxation with probability gamma)
    void ApplyAmplitudeDamping(size_t qubit, double gamma)
    {
        ValidateProbability(gamma, "Amplitude-damping probability");
        ValidateQubit(qubit);
        if (gamma == 0.)
            return;
        if (gamma == 1.)
        {
            ApplyReset(qubit);
            return;
        }
        const double coherence = std::sqrt(1. - gamma);
        ForEachLocalBlock<1>({qubit, 0}, [&](Scalar *base, const auto &o) {
            base[o[0]] += gamma * base[o[3]];
            base[o[3]] *= 1. - gamma;
            base[o[1]] *= coherence;
            base[o[2]] *= coherence;
        });
    }

    // phase damping / dephasing, suppresses the off diagonal coherences by lambda = sqrt(1 - gamma)
    void ApplyPhaseDamping(size_t qubit, double gamma)
    {
        ValidateProbability(gamma, "Phase-damping probability");
        ValidateQubit(qubit);
        ScaleCoherences(qubit, std::sqrt(1. - gamma));
    }

    // reset a qubit to |0>: E0 = |0><0|, E1 = |0><1|
    void ApplyReset(size_t qubit)
    {
        ValidateQubit(qubit);
        ForEachLocalBlock<1>({qubit, 0}, [](Scalar *base, const auto &o) {
            base[o[0]] += base[o[3]];
            base[o[1]] = base[o[2]] = base[o[3]] = 0.;
        });
    }

    // ---- measurement ----

    double GetQubitProbability(size_t qubit) const
    {
        ValidateQubit(qubit);
        const size_t mask = 1ULL << qubit;

        double p1 = 0;
        for (size_t i = 0; i < NrBasisStates; ++i)
            if (i & mask)
                p1 += rho(i, i).real();

        return p1;
    }

    // sample a computational basis outcome for a single qubit and collapse
    size_t MeasureQubit(size_t qubit)
    {
        ValidateQubit(qubit);
        const size_t mask = 1ULL << qubit;

        double p0 = 0;
        double p1 = 0;
        for (size_t i = 0; i < NrBasisStates; ++i)
        {
            const double population = ValidatedPopulation(i);
            if ((i & mask) == 0)
                p0 += population;
            else
                p1 += population;
        }

        const double total = p0 + p1;
        if (!std::isfinite(total) || total <= 1E-20)
            throw std::domain_error("Cannot measure a state with no probability mass");

        const double r = std::min(uniformZeroOne(rng) * total, std::nextafter(total, 0.));
        const size_t result = (r < p0) ? 0 : 1;
        const double pm = (result == 0) ? p0 : p1;

        CollapseQubit(qubit, result, pm);

        return result;
    }

    // non selective measurement of a qubit: rho' = P0 rho P0 + P1 rho P1
    // destroys the coherence between the two measurement sectors but keeps the populations
    void DephaseMeasure(size_t qubit)
    {
        ValidateQubit(qubit);
        ScaleCoherences(qubit, 0.);
    }

    // sample a full computational basis outcome from the diagonal populations without collapsing
    // the state - useful for repeated sampling that avoids re-executing the circuit each time.
    // The returned value is the measured basis state (bit k corresponds to qubit k).
    size_t MeasureNoCollapse()
    {
        // Reuse capacity, but rebuild every time: even protected state mutations by
        // subclasses must be reflected without requiring cache-invalidation hooks.
        const double total = BuildCumulativeProbabilities(samplingWorkspace);
        const double probability = std::min(uniformZeroOne(rng) * total, std::nextafter(total, 0.));
        const auto it = std::upper_bound(samplingWorkspace.begin(), samplingWorkspace.end(), probability);
        return it == samplingWorkspace.end() ? NrBasisStates - 1 : static_cast<size_t>(it - samplingWorkspace.begin());
    }

    PreparedSampler PrepareSampler() const
    {
        std::vector<double> cumulative;
        const double total = BuildCumulativeProbabilities(cumulative);
        return PreparedSampler(NrBasisStates, 0, NrQubits, std::move(cumulative), total);
    }

    // Packed marginal outcomes: firstQubit becomes bit zero. This opt-in sampler
    // has the same distribution as sampling the full state and masking, but a different
    // mapping from random draws to outcomes. Existing measurement APIs keep their sequence.
    PreparedSampler PrepareSampler(size_t firstQubit, size_t secondQubit) const
    {
        ValidateMeasurementRange(firstQubit, secondQubit);
        const size_t outcomes = size_t{1} << (secondQubit - firstQubit + 1);
        std::vector<double> cumulative(outcomes, 0.);
        for (size_t state = 0; state < NrBasisStates; ++state)
            cumulative[(state >> firstQubit) & (outcomes - 1)] += ValidatedPopulation(state);
        double total = 0.;
        for (double &value : cumulative)
        {
            total += value;
            value = total;
        }
        ValidateProbabilityMass(total);
        return PreparedSampler(NrBasisStates, firstQubit, secondQubit - firstQubit + 1, std::move(cumulative), total);
    }

    // Draw from the snapshot using this simulator's RNG. Any valid snapshot from a
    // register of the same size is accepted; its qubit metadata describes the returned bits.
    size_t MeasureNoCollapse(const PreparedSampler &sampler)
    {
        if (!sampler.isValid() || sampler.sourceBasisStates != NrBasisStates)
            throw std::invalid_argument("Prepared sampler is empty or does not match the register");
        const double probability = std::min(uniformZeroOne(rng) * sampler.total, std::nextafter(sampler.total, 0.));
        const auto &cumulative = sampler.cumulativeProbabilities;
        const auto it = std::upper_bound(cumulative.begin(), cumulative.end(), probability);
        return it == cumulative.end() ? cumulative.size() - 1 : static_cast<size_t>(it - cumulative.begin());
    }

    // sample a subset of qubits from the diagonal populations without collapsing the state.
    // Internally a full basis outcome is drawn from the exact marginal distribution and only the
    // requested qubits are reported. The map keys are the qubit indices, the values the outcomes.
    std::unordered_map<size_t, bool> MeasureNoCollapse(const std::set<size_t> &qubits)
    {
        std::unordered_map<size_t, bool> res;
        if (qubits.empty())
            return res;

        for (const size_t qubit : qubits)
            ValidateQubit(qubit);

        const size_t state = MeasureNoCollapse();
        res.reserve(qubits.size());
        for (const size_t qubit : qubits)
            res[qubit] = (state & (1ULL << qubit)) != 0;

        return res;
    }

    // repeatedly sample the full computational basis distribution without collapsing the state.
    // The cumulative distribution is built once, then reused for every shot.
    std::map<size_t, size_t> RepeatedMeasure(size_t nrTimes = 1000)
    {
        return RepeatedMeasureImpl<std::map<size_t, size_t>>(0, NrBasisStates - 1, nrTimes);
    }

    std::unordered_map<size_t, size_t> RepeatedMeasureUnordered(size_t nrTimes = 1000)
    {
        return RepeatedMeasureImpl<std::unordered_map<size_t, size_t>>(0, NrBasisStates - 1, nrTimes);
    }

    // repeatedly sample a contiguous subregister. The returned outcomes are packed so firstQubit
    // becomes bit zero, matching the statevector simulator's RepeatedMeasure overloads.
    std::map<size_t, size_t> RepeatedMeasure(size_t firstQubit, size_t secondQubit, size_t nrTimes = 1000)
    {
        ValidateMeasurementRange(firstQubit, secondQubit);
        const size_t firstPartMask = (1ULL << firstQubit) - 1;
        const size_t measuredPartMask = (1ULL << (secondQubit + 1)) - 1 - firstPartMask;
        return RepeatedMeasureImpl<std::map<size_t, size_t>>(firstQubit, measuredPartMask, nrTimes);
    }

    std::unordered_map<size_t, size_t> RepeatedMeasureUnordered(size_t firstQubit, size_t secondQubit,
                                                                size_t nrTimes = 1000)
    {
        ValidateMeasurementRange(firstQubit, secondQubit);
        const size_t firstPartMask = (1ULL << firstQubit) - 1;
        const size_t measuredPartMask = (1ULL << (secondQubit + 1)) - 1 - firstPartMask;
        return RepeatedMeasureImpl<std::unordered_map<size_t, size_t>>(firstQubit, measuredPartMask, nrTimes);
    }

    // ---- diagnostics ----

    std::complex<double> Trace() const
    {
        return rho.trace();
    }

    // Tr(rho^2), equals 1 for a pure state, < 1 for a mixed one
    double Purity() const
    {
        // For a Hermitian density matrix Tr(rho^2) is its squared Frobenius norm.
        return rho.squaredNorm();
    }

    bool IsHermitian(double eps = 1E-10) const
    {
        return (rho - rho.adjoint()).norm() < eps;
    }

    // Computes reduced density matrix rho_A = Tr_B(rho) for qubits in keepQubits
    MatrixClass PartialTrace(const std::vector<size_t> &keepQubits) const
    {
        const size_t numKeep = keepQubits.size();
        if (numKeep > NrQubits)
            throw std::invalid_argument("Keep qubits set size exceeds total qubits");

        std::vector<bool> isKept(NrQubits, false);
        for (size_t q : keepQubits)
        {
            if (q >= NrQubits)
                throw std::invalid_argument("Qubit index out of bounds");
            if (isKept[q])
                throw std::invalid_argument("Duplicate qubit index in keepQubits");
            isKept[q] = true;
        }

        const size_t dimA = 1ULL << numKeep;
        const size_t dimB = NrBasisStates / dimA;
        std::vector<size_t> keptOffsets(dimA, 0), tracedOffsets(dimB, 0);
        for (size_t k = 0; k < numKeep; ++k)
            for (size_t i = 0; i < (size_t{1} << k); ++i)
                keptOffsets[i | (size_t{1} << k)] = keptOffsets[i] | (size_t{1} << keepQubits[k]);
        size_t filled = 1;
        for (size_t q = 0; q < NrQubits; ++q)
            if (!isKept[q])
            {
                for (size_t i = 0; i < filled; ++i)
                    tracedOffsets[i + filled] = tracedOffsets[i] | (size_t{1} << q);
                filled *= 2;
            }

        MatrixClass rhoA(dimA, dimA);
        // Each output is owned by one worker, with a fixed summation order and no atomics.
        // Visit exactly dimA^2 * dimB contributing entries, in the requested qubit order.
        ForEachRange(dimA * dimA, NrBasisStates * dimA, [&](size_t begin, size_t end) {
            for (size_t i = begin; i < end; ++i)
            {
                const size_t row = keptOffsets[MatrixClass::IsRowMajor ? i / dimA : i % dimA];
                const size_t col = keptOffsets[MatrixClass::IsRowMajor ? i % dimA : i / dimA];
                Scalar value = 0.;
                for (size_t offset : tracedOffsets)
                    value += rho(row | offset, col | offset);
                rhoA.data()[i] = value;
            }
        });

        return rhoA;
    }

    // Tr(rho_1^\dagger rho_2) = Tr(rho_1 rho_2) Hilbert-Schmidt inner product / state overlap
    std::complex<double> HilbertSchmidtOverlap(const DensityMatrix<VectorClass, MatrixClass> &other) const
    {
        if (other.NrQubits != NrQubits)
            throw std::invalid_argument("Register dimensions do not match");

        return rho.cwiseProduct(other.rho.conjugate()).sum();
    }

    // <psi|rho|psi> / Tr(rho) fidelity with pure statevector psi
    double FidelityWithStatevector(const VectorClass &psi) const
    {
        if (psi.size() < 0 || static_cast<size_t>(psi.size()) != NrBasisStates)
            throw std::invalid_argument("Statevector dimension does not match the register");

        const std::complex<double> tr = Trace();
        if (std::abs(tr) < std::numeric_limits<double>::epsilon())
            return 0.;

        const std::complex<double> val = (psi.adjoint() * (rho * psi))(0);
        return std::clamp((val / tr).real(), 0., 1.);
    }

    double getBasisStateProbability(size_t State) const
    {
        if (State >= NrBasisStates)
            return 0;

        return rho(State, State).real();
    }

    // <O> = Tr(rho O), the caller should ensure O is Hermitian and take the real part
    std::complex<double> ExpectationValue(const MatrixClass &O) const
    {
        if (O.rows() != rho.rows() || O.cols() != rho.cols())
            throw std::invalid_argument("Observable dimensions do not match the density matrix");

        return rho.cwiseProduct(O.transpose()).sum();
    }

    // <P> = Tr(rho P) for a Pauli string P = (x) P_i, where character i of the string is
    // the single qubit Pauli ('I', 'X', 'Y' or 'Z') acting on qubit i (qubit 0 is the
    // rightmost / least significant bit, character 0 in the string).
    //
    // P|k> = phase(k) |k ^ flipMask>, so Tr(rho P) = sum_k phase(k) rho(k, k ^ flipMask).
    // This reads only 2^N entries of rho. The general operator overload reads all 4^N entries.
    std::complex<double> ExpectationValue(const std::string &pauliString) const
    {
        if (pauliString.size() != NrQubits)
            throw std::invalid_argument("Pauli string length must match the number of qubits");

        size_t flipMask = 0; // qubits where X or Y act (the bit flipped by P)
        size_t signMask = 0; // qubits where Y or Z act (contribute a (-1)^bit sign)
        size_t yCount = 0;   // number of Y factors (each contributes a factor of i)

        for (size_t i = 0; i < NrQubits; ++i)
        {
            const size_t bit = 1ULL << i;
            switch (toupper(static_cast<unsigned char>(pauliString[i])))
            {
            case 'I':
                break;
            case 'X':
                flipMask |= bit;
                break;
            case 'Y':
                flipMask |= bit;
                signMask |= bit;
                ++yCount;
                break;
            case 'Z':
                signMask |= bit;
                break;
            default:
                throw std::invalid_argument("Invalid operator in the Pauli string");
            }
        }

        std::complex<double> result = 0.;
        for (size_t k = 0; k < NrBasisStates; ++k)
        {
            // parity of the sign-contributing bits set in k
            size_t s = signMask & k;
            bool negative = false;
            while (s)
            {
                negative = !negative;
                s &= s - 1;
            }

            const std::complex<double> term = rho(k, k ^ flipMask);
            result += negative ? -term : term;
        }

        // each Y contributed a factor of i, fold i^yCount in at the end
        static const std::complex<double> iPow[4] = {{1., 0.}, {0., 1.}, {-1., 0.}, {0., -1.}};
        result *= iPow[yCount & 3];

        return result;
    }

  protected:
    template <class Measurements>
    Measurements RepeatedMeasureImpl(size_t firstQubit, size_t measuredPartMask, size_t nrTimes)
    {
        Measurements measurements;
        if (nrTimes == 0)
            return measurements;

        if (nrTimes == 1)
        {
            const size_t state = MeasureNoCollapse();
            ++measurements[(state & measuredPartMask) >> firstQubit];
            return measurements;
        }

        auto &cumulativeProbabilities = samplingWorkspace;
        const double total = BuildCumulativeProbabilities(cumulativeProbabilities);
        const double upperEndpoint = std::nextafter(total, 0.);
        const size_t outcomes = (measuredPartMask >> firstQubit) + 1;
        // Bound auxiliary memory, and avoid clearing a large histogram for a few shots.
        std::vector<size_t> counts;
        if (outcomes <= 65536 && outcomes <= nrTimes)
            counts.resize(outcomes, 0);

        for (size_t shot = 0; shot < nrTimes; ++shot)
        {
            const double probability = std::min(uniformZeroOne(rng) * total, upperEndpoint);
            const auto it =
                std::upper_bound(cumulativeProbabilities.begin(), cumulativeProbabilities.end(), probability);
            const size_t state = it == cumulativeProbabilities.end()
                                     ? NrBasisStates - 1
                                     : static_cast<size_t>(it - cumulativeProbabilities.begin());
            const size_t outcome = (state & measuredPartMask) >> firstQubit;
            if (counts.empty())
                ++measurements[outcome];
            else
                ++counts[outcome];
        }
        for (size_t outcome = 0; outcome < counts.size(); ++outcome)
            if (counts[outcome])
                measurements.emplace(outcome, counts[outcome]);

        return measurements;
    }

    static size_t CheckedBasisStateCount(size_t nrQubits)
    {
        if (nrQubits == 0)
            throw std::invalid_argument("Qubit number must be positive");
        if (nrQubits >= std::numeric_limits<size_t>::digits)
            throw std::invalid_argument("Qubit number is too large for basis-state indexing");

        const size_t nrBasisStates = size_t{1} << nrQubits;
        if (nrBasisStates > static_cast<size_t>(std::numeric_limits<Eigen::Index>::max()))
            throw std::length_error("Register dimension exceeds Eigen's index range");
        const size_t maxElements = std::numeric_limits<size_t>::max() / sizeof(typename MatrixClass::Scalar);
        if (nrBasisStates > maxElements / nrBasisStates)
            throw std::length_error("Density-matrix storage size overflows size_t");
        if (nrBasisStates > static_cast<size_t>(std::numeric_limits<Eigen::Index>::max()) / nrBasisStates)
            throw std::length_error("Density-matrix element count exceeds Eigen's index range");

        return nrBasisStates;
    }

    static size_t GetOperatorQubits(const MatrixClass &op, size_t maxQubits = 3)
    {
        if (op.rows() <= 0 || op.cols() <= 0 || op.rows() != op.cols())
            throw std::invalid_argument("Operator must be a non-empty square matrix");

        const size_t dimension = static_cast<size_t>(op.rows());
        if ((dimension & (dimension - 1)) != 0)
            throw std::invalid_argument("Operator dimension must be a power of two");

        size_t qubits = 0;
        for (size_t value = dimension; value > 1; value >>= 1)
            ++qubits;
        if (qubits == 0 || qubits > maxQubits)
            throw std::invalid_argument("Operator acts on an unsupported number of qubits");

        return qubits;
    }

    size_t ValidateSuperoperator(const MatrixClass &superoperator, size_t qubit, size_t controllingQubit1) const
    {
        const size_t gateQubits = superoperator.rows() == 4 ? 1 : superoperator.rows() == 16 ? 2 : 0;
        if (gateQubits == 0 || superoperator.cols() != superoperator.rows())
            throw std::invalid_argument("A superoperator must be a 4x4 (one qubit) or 16x16 (two qubits) matrix");
        if (!superoperator.allFinite())
            throw std::invalid_argument("A superoperator must contain only finite values");
        ValidateQubits(gateQubits, qubit, controllingQubit1, 0);
        return gateQubits;
    }

    bool UseOneQubitSuperoperator(size_t arity, const Gates::GateStructure &structure) const
    {
        return arity == 1 &&
               NrQubits >= (structure.kind == Gates::GateStructure::Kind::Antidiagonal ? AntidiagonalSuperoperatorQubits
                                                                                       : OneQubitSuperoperatorQubits);
    }

    using GateBatch = detail::DenseGateBatch<MatrixClass>;

    std::array<size_t, 3> GateBits(const std::array<size_t, 3> &qubits, unsigned arity, bool ket) const
    {
        const size_t shift = (ket == bool(MatrixClass::IsRowMajor)) ? NrQubits : 0;
        std::array<size_t, 3> bits{};
        for (unsigned k = 0; k < arity; ++k)
            bits[k] = size_t{1} << (qubits[k] + shift);
        return bits;
    }

    void QueueOperation(GateBatch &batch, const Gates::AppliedGate<MatrixClass> &gate)
    {
        if (gate.getCompactPayload())
        {
            batch.Flush();
            ApplyGate(gate);
            return;
        }
        const std::array<size_t, 3> qubits{gate.getQubit1(), gate.getQubit2(), gate.getQubit3()};
        const auto arity = static_cast<unsigned>(ValidateGateAndQubits(gate, qubits[0], qubits[1], qubits[2]));
        const auto ket = GateBits(qubits, arity, true), bra = GateBits(qubits, arity, false);
        const auto structure = gate.getStructure();
        const auto &matrix = gate.getRawOperatorMatrix();
        if (structure.kind == Gates::GateStructure::Kind::Diagonal)
        {
            if (HasExtremeDiagonal(matrix))
            {
                batch.Flush();
                ApplyGate(gate);
                return;
            }
            // Match the ordinary density kernel's multiplication order, including exact identity entries.
            auto diagonal = std::make_unique<Gates::StructuredGate>();
            for (unsigned k = 0; k < arity; ++k)
                diagonal->qubits.push_back(Clifford::detail::TrailingZero(ket[k]));
            for (unsigned k = 0; k < arity; ++k)
                diagonal->qubits.push_back(Clifford::detail::TrailingZero(bra[k]));
            const auto dimension = matrix.rows();
            for (Eigen::Index c = 0; c < dimension; ++c)
                for (Eigen::Index r = 0; r < dimension; ++r)
                    diagonal->diagonal.push_back(matrix(r, r) * std::conj(matrix(c, c)));
            batch.AddDiagonal(std::move(diagonal));
            return;
        }
        if (UseOneQubitSuperoperator(arity, structure))
        {
            std::array<std::complex<double>, 16> coefficients;
            if (OneQubitSuperoperator(matrix, coefficients))
            {
                batch.AddMap({coefficients.begin(), coefficients.end()}, {ket[0], bra[0], 0, 0}, 1);
                return;
            }
        }
        // Make both owning matrices before either pass can flush. Adding the prepared passes and
        // executing a tile use preallocated storage, so allocation failure cannot leave half a gate.
        MatrixClass conjugate = matrix.conjugate();
        batch.AddGate(matrix, structure, ket, arity);
        batch.AddGate(std::move(conjugate), structure, bra, arity);
    }

    void ApplyImmediate(const AppliedSuperoperator &op)
    {
        ApplySuperoperator(op.matrix, op.qubit, op.secondQubit);
    }

    void ApplyImmediate(const Gates::AppliedGate<MatrixClass> &gate)
    {
        ApplyGate(gate);
    }

    void QueueOperation(GateBatch &batch, const AppliedSuperoperator &op)
    {
        const auto arity = static_cast<unsigned>(ValidateSuperoperator(op.matrix, op.qubit, op.secondQubit));
        const std::array<size_t, 3> qubits{op.qubit, op.secondQubit, 0};
        const auto ket = GateBits(qubits, arity, true), bra = GateBits(qubits, arity, false);
        const std::array<size_t, 4> bits = arity == 1 ? std::array<size_t, 4>{ket[0], bra[0], 0, 0}
                                                      : std::array<size_t, 4>{ket[0], ket[1], bra[0], bra[1]};
        std::vector<std::complex<double>> coefficients;
        coefficients.reserve(static_cast<size_t>(op.matrix.size()));
        for (Eigen::Index row = 0; row < op.matrix.rows(); ++row)
            for (Eigen::Index col = 0; col < op.matrix.cols(); ++col)
                coefficients.emplace_back(op.matrix(row, col));
        batch.AddMap(std::move(coefficients), bits, arity);
    }

    template <class Item> void ApplyBatch(const std::vector<Item> &operations)
    {
        const auto visit = [](const auto &fn, const Item &item) {
            if constexpr (std::is_same_v<Item, Operation>)
                std::visit(fn, item);
            else
                fn(item);
        };
        const size_t count = static_cast<size_t>(rho.size());
        if constexpr (std::is_same_v<Scalar, std::complex<double>>)
        {
            if (GateBatch::Enabled(count, operations.size(), UseParallel(count)))
            {
                GateBatch batch(rho.data(), count);
                for (const auto &op : operations)
                {
                    try
                    {
                        visit([&](const auto &item) { QueueOperation(batch, item); }, op);
                    }
                    catch (const std::invalid_argument &)
                    {
                        batch.Flush();
                        throw;
                    }
                }
                batch.Flush();
                return;
            }
        }
        for (const auto &op : operations)
            visit([&](const auto &item) { ApplyImmediate(item); }, op);
    }

    size_t ValidateGateAndQubits(const GateClass &gate, size_t qubit, size_t controllingQubit1,
                                 size_t controllingQubit2) const
    {
        const MatrixClass &op = gate.getRawOperatorMatrix();
        const size_t gateQubits = GetOperatorQubits(op);
        if (gate.getQubitsNumber() != gateQubits)
            throw std::invalid_argument("Gate arity does not match its operator matrix");
        if (!op.allFinite())
            throw std::invalid_argument("Gate operator contains a non-finite value");

        ValidateQubits(gateQubits, qubit, controllingQubit1, controllingQubit2);
        return gateQubits;
    }

    void ValidateQubits(size_t gateQubits, size_t qubit, size_t controllingQubit1, size_t controllingQubit2) const
    {
        ValidateQubit(qubit);
        if (gateQubits >= 2)
        {
            ValidateQubit(controllingQubit1);
            if (qubit == controllingQubit1)
                throw std::invalid_argument("Gate qubits must be distinct");
        }
        if (gateQubits == 3)
        {
            ValidateQubit(controllingQubit2);
            if (qubit == controllingQubit2 || controllingQubit1 == controllingQubit2)
                throw std::invalid_argument("Gate qubits must be distinct");
        }
    }

    void ValidateQubit(size_t qubit) const
    {
        if (qubit >= NrQubits)
            throw std::invalid_argument("Qubit number is outside the register");
    }

    void ValidateMeasurementRange(size_t firstQubit, size_t secondQubit) const
    {
        if (firstQubit > secondQubit)
            throw std::invalid_argument("First measured qubit must not exceed the second");
        ValidateQubit(secondQubit);
    }

    static void ValidateProbability(double probability, const char *name)
    {
        if (!std::isfinite(probability) || probability < 0. || probability > 1.)
            throw std::invalid_argument(std::string(name) + " must be finite and in [0, 1]");
    }

    double ValidatedPopulation(size_t state) const
    {
        const auto diagonal = rho(state, state);
        const double population = diagonal.real();
        if (!std::isfinite(population) || !std::isfinite(diagonal.imag()) || std::abs(diagonal.imag()) > 1E-10)
            throw std::domain_error("Density-matrix populations must be finite and real");
        if (population < -1E-12)
            throw std::domain_error("Density-matrix populations must be non-negative");
        return std::max(0., population);
    }

    double BuildCumulativeProbabilities(std::vector<double> &cumulativeProbabilities) const
    {
        cumulativeProbabilities.resize(NrBasisStates);
        double cumulativeProbability = 0.;
        for (size_t state = 0; state < NrBasisStates; ++state)
        {
            cumulativeProbability += ValidatedPopulation(state);
            cumulativeProbabilities[state] = cumulativeProbability;
        }

        ValidateProbabilityMass(cumulativeProbability);
        return cumulativeProbability;
    }

    static void ValidateProbabilityMass(double mass)
    {
        if (!std::isfinite(mass) || mass <= 1E-20)
            throw std::domain_error("Cannot sample a state with no probability mass");
    }

    bool UseParallel(size_t elements) const
    {
        return GetMultithreading() && elements >= GetParallelMinElements();
    }

    // Disjoint tiles share one team, sized by the whole matrix as for gates (see ParallelTeamSize).
    // Calls from an existing OpenMP team remain serial.
    template <class Function> void ForEachRange(size_t count, size_t work, const Function &function) const
    {
#ifdef _OPENMP
        if (UseParallel(work) && !omp_in_parallel())
        {
            const int threads = ParallelTeamSize(static_cast<size_t>(rho.size()));
            if (threads > 1 && count > 1)
            {
                size_t tileSize = std::min<size_t>(1024, count);
                while (tileSize > 1 && count / tileSize < static_cast<size_t>(threads) * 4)
                    tileSize >>= 1;
                const size_t tiles = (count + tileSize - 1) / tileSize;
#pragma omp parallel for schedule(static) num_threads(threads)
                for (long long tile = 0; tile < static_cast<long long>(tiles); ++tile)
                {
                    const size_t begin = static_cast<size_t>(tile) * tileSize;
                    function(begin, std::min(begin + tileSize, count));
                }
                return;
            }
        }
#endif
        function(0, count);
    }

    // Enumerate independent d-by-d local density blocks. The small block uses
    // column-major local indices (row + d * column), for either physical storage order.
    template <unsigned Qubits, class Function>
    void ForEachLocalBlock(const std::array<size_t, 3> &qubits, const Function &function)
    {
        constexpr size_t dimension = size_t{1} << Qubits;
        std::array<size_t, 2 * Qubits> fixedBits{};
        std::array<size_t, dimension * dimension> offsets{};
        const size_t ketShift = MatrixClass::IsRowMajor ? NrQubits : 0;
        const size_t braShift = MatrixClass::IsRowMajor ? 0 : NrQubits;
        for (unsigned k = 0; k < Qubits; ++k)
        {
            fixedBits[k] = size_t{1} << (qubits[k] + ketShift);
            fixedBits[k + Qubits] = size_t{1} << (qubits[k] + braShift);
        }
        for (size_t i = 0; i < offsets.size(); ++i)
            for (unsigned k = 0; k < 2 * Qubits; ++k)
                if (i & (size_t{1} << k))
                    offsets[i] |= fixedBits[k];
        std::sort(fixedBits.begin(), fixedBits.end());
        for (auto &bit : fixedBits)
            --bit; // masks below each fixed bit
        const size_t elements = static_cast<size_t>(rho.size());
        Scalar *const data = rho.data();
        ForEachRange(elements >> (2 * Qubits), elements, [&](size_t begin, size_t end) {
            for (size_t i = begin; i < end; ++i)
            {
                size_t base = i;
                for (size_t mask : fixedBits)
                    base = (base & mask) | ((base & ~mask) << 1);
                function(data + base, offsets);
            }
        });
    }

    template <unsigned Qubits>
    void ApplyLocalChannel(const std::vector<MatrixClass> &kraus, const std::array<size_t, 2> &qubits)
    {
        constexpr size_t dimension = size_t{1} << Qubits;
        constexpr size_t blockSize = dimension * dimension;
        // Compile only the local 4x4 or 16x16 map; the kernel skips its exact zeros
        // and keeps small nonzero terms. Scratch never scales with the register size.
        std::array<std::complex<double>, blockSize * blockSize> coefficients{};
        for (size_t output = 0; output < blockSize; ++output)
            for (size_t input = 0; input < blockSize; ++input)
            {
                Scalar value = 0.;
                for (const auto &e : kraus)
                    value +=
                        e(output % dimension, input % dimension) * std::conj(e(output / dimension, input / dimension));
                coefficients[output * blockSize + input] = value;
            }
        ApplyLocalSuperoperator<Qubits>(coefficients.data(), qubits);
    }

    // A tile includes all six ket/bra bits, so every branch can run both gate passes
    // there. Pack the lowest remaining bits for contiguous copies and vector loads.
    void ApplyThreeQubitChannel(const std::vector<MatrixClass> &kraus, const std::array<size_t, 3> &qubits)
    {
        const size_t elements = static_cast<size_t>(rho.size());
        static constexpr size_t maxTile = 4096;
        const size_t tileSize = std::min(elements, maxTile);
        size_t targets = 0;
        for (size_t q : qubits)
            targets |= (size_t{1} << q) | (size_t{1} << (q + NrQubits));
        size_t tileMask = targets, outside = (elements - 1) ^ targets;
        for (size_t filled = 64; filled < tileSize; filled *= 2)
        {
            tileMask |= outside & (~outside + 1);
            outside &= outside - 1;
        }
        std::array<size_t, 3> ketBits{}, braBits{};
        const auto packedBit = [&](size_t bit) {
            return size_t{1} << Clifford::detail::Popcount(tileMask & ((size_t{1} << bit) - 1));
        };
        for (unsigned i = 0; i < 3; ++i)
        {
            ketBits[i] = packedBit(qubits[i] + (MatrixClass::IsRowMajor ? NrQubits : 0));
            braBits[i] = packedBit(qubits[i] + (MatrixClass::IsRowMajor ? 0 : NrQubits));
        }
        // Deposit the packed index into the set positions of bits. Tile indices use
        // outside, while run offsets within a tile use its complementary mask.
        const auto expand = [](size_t index, size_t bits) {
            size_t offset = 0;
            for (; index; index >>= 1, bits &= bits - 1)
                if (index & 1)
                    offset |= bits & (~bits + 1);
            return offset;
        };
        const size_t run = (tileMask + 1) & ~tileMask;
        std::vector<size_t> offsets(tileSize / run);
        for (size_t i = 0; i < offsets.size(); ++i)
            offsets[i] = expand(i * run, tileMask);

        struct Prepared
        {
            Gates::GateStructure structure;
            MatrixClass conjugate;
        };

        std::vector<Prepared> prepared;
        prepared.reserve(kraus.size());
        for (const auto &op : kraus)
            prepared.push_back({Gates::ClassifyGateMatrix(op), op.conjugate()});

        ForEachRange(elements / tileSize, elements, [&](size_t begin, size_t end) {
            std::array<Scalar, maxTile> sumStorage, branchStorage;
            FlatView sum(sumStorage.data(), tileSize), branch(branchStorage.data(), tileSize);
            for (size_t t = begin; t < end; ++t)
            {
                Scalar *const base = rho.data() + expand(t, outside);
                for (size_t k = 0; k < kraus.size(); ++k)
                {
                    FlatView &output = k == 0 ? sum : branch;
                    for (size_t i = 0; i < offsets.size(); ++i)
                        std::copy_n(base + offsets[i], run, output.data() + i * run);
                    FlatCalculator::ApplyGateInPlace(output, kraus[k], prepared[k].structure, ketBits, 3, tileSize,
                                                     false);
                    FlatCalculator::ApplyGateInPlace(output, prepared[k].conjugate, prepared[k].structure, braBits, 3,
                                                     tileSize, false);
                    if (k > 0)
                        sum += branch;
                }
                for (size_t i = 0; i < offsets.size(); ++i)
                    std::copy_n(sum.data() + i * run, run, base + offsets[i]);
            }
        });
    }

    // One pass of the statevector kernels over the flat matrix: a local map on the ket and bra
    // bits of the targets. A local density block is indexed row + d * column, so its low index
    // bits are the ket bits (targets[0] lowest) and its high ones the bra bits.
    template <unsigned Qubits>
    void ApplyLocalSuperoperator(const std::complex<double> *matrix, const std::array<size_t, 2> &qubits)
    {
        const size_t ketShift = MatrixClass::IsRowMajor ? NrQubits : 0;
        const size_t braShift = MatrixClass::IsRowMajor ? 0 : NrQubits;
        std::array<size_t, 2 * Qubits> bits{};
        for (unsigned k = 0; k < Qubits; ++k)
        {
            bits[k] = size_t{1} << (qubits[k] + ketShift);
            bits[k + Qubits] = size_t{1} << (qubits[k] + braShift);
        }
        FlatView state(rho.data(), rho.size());
        FlatCalculator::template ApplyLocalMap<2 * Qubits>(state, matrix, bits, static_cast<size_t>(rho.size()),
                                                           UseParallel(static_cast<size_t>(rho.size())));
    }

    // rho -> U rho U^dagger as one local map on the ket and bra bits of the qubit: the block entry with
    // local index row + 2 * column takes sum U(row, r) conj(U(column, c)) over the entries r + 2 * c.
    // The operator need not be unitary. A coefficient is a product of two of its entries, and the
    // product can leave the range of a double where every intermediate of the two passes stays in it:
    // with an entry of 1e200 it overflows (infinity times a zero entry of rho is NaN), with one of
    // 1e-200 it rounds to zero (and rho, scaled up by an earlier operator, loses what the two passes
    // keep). If a product of two nonzero entries is not finite, or its magnitude is not a normal
    // number, nothing is applied and false is returned, for the caller to use the two passes.
    static bool OneQubitSuperoperator(const MatrixClass &U, std::array<std::complex<double>, 16> &coefficients)
    {
        for (size_t output = 0; output < 4; ++output)
            for (size_t input = 0; input < 4; ++input)
            {
                const std::complex<double> ket = U(output % 2, input % 2), bra = U(output / 2, input / 2);
                const std::complex<double> value = ket * std::conj(bra);
                if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                    return false;
                if (ket != std::complex<double>(0.) && bra != std::complex<double>(0.) &&
                    !std::isnormal(std::abs(ket) * std::abs(bra)))
                    return false;
                coefficients[output * 4 + input] = value;
            }
        return true;
    }

    bool ApplyOneQubitGateSuperoperator(const MatrixClass &U, size_t qubit)
    {
        std::array<std::complex<double>, 16> coefficients;
        if (!OneQubitSuperoperator(U, coefficients))
            return false;
        ApplyLocalSuperoperator<1>(coefficients.data(), {qubit, 0});
        return true;
    }

    void ScaleCoherences(size_t qubit, double scale)
    {
        if (scale == 1.)
            return;
        ForEachLocalBlock<1>({qubit, 0}, [&](Scalar *base, const auto &o) {
            if (scale == 0.)
                base[o[1]] = base[o[2]] = 0.;
            else
            {
                base[o[1]] *= scale;
                base[o[2]] *= scale;
            }
        });
    }

    // One operator, one traversal: multiply rho(r,c) by u(r)*conjugate(u(c)).
    // This also handles non-unitary diagonal operators without assuming unit-modulus entries.
    template <unsigned Qubits> void ApplyDensityDiagonal(const MatrixClass &matrix, const std::array<size_t, 3> &qubits)
    {
        constexpr size_t dimension = size_t{1} << Qubits;
        std::array<Scalar, dimension * dimension> factors;
        bool identity = true;
        for (size_t c = 0; c < dimension; ++c)
            for (size_t r = 0; r < dimension; ++r)
            {
                factors[r + dimension * c] = matrix(r, r) * std::conj(matrix(c, c));
                identity = identity && factors[r + dimension * c] == Scalar(1.);
            }
        if (identity)
            return;
        size_t lowQubit = qubits[0];
        for (unsigned k = 1; k < Qubits; ++k)
            lowQubit = std::min(lowQubit, qubits[k]);
        // Short runs otherwise repeat bit extraction for virtually every entry. Enumerate
        // local blocks instead, amortizing index expansion over their 4, 16, or 64 entries.
        if (lowQubit < 2)
        {
            ForEachLocalBlock<Qubits>(qubits, [&](Scalar *base, const auto &offsets) {
                for (size_t i = 0; i < offsets.size(); ++i)
                    if (factors[i] != Scalar(1.))
                        base[offsets[i]] *= factors[i];
            });
            return;
        }
        const size_t runMask = (size_t{1} << lowQubit) - 1;
        const size_t ketShift = MatrixClass::IsRowMajor ? NrQubits : 0;
        const size_t braShift = MatrixClass::IsRowMajor ? 0 : NrQubits;
        const size_t count = static_cast<size_t>(rho.size());
        Scalar *const data = rho.data();
        ForEachRange(count, count, [&](size_t begin, size_t end) {
            for (size_t i = begin; i < end;)
            {
                size_t r = 0, c = 0;
                for (unsigned k = 0; k < Qubits; ++k)
                {
                    r |= ((i >> (qubits[k] + ketShift)) & 1) << k;
                    c |= ((i >> (qubits[k] + braShift)) & 1) << k;
                }
                const Scalar factor = factors[r + dimension * c];
                const size_t stop = std::min((i | runMask) + 1, end);
                if (factor == Scalar(1.))
                    i = stop;
                else if (factor == Scalar(-1.))
                    for (; i < stop; ++i)
                        data[i] = -data[i];
                else
                    for (; i < stop; ++i)
                        data[i] *= factor;
            }
        });
    }

    void ApplyGateToBuffer(const MatrixClass &matrix, const Gates::GateStructure &structure, size_t gateQubits,
                           size_t qubit, size_t qubit2, size_t qubit3, bool ket)
    {
        const auto bits = GateBits({qubit, qubit2, qubit3}, static_cast<unsigned>(gateQubits), ket);
        FlatView state(rho.data(), rho.size());
        FlatCalculator::ApplyGateInPlace(state, matrix, structure, bits, static_cast<unsigned>(gateQubits),
                                         static_cast<size_t>(rho.size()), UseParallel(static_cast<size_t>(rho.size())));
    }

    // Retain the protected entry points for subclasses; each is now one full-buffer pass.
    void ApplyGateToColumns(const GateClass &gate, const MatrixClass &gateMatrix, size_t gateQubits, size_t qubit,
                            size_t controllingQubit1, size_t controllingQubit2)
    {
        ApplyGateToBuffer(gateMatrix, gate.getStructure(), gateQubits, qubit, controllingQubit1, controllingQubit2,
                          true);
    }

    // Right multiplication by U^dagger applies conjugate(U) to each row.
    // Even specialized Y/phase/iSWAP paths read that supplied matrix; no
    // replacement gate object or hardcoded conjugation exception is needed.
    void ApplyGateToRows(const GateClass &gate, const MatrixClass &gateMatrix, size_t gateQubits, size_t qubit,
                         size_t controllingQubit1, size_t controllingQubit2)
    {
        ApplyGateToBuffer(gateMatrix, gate.getStructure(), gateQubits, qubit, controllingQubit1, controllingQubit2,
                          false);
    }

    void CollapseQubit(size_t qubit, size_t result, double pm)
    {
        if (!std::isfinite(pm) || pm <= 0.)
            throw std::domain_error("Cannot collapse onto an outcome with no probability mass");

        const size_t bit = size_t{1} << qubit;
        const size_t lowMask = bit - 1;
        const size_t selected = result == 0 ? 0 : bit;
        const size_t dimension = NrBasisStates / 2;
        size_t tileSize = 16;
#ifdef _OPENMP
        if (UseParallel(static_cast<size_t>(rho.size())) && !omp_in_parallel())
        {
            // Give each worker at least a short/long pair of tile rows, even
            // for small matrices at the parallel threshold.
            const size_t targetTiles = 2 * static_cast<size_t>(ParallelTeamSize(static_cast<size_t>(rho.size())));
            while (tileSize > 1 && dimension / tileSize < targetTiles)
                tileSize >>= 1;
        }
#endif
        const size_t tiles = (dimension + tileSize - 1) / tileSize;
        Scalar *const data = rho.data();
        // These are physical inner/outer indices. Swapping their roles for
        // row-major storage leaves the symmetric projection unchanged.
        const auto expand = [=](size_t index) { return (index & lowMask) | ((index & ~lowMask) << 1) | selected; };
        // Pair nearby tiles of the surviving sector so both sides of each
        // Hermitian pair stay in cache. Alternate short and long tile rows
        // to balance the triangular work across contiguous OpenMP ranges.
        ForEachRange(tiles, static_cast<size_t>(rho.size()), [&](size_t begin, size_t end) {
            for (size_t tile = begin; tile < end; ++tile)
            {
                const size_t outerTile = (tile & 1) ? tiles - 1 - tile / 2 : tile / 2;
                const size_t outerBegin = outerTile * tileSize;
                const size_t outerEnd = std::min(outerBegin + tileSize, dimension);
                // Clear discarded columns and row runs contiguously. They are
                // disjoint from every surviving tile, so no barrier is needed.
                for (size_t outer = outerBegin; outer < outerEnd; ++outer)
                {
                    const size_t column = expand(outer);
                    std::fill_n(data + (column ^ bit) * NrBasisStates, NrBasisStates, Scalar(0.));
                    Scalar *const kept = data + column * NrBasisStates;
                    for (size_t row = 0; row < NrBasisStates; row += 2 * bit)
                        std::fill_n(kept + row + (selected ^ bit), bit, Scalar(0.));
                }
                for (size_t innerBegin = 0; innerBegin <= outerBegin; innerBegin += tileSize)
                    for (size_t outer = outerBegin; outer < outerEnd; ++outer)
                    {
                        const size_t column = expand(outer);
                        const size_t innerEnd = std::min(innerBegin + tileSize, outer + 1);
                        for (size_t inner = innerBegin; inner < innerEnd; ++inner)
                        {
                            const size_t row = expand(inner);
                            const size_t index = row * NrBasisStates + column;
                            const size_t transposed = column * NrBasisStates + row;
                            // Project out anti-Hermitian roundoff BEFORE a rare
                            // outcome amplifies it. Each pair has one writer.
                            // Keep division: 1 / pm can overflow for tiny pm.
                            if (inner == outer)
                                data[index] = Scalar(std::max(0., data[index].real()) / pm, 0.);
                            else
                            {
                                const Scalar value = (0.5 * data[index] + 0.5 * std::conj(data[transposed])) / pm;
                                data[index] = value;
                                data[transposed] = std::conj(value);
                            }
                        }
                    }
            }
        });
    }

    size_t NrQubits;
    size_t NrBasisStates;

    MatrixClass rho;
    MatrixClass savedStateStorage;
    std::vector<double> samplingWorkspace; // capacity reuse only; values are never treated as a cached distribution

    bool enableMultithreading = true;

    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniformZeroOne;
};

} // namespace QC
