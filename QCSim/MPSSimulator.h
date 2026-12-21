#pragma once

#include "MPSSimulatorImpl.h"
#include "TensorRouting.h"

#include <algorithm>
#include <functional>
#include <optional>
#include <unordered_set>
#include <vector>

namespace QC
{

namespace TensorNetworks
{
class MPSSimulatorState : public MPSSimulatorBaseState
{
  public:
    MPSSimulatorState() = default;

    MPSSimulatorState(const MPSSimulatorState &) = default;
    MPSSimulatorState(MPSSimulatorState &&) = default;

    MPSSimulatorState &operator=(const MPSSimulatorState &) = default;
    MPSSimulatorState &operator=(MPSSimulatorState &&) = default;

    std::vector<MPSSimulatorInterface::IndexType> qubitsMap;
    std::vector<MPSSimulatorInterface::IndexType> qubitsMapInv;
};

// this is going to allow two qubit gates to be applied on qubits that are not adjacent
// it's a sort of decorator pattern, contains the simulator inside and exposes the same interface
// adding on top of the implementation the qubits mapping
class MPSSimulator : public MPSSimulatorInterface,
                     public StructuredGateOperations<MPSSimulator, MPSSimulatorInterface::MatrixClass>
{
  public:
    // Callback signature: (bondDims) -> meetPosition
    using MeetingPositionCallback = std::function<IndexType(
        // const std::vector<IndexType>&,
        const std::vector<IndexType> &)>;

    using BondDimensionCallback = std::function<void(const std::vector<IndexType> &)>;
    using BondDimensionSummaryCallback = std::function<void(IndexType)>;

    static double ClampProbability(double probability)
    {
        constexpr double tolerance = 1E-12;
        if (probability < 0. && probability > -tolerance)
            return 0.;
        if (probability > 1. && probability < 1. + tolerance)
            return 1.;

        return probability;
    }

    MPSSimulator() = delete;

    MPSSimulator(size_t N, unsigned int addseed = 0) : impl(N, addseed)
    {
        InitQubitsMap();
    }

    // Current logical-to-physical chain mapping, for external routing planners.
    const std::vector<IndexType> &getQubitsMap() const
    {
        return qubitsMap;
    }

    void SetSeed(uint64_t seed)
    {
        impl.SetSeed(seed);
    }

    size_t getNrQubits() const final
    {
        return impl.getNrQubits();
    }

    void Clear() override
    {
        impl.Clear();
        InitQubitsMap();
    }

    void InitOnesState() override
    {
        impl.InitOnesState();
        InitQubitsMap();
    }

    void setToQubitState(IndexType q) override
    {
        impl.setToQubitState(q);
        InitQubitsMap();
    }

    void setToBasisState(size_t State) override
    {
        if (impl.TrySetBasisState(State))
            InitQubitsMap();
    }

    void setToBasisState(const std::vector<bool> &State) override
    {
        impl.setToBasisState(State);
        InitQubitsMap();
    }

    void SetInitialQubitsMap(const std::vector<long long int> &initialMap)
    {
        const size_t nrQubits = getNrQubits();
        if (initialMap.size() != nrQubits)
            throw std::invalid_argument("Initial qubit-map size must match the number of qubits");

        std::vector<IndexType> inverse(nrQubits, -1);
        for (size_t logical = 0; logical < nrQubits; ++logical)
        {
            const auto physical = initialMap[logical];
            if (physical < 0 || static_cast<unsigned long long>(physical) >= nrQubits ||
                inverse[static_cast<size_t>(physical)] != -1)
                throw std::invalid_argument("Initial qubit map must be a permutation");
            inverse[static_cast<size_t>(physical)] = static_cast<IndexType>(logical);
        }

        std::vector<IndexType> forward(initialMap.begin(), initialMap.end());
        qubitsMap.swap(forward);
        qubitsMapInv.swap(inverse);
    }

    void setLimitBondDimension(IndexType chival) override
    {
        impl.setLimitBondDimension(chival);
    }

    void setLimitEntanglement(double svdThreshold) override
    {
        impl.setLimitEntanglement(svdThreshold);
    }

    void dontLimitBondDimension() override
    {
        impl.dontLimitBondDimension();
    }

    void dontLimitEntanglement() override
    {
        impl.dontLimitEntanglement();
    }

    bool setTruncationMode(TruncationMode mode) override
    {
        return impl.setTruncationMode(mode);
    }

    TruncationMode getTruncationMode() const override
    {
        return impl.getTruncationMode();
    }

    void setKeepNonzeroSingularValues(bool enable)
    {
        impl.setKeepNonzeroSingularValues(enable);
    }

    bool getKeepNonzeroSingularValues() const
    {
        return impl.getKeepNonzeroSingularValues();
    }

    void SetEnvironmentCacheBytes(size_t bytes)
    {
        impl.SetEnvironmentCacheBytes(bytes);
    }

    size_t GetEnvironmentCacheBytes() const
    {
        return impl.GetEnvironmentCacheBytes();
    }

    size_t GetEnvironmentCacheUsageBytes() const
    {
        return impl.GetEnvironmentCacheUsageBytes();
    }

    void setCutObserver(TensorCutObserver observer)
    {
        impl.setCutObserver(std::move(observer));
    }

    void setOptimizeThreeQubitCuts(bool enable)
    {
        impl.setOptimizeThreeQubitCuts(enable);
    }

    bool getOptimizeThreeQubitCuts() const
    {
        return impl.getOptimizeThreeQubitCuts();
    }

    bool setThreeQubitCutOrder(int order)
    {
        return impl.setThreeQubitCutOrder(order);
    }

    int getThreeQubitCutOrder() const
    {
        return impl.getThreeQubitCutOrder();
    }

    void setUseGramSplit(bool enable)
    {
        impl.setUseGramSplit(enable);
    }

    bool getUseGramSplit() const
    {
        return impl.getUseGramSplit();
    }

    void setStageIndependentGates(bool enable)
    {
        impl.setStageIndependentGates(enable);
    }

    bool getStageIndependentGates() const
    {
        return impl.getStageIndependentGates();
    }

    // See MPSSimulatorImpl::setThreeQubitEnvironmentRefresh.
    void setThreeQubitEnvironmentRefresh(bool enable)
    {
        impl.setThreeQubitEnvironmentRefresh(enable);
    }

    bool getThreeQubitEnvironmentRefresh() const
    {
        return impl.getThreeQubitEnvironmentRefresh();
    }

    void SetMultithreading(bool enable = true) override
    {
        impl.SetMultithreading(enable);
    }

    bool GetMultithreading() const override
    {
        return impl.GetMultithreading();
    }

    void Trim() override
    {
        impl.Trim();
    }

    void ReCanonicalize() override
    {
        impl.ReCanonicalize();
    }

    // Restore the gauge without applying a bond cap or a truncation threshold.
    void RepairGauge()
    {
        impl.RepairGauge();
    }

    // The logical placement does not affect the norm. No state vector is materialized.
    double SquaredNorm() const
    {
        return impl.SquaredNorm();
    }

    VectorClass getRegisterStorage() const override
    {
        const auto statev = impl.getRegisterStorage();

        VectorClass res(statev.size());

        // the real/internal qubits are actually in some other positions than 'seen' from outside
        // the correspondence is in the qubitsMap
        // they need to be translated from the internal state to the external state

        for (IndexType state = 0; state < res.size(); ++state)
        {
            size_t tmp = state;

            size_t mappedState = 0;
            for (IndexType i = 0; i < static_cast<IndexType>(getNrQubits()); ++i)
            {
                if (tmp & 1ULL)
                {
                    const IndexType mappedQubit = qubitsMap.at(i);
                    mappedState |= (1ULL << mappedQubit);
                }

                tmp >>= 1;
            }

            res[state] = statev[mappedState];
        }

        return res;
    }

    void print() const override
    {
        impl.print();

        std::cout << "Qubits map: ";
        for (int q = 0; q < static_cast<int>(qubitsMap.size()); ++q)
            std::cout << q << "->" << qubitsMap[q] << " ";
        std::cout << std::endl;
    }

    void ApplyGate(const Gates::AppliedGate<MatrixClass> &gate) override
    {
        if (const auto *compact = gate.getStructuredGate())
            ApplyStructuredGate(*compact);
        else if (gate.getQubitsNumber() <= 2)
            ApplyGate(gate, gate.getQubit1(), gate.getQubit2());
        else
            ApplyGate(gate, gate.getQubit1(), gate.getQubit2(), gate.getQubit3());
    }

    // A compact gate on logical qubits; also what ApplyMCX, ApplyMCZ, ApplyMCP, ApplyMCRX/Y/Z,
    // ApplyMCU, ApplyMultiControlledGate, ApplyDiagonalGate and the multiplexed rotations call.
    // A multi-controlled one-qubit unitary on more than three qubits is applied where its
    // qubits are, for any number of controls: no routing, no ancillas. So is a diagonal or a
    // multiplexed rotation on more than three qubits, as the chain operator of its table.
    // Every other compact gate is expanded to its matrix and routed as a local gate.
    void ApplyStructuredGate(const Gates::StructuredGate &gate)
    {
        gate.Validate(impl.getNrQubits());
        if (gate.kind == Gates::StructuredGate::Kind::Controlled && gate.Arity() <= 3 &&
            InactiveControl(gate, [this](size_t q) { return impl.BasisBit(qubitsMap[q]); }))
        {
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            return;
        }
        if (gate.kind == Gates::StructuredGate::Kind::Controlled && gate.Arity() > 3)
        {
            MatrixClass u(2, 2);
            u << gate.matrix[0], gate.matrix[1], gate.matrix[2], gate.matrix[3];
            std::vector<IndexType> controls;
            std::vector<bool> values;
            for (size_t k = 0; k < gate.qubits.size(); ++k)
            {
                controls.push_back(qubitsMap[gate.qubits[k]]);
                values.push_back(gate.controlState == std::numeric_limits<size_t>::max() ||
                                 ((gate.controlState >> k) & 1));
            }
            impl.ApplyMultiControlledSites(u, qubitsMap[gate.target], controls, values);
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            return;
        }
        if (gate.Arity() > 3)
        {
            // A wide diagonal or multiplexed table is applied where its qubits are, as the
            // chain operator of the table: no routing.
            impl.ApplyChainOperator(impl.SupportedWideTable(gate, [this](size_t qubit) { return qubitsMap[qubit]; }));
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            return;
        }
        const auto qubits = gate.OrderedQubits();
        if (qubits.empty())
        {
            // A table of one entry is a scalar; the normalized state keeps only its phase.
            if (gate.diagonal[0] == std::complex<double>(0.))
                throw std::domain_error("A zero operator cannot produce a normalized MPS");
            ApplyGate(Gates::AppliedGate<MatrixClass>(
                MatrixClass((gate.diagonal[0] / std::abs(gate.diagonal[0])) * MatrixClass::Identity(2, 2)), 0));
            return;
        }
        ApplyGate(Gates::AppliedGate<MatrixClass>(gate.DenseMatrix<MatrixClass>(3), qubits[0],
                                                  qubits.size() > 1 ? qubits[1] : 0,
                                                  qubits.size() > 2 ? qubits[2] : 0));
    }

    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t gateQubits = gate.getQubitsNumber();
        if (gateQubits < 1 || gateQubits > 2)
            throw std::invalid_argument("This MPS overload requires a one- or two-qubit gate");
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");
        else if (gateQubits > 1 &&
                 (controllingQubit1 < 0 || controllingQubit1 >= static_cast<IndexType>(impl.getNrQubits())))
            throw std::invalid_argument("Qubit index out of bounds");
        // Compact payloads have no dense matrix; reject them before any routing, and a matrix of the wrong shape
        // with them. The impl validates and reuses the matrix for a one-site application.
        if (gateQubits > 1)
            MPSSimulatorImpl::RequireGateMatrixSize(gate.getRawOperatorMatrix(), gateQubits);

        if (gateQubits == 2 && qubit != controllingQubit1 &&
            TryPairGate(gate.getRawOperatorMatrix(), qubit, controllingQubit1))
        {
            // Named SWAPs historically only exchange labels. Matrix updates
            // still report their final dimensions, with no intermediate cuts.
            if (!gate.isSwapGate() && (bondDimensionCallback || bondDimensionSummaryCallback))
                NotifyBondDimensions();
            return;
        }

        const IndexType qubit1 = qubitsMap[qubit];
        const IndexType qubit2 = gateQubits > 1 ? qubitsMap[controllingQubit1] : qubit1;

        // for two qubit gates:
        // if the qubits are not adjacent, apply swap gates until they are
        // don't forget to update the qubitsMap
        if (gateQubits > 1 && abs(qubit1 - qubit2) > 1)
        {
            // The swaps change the map and, on a chain that is limited, cut its bonds. What the impl refuses is
            // refused before them, where the matrix alone tells, or undone with them: a filter is weighed where
            // its qubits meet, and one that leaves nothing of the state there is refused with the chain, the map
            // and what the callbacks were told as they were before the call.
            const auto &matrix = gate.getRawOperatorMatrix();
            if (!matrix.allFinite())
                throw std::invalid_argument("Gate matrix contains a non-finite value");
            // Keep the advertised routing callbacks on their original path.
            if (useOptimalMeetingPosition && !meetingPositionCallback && !bondDimensionCallback &&
                !bondDimensionSummaryCallback && gate.isUnitary() &&
                TryRestrictedGate(matrix, qubit, controllingQubit1))
                return;
            if (!gate.isUnitary() && NeedsRoutingRollback(&matrix, 1))
            {
                WithRoutingRollback(
                    [&]() {
                        BringTwoQubitsTogether(qubit, controllingQubit1);
                        impl.ApplyFilter(matrix, 2, qubitsMap[qubit], qubitsMap[controllingQubit1]);
                    },
                    qubit1, qubit2);
                return;
            }
            BringTwoQubitsTogether(qubit, controllingQubit1);
            impl.ApplyGate(gate, qubitsMap[qubit], qubitsMap[controllingQubit1]);
        }
        else
            impl.ApplyGate(gate, qubit1, qubit2);

        if ((bondDimensionCallback || bondDimensionSummaryCallback) && gateQubits > 1)
            NotifyBondDimensions();
    }

  private:
    using ScalarAction = MPSSimulatorImpl::ScalarAction;
    using KrausPlan = detail::MPSKrausPlan;

    void ApplyScalarAction(ScalarAction action, std::complex<double> c, IndexType qubit, IndexType other)
    {
        // The magnitude cancels on normalization. Preserve the selected
        // coefficient's phase even if its squared norm is outside double.
        if (c == std::complex<double>{})
            throw std::domain_error("A zero operator cannot produce a normalized MPS");
        if (c.imag() != 0. || c.real() < 0.)
        {
            const auto z =
                KrausPlan::ScaledCoefficient(c, std::ilogb(std::max(std::abs(c.real()), std::abs(c.imag()))));
            const auto phase = z / std::abs(z);
            impl.ApplySingleQubitUnitary(qubitsMap[qubit], phase * MatrixClass::Identity(2, 2));
        }
        if (action != ScalarAction::Identity)
            ExchangeQubitPositions(qubit, other);
    }

    bool TryPairGate(const MatrixClass &matrix, IndexType qubit, IndexType other)
    {
        const auto action = MPSSimulatorImpl::ClassifyScalarAction(matrix);
        if (action != ScalarAction::Other)
        {
            ApplyScalarAction(action, matrix(0, 0), qubit, other);
            return true;
        }
        // In A (x) B, nonzero entries (0,0) and (3,2) require
        // A(1,1) and B(0,0), hence (2,2). Reject controlled flips early.
        if (matrix(0, 0) != 0. && matrix(2, 2) == 0. && matrix(3, 2) != 0.)
            return false;
        return TryFactoredGate(matrix, qubit, other);
    }

    bool TryFactoredGate(const MatrixClass &matrix, IndexType qubit, IndexType other, IndexType third = 0,
                         bool *delegatedPair = nullptr)
    {
        const IndexType sites[] = {qubit, other, third};
        const int n = matrix.rows() == 4 ? 2 : 3;
        if (n == 3)
        {
            int from[3];
            if (detail::ClassifyWirePermutation(matrix, from))
            {
                ApplyScalarAction(ScalarAction::Identity, matrix(0, 0), qubit, other);
                const IndexType old[] = {qubitsMap[qubit], qubitsMap[other], qubitsMap[third]};
                for (int bit = 0; bit < 3; ++bit)
                {
                    qubitsMap[sites[bit]] = old[from[bit]];
                    qubitsMapInv[old[from[bit]]] = sites[bit];
                }
                return true;
            }
        }
        MatrixClass local[3];
        for (int bit = 0; bit < n; ++bit)
            if (detail::DropSpectator(matrix, bit, &local[0]))
            {
                const auto a = sites[bit == 0 ? 1 : 0];
                if (n == 2)
                    ApplyGate(Gates::SingleQubitGate<>(local[0]), a);
                else
                {
                    if (delegatedPair)
                        *delegatedPair = true;
                    ApplyGate(Gates::TwoQubitsGate<>(local[0]), a, sites[bit == 2 ? 1 : 2]);
                }
                return true;
            }
        // A common positive gain cancels when normalizing this gate.
        double gain;
        if (!detail::ScaledLocalProduct(matrix, local, gain))
            return false;
        for (int i = 0; i < n; ++i)
            impl.ApplySingleQubitUnitary(qubitsMap[sites[i]], local[i]);
        return true;
    }

    bool TryRestrictedGate(const MatrixClass &matrix, IndexType first, IndexType second, IndexType third = 0)
    {
        const IndexType sites[] = {first, second, third};
        MatrixClass reduced;
        int active[2];
        const int count =
            RestrictedGate(matrix, [&](int j) { return impl.BasisBit(qubitsMap[sites[j]]); }, active, reduced);
        if (count < 0)
            return false;
        if (count == 2)
            ApplyGate(Gates::TwoQubitsGate<MatrixClass>(reduced), sites[active[0]], sites[active[1]]);
        else
        {
            if (count == 1)
                MPSSimulator::ApplyGate(Gates::SingleQubitGate<MatrixClass>(reduced), sites[active[0]]);
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
        }
        return true;
    }

  public:
    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1,
                   IndexType controllingQubit2) override
    {
        if (gate.getQubitsNumber() != 3)
        {
            ApplyGate(gate, qubit, controllingQubit1);
            return;
        }
        const auto &matrix = gate.getRawOperatorMatrix();
        ThreeSite::Validate(matrix, static_cast<IndexType>(impl.getNrQubits()), qubit, controllingQubit1,
                            controllingQubit2);
        // Reject before reducing the operator or opening a routed transaction.
        if ((matrix.array() == std::complex<double>{}).all())
            throw std::domain_error("A zero three-qubit operator cannot produce a normalized MPS");
        bool delegatedPair = false;
        if (TryFactoredGate(matrix, qubit, controllingQubit1, controllingQubit2, &delegatedPair))
        {
            if (!delegatedPair && (bondDimensionCallback || bondDimensionSummaryCallback))
                NotifyBondDimensions();
            return;
        }
        const bool unitary = ThreeSite::IsUnitary(matrix);
        // A general routed gate is also the reference for per-swap
        // notifications on normalized filters. Keep that contract, as
        // well as the existing shortcut for named controlled gates.
        const bool observed = meetingPositionCallback || bondDimensionCallback || bondDimensionSummaryCallback;
        if (unitary && (!observed || gate.isControlled()) &&
            TryRestrictedGate(matrix, qubit, controllingQubit1, controllingQubit2))
            return;
        if (!unitary)
        {
            WithRoutingRollback(
                [&]() {
                    BringThreeQubitsTogether(qubit, controllingQubit1, controllingQubit2);
                    impl.ApplyThreeQubitGate(gate, qubitsMap[qubit], qubitsMap[controllingQubit1],
                                             qubitsMap[controllingQubit2], false);
                },
                qubitsMap[qubit], qubitsMap[controllingQubit1], nullptr, qubitsMap[controllingQubit2]);
            return;
        }
        if (TryTripleTrain(matrix, qubit, controllingQubit1, controllingQubit2))
            return;
        BringThreeQubitsTogether(qubit, controllingQubit1, controllingQubit2);
        impl.ApplyThreeQubitGate(gate, qubitsMap[qubit], qubitsMap[controllingQubit1], qubitsMap[controllingQubit2],
                                 true);
        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions();
    }

    // One sampled Kraus operator of a one-qubit channel, a step of a quantum trajectory: see
    // MPSSimulatorImpl::ApplyKrausOperator, also for the precision of the weights and for what is refused.
    // Returns the index of the operator applied.
    size_t ApplyKrausOperator(const std::vector<MatrixClass> &kraus, double random, IndexType qubit)
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");
        return impl.ApplyKrausOperator(kraus, random, qubitsMap[qubit]);
    }

    size_t ApplyKrausOperator(const CompiledKraus &kraus, double random, IndexType qubit)
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");
        return impl.ApplyKrausOperator(kraus, random, qubitsMap[qubit]);
    }

    // The same for 4x4 operators on two qubits, `qubit` the low bit of the matrix index and `controllingQubit1`
    // the high one. Qubits that are not neighbours on the chain are brought together first, as for a gate, and as
    // for a gate a step that is refused leaves the chain, the map and what the callbacks were told as they were:
    // the operators are checked before the swaps, and routing is rolled back if the swaps or operators can
    // leave the state with zero weight.
    size_t ApplyKrausOperator(const std::vector<MatrixClass> &kraus, double random, IndexType qubit,
                              IndexType controllingQubit1)
    {
        return ApplyPairKraus(kraus, random, qubit, controllingQubit1, nullptr);
    }

    size_t ApplyKrausOperator(const CompiledKraus &kraus, double random, IndexType qubit, IndexType controllingQubit1)
    {
        return ApplyPairKraus(kraus.Operators(), random, qubit, controllingQubit1, nullptr, &kraus);
    }

  private:
    // Each c_k P_k has state-independent weight |c_k|^2. A trajectory
    // applies just the selected permutation, even for a mixture of I and SWAP.
    bool TryScalarTrajectory(const std::vector<MatrixClass> &kraus, double random, IndexType qubit, IndexType other,
                             size_t &chosen)
    {
        double peak;
        if (!KrausPlan::InspectScalars(kraus, chosen, peak))
            return false;
        if (chosen == kraus.size())
            throw std::domain_error("No Kraus operator has any probability on this state");
        // At zero the first nonzero branch wins, even below the scale of
        // the largest coefficient. Use a common binary scale for other draws.
        if (random != 0. && kraus.size() > 1)
        {
            std::vector<double> weights;
            const double total = KrausPlan::ScalarWeights(kraus, peak, weights);
            MPSSimulatorImpl::DrawOperator(weights.data(), weights.size(), total, 0., random, chosen);
        }
        const auto &selected = kraus[chosen];
        ApplyScalarAction(selected(1, 1) == selected(0, 0) ? ScalarAction::Identity : ScalarAction::Swap01,
                          selected(0, 0), qubit, other);
        return true;
    }

    // For K_i = c_i (U_i x V_i), the weight is independent of the state.
    // Validate the entire family before drawing. Only the winning factors
    // act on the state, including their phase and logical wire order.
    bool TryProductTrajectory(const std::vector<MatrixClass> &kraus, double random, IndexType first, IndexType second,
                              size_t &chosen)
    {
        MatrixClass unit, factors[3];
        std::vector<double> gains;
        const double peak = KrausPlan::InspectProducts(kraus, chosen, gains, unit, factors);
        if (!peak)
            return false;
        if (!gains.empty())
        {
            if (random != 0.)
            {
                const double total = KrausPlan::ProductWeights(gains, peak);
                MPSSimulatorImpl::DrawOperator(gains.data(), gains.size(), total, 0., random, chosen);
            }
            double gain;
            if (!detail::NormalizePair(kraus[chosen], gain, unit) || !detail::ExactLocalProduct(unit, factors))
                return false;
        }
        impl.ApplySingleQubitUnitary(qubitsMap[first], factors[0]);
        impl.ApplySingleQubitUnitary(qubitsMap[second], factors[1]);
        return true;
    }

    bool TryLocalTrajectory(const std::vector<MatrixClass> &kraus, double random, IndexType qubit,
                            IndexType controllingQubit1, size_t &chosen)
    {
        if (TryScalarTrajectory(kraus, random, qubit, controllingQubit1, chosen))
            return true;
        // Only a common identity factor can be removed before the draw.
        // Keep every member and its index, including zero-weight members.
        if (!kraus.empty() && kraus.front().rows() == 4 && kraus.front().cols() == 4)
            for (int bit = 0; bit < 2; ++bit)
            {
                if (!detail::DropSpectator(kraus.front(), bit, nullptr))
                    continue;
                // An identity first member is common in correlated noise.
                // Reject a missing spectator before allocating the reduced
                // family. The one-site call validates all retained entries.
                size_t k = 1;
                while (k < kraus.size() && kraus[k].rows() == 4 && kraus[k].cols() == 4 &&
                       detail::DropSpectator(kraus[k], bit, nullptr))
                    ++k;
                if (k != kraus.size())
                    continue;
                std::vector<MatrixClass> local(kraus.size());
                for (k = 0; k < kraus.size(); ++k)
                    detail::DropSpectator(kraus[k], bit, &local[k]);
                chosen = impl.ApplyKrausOperator(local, random, qubitsMap[bit ? qubit : controllingQubit1]);
                return true;
            }
        return TryProductTrajectory(kraus, random, qubit, controllingQubit1, chosen);
    }

    bool TryLocalTrajectory(const CompiledKraus &kraus, double random, IndexType qubit, IndexType other, size_t &chosen)
    {
        kraus.RequireArity(2);
        const auto &plan = kraus.MPSPlan();
        // The scalar shortcut takes precedence when both wires carry the identity.
        const bool scalar = plan.scalar;
        const int bit = plan.spectator;
        if (!scalar && bit >= 0)
        {
            chosen = impl.ApplyKrausOperator(*plan.reduced, random, qubitsMap[bit ? qubit : other]);
            return true;
        }

        if (!scalar && plan.factors.empty())
            return false;
        chosen = plan.Draw(random);
        if (chosen == kraus.size())
            throw std::domain_error("No Kraus operator has any probability on this state");
        if (scalar)
        {
            const auto &selected = kraus.Operators()[chosen];
            ApplyScalarAction(selected(1, 1) == selected(0, 0) ? ScalarAction::Identity : ScalarAction::Swap01,
                              selected(0, 0), qubit, other);
        }
        else
        {
            const auto &factors = plan.factors[chosen];
            impl.ApplySingleQubitUnitary(qubitsMap[qubit], factors[0]);
            impl.ApplySingleQubitUnitary(qubitsMap[other], factors[1]);
        }
        return true;
    }

    size_t ApplyPairKraus(const std::vector<MatrixClass> &kraus, double random, IndexType qubit,
                          IndexType controllingQubit1, bool *committed, const CompiledKraus *compiled = nullptr)
    {
        const IndexType count = static_cast<IndexType>(impl.getNrQubits());
        if (qubit < 0 || qubit >= count || controllingQubit1 < 0 || controllingQubit1 >= count ||
            qubit == controllingQubit1)
            throw std::invalid_argument("Qubit index out of bounds");
        MPSSimulatorImpl::RequireKrausDraw(random);
        size_t chosen = 0;
        const bool local = compiled ? TryLocalTrajectory(*compiled, random, qubit, controllingQubit1, chosen)
                                    : TryLocalTrajectory(kraus, random, qubit, controllingQubit1, chosen);
        if (!local)
        {
            const auto apply = [&]() {
                chosen =
                    impl.ApplyTwoSiteChannel(kraus, random, qubitsMap[qubit], qubitsMap[controllingQubit1], compiled);
            };
            if (abs(qubitsMap[qubit] - qubitsMap[controllingQubit1]) > 1)
            {
                if (!compiled)
                    MPSSimulatorImpl::RequireTwoQubitKrausOperators(kraus);
                const auto routed = [&]() {
                    BringTwoQubitsTogether(qubit, controllingQubit1);
                    apply();
                };
                if (NeedsRoutingRollback(kraus.data(), kraus.size(), compiled))
                {
                    WithRoutingRollback(routed, qubitsMap[qubit], qubitsMap[controllingQubit1], committed);
                    return chosen;
                }
                routed();
            }
            else
                apply();
        }
        if (committed)
            *committed = true;
        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions();
        return chosen;
    }

  public:
    // Advance the same generator as measurement by one draw on success.
    // Rejected trajectories do not consume a draw.
    size_t ApplyKrausOperatorSeeded(const std::vector<MatrixClass> &kraus, IndexType qubit)
    {
        return impl.DrawKraus([&](double draw) { return ApplyKrausOperator(kraus, draw, qubit); });
    }

    size_t ApplyKrausOperatorSeeded(const std::vector<MatrixClass> &kraus, IndexType qubit, IndexType other)
    {
        bool committed = false;
        return impl.DrawKraus([&](double draw) { return ApplyPairKraus(kraus, draw, qubit, other, &committed); },
                              &committed);
    }

    size_t ApplyKrausOperatorSeeded(const CompiledKraus &kraus, IndexType qubit)
    {
        return impl.DrawKraus([&](double draw) { return ApplyKrausOperator(kraus, draw, qubit); });
    }

    size_t ApplyKrausOperatorSeeded(const CompiledKraus &kraus, IndexType qubit, IndexType other)
    {
        bool committed = false;
        return impl.DrawKraus(
            [&](double draw) { return ApplyPairKraus(kraus.Operators(), draw, qubit, other, &committed, &kraus); },
            &committed);
    }

    // Reduced density matrix of one qubit; the state is not changed.
    MatrixClass LocalDensityMatrix(IndexType qubit)
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");
        return impl.LocalDensityMatrix(qubitsMap[qubit]);
    }

    void ApplyGates(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) override
    {
        for (size_t i = 0; i < gates.size();)
        {
            const size_t count = impl.stageIndependentGates && !bondDimensionCallback && !bondDimensionSummaryCallback
                                     ? impl.StagePairs(gates, i, &qubitsMap)
                                     : 0;
            if (count)
                i += count;
            else
                detail::ApplyBatchGate(gates, i++, qubitsMap,
                                       pairRoutingMode == 2 && useOptimalMeetingPosition && !meetingPositionCallback &&
                                           !bondDimensionCallback && !bondDimensionSummaryCallback,
                                       nextPairA, nextPairB, [this](const auto &gate) { ApplyGate(gate); });
        }
    }

    bool MeasureQubit(IndexType qubit) override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");

        const auto result = impl.MeasureQubit(qubitsMap[qubit]);
        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions();
        return result;
    }

    std::unordered_map<IndexType, bool> MeasureQubits(const std::set<IndexType> &qubits) override
    {
        ValidateQubitSet(qubits);

        std::set<IndexType> mappedQubits;
        for (const auto qubit : qubits)
            mappedQubits.insert(qubitsMap[qubit]);

        const auto measuredQubits = impl.MeasureQubits(mappedQubits);

        std::unordered_map<IndexType, bool> res;
        for (const auto &[qubit, val] : measuredQubits)
            res[qubitsMapInv[qubit]] = val;

        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions();

        return res;
    }

    // Joint noncollapsing shots. Bit i represents logical qubits[i], including repeated indices.
    std::unordered_map<size_t, size_t> SampleCounts(const std::vector<size_t> &qubits, size_t shots)
    {
        return TensorSampleCounts<size_t>(qubitsMap, qubits, shots, [&](size_t sites, const auto &emit) {
            impl.ForEachSampleUpTo(sites, shots, emit);
        });
    }

    std::unordered_map<std::vector<bool>, size_t> SampleCountsMany(const std::vector<size_t> &qubits, size_t shots)
    {
        return TensorSampleCounts<std::vector<bool>>(qubitsMap, qubits, shots, [&](size_t sites, const auto &emit) {
            impl.ForEachSampleUpTo(sites, shots, emit);
        });
    }

    std::unordered_map<IndexType, bool> MeasureNoCollapse() override
    {
        return impl.SampleAllSites(&qubitsMapInv);
    }

    double GetProbability(IndexType qubit, bool zeroVal = true) const override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");

        return impl.GetProbability(qubitsMap.at(qubit), zeroVal);
    }

    std::complex<double> getBasisStateAmplitude(size_t State) const override
    {
        std::vector<bool> state(getNrQubits());

        for (size_t i = 0; i < state.size(); ++i)
        {
            state[i] = (State & 1) == 1;
            State >>= 1;
        }

        return getBasisStateAmplitude(state);
    }

    std::complex<double> getBasisStateAmplitude(std::vector<bool> &State) const override
    {
        std::vector<bool> state(getNrQubits(), false);

        for (size_t q = 0; q < State.size(); ++q)
            state[qubitsMap.at(q)] = State[q];

        return impl.getBasisStateAmplitude(state);
    }

    double getBasisStateProbability(size_t State) const override
    {
        return ClampProbability(std::norm(getBasisStateAmplitude(State)));
    }

    double getBasisStateProbability(std::vector<bool> &State) const override
    {
        return ClampProbability(std::norm(getBasisStateAmplitude(State)));
    }

    std::shared_ptr<MPSSimulatorStateInterface> getState() const override
    {
        auto baseState = std::static_pointer_cast<MPSSimulatorBaseState>(impl.getState());
        if (!baseState)
            return nullptr;

        auto state = std::make_shared<MPSSimulatorState>();
        state->gammas.swap(baseState->gammas);
        state->lambdas.swap(baseState->lambdas);
        state->canonicalFormExact = baseState->canonicalFormExact;
        state->canonicalBond = baseState->canonicalBond;
        state->schmidtValuesDiscarded = baseState->schmidtValuesDiscarded;
        state->weakBranchThreshold = baseState->weakBranchThreshold;
        state->persistentGauge = baseState->persistentGauge;
        state->filteredGauge = baseState->filteredGauge;
        state->qubitsMap = qubitsMap;
        state->qubitsMapInv = qubitsMapInv;
        return state;
    }

    void setState(const std::shared_ptr<MPSSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        auto baseState = std::static_pointer_cast<MPSSimulatorBaseState>(state);
        impl.setState(baseState);

        auto simState = std::static_pointer_cast<MPSSimulatorState>(state);
        qubitsMap = simState->qubitsMap;
        qubitsMapInv = simState->qubitsMapInv;
    }

    void setStateDestructive(std::shared_ptr<MPSSimulatorStateInterface> &state) override
    {
        if (!state)
            return;
        impl.setStateDestructive(state);

        auto simState = std::static_pointer_cast<MPSSimulatorState>(state);
        qubitsMap.swap(simState->qubitsMap);
        qubitsMapInv.swap(simState->qubitsMapInv);

        state.reset();
    }

    void SaveState()
    {
        savedState = getState();
    }

    void RestoreState()
    {
        setState(savedState);
    }

    void RestoreStateDestructive()
    {
        if (!savedState)
            return;
        impl.setStateDestructive(savedState);

        auto simState = std::static_pointer_cast<MPSSimulatorState>(savedState);
        qubitsMap = simState->qubitsMap;
        qubitsMapInv = simState->qubitsMapInv;
        savedState.reset();
    }

    std::unique_ptr<MPSSimulator> Clone() const
    {
        auto sim = std::make_unique<MPSSimulator>(1);

        sim->qubitsMap = qubitsMap;
        sim->qubitsMapInv = qubitsMapInv;
        sim->impl.limitSize = impl.limitSize;
        sim->impl.limitEntanglement = impl.limitEntanglement;
        sim->impl.chi = impl.chi;
        sim->impl.singularValueThreshold = impl.singularValueThreshold;
        sim->impl.truncationMode = impl.truncationMode;
        sim->impl.keepNonzeroSingularValues = impl.keepNonzeroSingularValues;
        sim->impl.environmentCacheBytes = impl.environmentCacheBytes;
        sim->impl.checkpoints = impl.checkpoints;
        sim->impl.cutObserver = impl.cutObserver;
        sim->impl.threeQubitCutOrder = impl.threeQubitCutOrder;
        sim->impl.useGramSplit = impl.useGramSplit;
        sim->impl.stageIndependentGates = impl.stageIndependentGates;
        sim->impl.enableMultithreading = impl.enableMultithreading;
        sim->impl.refreshThreeSiteEnvironments = impl.refreshThreeSiteEnvironments;

        sim->impl.lambdas = impl.lambdas;
        sim->impl.gammas = impl.gammas;
        sim->impl.canonicalFormExact = impl.canonicalFormExact;
        sim->impl.canonicalBond = impl.canonicalBond;
        sim->impl.schmidtValuesDiscarded = impl.schmidtValuesDiscarded;
        sim->impl.weakBranchThreshold = impl.weakBranchThreshold;
        // Implicit Grams use the clone's own lambdas. Leave invalid entries empty instead of copying stale data.
        sim->impl.gaugeMode = impl.gaugeMode;
        sim->impl.gaugeForReads = impl.gaugeForReads;
        sim->impl.localTrajectory = impl.localTrajectory;
        sim->impl.leftValid = impl.leftValid;
        sim->impl.rightValid = impl.rightValid;
        if (impl.gaugeMode)
        {
            sim->impl.leftEnv.resize(impl.leftEnv.size());
            sim->impl.rightEnv.resize(impl.rightEnv.size());
            std::copy_n(impl.leftEnv.begin(), impl.leftValid, sim->impl.leftEnv.begin());
            std::copy(impl.rightEnv.begin() + impl.rightValid, impl.rightEnv.end(),
                      sim->impl.rightEnv.begin() + impl.rightValid);
        }

        sim->useOptimalMeetingPosition = useOptimalMeetingPosition;
        sim->pairRoutingMode = pairRoutingMode;
        sim->nextPairA = nextPairA;
        sim->nextPairB = nextPairB;
        sim->meetingPositionCallback = meetingPositionCallback;
        sim->bondDimensionCallback = bondDimensionCallback;
        sim->bondDimensionSummaryCallback = bondDimensionSummaryCallback;
        sim->impl.bondDimensions = impl.bondDimensions;

        if (savedState)
        {
            auto simState = std::static_pointer_cast<MPSSimulatorState>(savedState);
            auto clonedSavedState = std::make_shared<MPSSimulatorState>();

            clonedSavedState->gammas = simState->gammas;
            clonedSavedState->lambdas = simState->lambdas;
            clonedSavedState->canonicalFormExact = simState->canonicalFormExact;
            clonedSavedState->canonicalBond = simState->canonicalBond;
            clonedSavedState->schmidtValuesDiscarded = simState->schmidtValuesDiscarded;
            clonedSavedState->weakBranchThreshold = simState->weakBranchThreshold;
            clonedSavedState->persistentGauge = simState->persistentGauge;
            clonedSavedState->filteredGauge = simState->filteredGauge;
            clonedSavedState->qubitsMap = simState->qubitsMap;
            clonedSavedState->qubitsMapInv = simState->qubitsMapInv;

            sim->savedState = clonedSavedState;
        }

        return sim;
    }

    // Clone() retains its independent stream. This variant replays the
    // current stream, without changing the state-only checkpoint contract.
    std::unique_ptr<MPSSimulator> CloneWithRandomState() const
    {
        auto sim = Clone();
        sim->impl.rng = impl.rng;
        sim->impl.uniformZeroOne = impl.uniformZeroOne;
        return sim;
    }

    // Enable/disable immediate meeting position optimization
    // using actual bond dimensions (no lookahead, just cheapest path)
    void SetUseOptimalMeetingPosition(bool enable)
    {
        useOptimalMeetingPosition = enable;
    }

    // Choose the smallest intervening bond when the cost model is off.
    // An explicit meeting-position callback still has priority.
    void SetUseBondCostRouting(bool enable)
    {
        pairRoutingMode = enable ? 1 : 0;
    }

    bool GetUseBondCostRouting() const
    {
        return pairRoutingMode != 0;
    }

    // 0 chooses the minimum bond, 1 estimates cost, and 2 prefers
    // routes whose SWAPs and gate are guaranteed to fit the cap.
    bool SetPairRoutingMode(int mode)
    {
        if (mode < 0 || mode > 2)
            return false;
        pairRoutingMode = mode;
        return true;
    }

    // In mode 2, supply the next pair before a pair or automatic triple.
    // (-1,-1) clears the hint. ApplyGates can infer a missing hint from
    // the batch when no routing or bond observer callbacks are installed.
    bool SetPairRoutingLookahead(IndexType a, IndexType b)
    {
        if ((a != -1 || b != -1) &&
            (a < 0 || b < 0 || a == b || size_t(a) >= qubitsMap.size() || size_t(b) >= qubitsMap.size()))
            return false;
        nextPairA = a;
        nextPairB = b;
        return true;
    }

    int GetPairRoutingMode() const
    {
        return pairRoutingMode;
    }

    // Set a callback for external lookahead-based meeting position.
    // When set, this takes priority over both the heuristic and the
    // local optimizer.  Pass nullptr to clear.
    void SetMeetingPositionCallback(MeetingPositionCallback callback)
    {
        meetingPositionCallback = std::move(callback);
    }

    // Report bond dimensions at each routing swap and at the final gate. A guarded filter or channel
    // delivers these snapshots after it commits, so a callback querying the simulator sees the final map.
    // A refused operation emits no snapshots. Pass nullptr to clear.
    void SetBondDimensionCallback(BondDimensionCallback callback)
    {
        bondDimensionCallback = std::move(callback);
    }

    // Uses the same delivery timing. Each payload is the largest bond at that step of the operation.
    void SetBondDimensionSummaryCallback(BondDimensionSummaryCallback callback)
    {
        impl.EnableBondDimensionSummary(static_cast<bool>(callback));
        bondDimensionSummaryCallback = std::move(callback);
    }

    IndexType getMaxBondDimension() const
    {
        return impl.getMaxBondDimension();
    }

    // Get actual bond dimensions from the underlying simulator
    std::vector<IndexType> getBondDimensions() const
    {
        return impl.getBondDimensions();
    }

    void MoveAtBeginningOfChain(const std::set<IndexType> &qubits) override
    {
        ValidateQubitSet(qubits);
        std::unordered_set<IndexType> handledQubits;

        IndexType currentQubitPos = 0;
        // skip over all qubits that are already in the right position, that is, at the beginning of the chain
        for (; currentQubitPos < static_cast<IndexType>(qubitsMap.size()); ++currentQubitPos)
        {
            const IndexType logicalQubit = qubitsMapInv[currentQubitPos];
            if (qubits.find(logicalQubit) == qubits.end())
                break;
            handledQubits.insert(logicalQubit);
        }

        if (handledQubits.size() == qubits.size())
            return;

        for (IndexType pos = currentQubitPos; pos < static_cast<IndexType>(qubitsMap.size()); ++pos)
        {
            const IndexType logicalQubit = qubitsMapInv[pos];
            // is this a qubit that doesn't need to be moved?
            if (qubits.find(logicalQubit) == qubits.end())
                continue;

            // needs to be moved if it's not already in the right position
            const IndexType currentLogicalPosQubit = qubitsMapInv[currentQubitPos];
            SwapQubits(currentLogicalPosQubit, logicalQubit, true);

            // they are brought together, now swap them
            const IndexType movingQubitReal = qubitsMap[logicalQubit];
            const IndexType toQubitReal = qubitsMap[currentLogicalPosQubit];

            assert(abs(movingQubitReal - toQubitReal) == 1);

            impl.ApplyRoutingSwap(swapGate, movingQubitReal, toQubitReal);

            // update the maps
            qubitsMap[logicalQubit] = toQubitReal;
            qubitsMap[currentLogicalPosQubit] = movingQubitReal;
            qubitsMapInv[toQubitReal] = logicalQubit;
            qubitsMapInv[movingQubitReal] = currentLogicalPosQubit;

            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();

            handledQubits.insert(logicalQubit);
            if (handledQubits.size() == qubits.size())
                break;

            ++currentQubitPos;
        }
    }

    // One-site operator products may be non-Hermitian, so the result is complex.
    // Only the affected physical interval is contracted.
    std::vector<std::complex<double>> ExpectationValues(const std::vector<std::string> &paulis) const
    {
        std::vector<std::string> mapped;
        mapped.reserve(paulis.size());
        for (const auto &pauli : paulis)
        {
            ValidatePauliString(pauli, getNrQubits());
            std::string physical(pauli.size(), 'I');
            for (size_t q = 0; q < pauli.size(); ++q)
                physical[qubitsMap[q]] = CanonicalPauli(pauli[q]);
            mapped.push_back(std::move(physical));
        }
        return impl.ExpectationValues(mapped);
    }

    std::complex<double> ExpectationValue(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) override
    {
        return impl.ExpectationValueImpl(gates, &qubitsMap);
    }

    std::complex<double> ProjectOnZero() const override
    {
        return impl.ProjectOnZero();
    }

    // Moving the requested qubits toward the beginning is optional and can shorten the sampled prefix.
    std::unordered_map<IndexType, bool> MeasureNoCollapse(const std::set<IndexType> &qubits) override
    {
        return impl.SampleSubset(qubits, &qubitsMap);
    }

  private:
    void InitQubitsMap()
    {
        qubitsMap.resize(getNrQubits());
        qubitsMapInv.resize(getNrQubits());

        for (IndexType i = 0; i < static_cast<IndexType>(getNrQubits()); ++i)
            qubitsMapInv[i] = qubitsMap[i] = i;
    }

    // A sweep can change several bonds. Between sweeps, adjacent swaps only update the bond they cross.
    struct BondNotification
    {
        std::vector<IndexType> dimensions;
        IndexType changedBond;
        IndexType dimension;
        IndexType maximum;
    };

    struct RoutingNotifications
    {
        bool active = false;
        std::vector<BondNotification> events;

        RoutingNotifications() = default;

        // Each simulator owns its in-flight operations, including when a meeting callback copies it.
        RoutingNotifications(const RoutingNotifications &) noexcept
        {
        }

        RoutingNotifications &operator=(const RoutingNotifications &) = delete;
    };

    bool NeedsRoutingRollback(const MatrixClass *operators, size_t count, const CompiledKraus *compiled = nullptr) const
    {
        // The lower bound on operator weight assumes the routed state still has a nonzero norm. Cuts can
        // discard its last component, and callbacks can change the state or its limits while routing.
        return impl.limitSize || impl.limitEntanglement || impl.schmidtValuesDiscarded ||
               !impl.CanReuseCanonicalGrams() || meetingPositionCallback || bondDimensionCallback ||
               bondDimensionSummaryCallback ||
               (compiled ? compiled->MPSPlan().mayLeaveNothing : MPSSimulatorImpl::MayLeaveNothing(operators, count));
    }

    // A refused operation must hide its tentative swaps and cuts from observers. Queue their historical
    // payloads until the outer operation commits. A nested refusal removes only its own events.
    template <class Operation>
    void WithRoutingRollback(Operation &&operation, IndexType site1, IndexType site2,
                             bool *operationCommitted = nullptr, IndexType site3 = -1)
    {
        // A meeting callback can change any site. The three-site algorithm can also sweep outside its route.
        const bool local = site3 < 0 && !meetingPositionCallback;
        const size_t first = local ? static_cast<size_t>(std::min(site1, site2)) : 0;
        const size_t end = local ? static_cast<size_t>(std::max(site1, site2)) + 1 : qubitsMap.size();
        MPSSimulatorImpl::SavedRange<IndexType> previousInverse(qubitsMapInv, first, end);
        // A callback can replace the chain with one of another size. Keep both full maps in that case.
        auto previousMap = local ? std::vector<IndexType>{} : qubitsMap;
        std::optional<detail::RoutedCuts> cuts;
        // Even a contiguous triple can roll back after a split, for
        // example while collecting the final bond notification.
        if (impl.cutObserver)
            cuts.emplace(impl.cutObserver);
        const bool nested = routingNotifications.active;
        const size_t firstEvent = routingNotifications.events.size();
        routingNotifications.active = true;
        try
        {
            impl.WithRollback(
                [&]() {
                    operation();
                    // Include the gate's final payload before any replayed callback can change the chain.
                    if (bondDimensionCallback || bondDimensionSummaryCallback)
                        NotifyBondDimensions();
                },
                first, end);
        }
        catch (...)
        {
            routingNotifications.events.resize(firstEvent);
            routingNotifications.active = nested;
            previousInverse.Restore(qubitsMapInv);
            if (local)
                for (size_t site = first; site < end; ++site)
                    qubitsMap[qubitsMapInv[site]] = static_cast<IndexType>(site);
            else
                qubitsMap.swap(previousMap);
            throw;
        }
        routingNotifications.active = nested;
        if (operationCommitted)
            *operationCommitted = true;
        // Detach the committed events before callbacks can start another routing operation.
        std::vector<BondNotification> committed;
        if (!nested)
            committed.swap(routingNotifications.events);
        if (cuts)
            cuts->Commit();
        std::vector<IndexType> dimensions;
        for (auto &event : committed)
        {
            if (event.changedBond < 0)
                dimensions.swap(event.dimensions);
            else
                dimensions[event.changedBond] = event.dimension;
            if (bondDimensionCallback)
                bondDimensionCallback(dimensions);
            if (bondDimensionSummaryCallback)
                bondDimensionSummaryCallback(event.maximum);
        }
    }

    // Swaps two logical qubits that are apart until they are neighbours on the chain.
    void BringTwoQubitsTogether(IndexType qubit1, IndexType qubit2)
    {
        if (meetingPositionCallback) // an external lookahead optimizer supplies the meeting position
            SwapQubitsToPosition(qubit1, qubit2, meetingPositionCallback(impl.getBondDimensions()));
        else if (useOptimalMeetingPosition) // the actual bond dimensions, for the immediate cost
            SwapQubitsToPosition(qubit1, qubit2, FindBestMeetingPositionLocal(qubit1, qubit2));
        else
            SwapQubits(qubit1, qubit2); // the heuristic
        assert(abs(qubitsMap[qubit1] - qubitsMap[qubit2]) == 1);
    }

    bool TryTripleTrain(const MatrixClass &matrix, IndexType a, IndexType b, IndexType c)
    {
        if (pairRoutingMode != 2 || !impl.limitSize || !useOptimalMeetingPosition || getThreeQubitCutOrder() ||
            meetingPositionCallback || bondDimensionCallback || bondDimensionSummaryCallback ||
            size_t(nextPairA) >= qubitsMap.size() || size_t(nextPairB) >= qubitsMap.size() ||
            (impl.limitEntanglement && impl.singularValueThreshold > 0.))
            return false;
        const std::array<IndexType, 3> sites{qubitsMap[a], qubitsMap[b], qubitsMap[c]};
        const auto bond = [&](IndexType i) -> double {
            return i < 0 || i + 1 >= static_cast<IndexType>(qubitsMap.size()) ? 1. : double(impl.getBondDimension(i));
        };
        const double cap = double(impl.chi);
        // Moving an unentangled endpoint is cheap. On the CPU the extra
        // train sweep pays for itself primarily by avoiding lossy swaps.
        // When the train fits, also consider the next forced join.
        double peak = 1.;
        const auto bounds = std::minmax_element(sites.begin(), sites.end());
        for (IndexType i = *bounds.first; i < *bounds.second; ++i)
            peak = std::max(peak, bond(i));
        if (peak == 1.)
            return false;
        const bool trainFits = 2. * peak <= cap;
        if (detail::EstimateTriplePlacement(bond, sites, qubitsMap[nextPairA], qubitsMap[nextPairB], 2, cap, true,
                                            trainFits) != detail::TriplePlacement::Preserve)
            return false;
        // A basis permutation on rank-two cuts costs less to gather
        // than to sweep. The next join bound can be pessimistic here.
        // Keep the existing protection when the current cap binds.
        if (trainFits && peak == 2. && ((matrix.array() == 0.) || (matrix.array() == 1.)).all())
            return false;
        ChainOperator train;
        if (!MakeTripleTrain(matrix, sites, train))
            return false;
        impl.ApplyChainOperator(train);
        return true;
    }

    // The median physical site stays fixed. Only the two outer sites move,
    // along disjoint paths, until they flank it; callbacks observe each swap.
    void BringThreeQubitsTogether(IndexType q1, IndexType q2, IndexType q3)
    {
        std::array<IndexType, 3> logical{q1, q2, q3};
        std::sort(logical.begin(), logical.end(),
                  [this](IndexType a, IndexType b) { return qubitsMap[a] < qubitsMap[b]; });
        const IndexType middle = qubitsMap[logical[1]];
        bool firstSwap = true;
        for (int side : {0, 2})
        {
            const IndexType moving = logical[side];
            const IndexType step = side == 0 ? 1 : -1;
            const IndexType destination = middle - step;
            while (qubitsMap[moving] != destination)
            {
                const IndexType from = qubitsMap[moving], to = from + step;
                SwapAdjacentSites(from, to, firstSwap);
            }
        }
    }

    void ExchangeQubitPositions(IndexType qubit1, IndexType qubit2)
    {
        const IndexType real1 = qubitsMap[qubit1];
        const IndexType real2 = qubitsMap[qubit2];

        qubitsMap[qubit1] = real2;
        qubitsMap[qubit2] = real1;
        qubitsMapInv[real1] = qubit2;
        qubitsMapInv[real2] = qubit1;
    }

    void SwapAdjacentSites(IndexType first, IndexType second, bool &firstSwap)
    {
        const bool swept = impl.ApplyRoutingSwap(swapGate, first, second);
        ExchangeQubitPositions(qubitsMapInv[first], qubitsMapInv[second]);
        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions(firstSwap || swept ? -1 : std::min(first, second));
        firstSwap = false;
    }

    // Validates the complete set before either qubit map is read (as MPOSimulator does).
    void ValidateQubitSet(const std::set<IndexType> &qubits) const
    {
        for (const IndexType qubit : qubits)
            if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
                throw std::invalid_argument("Qubit index out of bounds");
    }

    void SwapQubits(IndexType qubit1, IndexType qubit2, bool forceSwapDown = false)
    {
        // if the qubits are not adjacent, apply swap gates until they are
        // don't forget to update the qubitsMap
        IndexType realq1 = qubitsMap[qubit1];
        IndexType realq2 = qubitsMap[qubit2];
        if (realq1 > realq2)
        {
            std::swap(realq1, realq2);
            std::swap(qubit1, qubit2);
        }

        if (realq2 - realq1 <= 1)
            return;

        // const bool swapDown =
        //	realq1 + realq2 <= static_cast<IndexType>(qubitsMap.size()) - 1;

        if (!forceSwapDown)
        {
            const IndexType mid = (qubitsMap.size() - 1) >> 1;
            if (realq1 < mid && realq2 > mid) // is the middle between the two qubits?
            {
                const IndexType mappedMid = qubitsMapInv[mid];
                SwapQubits(qubit1, mappedMid); // this brings qubit1 near the middle
                realq1 = qubitsMap[qubit1];
                // the other qubit is above the middle, so it won't be affected by the swap
                // the code that follows will bring qubit2 in the middle
            } // otherwise the qubit that's near an end of the chain will be moved towards the other qubit
        }

        // this is just a heuristic, better solutions that minimize the number of swaps would be possible
        const bool swapDown = forceSwapDown ? true : static_cast<IndexType>(qubitsMap.size()) - realq2 <= realq1;

        const IndexType targetQubitReal = swapDown ? realq1 + 1 : realq2 - 1;
        IndexType movingQubitReal = swapDown ? realq2 : realq1;
        bool firstSwap = true;
        do
        {
            const IndexType toQubitReal = movingQubitReal + (swapDown ? -1 : 1);
            SwapAdjacentSites(movingQubitReal, toQubitReal, firstSwap);
            movingQubitReal = toQubitReal;
        } while (movingQubitReal != targetQubitReal);

        assert(abs(qubitsMap[qubit1] - qubitsMap[qubit2]) == 1);
        /*
        if (abs(qubitsMap[qubit1] - qubitsMap[qubit2]) != 1)
        {
            std::cerr << "Error: qubits not adjacent after SwapQubits" << std::endl;
            exit(1);
        }
        */
    }

    // Swap two logical qubits so they meet at a specified bond position.
    // meetPosition is the bond index (in real/chain coordinates) where
    // the two qubits will end up adjacent: one at meetPosition, the other
    // at meetPosition+1.
    void SwapQubitsToPosition(IndexType qubit1, IndexType qubit2, IndexType meetPosition)
    {
        IndexType realq1 = qubitsMap[qubit1];
        IndexType realq2 = qubitsMap[qubit2];
        if (realq1 > realq2)
        {
            std::swap(realq1, realq2);
            std::swap(qubit1, qubit2);
        }

        if (realq2 - realq1 <= 1)
            return;

        // just in case some invalid meeting position is given, fallback to the heuristic
        if (meetPosition < realq1 || meetPosition >= realq2)
        {
            if (useOptimalMeetingPosition)
                meetPosition = FindBestMeetingPositionLocal(qubit1, qubit2);
            else
            {
                SwapQubits(qubit1, qubit2);
                return;
            }
        }

        /*
        if (meetPosition < realq1 || meetPosition >= realq2)
        {
            std::cerr << "Error: invalid meeting position in SwapQubitsToPosition" << std::endl;
            exit(1);
        }
        */

        // A callback may request local routing by returning -1.
        assert(meetPosition >= realq1 && meetPosition < realq2);

        bool firstSwap = true;
        // Move lower qubit (qubit1) rightward from realq1 to meetPosition
        {
            IndexType movingReal = realq1;
            while (movingReal < meetPosition)
            {
                const IndexType toReal = movingReal + 1;
                SwapAdjacentSites(movingReal, toReal, firstSwap);
                movingReal = toReal;
            }
        }

        // Move upper qubit (qubit2) leftward from realq2 to meetPosition+1
        {
            IndexType movingReal = realq2;
            while (movingReal > meetPosition + 1)
            {
                const IndexType toReal = movingReal - 1;
                SwapAdjacentSites(toReal, movingReal, firstSwap);
                movingReal = toReal;
            }
        }

        assert(abs(qubitsMap[qubit1] - qubitsMap[qubit2]) == 1);
        /*
        if (abs(qubitsMap[qubit1] - qubitsMap[qubit2]) != 1)
        {
            std::cerr << "Error: qubits not adjacent after SwapQubits" << std::endl;
            exit(1);
        }
        */
    }

    // Cut-preserving, outer-bond-aware local meeting position heuristic:
    // avoids dragging a heavily entangled endpoint cluster across a smaller
    // cut bond and breaks ties using the immediate outer SVD bond context.
    IndexType FindBestMeetingPositionLocal(IndexType logicalQ1, IndexType logicalQ2) const
    {
        IndexType realq1 = qubitsMap[logicalQ1];
        IndexType realq2 = qubitsMap[logicalQ2];
        if (realq1 > realq2)
            std::swap(realq1, realq2);

        const IndexType span = realq2 - realq1;
        if (span <= 1)
            return realq1;
        if (!pairRoutingMode)
        {
            IndexType best = realq1;
            for (IndexType i = realq1 + 1; i < realq2; ++i)
                if (impl.getBondDimension(i) < impl.getBondDimension(best))
                    best = i;
            return best;
        }

        const auto bond = [&](IndexType i) -> double {
            return i < 0 || i + 1 >= static_cast<IndexType>(qubitsMap.size()) ? 1. : double(impl.getBondDimension(i));
        };
        const bool hint = pairRoutingMode == 2 && size_t(nextPairA) < qubitsMap.size() &&
                          size_t(nextPairB) < qubitsMap.size() && !detail::CheapRoutingSite(impl.gammas[realq1 + 1]) &&
                          !detail::CheapRoutingSite(impl.gammas[realq2 - 1]);
        return detail::EstimateMeetingPosition(
            bond, realq1, realq2, 2,
            pairRoutingMode == 2 && impl.limitSize ? double(impl.chi) : std::numeric_limits<double>::infinity(),
            hint ? qubitsMap[nextPairA] : IndexType(-1), hint ? qubitsMap[nextPairB] : IndexType(-1),
            [&](IndexType i) { return detail::ProductRoutingSite(impl.gammas[i], 2); });
    }

    MPSSimulatorImpl impl;
    std::vector<IndexType> qubitsMap;
    std::vector<IndexType> qubitsMapInv;
    QC::Gates::SwapGate<MatrixClass> swapGate;

    bool useOptimalMeetingPosition = true;
    int pairRoutingMode = 0;
    IndexType nextPairA = -1, nextPairB = -1;

    MeetingPositionCallback meetingPositionCallback;

    void NotifyBondDimensions(IndexType changedBond = -1)
    {
        if (routingNotifications.active)
        {
            // Either callback may be installed during replay. Keep the first snapshot of each route and
            // subsequent local changes so a summary observer need not store the whole chain for every swap.
            BondNotification event{{}, changedBond, 0, impl.getMaxBondDimension()};
            if (changedBond < 0)
                event.dimensions = impl.getBondDimensions();
            else
                event.dimension = impl.getBondDimension(changedBond);
            routingNotifications.events.push_back(std::move(event));
            return;
        }
        if (bondDimensionCallback)
            bondDimensionCallback(impl.getBondDimensions());
        if (bondDimensionSummaryCallback)
            bondDimensionSummaryCallback(impl.getMaxBondDimension());
    }

    BondDimensionCallback bondDimensionCallback;
    BondDimensionSummaryCallback bondDimensionSummaryCallback;
    RoutingNotifications routingNotifications;

    std::shared_ptr<MPSSimulatorStateInterface> savedState;
};

} // namespace TensorNetworks

} // namespace QC
