#pragma once

#include "MPOSimulatorImpl.h"
#include "TensorFactors.h"
#include "TensorRouting.h"

#include <algorithm>
#include <functional>
#include <iterator>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace QC
{

namespace TensorNetworks
{
class MPOSimulatorState : public MPOSimulatorBaseState
{
  public:
    MPOSimulatorState() = default;

    MPOSimulatorState(const MPOSimulatorState &) = default;
    MPOSimulatorState(MPOSimulatorState &&) = default;

    MPOSimulatorState &operator=(const MPOSimulatorState &) = default;
    MPOSimulatorState &operator=(MPOSimulatorState &&) = default;

    std::vector<MPOSimulatorInterface::IndexType> qubitsMap;
    std::vector<MPOSimulatorInterface::IndexType> qubitsMapInv;
};

// Decorator over MPOSimulatorImpl that allows two qubit gates to be applied on
// non adjacent qubits: it keeps a logical -> physical qubit mapping and inserts
// swap gates to bring the involved qubits together before applying the gate.
// This mirrors the MPSSimulator decorator over MPSSimulatorImpl.
class MPOSimulator : public MPOSimulatorInterface,
                     public StructuredGateOperations<MPOSimulator, MPOSimulatorInterface::MatrixClass>
{
  public:
    // Callback signature: (bondDims) -> meetPosition
    using MeetingPositionCallback = std::function<IndexType(const std::vector<IndexType> &)>;

    using BondDimensionCallback = std::function<void(const std::vector<IndexType> &)>;
    using BondDimensionSummaryCallback = std::function<void(IndexType)>;

    MPOSimulator() = delete;

    MPOSimulator(size_t N, unsigned int addseed = 0) : impl(N, addseed)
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
        impl.setToBasisState(State);
        InitQubitsMap();
    }

    void setToBasisState(const std::vector<bool> &State) override
    {
        impl.setToBasisState(State);
        InitQubitsMap();
    }

    void setToMixtureOfBasisStates(const std::vector<std::pair<size_t, double>> &mixture) override
    {
        impl.setToMixtureOfBasisStates(mixture);
        InitQubitsMap();
    }

    void setToMixtureOfBasisStates(const std::vector<std::pair<std::vector<bool>, double>> &mixture) override
    {
        impl.setToMixtureOfBasisStates(mixture);
        InitQubitsMap();
    }

    void SetInitialQubitsMap(const std::vector<long long int> &initialMap)
    {
        const size_t nrQubits = getNrQubits();
        if (initialMap.size() != nrQubits)
            throw std::invalid_argument("Initial qubit-map size must match the number of qubits");

        std::vector<IndexType> newQubitsMap(nrQubits);
        std::vector<IndexType> newQubitsMapInv(nrQubits);
        std::vector<bool> seenPhysical(nrQubits, false);
        for (size_t logical = 0; logical < nrQubits; ++logical)
        {
            const long long int physical = initialMap[logical];
            if (physical < 0 || static_cast<unsigned long long>(physical) >= nrQubits ||
                seenPhysical[static_cast<size_t>(physical)])
                throw std::invalid_argument("Initial qubit map must be a permutation");

            seenPhysical[static_cast<size_t>(physical)] = true;
            newQubitsMap[logical] = static_cast<IndexType>(physical);
            newQubitsMapInv[static_cast<size_t>(physical)] = static_cast<IndexType>(logical);
        }

        qubitsMap.swap(newQubitsMap);
        qubitsMapInv.swap(newQubitsMapInv);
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

    void setCutObserver(TensorCutObserver observer)
    {
        impl.setCutObserver(std::move(observer));
    }

    // 0 preserves the original right-first split, 1 starts at the left bond,
    // 2 at the right bond, 3 selects the sweep retaining more operator weight.
    bool setThreeQubitCutOrder(int order)
    {
        return impl.setThreeQubitCutOrder(order);
    }

    int getThreeQubitCutOrder() const
    {
        return impl.getThreeQubitCutOrder();
    }

    void setOptimizeThreeQubitCuts(bool enable)
    {
        impl.setOptimizeThreeQubitCuts(enable);
    }

    bool getOptimizeThreeQubitCuts() const
    {
        return impl.getOptimizeThreeQubitCuts();
    }

    // Opt in before evolution to retain weak computed directions. Explicit compression limits still apply.
    void setKeepNonzeroSingularValues(bool enable)
    {
        impl.setKeepNonzeroSingularValues(enable);
    }

    bool getKeepNonzeroSingularValues() const
    {
        return impl.getKeepNonzeroSingularValues();
    }

    void SetMultithreading(bool enable = true) override
    {
        impl.SetMultithreading(enable);
    }

    bool GetMultithreading() const override
    {
        return impl.GetMultithreading();
    }

    bool setKrausCompletenessCheck(KrausCompletenessCheck mode) override
    {
        return impl.setKrausCompletenessCheck(mode);
    }

    KrausCompletenessCheck getKrausCompletenessCheck() const override
    {
        return impl.getKrausCompletenessCheck();
    }

    void setRestoreTraceAfterTruncation(bool enable) override
    {
        impl.setRestoreTraceAfterTruncation(enable);
    }

    bool getRestoreTraceAfterTruncation() const override
    {
        return impl.getRestoreTraceAfterTruncation();
    }

    void setHermitizeAfterTruncation(bool enable) override
    {
        impl.setHermitizeAfterTruncation(enable);
    }

    bool getHermitizeAfterTruncation() const override
    {
        return impl.getHermitizeAfterTruncation();
    }

    void Trim() override
    {
        impl.Trim();
    }

    void ReCanonicalize() override
    {
        impl.ReCanonicalize();
    }

    void RestoreTrace() override
    {
        impl.RestoreTrace();
    }

    void Hermitize() override
    {
        impl.Hermitize();
    }

    MatrixClass getDensityMatrix() const override
    {
        return RemapPhysicalDensityMatrix(impl.getDensityMatrix());
    }

    MatrixClass getUnnormalizedDensityMatrix() const override
    {
        return RemapPhysicalDensityMatrix(impl.getUnnormalizedDensityMatrix());
    }

    void print() const override
    {
        impl.print();

        std::cout << "Qubits map: ";
        for (int q = 0; q < static_cast<int>(qubitsMap.size()); ++q)
            std::cout << q << "->" << qubitsMap[q] << " ";
        std::cout << std::endl;
    }

    // remap the logical Pauli string into the physical (impl) qubit ordering, then delegate
    std::complex<double> ExpectationValue(const std::string &pauliString) const override
    {
        return impl.ExpectationValue(MapPauliString(pauliString));
    }

    std::vector<std::complex<double>> ExpectationValues(const std::vector<std::string> &paulis,
                                                        bool normalized = true) const
    {
        std::vector<std::string> mapped;
        mapped.reserve(paulis.size());
        for (const auto &pauli : paulis)
            mapped.push_back(MapPauliString(pauli));
        return impl.ExpectationValues(mapped, normalized);
    }

    std::complex<double> UnnormalizedExpectationValue(const std::string &pauliString) const override
    {
        return impl.UnnormalizedExpectationValue(MapPauliString(pauliString));
    }

    void ApplyGate(const Gates::AppliedGate<MatrixClass> &gate) override
    {
        if (const auto *compact = gate.getStructuredGate())
            ApplyStructuredGate(*compact);
        else if (gate.getQubitsNumber() <= 2)
            ApplyOperator(gate);
        else
            ApplyGate(gate, gate.getQubit1(), gate.getQubit2(), gate.getQubit3());
    }

    // A compact gate on logical qubits; also what ApplyMCX, ApplyMCZ, ApplyMCP, ApplyMCRX/Y/Z,
    // ApplyMCU, ApplyMultiControlledGate, ApplyDiagonalGate and the multiplexed rotations call.
    // A multi-controlled one-qubit operator is applied where its qubits are, for any number of
    // controls: no routing, no ancillas. A diagonal or multiplexed gate on at most three qubits
    // is expanded to its matrix and routed as a local operator; on more qubits it is applied
    // where its qubits are as well, as the chain operator of its table.
    void ApplyStructuredGate(const Gates::StructuredGate &gate)
    {
        gate.Validate(impl.getNrQubits());
        if (gate.kind == Gates::StructuredGate::Kind::Controlled && gate.Arity() <= 3 &&
            InactiveControl(gate, [this](size_t q) {
                const int slice = impl.ProjectedSlice(impl.gammas[qubitsMap[q]]);
                return slice < 0 ? -1 : slice / 3;
            }))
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
            impl.ApplyWideTable(gate, [this](size_t qubit) { return qubitsMap[qubit]; });
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            return;
        }
        const auto qubits = gate.OrderedQubits();
        if (qubits.empty())
        {
            // A table of one entry is a scalar: rho is multiplied by its squared modulus.
            ApplyOperator(
                Gates::AppliedGate<MatrixClass>(MatrixClass(gate.diagonal[0] * MatrixClass::Identity(2, 2)), 0));
            return;
        }
        ApplyGate(Gates::AppliedGate<MatrixClass>(gate.DenseMatrix<MatrixClass>(3), qubits[0],
                                                  qubits.size() > 1 ? qubits[1] : 0,
                                                  qubits.size() > 2 ? qubits[2] : 0));
    }

    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        if (gate.getQubitsNumber() == 1)
        {
            ValidateLogicalQubit(qubit);
            impl.ApplyGate(gate, qubitsMap[qubit]);
            return;
        }
        ApplyOperator(gate, qubit, controllingQubit1);
    }

    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1,
                   IndexType controllingQubit2) override
    {
        if (gate.getQubitsNumber() == 3)
        {
            ThreeSite::Validate(gate.getRawOperatorMatrix(), static_cast<IndexType>(impl.getNrQubits()), qubit,
                                controllingQubit1, controllingQubit2);
            if (TryFactoredOperator(gate, qubit, controllingQubit1, false, controllingQubit2) ||
                TryRestrictedGate(gate.getRawOperatorMatrix(), qubit, controllingQubit1, controllingQubit2) ||
                (!meetingPositionCallback && !bondDimensionCallback && !bondDimensionSummaryCallback &&
                 impl.TryCorrelatedPhase(gate.getRawOperatorMatrix(), {qubitsMap[qubit], qubitsMap[controllingQubit1],
                                                                       qubitsMap[controllingQubit2]})) ||
                TryTripleTrain(gate.getRawOperatorMatrix(), qubit, controllingQubit1, controllingQubit2))
                return;
            BringThreeQubitsTogether(qubit, controllingQubit1, controllingQubit2);
            impl.ApplyGate(gate, qubitsMap[qubit], qubitsMap[controllingQubit1], qubitsMap[controllingQubit2]);
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            return;
        }
        ApplyGate(gate, qubit, controllingQubit1);
    }

    void ApplyGates(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) override
    {
        for (size_t i = 0; i < gates.size(); ++i)
            detail::ApplyBatchGate(gates, i, qubitsMap,
                                   pairRoutingMode == 2 && useOptimalMeetingPosition && !meetingPositionCallback &&
                                       !bondDimensionCallback && !bondDimensionSummaryCallback,
                                   nextPairA, nextPairB, [this](const auto &gate) { ApplyGate(gate); });
    }

    void ApplyOperator(const Gates::AppliedGate<MatrixClass> &op) override
    {
        if (const auto *compact = op.getStructuredGate())
        {
            ApplyStructuredGate(*compact);
            return;
        }
        const size_t qubitsNumber = op.getQubitsNumber();
        if (qubitsNumber == 3)
        {
            ApplyOperator(op, CheckedAppliedQubit(op.getQubit1()), CheckedAppliedQubit(op.getQubit2()),
                          CheckedAppliedQubit(op.getQubit3()));
            return;
        }
        ValidateOperator(op, qubitsNumber);
        const IndexType qubit = CheckedAppliedQubit(op.getQubit1());
        const IndexType controllingQubit1 = qubitsNumber > 1 ? CheckedAppliedQubit(op.getQubit2()) : 0;

        ApplyValidatedOperator(op, qubit, controllingQubit1, qubitsNumber);
    }

    void ApplyOperator(const GateClass &op, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t qubitsNumber = ValidateOperator(op);
        ApplyValidatedOperator(op, qubit, controllingQubit1, qubitsNumber);
    }

    void ApplyOperators(const std::vector<Gates::AppliedGate<MatrixClass>> &ops) override
    {
        for (const auto &op : ops)
            ApplyOperator(op);
    }

    void ApplyOperator(const GateClass &op, IndexType qubit, IndexType controllingQubit1,
                       IndexType controllingQubit2) override
    {
        ApplyGate(op, qubit, controllingQubit1, controllingQubit2);
    }

    void ApplyOperatorAndNormalize(const Gates::AppliedGate<MatrixClass> &op) override
    {
        const size_t qubitsNumber = op.getQubitsNumber();
        if (qubitsNumber == 3)
        {
            ApplyOperatorAndNormalize(op, CheckedAppliedQubit(op.getQubit1()), CheckedAppliedQubit(op.getQubit2()),
                                      CheckedAppliedQubit(op.getQubit3()));
            return;
        }
        ValidateOperator(op, qubitsNumber);
        const IndexType qubit = CheckedAppliedQubit(op.getQubit1());
        const IndexType controllingQubit1 = qubitsNumber > 1 ? CheckedAppliedQubit(op.getQubit2()) : 0;

        ApplyValidatedOperatorAndNormalize(op, qubit, controllingQubit1, qubitsNumber);
    }

    void ApplyOperatorAndNormalize(const GateClass &op, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t qubitsNumber = ValidateOperator(op);
        ApplyValidatedOperatorAndNormalize(op, qubit, controllingQubit1, qubitsNumber);
    }

    void ApplyOperatorAndNormalize(const GateClass &op, IndexType qubit, IndexType controllingQubit1,
                                   IndexType controllingQubit2) override
    {
        if (op.getQubitsNumber() != 3)
        {
            ApplyOperatorAndNormalize(op, qubit, controllingQubit1);
            return;
        }
        const auto &matrix = op.getRawOperatorMatrix();
        ThreeSite::Validate(matrix, static_cast<IndexType>(impl.getNrQubits()), qubit, controllingQubit1,
                            controllingQubit2);
        if (TryFactoredOperator(op, qubit, controllingQubit1, true, controllingQubit2))
            return;
        const IndexType first =
            std::min({qubitsMap[qubit], qubitsMap[controllingQubit1], qubitsMap[controllingQubit2]});
        const IndexType last = std::max({qubitsMap[qubit], qubitsMap[controllingQubit1], qubitsMap[controllingQubit2]});
        if (last - first > 2)
            WithRoutingRollback([&]() {
                BringThreeQubitsTogether(qubit, controllingQubit1, controllingQubit2);
                impl.ApplyAndNormalizeWithoutBackup(matrix, 3, qubitsMap[qubit], qubitsMap[controllingQubit1],
                                                    qubitsMap[controllingQubit2]);
            });
        else
            impl.ApplyOperatorAndNormalize(op, qubitsMap[qubit], qubitsMap[controllingQubit1],
                                           qubitsMap[controllingQubit2]);
        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions();
    }

    void ApplyKrausOperators(const std::vector<Gates::AppliedGate<MatrixClass>> &ops) override
    {
        if (ops.empty())
            return;

        const size_t qubitsNumber = ValidateOperator(ops.front());
        const size_t rawQubit = ops.front().getQubit1();
        const size_t rawControllingQubit1 = ops.front().getQubit2();
        for (const auto &op : ops)
        {
            if (ValidateOperator(op) != qubitsNumber)
                throw std::invalid_argument("All Kraus operators need to have the same number of qubits");
            if (op.getQubit1() != rawQubit || (qubitsNumber > 1 && op.getQubit2() != rawControllingQubit1))
                throw std::invalid_argument("All Kraus operators need to act on the same qubits");
        }

        const IndexType qubit = CheckedAppliedQubit(rawQubit);
        const IndexType controllingQubit1 = qubitsNumber > 1 ? CheckedAppliedQubit(rawControllingQubit1) : 0;
        ApplyKrausOperatorsImpl(ops, qubit, controllingQubit1);
    }

    void ApplyKrausOperators(const std::vector<MatrixClass> &ops, IndexType qubit,
                             IndexType controllingQubit1 = 0) override
    {
        ApplyKrausOperatorsImpl(ops, qubit, controllingQubit1);
    }

    // A linear map on the operator space of one or two qubits, as a superoperator: see
    // MPOSimulatorImpl::ApplySuperoperator. Two qubits that are not neighbours are brought together first, as
    // for a two-qubit gate.
    void ApplySuperoperator(const MatrixClass &superoperator, IndexType qubit, IndexType controllingQubit1 = 0)
    {
        const size_t qubitsNumber = superoperator.rows() == 4 ? 1 : superoperator.rows() == 16 ? 2 : 0;
        if (!qubitsNumber || superoperator.cols() != superoperator.rows() || !superoperator.allFinite())
            throw std::invalid_argument("A superoperator must be a finite 4x4 or 16x16 matrix");
        ValidateOperatorQubits(qubitsNumber, qubit, controllingQubit1);

        bool swap = false;
        if (MPOSimulatorImpl::IsScalarPermutation(superoperator, swap, qubitsNumber == 2))
        {
            impl.ApplyScalarFactor({superoperator(0, 0), 0}, qubitsMap[qubit]);
            if (swap)
                ExchangeQubitPositions(qubit, controllingQubit1);
        }
        else if (qubitsNumber != 2 || !TryLocalMap(superoperator, qubit, controllingQubit1))
        {
            const bool balance = MPOSimulatorImpl::NeedsMapScaling(superoperator);
            const auto apply = [&]() {
                const auto [first, second] = RouteOperatorQubits(qubit, controllingQubit1, qubitsNumber);
                impl.ApplyValidatedSuperoperator(superoperator, first, second, balance);
            };
            if (balance && qubitsNumber == 2 && std::abs(qubitsMap[qubit] - qubitsMap[controllingQubit1]) > 1)
                WithRoutingRollback(apply);
            else
                apply();
        }
        if ((bondDimensionCallback || bondDimensionSummaryCallback) && qubitsNumber > 1)
            NotifyBondDimensions();
    }

    bool MeasureQubit(IndexType qubit) override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");

        const bool result = impl.MeasureQubit(qubitsMap[qubit]);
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

    // Automatic uses the same physical-subset rule for scalar and batched
    // noncollapsing measurements. Pin a mode to fix the draw order.
    bool setSamplingMode(SamplingMode mode)
    {
        return impl.setSamplingMode(mode);
    }

    SamplingMode getSamplingMode() const
    {
        return impl.getSamplingMode();
    }

    double getLastSamplingExcursion() const
    {
        return impl.getLastSamplingExcursion();
    }

    // True forces one draw per distinct requested physical site, false
    // restores the historical dense stream through the last requested site.
    void setSparseSampling(bool enable)
    {
        impl.setSparseSampling(enable);
    }

    bool getSparseSampling() const
    {
        return impl.getSparseSampling();
    }

    // Joint noncollapsing shots. Bit i represents logical qubits[i], including repeated indices.
    std::unordered_map<size_t, size_t> SampleCounts(const std::vector<size_t> &qubits, size_t shots)
    {
        return SampleCountsImpl<size_t>(qubits, shots);
    }

    std::unordered_map<std::vector<bool>, size_t> SampleCountsMany(const std::vector<size_t> &qubits, size_t shots)
    {
        return SampleCountsImpl<std::vector<bool>>(qubits, shots);
    }

    std::unordered_map<IndexType, bool> MeasureNoCollapse() override
    {
        const auto measuredQubits = impl.MeasureNoCollapse();

        std::unordered_map<IndexType, bool> res;
        for (const auto &[qubit, val] : measuredQubits)
            res[qubitsMapInv[qubit]] = val;

        return res;
    }

    std::unordered_map<IndexType, bool> MeasureNoCollapse(const std::set<IndexType> &qubits) override
    {
        if (qubits.empty())
            return {};
        ValidateQubitSet(qubits);

        std::set<IndexType> mappedQubits;
        for (const auto qubit : qubits)
            mappedQubits.insert(qubitsMap[qubit]);

        const auto measuredQubits = impl.MeasureNoCollapse(mappedQubits);

        std::unordered_map<IndexType, bool> res;
        for (const auto &[qubit, val] : measuredQubits)
            res[qubitsMapInv[qubit]] = val;

        return res;
    }

    // moves the given qubits at the beginning of the chain (helps with sampling a subset of qubits faster)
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

            assert(std::abs(movingQubitReal - toQubitReal) == 1);

            impl.ApplyGate(swapGate, movingQubitReal, toQubitReal);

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

    double GetProbability(IndexType qubit, bool zeroVal = true) const override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");

        return impl.GetProbability(qubitsMap.at(qubit), zeroVal);
    }

    std::complex<double> getBasisStateMatrixElement(size_t row, size_t col) const override
    {
        const size_t nrQubits = getNrQubits();

        std::vector<bool> rowState(nrQubits, false);
        std::vector<bool> colState(nrQubits, false);

        for (size_t i = 0; i < nrQubits; ++i)
        {
            rowState[i] = (row & 1) == 1;
            row >>= 1;
        }

        for (size_t i = 0; i < nrQubits; ++i)
        {
            colState[i] = (col & 1) == 1;
            col >>= 1;
        }

        return getBasisStateMatrixElement(rowState, colState);
    }

    std::complex<double> getBasisStateMatrixElement(const std::vector<bool> &row,
                                                    const std::vector<bool> &col) const override
    {
        const size_t nrQubits = getNrQubits();

        std::vector<bool> rowState(nrQubits, false);
        std::vector<bool> colState(nrQubits, false);

        for (size_t q = 0; q < row.size(); ++q)
            rowState[qubitsMap.at(q)] = row[q];
        for (size_t q = 0; q < col.size(); ++q)
            colState[qubitsMap.at(q)] = col[q];

        return impl.getBasisStateMatrixElement(rowState, colState);
    }

    double getBasisStateProbability(size_t State) const override
    {
        std::vector<bool> physical(getNrQubits());
        for (size_t q = 0; State && q < physical.size(); ++q, State >>= 1)
            physical[qubitsMap[q]] = (State & 1) != 0;
        return impl.getBasisStateProbability(physical);
    }

    double getBasisStateProbability(const std::vector<bool> &State) const override
    {
        std::vector<bool> physical(getNrQubits());
        for (size_t q = 0; q < State.size(); ++q)
            physical[qubitsMap.at(q)] = State[q];
        return impl.getBasisStateProbability(physical);
    }

    std::complex<double> Trace() const override
    {
        return impl.Trace();
    }

    std::complex<double> TraceOfSquare() const override
    {
        return impl.TraceOfSquare();
    }

    double Purity() const override
    {
        return impl.Purity();
    }

    double HermiticityResidual() const override
    {
        return impl.HermiticityResidual();
    }

    bool IsHermitian(double eps = 1E-10) const override
    {
        return impl.IsHermitian(eps);
    }

    MatrixClass PartialTrace(const std::vector<IndexType> &keepQubits) const override
    {
        std::vector<IndexType> physicalKeep;
        physicalKeep.reserve(keepQubits.size());

        for (IndexType logical : keepQubits)
        {
            ValidateLogicalQubit(logical);
            physicalKeep.push_back(qubitsMap[logical]);
        }

        return impl.PartialTrace(physicalKeep);
    }

    std::complex<double> HilbertSchmidtOverlap(const MPOSimulatorInterface &other) const override
    {
        if (other.getNrQubits() != getNrQubits())
            throw std::invalid_argument("MPO register sizes do not match");
        if (const auto *decorated = dynamic_cast<const MPOSimulator *>(&other))
        {
            if (qubitsMap == decorated->qubitsMap)
                return impl.HilbertSchmidtOverlap(decorated->impl);
            if (decorated->TensorStorageSize() < TensorStorageSize())
            {
                const auto aligned = decorated->CopyWithQubitsMap(qubitsMap);
                return impl.HilbertSchmidtOverlap(aligned->impl);
            }
            const auto aligned = CopyWithQubitsMap(decorated->qubitsMap);
            return aligned->impl.HilbertSchmidtOverlap(decorated->impl);
        }
        if (const auto *physical = dynamic_cast<const MPOSimulatorBase *>(&other))
        {
            std::vector<IndexType> identity(getNrQubits());
            for (size_t q = 0; q < identity.size(); ++q)
                identity[q] = static_cast<IndexType>(q);
            if (qubitsMap == identity)
                return impl.HilbertSchmidtOverlap(*physical);
            const auto aligned = CopyWithQubitsMap(identity);
            return aligned->impl.HilbertSchmidtOverlap(*physical);
        }
        throw std::invalid_argument("MPO overlap requires compatible tensor chains");
    }

    double FidelityWithStatevector(const VectorClass &psi) const override
    {
        const size_t nrQubits = getNrQubits();
        const IndexType n = static_cast<IndexType>(nrQubits);
        const size_t dim = CheckedStatevectorDimension(nrQubits);
        if (psi.size() < 0 || static_cast<size_t>(psi.size()) != dim)
            throw std::invalid_argument("Statevector dimension does not match the register");

        bool identityMap = true;
        for (IndexType q = 0; q < n; ++q)
            if (qubitsMap[q] != q)
            {
                identityMap = false;
                break;
            }
        if (identityMap)
            return impl.FidelityWithStatevector(psi);

        auto mapBasisState = [&](IndexType state) {
            IndexType mapped = 0;
            for (IndexType q = 0; q < n; ++q)
            {
                if (state & 1)
                    mapped |= IndexType{1} << qubitsMap[q];
                state >>= 1;
            }
            return mapped;
        };
        // Keep sparse inputs sparse while converting logical indices to physical ones.
        // Dense inputs stop the scan early and use the usual vector contraction.
        auto nonzero = impl.CollectSparseStatevector(psi);
        if (nonzero.size() <= impl.sparseStatevectorLimit)
        {
            const auto tr = Trace();
            impl.RequireNormalizableTrace(tr);
            for (auto &entry : nonzero)
                entry.first = mapBasisState(entry.first);
            return impl.FidelityWithSparseStatevector(nonzero, tr);
        }

        VectorClass psiMapped(dim);
        for (IndexType s = 0; s < psi.size(); ++s)
            psiMapped(mapBasisState(s)) = psi(s);

        return impl.FidelityWithStatevector(psiMapped);
    }

    std::shared_ptr<MPOSimulatorStateInterface> getState() const override
    {
        auto baseState = std::dynamic_pointer_cast<MPOSimulatorBaseState>(impl.getState());
        if (!baseState)
            throw std::logic_error("MPO implementation returned an incompatible state type");

        auto state = std::make_shared<MPOSimulatorState>();
        state->gammas.swap(baseState->gammas);
        state->lambdas.swap(baseState->lambdas);
        state->scaleExponent = baseState->scaleExponent;
        state->qubitsMap = qubitsMap;
        state->qubitsMapInv = qubitsMapInv;
        return state;
    }

    void setState(const std::shared_ptr<MPOSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        const auto simState = std::dynamic_pointer_cast<const MPOSimulatorState>(state);
        if (!simState)
            throw std::invalid_argument("State is not compatible with MPOSimulator");
        ValidateStateStructure(*simState);

        // Complete every allocation before changing either the MPO or its logical mapping.
        auto implState = MakeImplStateCopy(*simState);
        auto newQubitsMap = simState->qubitsMap;
        auto newQubitsMapInv = simState->qubitsMapInv;
        std::shared_ptr<MPOSimulatorStateInterface> implStateInterface = implState;

        // The temporary has the exact base-state type expected by MPOSimulatorImpl.
        // Destructive restore avoids a second tensor copy while leaving the caller's
        // non-destructive state untouched.
        impl.setStateDestructive(implStateInterface);
        qubitsMap.swap(newQubitsMap);
        qubitsMapInv.swap(newQubitsMapInv);
    }

    void setStateDestructive(std::shared_ptr<MPOSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        auto simState = std::dynamic_pointer_cast<MPOSimulatorState>(state);
        if (!simState)
            throw std::invalid_argument("State is not compatible with MPOSimulator");
        ValidateStateStructure(*simState);

        // Allocate the exact base-state wrapper before moving anything out of the
        // caller's state. From this point onward only noexcept vector swaps occur.
        auto implState = std::make_shared<MPOSimulatorBaseState>();
        implState->gammas.swap(simState->gammas);
        implState->lambdas.swap(simState->lambdas);
        implState->scaleExponent = simState->scaleExponent;
        std::shared_ptr<MPOSimulatorStateInterface> implStateInterface = implState;

        try
        {
            impl.setStateDestructive(implStateInterface);
        }
        catch (...)
        {
            // A conforming implementation validates before mutation. Restore the source
            // as well so a rejected destructive restore has strong exception safety.
            simState->gammas.swap(implState->gammas);
            simState->lambdas.swap(implState->lambdas);
            throw;
        }

        qubitsMap.swap(simState->qubitsMap);
        qubitsMapInv.swap(simState->qubitsMapInv);
        // Preserve the previous destructive semantics for any outstanding aliases:
        // they observe the simulator state which was replaced.
        simState->gammas.swap(implState->gammas);
        simState->lambdas.swap(implState->lambdas);
        simState->scaleExponent = implState->scaleExponent;
        state.reset();
    }

    void SaveState()
    {
        // Own the snapshot whose canonical metadata we retain, including in subclasses.
        savedState = MPOSimulator::getState();
        savedCanonicalMetadata = impl.GetCanonicalMetadata();
    }

    void RestoreState()
    {
        setState(savedState);
        if (savedState)
            impl.RestoreCanonicalMetadata(savedCanonicalMetadata);
    }

    void RestoreStateDestructive()
    {
        // A C++ copy may share the private snapshot. Do not mutate its tensors
        // behind the other owner's saved canonical metadata.
        if (savedState && savedState.use_count() > 1)
        {
            RestoreState();
            savedState.reset();
            return;
        }
        const bool hadState = static_cast<bool>(savedState);
        setStateDestructive(savedState);
        if (hadState)
            impl.RestoreCanonicalMetadata(savedCanonicalMetadata);
    }

    std::unique_ptr<MPOSimulator> Clone() const
    {
        auto sim = std::make_unique<MPOSimulator>(getNrQubits());

        sim->qubitsMap = qubitsMap;
        sim->qubitsMapInv = qubitsMapInv;
        sim->impl.limitSize = impl.limitSize;
        sim->impl.limitEntanglement = impl.limitEntanglement;
        sim->impl.chi = impl.chi;
        sim->impl.singularValueThreshold = impl.singularValueThreshold;
        sim->impl.truncationMode = impl.truncationMode;
        sim->impl.setKeepNonzeroSingularValues(impl.getKeepNonzeroSingularValues());
        sim->impl.setThreeQubitCutOrder(impl.getThreeQubitCutOrder());
        sim->impl.cutObserver = impl.cutObserver;
        sim->impl.setSamplingMode(impl.getSamplingMode());
        sim->impl.krausCompletenessCheck = impl.krausCompletenessCheck;
        sim->impl.restoreTraceAfterTruncation = impl.restoreTraceAfterTruncation;
        sim->impl.hermitizeAfterTruncation = impl.hermitizeAfterTruncation;
        sim->impl.enableMultithreading = impl.enableMultithreading;
        sim->impl.lambdas = impl.lambdas;
        sim->impl.gammas = impl.gammas;
        sim->impl.scaleExponent = impl.scaleExponent;
        sim->impl.RestoreCanonicalMetadata(impl.GetCanonicalMetadata());
        sim->savedCanonicalMetadata = savedCanonicalMetadata;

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
            const auto state = std::dynamic_pointer_cast<const MPOSimulatorState>(savedState);
            if (!state)
                throw std::logic_error("Saved MPO state has an incompatible type");
            ValidateStateStructure(*state);

            auto stateClone = std::make_shared<MPOSimulatorState>();
            stateClone->gammas = state->gammas;
            stateClone->lambdas = state->lambdas;
            stateClone->scaleExponent = state->scaleExponent;
            stateClone->qubitsMap = state->qubitsMap;
            stateClone->qubitsMapInv = state->qubitsMapInv;
            sim->savedState = stateClone;
        }

        return sim;
    }

    // Continue the measurement stream from its current position. Clone()
    // and state-only checkpoints retain their existing seed semantics.
    std::unique_ptr<MPOSimulator> CloneWithRandomState() const
    {
        auto sim = Clone();
        sim->impl.rng = impl.rng;
        sim->impl.uniformZeroOne = impl.uniformZeroOne;
        return sim;
    }

    // Same notification boundaries as the full snapshot callback. Reports the
    // current maximum (not a historical maximum); callers may accumulate it.
    void SetBondDimensionSummaryCallback(BondDimensionSummaryCallback callback)
    {
        impl.EnableBondDimensionSummary(static_cast<bool>(callback));
        bondDimensionSummaryCallback = std::move(callback);
    }

    IndexType getMaxBondDimension() const
    {
        return impl.getMaxBondDimension();
    }

    std::vector<IndexType> getBondDimensions() const
    {
        return impl.getBondDimensions();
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
    // local optimizer. Pass nullptr to clear.
    void SetMeetingPositionCallback(MeetingPositionCallback callback)
    {
        meetingPositionCallback = std::move(callback);
    }

    // Set a callback that receives the current bond dimensions after an
    // operation that can change them. Routed normalized operations notify once
    // after commit; failed operations do not emit intermediate notifications.
    // Meeting-position callbacks are planning requests and may precede a failure.
    // Pass nullptr to clear.
    void SetBondDimensionCallback(BondDimensionCallback callback)
    {
        bondDimensionCallback = std::move(callback);
    }

  private:
    template <class Key>
    std::unordered_map<Key, size_t> SampleCountsImpl(const std::vector<size_t> &qubits, size_t shots)
    {
        // TensorSampleCounts validates the logical indices before invoking the
        // callback and packs in caller order, including repeated positions.
        return TensorSampleCounts<Key>(qubitsMap, qubits, shots, [&](size_t sites, const auto &emit) {
            std::vector<size_t> selected;
            // Strictly increasing logical indices are already distinct.
            // Dense requests can then bypass the physical sort entirely.
            if (impl.UseSparseSampling(1, sites) &&
                (impl.UseSparseSampling(qubits.size(), sites) ||
                 std::adjacent_find(qubits.begin(), qubits.end(), std::greater_equal<size_t>()) != qubits.end()))
            {
                selected.reserve(qubits.size());
                for (size_t q : qubits)
                    selected.push_back(static_cast<size_t>(qubitsMap[q]));
                std::sort(selected.begin(), selected.end());
                selected.erase(std::unique(selected.begin(), selected.end()), selected.end());
                if (!impl.UseSparseSampling(selected.size(), sites))
                    selected.clear();
            }
            const bool sparse = !selected.empty();
            std::vector<unsigned char> expanded(sparse ? sites : 0);
            impl.ForEachSample(sparse ? selected.size() : sites, shots, sparse ? selected.data() : nullptr,
                               [&](const auto &bits) {
                                   if (sparse)
                                       for (size_t i = 0; i < selected.size(); ++i)
                                           expanded[selected[i]] = bits[i];
                                   emit(sparse ? expanded : bits);
                               });
        });
    }

    std::complex<double> OverlapWithPhysicalChain(const MPOSimulatorInterface &physical) const override
    {
        return HilbertSchmidtOverlap(physical);
    }

    // Queries must not truncate, invoke routing callbacks, or mutate either operand.
    std::unique_ptr<MPOSimulator> CopyWithQubitsMap(const std::vector<IndexType> &targetMap) const
    {
        // This private query workspace is deliberately distinct from Clone(),
        // whose public contract includes settings, callbacks and the saved state.
        auto aligned = std::make_unique<MPOSimulator>(getNrQubits());
        aligned->impl.gammas = impl.gammas;
        aligned->impl.lambdas = impl.lambdas;
        aligned->impl.scaleExponent = impl.scaleExponent;
        aligned->impl.RestoreCanonicalMetadata(impl.GetCanonicalMetadata());
        aligned->impl.enableMultithreading = impl.enableMultithreading;
        aligned->impl.setKeepNonzeroSingularValues(impl.getKeepNonzeroSingularValues());
        aligned->impl.setThreeQubitCutOrder(impl.getThreeQubitCutOrder());
        aligned->qubitsMap = qubitsMap;
        aligned->qubitsMapInv = qubitsMapInv;
        if (std::all_of(impl.lambdas.begin(), impl.lambdas.end(),
                        [](const LambdaType &bond) { return bond.size() == 1; }))
        {
            for (size_t logical = 0; logical < targetMap.size(); ++logical)
            {
                aligned->impl.gammas[targetMap[logical]] = impl.gammas[qubitsMap[logical]];
                aligned->qubitsMapInv[targetMap[logical]] = static_cast<IndexType>(logical);
            }
            aligned->qubitsMap = targetMap;
            aligned->impl.InvalidateCanonicalForm();
            return aligned;
        }
        std::vector<IndexType> targetInverse(targetMap.size());
        for (size_t logical = 0; logical < targetMap.size(); ++logical)
            targetInverse[targetMap[logical]] = static_cast<IndexType>(logical);
        for (IndexType destination = 0; destination < static_cast<IndexType>(targetMap.size()); ++destination)
        {
            const IndexType logical = targetInverse[destination];
            for (IndexType position = aligned->qubitsMap[logical]; position > destination; --position)
            {
                const IndexType displaced = aligned->qubitsMapInv[position - 1];
                aligned->impl.SwapSitesForOverlap(position - 1);
                aligned->qubitsMap[logical] = position - 1;
                aligned->qubitsMap[displaced] = position;
                aligned->qubitsMapInv[position - 1] = logical;
                aligned->qubitsMapInv[position] = displaced;
            }
        }
        return aligned;
    }

    size_t TensorStorageSize() const
    {
        size_t result = 0;
        for (const auto &gamma : impl.gammas)
            result += static_cast<size_t>(gamma.size());
        return result;
    }

    template <class Func> void WithRoutingRollback(Func &&operation)
    {
        auto originalLambdas = impl.lambdas;
        auto originalGammas = impl.gammas;
        auto originalMap = qubitsMap;
        auto originalInverse = qubitsMapInv;
        const auto originalMetadata = impl.GetCanonicalMetadata();
        const int64_t originalExponent = impl.scaleExponent;
        std::optional<detail::RoutedCuts> cuts;
        if (impl.cutObserver)
            cuts.emplace(impl.cutObserver);
        try
        {
            MPOSimulatorImpl::ScopedFlag notificationGuard(suppressBondNotifications);
            operation();
        }
        catch (...)
        {
            impl.lambdas.swap(originalLambdas);
            impl.gammas.swap(originalGammas);
            impl.scaleExponent = originalExponent;
            qubitsMap.swap(originalMap);
            qubitsMapInv.swap(originalInverse);
            impl.RestoreCanonicalMetadata(originalMetadata);
            throw;
        }
        if (cuts)
            cuts->Commit();
    }

    static size_t ValidateOperatorMatrix(const MatrixClass &op)
    {
        if (op.rows() != op.cols() || (op.rows() != 2 && op.rows() != 4))
            throw std::invalid_argument("MPO operators must be finite 2x2 or 4x4 matrices");
        if (!op.allFinite())
            throw std::invalid_argument("MPO operator contains a non-finite value");

        return op.rows() == 2 ? 1 : 2;
    }

    static size_t ValidateOperator(const GateClass &op, size_t knownArity = 0)
    {
        const size_t matrixQubits = ValidateOperatorMatrix(op.getRawOperatorMatrix());
        if ((knownArity ? knownArity : op.getQubitsNumber()) != matrixQubits)
            throw std::invalid_argument("Operator matrix dimensions do not match its declared arity");
        return matrixQubits;
    }

    static IndexType CheckedAppliedQubit(size_t qubit)
    {
        if (qubit > static_cast<size_t>(std::numeric_limits<IndexType>::max()))
            throw std::invalid_argument("Qubit index out of bounds");
        return static_cast<IndexType>(qubit);
    }

    void ValidateLogicalQubit(IndexType qubit) const
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(impl.getNrQubits()))
            throw std::invalid_argument("Qubit index out of bounds");
    }

    void ValidateOperatorQubits(size_t qubitsNumber, IndexType qubit, IndexType controllingQubit1) const
    {
        ValidateLogicalQubit(qubit);
        if (qubitsNumber > 1)
        {
            ValidateLogicalQubit(controllingQubit1);
            if (qubit == controllingQubit1)
                throw std::invalid_argument("Two-qubit operators require distinct qubits");
        }
    }

    void ValidateQubitSet(const std::set<IndexType> &qubits) const
    {
        // Validate the complete set before the caller reads or changes either map.
        for (const IndexType qubit : qubits)
            ValidateLogicalQubit(qubit);
    }

    std::pair<IndexType, IndexType> RouteOperatorQubits(IndexType qubit, IndexType controllingQubit1,
                                                        size_t qubitsNumber)
    {
        ValidateOperatorQubits(qubitsNumber, qubit, controllingQubit1);

        IndexType qubit1 = qubitsMap[qubit];
        IndexType qubit2 = qubitsNumber > 1 ? qubitsMap[controllingQubit1] : qubit1;

        if (qubitsNumber > 1 && std::abs(qubit1 - qubit2) > 1)
        {
            BringQubitsTogether(qubit, controllingQubit1);
            qubit1 = qubitsMap[qubit];
            qubit2 = qubitsMap[controllingQubit1];
            assert(std::abs(qubit1 - qubit2) == 1);
        }

        return {qubit1, qubit2};
    }

    // Both density indices must select one basis value. A small
    // population or coherence on the other bit still matters.
    bool TryRestrictedGate(const MatrixClass &matrix, IndexType first, IndexType second, IndexType third = 0)
    {
        const IndexType sites[] = {first, second, third};
        MatrixClass reduced;
        int active[2];
        const int count = RestrictedGate(
            matrix,
            [&](int j) {
                const int slice = impl.ProjectedSlice(impl.gammas[qubitsMap[sites[j]]]);
                return slice < 0 ? -1 : slice / 3;
            },
            active, reduced);
        if (count < 0)
            return false;
        if (count == 2)
            ApplyGate(Gates::TwoQubitsGate<MatrixClass>(reduced), sites[active[0]], sites[active[1]]);
        else
        {
            if (count == 1)
                MPOSimulator::ApplyGate(Gates::SingleQubitGate<MatrixClass>(reduced), sites[active[0]]);
            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
        }
        return true;
    }

    // The operator-space index is ket + 4 * bra. Both bits of the same
    // wire must be spectators, including on coherences.
    bool TryLocalMap(const MatrixClass &map, IndexType first, IndexType second)
    {
        MatrixClass intermediate, local;
        for (int bit = 0; bit < 2; ++bit)
            if (detail::DropSpectator(map, bit + 2, &intermediate) && detail::DropSpectator(intermediate, bit, &local))
            {
                impl.ApplyValidatedSuperoperator(local, qubitsMap[bit ? first : second], 0,
                                                 MPOSimulatorImpl::NeedsMapScaling(local));
                return true;
            }
        // A joint filter can suppress a large column before it contributes.
        // Keep extreme scales together until joint support is known.
        if (!detail::FactorPairMap(map, intermediate, local))
            return TryCorrelatedPaulis(map, qubitsMap[first], qubitsMap[second]);
        if (MPOSimulatorImpl::NeedsMapScaling(intermediate) || MPOSimulatorImpl::NeedsMapScaling(local))
            return false;
        impl.WithStateRollback([&] {
            impl.ApplyValidatedSuperoperator(intermediate, qubitsMap[first], 0, false);
            impl.ApplyValidatedSuperoperator(local, qubitsMap[second], 0, false);
        });
        return true;
    }

    bool PreferTwoPaths(IndexType a, IndexType b) const
    {
        const auto [first, last] = std::minmax(a, b);
        if (last == first + 1 || !impl.limitSize || impl.limitEntanglement || meetingPositionCallback)
            return false;
        IndexType peak = 1;
        for (IndexType q = first; q < last; ++q)
            peak = std::max(peak, impl.lambdas[q].size());
        // A routing swap can multiply a neighboring bond by four. Use
        // the direct sum only when it fits and that bound does not.
        return peak <= impl.chi / 2 && peak > impl.chi / 4;
    }

    // Two Pauli products can share a single label across the interval.
    // Distinct flips use a classical branch. Equal flips use the first
    // site's diagonal/off-diagonal index to avoid cancellation.
    bool TryCorrelatedPaulis(const MatrixClass &map, IndexType a, IndexType b)
    {
        if (!PreferTwoPaths(a, b))
            return false;
        const auto [first, last] = std::minmax(a, b);
        int flip[2], phase[2], count = 0;
        double weight[2];
        for (int mask = 0; mask < 4; ++mask)
        {
            const int row = 5 * mask;
            const double p = map(row, 0).real();
            if (!p)
                continue;
            if (count == 2 || p < 0x1p-32 || p > 1. + 32 * std::numeric_limits<double>::epsilon())
                return false;
            weight[count] = p;
            flip[count] = mask;
            phase[count++] = int(map(row ^ 1, 1).real() < 0.) + 2 * int(map(row ^ 2, 2).real() < 0.);
        }
        const bool sharedFlip = count == 1;
        if (sharedFlip)
        {
            // After a common sign on the high wire the coefficients are
            // [sum, difference, difference, sum]. The two probabilities
            // are nonnegative iff |difference| <= sum.
            const int row = 5 * flip[0];
            weight[1] = map(row ^ 1, 1).real();
            if (!(std::abs(weight[1]) < weight[0]))
                return false;
            flip[1] = flip[0];
            phase[0] = phase[1] = map(row ^ 3, 3).real() < 0. ? 2 : 0;
        }
        else if (count != 2)
            return false;
        if (std::abs((sharedFlip ? weight[0] : weight[0] + weight[1]) - 1.) >
            32 * std::numeric_limits<double>::epsilon())
            return false;
        for (int col = 0; col < 16; ++col)
            for (int row = 0; row < 16; ++row)
            {
                double expected = 0.;
                for (int k = 0; k < (sharedFlip ? 1 : 2); ++k)
                    if ((row ^ col) == 5 * flip[k])
                    {
                        const int bits = (col ^ (col >> 2)) & 3;
                        const int odd = bits & phase[k];
                        const double value = weight[sharedFlip ? int(bits == 1 || bits == 2) : k];
                        expected = odd == 1 || odd == 2 ? -value : value;
                    }
                if (map(row, col) != expected)
                    return false;
            }

        std::vector<TensorType> sites;
        std::vector<LambdaType> bonds;
        sites.reserve(last - first + 1);
        bonds.reserve(last - first);
        for (IndexType q = first; q <= last; ++q)
        {
            const auto &src = impl.gammas[q];
            const IndexType L = src.dimension(0), R = src.dimension(3);
            auto &dst = sites.emplace_back(q == first ? L : 2 * L, 2, 2, q == last ? R : 2 * R);
            dst.setZero();
            if (q < last)
                bonds.push_back(LambdaType::Ones(2 * R));
            const int mask = q == a ? 1 : q == b ? 2 : 0;
            for (int k = 0; k < 2; ++k)
            {
                const int x = (flip[k] & mask) != 0;
                for (int ket = 0; ket < 2; ++ket)
                    for (int bra = 0; bra < 2; ++bra)
                    {
                        const double sign = ket != bra && (phase[k] & mask) ? -1. : 1.;
                        double scale = sign;
                        if (sharedFlip && q == first && k != int(ket != bra))
                            continue;
                        if (sharedFlip && q == last)
                            scale *= weight[k ^ int(ket != bra)];
                        else if (!sharedFlip && q == first)
                            scale *= weight[k];
                        for (IndexType r = 0; r < R; ++r)
                            for (IndexType l = 0; l < L; ++l)
                                dst(l + (q == first ? 0 : k * L), ket ^ x, bra ^ x, r + (q == last ? 0 : k * R)) =
                                    scale * src(l, ket, bra, r);
                    }
            }
        }
        for (IndexType q = first; q <= last; ++q)
        {
            impl.gammas[q] = std::move(sites[q - first]);
            if (q < last)
            {
                impl.lambdas[q] = std::move(bonds[q - first]);
                impl.bondDimensions.Update(q, impl.lambdas[q].size());
            }
        }
        impl.InvalidateCanonicalForm(first, last);
        return true;
    }

    // Only logical operations may bypass a physical cut. Internal routing
    // swaps still run through the physical simulator.
    bool TryFactoredOperator(const GateClass &op, IndexType first, IndexType second, bool normalize,
                             IndexType third = 0)
    {
        const auto &matrix = op.getRawOperatorMatrix();
        const int n = matrix.rows() == 4 ? 2 : 3;
        if (n == 2)
            ValidateOperatorQubits(2, first, second);
        const IndexType sites[] = {first, second, third};
        int source[3];
        bool swap = false;
        // A permutation fixing the first two wires of a triple is the identity.
        const bool fixed = matrix(1, 1) == matrix(0, 0) && matrix(2, 2) == matrix(0, 0);
        if ((n == 2 || fixed) && MPOSimulatorImpl::IsScalarPermutation(matrix, swap, n == 2))
        {
            impl.ApplyScalarChannel(matrix(0, 0), qubitsMap[first], normalize);
            if (swap)
                ExchangeQubitPositions(first, second);
        }
        else if (n == 3 && !fixed && detail::ClassifyWirePermutation(matrix, source))
        {
            // Validate the postselection before changing either map.
            impl.ApplyScalarChannel(matrix(0, 0), qubitsMap[first], normalize);
            const IndexType old[] = {qubitsMap[first], qubitsMap[second], qubitsMap[third]};
            for (int i = 0; i < n; ++i)
            {
                qubitsMap[sites[i]] = old[source[i]];
                qubitsMapInv[old[source[i]]] = sites[i];
            }
        }
        else
        {
            MatrixClass reduced;
            for (int bit = 0; bit < n; ++bit)
                if (detail::DropSpectator(matrix, bit, &reduced))
                {
                    const IndexType a = sites[bit == 0 ? 1 : 0];
                    if (n == 3)
                    {
                        const IndexType b = sites[bit == 2 ? 1 : 2];
                        const Gates::TwoQubitsGate<MatrixClass> pair(reduced);
                        if (normalize)
                            ApplyOperatorAndNormalize(pair, a, b);
                        else
                            ApplyOperator(pair, a, b);
                        // The reduced pair already notified its observers.
                        return true;
                    }
                    if (normalize)
                        impl.ApplySingleQubitOperatorAndNormalize(reduced, qubitsMap[a]);
                    else
                        impl.ApplyValidatedOperator(reduced, 1, qubitsMap[a], 0);
                    if (bondDimensionCallback || bondDimensionSummaryCallback)
                        NotifyBondDimensions();
                    return true;
                }

            MatrixClass local[3];
            double gain;
            if (!detail::ScaledLocalProduct(matrix, local, gain))
                return false;
            const auto applyPrefix = [&](int count) {
                if (gain != 1.)
                    impl.ApplyScalarChannel(gain, qubitsMap[first]);
                for (int i = 0; i < count; ++i)
                    impl.ApplyValidatedOperator(local[i], 1, qubitsMap[sites[i]], 0);
            };
            if (normalize)
                impl.WithStateRollback([&] {
                    // The success weight includes the common gain. Capture the reference
                    // before applying any factor, using the final site's trace boundaries.
                    const IndexType last = qubitsMap[sites[n - 1]];
                    const auto traceBefore = impl.LocalTrace(last, impl.gammas[last]);
                    applyPrefix(n - 1);
                    impl.ApplySingleQubitOperatorAndNormalize(local[n - 1], last, traceBefore);
                });
            else
                applyPrefix(n);
        }
        // Named raw SWAPs historically only exchange labels.
        if ((bondDimensionCallback || bondDimensionSummaryCallback) && (normalize || !op.isSwapGate()))
            NotifyBondDimensions();
        return true;
    }

    void ApplyValidatedOperator(const GateClass &op, IndexType qubit, IndexType controllingQubit1, size_t qubitsNumber)
    {
        if (qubitsNumber == 2 && TryFactoredOperator(op, qubit, controllingQubit1, false))
            return;

        if (qubitsNumber == 2 && useOptimalMeetingPosition && !meetingPositionCallback && !bondDimensionCallback &&
            !bondDimensionSummaryCallback)
        {
            ValidateOperatorQubits(qubitsNumber, qubit, controllingQubit1);
            const auto target = qubitsMap[qubit], control = qubitsMap[controllingQubit1];
            if (std::abs(target - control) > 1 && op.isUnitary() &&
                TryRestrictedGate(op.getRawOperatorMatrix(), qubit, controllingQubit1))
                return;
        }

        const auto apply = [&] {
            const auto [qubit1, qubit2] = RouteOperatorQubits(qubit, controllingQubit1, qubitsNumber);
            impl.ApplyOperator(op, qubit1, qubit2);
        };
        if (qubitsNumber == 2 && std::abs(qubitsMap[qubit] - qubitsMap[controllingQubit1]) > 1 &&
            MPOSimulatorImpl::NeedsLocalScaling(op.getRawOperatorMatrix()))
            WithRoutingRollback(apply);
        else
            apply();
        if ((bondDimensionCallback || bondDimensionSummaryCallback) && qubitsNumber > 1)
            NotifyBondDimensions();
    }

    void ApplyValidatedOperatorAndNormalize(const GateClass &op, IndexType qubit, IndexType controllingQubit1,
                                            size_t qubitsNumber)
    {
        if (qubitsNumber == 2 && TryFactoredOperator(op, qubit, controllingQubit1, true))
            return;
        ValidateOperatorQubits(qubitsNumber, qubit, controllingQubit1);
        if (qubitsNumber > 1 && std::abs(qubitsMap[qubit] - qubitsMap[controllingQubit1]) > 1)
            WithRoutingRollback([&]() {
                const auto [qubit1, qubit2] = RouteOperatorQubits(qubit, controllingQubit1, qubitsNumber);
                impl.ApplyAndNormalizeWithoutBackup(op.getRawOperatorMatrix(), qubitsNumber, qubit1, qubit2);
            });
        else
        {
            const auto [qubit1, qubit2] = RouteOperatorQubits(qubit, controllingQubit1, qubitsNumber);
            impl.ApplyOperatorAndNormalize(op, qubit1, qubit2);
        }
        if ((bondDimensionCallback || bondDimensionSummaryCallback) && qubitsNumber > 1)
            NotifyBondDimensions();
    }

    template <class OperatorsContainer>
    void ApplyKrausOperatorsImpl(const OperatorsContainer &ops, IndexType qubit, IndexType controllingQubit1)
    {
        if (ops.empty())
            return;

        // Validate every matrix and every relevant target before routing performs swaps.
        const size_t qubitsNumber = ValidateOperatorMatrix(KrausOperatorMatrix(ops.front()));
        for (auto it = std::next(ops.begin()); it != ops.end(); ++it)
            if (ValidateOperatorMatrix(KrausOperatorMatrix(*it)) != qubitsNumber)
                throw std::invalid_argument("All Kraus operators need to have the same number of qubits");
        ValidateOperatorQubits(qubitsNumber, qubit, controllingQubit1);

        // Check before changing either the tensors or the logical map.
        impl.CheckKrausCompleteness(ops);
        bool swap = false;
        if (impl.TryScalarChannel(ops, qubitsMap[qubit], swap, qubitsNumber == 2))
        {
            if (swap)
                ExchangeQubitPositions(qubit, controllingQubit1);
            if (qubitsNumber == 2 && (bondDimensionCallback || bondDimensionSummaryCallback))
                NotifyBondDimensions();
            return;
        }
        if (qubitsNumber == 1)
        {
            impl.ApplySingleQubitChannel(ops, qubitsMap[qubit]);
            return;
        }
        if (ops.size() == 1 && TryFactoredOperator(Gates::TwoQubitsGate<MatrixClass>(KrausOperatorMatrix(ops.front())),
                                                   qubit, controllingQubit1, false))
            return;
        if ((ops.size() == 1 || !TryLocalChannel(ops, qubit, controllingQubit1)) &&
            !TryProductChannel(ops, qubit, controllingQubit1))
        {
            const bool balance = MPOSimulatorImpl::NeedsChannelScaling<2>(ops);
            if (balance || ops.size() == 1 || !TrySummedChannel(ops, qubit, controllingQubit1))
            {
                const auto apply = [&] {
                    const auto [first, second] = RouteOperatorQubits(qubit, controllingQubit1, 2);
                    impl.ApplyTwoQubitChannel(ops, first, second, balance);
                };
                if (balance && std::abs(qubitsMap[qubit] - qubitsMap[controllingQubit1]) > 1)
                    WithRoutingRollback(apply);
                else
                    apply();
            }
        }
        if (bondDimensionCallback || bondDimensionSummaryCallback)
            NotifyBondDimensions();
    }

    // For a product of local channels, the Choi ranks multiply. With
    // fewer than four Kraus operators at least one local rank must be
    // one. Every member must then share that factor. Test just the
    // first occupied output and one minor on each wire to reject
    // common correlated errors without assembling a 16 by 16 map.
    static bool MayShareFactor(const MatrixClass &a, const MatrixClass &b)
    {
        int i = 0, j = 0;
        while (i < 4 && a(i, 0) == 0.)
            ++i;
        while (j < 4 && b(j, 0) == 0.)
            ++j;
        if (i == 4 || j == 4)
            return true;
        for (int bit : {1, 2})
            if (!((i ^ j) & bit))
            {
                const auto x = a(i, 0) * b(j ^ bit, bit), y = b(j, 0) * a(i ^ bit, bit);
                constexpr double tolerance = 64. * std::numeric_limits<double>::epsilon();
                if (std::norm(x - y) <= tolerance * tolerance * std::max(std::norm(x), std::norm(y)))
                    return true;
            }
        return false;
    }

    // Independent local channels can have nonproportional Kraus members.
    // Test the whole physical map, with ket bits below bra bits, before
    // any swap can truncate a bond that the actual channel leaves alone.
    template <class OperatorsContainer>
    EIGEN_DONT_INLINE bool TrySummedChannel(const OperatorsContainer &ops, IndexType first, IndexType second)
    {
        if (ops.size() < 4 &&
            !MayShareFactor(KrausOperatorMatrix(ops.front()), KrausOperatorMatrix(*std::next(ops.begin()))) &&
            !PreferTwoPaths(qubitsMap[first], qubitsMap[second]))
            return false;
        MatrixClass map = MatrixClass::Zero(16, 16);
        for (const auto &op : ops)
        {
            const auto &k = KrausOperatorMatrix(op);
            for (int j = 0; j < 16; ++j)
            {
                const auto bra = std::conj(k.data()[j]);
                if (bra == 0.)
                    continue;
                for (int i = 0; i < 16; ++i)
                {
                    const auto ket = k.data()[i];
                    const auto product = ket * bra;
                    if (product == 0. && ket != 0.)
                        return false;
                    map((i & 3) + 4 * (j & 3), (i >> 2) + 4 * (j >> 2)) += product;
                }
            }
        }
        return TryLocalMap(map, first, second);
    }

    // A common product may be applied once with the sum of squared gains.
    // Different products can create correlations and require a real channel.
    template <class OperatorsContainer>
    bool TryProductChannel(const OperatorsContainer &ops, IndexType first, IndexType second)
    {
        // Most channels have distinct members. Reject an independent
        // pair before allocating factors or normalizing the first one.
        if (ops.size() > 1 &&
            detail::IndependentPair(KrausOperatorMatrix(ops.front()), KrausOperatorMatrix(*std::next(ops.begin()))))
            return false;
        MatrixClass reference, factors[3];
        std::vector<MatrixClass> scalars;
        for (const auto &op : ops)
        {
            const auto &matrix = KrausOperatorMatrix(op);
            std::complex<double> coefficient;
            if (!reference.size())
            {
                double gain;
                if (!detail::NormalizePair(matrix, gain, reference))
                    return false;
                if (!gain)
                    continue;
                if (!detail::ExactLocalProduct(reference, factors))
                    return false;
                coefficient = gain;
            }
            else if (!detail::ProportionalPair(matrix, reference, coefficient))
                return false;
            scalars.emplace_back(coefficient * MatrixClass::Identity(2, 2));
        }
        bool swap = false;
        if (scalars.empty() || !impl.TryScalarChannel(scalars, qubitsMap[first], swap, false))
            return false;
        impl.ApplyValidatedOperator(factors[0], 1, qubitsMap[first], 0);
        impl.ApplyValidatedOperator(factors[1], 1, qubitsMap[second], 0);
        return true;
    }

    template <class OperatorsContainer>
    bool TryLocalChannel(const OperatorsContainer &ops, IndexType first, IndexType second)
    {
        // Different members may act on different sites. Only a spectator
        // common to the entire family is removable from a Kraus sum.
        for (int bit = 0; bit < 2; ++bit)
        {
            if (!detail::DropSpectator(KrausOperatorMatrix(ops.front()), bit, nullptr))
                continue;
            std::vector<MatrixClass> local;
            local.reserve(ops.size());
            const auto reduce = [&](const auto &op) {
                return detail::DropSpectator(KrausOperatorMatrix(op), bit, &local.emplace_back());
            };
            if (std::all_of(ops.begin(), ops.end(), reduce))
            {
                impl.ApplySingleQubitChannel(local, qubitsMap[bit ? first : second]);
                return true;
            }
        }
        return false;
    }

    static const MatrixClass &KrausOperatorMatrix(const Gates::AppliedGate<MatrixClass> &op)
    {
        return op.getRawOperatorMatrix();
    }

    static const MatrixClass &KrausOperatorMatrix(const MatrixClass &op)
    {
        return op;
    }

    void ValidateStateStructure(const MPOSimulatorState &state) const
    {
        const size_t nrQubits = getNrQubits();
        const size_t nrBonds = nrQubits > 0 ? nrQubits - 1 : 0;

        if (state.gammas.size() != nrQubits || state.lambdas.size() != nrBonds)
            throw std::invalid_argument("MPO state qubit or bond count does not match the simulator");
        if (state.qubitsMap.size() != nrQubits || state.qubitsMapInv.size() != nrQubits)
            throw std::invalid_argument("MPO state qubit-map size does not match the simulator");

        for (size_t q = 0; q < nrQubits; ++q)
        {
            const auto &gamma = state.gammas[q];
            if (gamma.dimension(0) <= 0 || gamma.dimension(1) != 2 || gamma.dimension(2) != 2 ||
                gamma.dimension(3) <= 0)
                throw std::invalid_argument("MPO state contains an invalid site tensor");
            if ((q == 0 && gamma.dimension(0) != 1) || (q + 1 == nrQubits && gamma.dimension(3) != 1))
                throw std::invalid_argument("MPO state has invalid boundary bond dimensions");

            for (IndexType i = 0; i < gamma.size(); ++i)
            {
                const auto value = gamma.data()[i];
                if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                    throw std::invalid_argument("MPO state contains a non-finite tensor value");
            }
        }

        for (size_t bond = 0; bond < nrBonds; ++bond)
        {
            const IndexType dimension = state.lambdas[bond].size();
            if (dimension <= 0 || state.gammas[bond].dimension(3) != dimension ||
                state.gammas[bond + 1].dimension(0) != dimension || !state.lambdas[bond].allFinite() ||
                (state.lambdas[bond].array() < 0.).any())
                throw std::invalid_argument("MPO state has inconsistent bond dimensions");
        }

        std::vector<bool> seenPhysical(nrQubits, false);
        std::vector<bool> seenLogical(nrQubits, false);
        for (size_t logical = 0; logical < nrQubits; ++logical)
        {
            const IndexType physical = state.qubitsMap[logical];
            if (physical < 0 || static_cast<size_t>(physical) >= nrQubits || seenPhysical[physical])
                throw std::invalid_argument("MPO state qubit map is not a permutation");
            seenPhysical[physical] = true;
        }

        for (size_t physical = 0; physical < nrQubits; ++physical)
        {
            const IndexType logical = state.qubitsMapInv[physical];
            if (logical < 0 || static_cast<size_t>(logical) >= nrQubits || seenLogical[logical])
                throw std::invalid_argument("MPO state inverse qubit map is not a permutation");
            seenLogical[logical] = true;
            if (state.qubitsMap[logical] != static_cast<IndexType>(physical))
                throw std::invalid_argument("MPO state qubit maps are not inverses");
        }
    }

    static std::shared_ptr<MPOSimulatorBaseState> MakeImplStateCopy(const MPOSimulatorState &state)
    {
        auto implState = std::make_shared<MPOSimulatorBaseState>();
        implState->gammas = state.gammas;
        implState->lambdas = state.lambdas;
        implState->scaleExponent = state.scaleExponent;
        return implState;
    }

    static double ClampProbability(double probability)
    {
        constexpr double tolerance = 1E-12;
        if (probability < 0. && probability > -tolerance)
            return 0.;
        if (probability > 1. && probability < 1. + tolerance)
            return 1.;

        return probability;
    }

    void InitQubitsMap()
    {
        qubitsMap.resize(getNrQubits());
        qubitsMapInv.resize(getNrQubits());

        for (IndexType i = 0; i < static_cast<IndexType>(getNrQubits()); ++i)
            qubitsMapInv[i] = qubitsMap[i] = i;
    }

    std::string MapPauliString(const std::string &pauliString) const
    {
        const size_t nrQubits = getNrQubits();
        if (pauliString.size() != nrQubits)
            throw std::invalid_argument("Pauli string length must match the number of qubits");

        std::string mapped(nrQubits, 'I');
        for (size_t i = 0; i < nrQubits; ++i)
            mapped[static_cast<size_t>(qubitsMap[i])] = pauliString[i];

        return mapped;
    }

    MatrixClass RemapPhysicalDensityMatrix(const MatrixClass &rhoInternal) const
    {
        const IndexType n = rhoInternal.rows();

        std::vector<IndexType> mapState(n);
        for (IndexType s = 0; s < n; ++s)
        {
            size_t tmp = static_cast<size_t>(s);
            size_t mapped = 0;
            for (IndexType i = 0; i < static_cast<IndexType>(getNrQubits()); ++i)
            {
                if (tmp & 1ULL)
                    mapped |= (1ULL << qubitsMap[i]);
                tmp >>= 1;
            }
            mapState[s] = static_cast<IndexType>(mapped);
        }

        MatrixClass rho(n, n);
        for (IndexType r = 0; r < n; ++r)
            for (IndexType c = 0; c < n; ++c)
                rho(r, c) = rhoInternal(mapState[r], mapState[c]);

        return rho;
    }

    void ExchangeQubitPositions(IndexType logical1, IndexType logical2)
    {
        const IndexType real1 = qubitsMap[logical1];
        const IndexType real2 = qubitsMap[logical2];

        qubitsMap[logical1] = real2;
        qubitsMap[logical2] = real1;
        qubitsMapInv[real1] = logical2;
        qubitsMapInv[real2] = logical1;
    }

    void BringQubitsTogether(IndexType logical1, IndexType logical2)
    {
        if (meetingPositionCallback)
        {
            const IndexType meetPosition = meetingPositionCallback(impl.getBondDimensions());
            SwapQubitsToPosition(logical1, logical2, meetPosition);
        }
        else if (useOptimalMeetingPosition)
        {
            const IndexType meetPosition = FindBestMeetingPositionLocal(logical1, logical2);
            SwapQubitsToPosition(logical1, logical2, meetPosition);
        }
        else
            SwapQubits(logical1, logical2);
    }

    bool TryTripleTrain(const MatrixClass &matrix, IndexType a, IndexType b, IndexType c)
    {
        if (pairRoutingMode != 2 || !useOptimalMeetingPosition || getThreeQubitCutOrder() || meetingPositionCallback ||
            bondDimensionCallback || bondDimensionSummaryCallback || size_t(nextPairA) >= qubitsMap.size() ||
            size_t(nextPairB) >= qubitsMap.size() || (impl.limitEntanglement && impl.singularValueThreshold > 0.))
            return false;
        const std::array<IndexType, 3> sites{qubitsMap[a], qubitsMap[b], qubitsMap[c]};
        const auto bond = [&](IndexType i) -> double {
            return i < 0 || i + 1 >= static_cast<IndexType>(qubitsMap.size()) ? 1. : double(impl.getBondDimension(i));
        };
        const double cap = impl.limitSize ? double(impl.chi) : std::numeric_limits<double>::infinity();
        // The ket and bra labels can quadruple each bond. Keep the CPU
        // train on narrow entangled intervals whose expanded cuts fit.
        // Product swaps and splits on already wide bonds cost less routed.
        double peak = 1.;
        const auto bounds = std::minmax_element(sites.begin(), sites.end());
        for (IndexType i = *bounds.first; i < *bounds.second; ++i)
            peak = std::max(peak, bond(i));
        if (peak == 1. || peak > 4. || 4. * peak > cap)
            return false;
        if (detail::EstimateTriplePlacement(bond, sites, qubitsMap[nextPairA], qubitsMap[nextPairB], 4, cap, true) !=
            detail::TriplePlacement::Preserve)
            return false;
        ChainOperator train;
        if (!ThreeSite::IsUnitary(matrix) || !MakeTripleTrain(matrix, sites, train))
            return false;
        impl.ApplyChainOperator(train, true);
        return true;
    }

    // Keep the median physical site fixed and route the outer two beside it.
    void BringThreeQubitsTogether(IndexType q1, IndexType q2, IndexType q3)
    {
        std::array<IndexType, 3> logical{q1, q2, q3};
        std::sort(logical.begin(), logical.end(),
                  [this](IndexType a, IndexType b) { return qubitsMap[a] < qubitsMap[b]; });
        const IndexType middle = qubitsMap[logical[1]];
        for (int side : {0, 2})
        {
            const IndexType moving = logical[side];
            const IndexType step = side == 0 ? 1 : -1;
            const IndexType destination = middle - step;
            while (qubitsMap[moving] != destination)
            {
                const IndexType from = qubitsMap[moving], to = from + step;
                const IndexType displaced = qubitsMapInv[to];
                impl.ApplyGate(swapGate, from, to);
                ExchangeQubitPositions(moving, displaced);
                if (bondDimensionCallback || bondDimensionSummaryCallback)
                    NotifyBondDimensions();
            }
        }
    }

    // Brings the two logical qubits to adjacent physical positions using nearest
    // neighbour swaps. The default heuristic prefers the chain middle when the
    // qubits straddle it, otherwise it moves the qubit that is closer to an end.
    void SwapQubits(IndexType qubit1, IndexType qubit2, bool forceSwapDown = false)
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
        const IndexType movingQubitInv = swapDown ? qubit2 : qubit1;

        do
        {
            const IndexType toQubitReal = movingQubitReal + (swapDown ? -1 : 1);
            const IndexType toQubitInv = qubitsMapInv[toQubitReal];

            impl.ApplyGate(swapGate, movingQubitReal, toQubitReal);

            qubitsMap[toQubitInv] = movingQubitReal;
            qubitsMapInv[movingQubitReal] = toQubitInv;

            qubitsMap[movingQubitInv] = toQubitReal;
            qubitsMapInv[toQubitReal] = movingQubitInv;

            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();

            movingQubitReal = toQubitReal;
        } while (movingQubitReal != targetQubitReal);

        assert(std::abs(qubitsMap[qubit1] - qubitsMap[qubit2]) == 1);
    }

    // Swap two logical qubits so they meet at a specified bond position.
    // meetPosition is expressed in physical chain coordinates; the qubits
    // finish at meetPosition and meetPosition + 1.
    void SwapQubitsToPosition(IndexType logical1, IndexType logical2, IndexType meetPosition)
    {
        IndexType r1 = qubitsMap[logical1];
        IndexType r2 = qubitsMap[logical2];
        if (r1 > r2)
        {
            std::swap(r1, r2);
            std::swap(logical1, logical2);
        }

        if (r2 - r1 <= 1)
            return;

        // Fall back to the local optimizer or the existing heuristic if the
        // callback returns a bond outside the interval between the two qubits.
        if (meetPosition < r1 || meetPosition >= r2)
        {
            if (useOptimalMeetingPosition)
                meetPosition = FindBestMeetingPositionLocal(logical1, logical2);
            else
            {
                SwapQubits(logical1, logical2);
                return;
            }
        }

        while (r1 < meetPosition)
        {
            const IndexType to = r1 + 1;
            const IndexType displacedLogical = qubitsMapInv[to];

            impl.ApplyGate(swapGate, r1, to);

            qubitsMap[displacedLogical] = r1;
            qubitsMapInv[r1] = displacedLogical;
            qubitsMap[logical1] = to;
            qubitsMapInv[to] = logical1;

            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            r1 = to;
        }

        while (r2 > meetPosition + 1)
        {
            const IndexType to = r2 - 1;
            const IndexType displacedLogical = qubitsMapInv[to];

            impl.ApplyGate(swapGate, to, r2);

            qubitsMap[displacedLogical] = r2;
            qubitsMapInv[r2] = displacedLogical;
            qubitsMap[logical2] = to;
            qubitsMapInv[to] = logical2;

            if (bondDimensionCallback || bondDimensionSummaryCallback)
                NotifyBondDimensions();
            r2 = to;
        }

        assert(std::abs(qubitsMap[logical1] - qubitsMap[logical2]) == 1);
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
            bond, realq1, realq2, 4,
            pairRoutingMode == 2 && impl.limitSize ? double(impl.chi) : std::numeric_limits<double>::infinity(),
            hint ? qubitsMap[nextPairA] : IndexType(-1), hint ? qubitsMap[nextPairB] : IndexType(-1),
            [&](IndexType i) { return detail::ProductRoutingSite(impl.gammas[i], 4); });
    }

    MPOSimulatorImpl impl;
    std::vector<IndexType> qubitsMap;
    std::vector<IndexType> qubitsMapInv;
    QC::Gates::SwapGate<MatrixClass> swapGate;

    bool useOptimalMeetingPosition = true;
    int pairRoutingMode = 0;
    IndexType nextPairA = -1, nextPairB = -1;

    MeetingPositionCallback meetingPositionCallback;
    BondDimensionCallback bondDimensionCallback;
    BondDimensionSummaryCallback bondDimensionSummaryCallback;

    std::shared_ptr<MPOSimulatorStateInterface> savedState;
    MPOSimulatorBase::CanonicalMetadata savedCanonicalMetadata;
    bool suppressBondNotifications = false;

    void NotifyBondDimensions() const
    {
        if (suppressBondNotifications)
            return;
        if (bondDimensionCallback)
            bondDimensionCallback(impl.getBondDimensions());
        if (bondDimensionSummaryCallback)
            bondDimensionSummaryCallback(impl.getMaxBondDimension());
    }
};

} // namespace TensorNetworks

} // namespace QC
