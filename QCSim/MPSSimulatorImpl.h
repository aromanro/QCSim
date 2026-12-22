#pragma once

#include "CompiledKraus.h"
#include "MPSKraus.h"
#include "MPSSimulatorBase.h"
#include "StructuredGateOperations.h"
#include "TableTrain.h"
#include "TensorBondSVD.h"
#include "TensorCut.h"
#include "TensorFactors.h"
#include "TensorPauli.h"
#include "TensorSampling.h"
#include "ThreeSiteTensor.h"

#include <Eigen/Eigenvalues>

#include <array>
#include <iomanip>
#include <memory>
#include <mutex>
#include <sstream>
#include <unordered_map>

#define USE_FAST_SVD 1

namespace QC
{

namespace TensorNetworks
{

class MPSSimulatorImpl : public MPSSimulatorBase,
                         public StructuredGateOperations<MPSSimulatorImpl, MPSSimulatorInterface::MatrixClass>
{
  public:
    friend class MPSSimulator;

    MPSSimulatorImpl(size_t N, unsigned int addseed = 0) : MPSSimulatorBase(N, addseed)
    {
#if defined(USE_FAST_SVD) && !defined(QCSIM_USE_LAPACKE)
        // 16 is Eigen's default. With the Vidal form (dividing by the lambdas) it caused precision issues in tests
        // against statevector, so it used to be 64, but with Hastings' method it's as precise as Jacobi and much faster
        // for bond dimensions between 8 and 32
        SVD.setSwitchSize(blockSizeLimit); // lower sizes will use Jacobi
#endif
    }

    // Limit the retained Gram matrix payload. Work matrices for the current
    // contraction and the simulator's tensors are separate from this budget.
    // A zero budget streams all explicit environments.
    void SetEnvironmentCacheBytes(size_t bytes)
    {
        if (environmentCacheBytes == bytes)
            return;
        if (activeRollback.tensors)
            throw std::logic_error("Cannot resize the MPS environment cache during a tentative update");
        InvalidateTensorReads();
        environmentCacheBytes = bytes;
        if (gaugeMode)
        {
            leftEnv.assign(lambdas.size(), MatrixClass{});
            rightEnv.assign(lambdas.size(), MatrixClass{});
            leftValid = 0;
            rightValid = static_cast<IndexType>(lambdas.size());
            PlanCheckpoints();
        }
    }

    size_t GetEnvironmentCacheBytes() const
    {
        return environmentCacheBytes;
    }

    void setCutObserver(TensorCutObserver observer)
    {
        cutObserver.callback = std::move(observer);
    }

    // The usual right-first sweep is cheaper. When it truncates, this
    // option also tries the opposite direction and compares retained mass.
    void setOptimizeThreeQubitCuts(bool enable)
    {
        threeQubitCutOrder = enable ? 3 : 0;
    }

    bool getOptimizeThreeQubitCuts() const
    {
        return threeQubitCutOrder == 3;
    }

    // 0 preserves the original sweep. 1 splits the left bond first,
    // 2 the right bond first, and 3 compares both retained weights.
    bool setThreeQubitCutOrder(int order)
    {
        if (order < 0 || order > 3)
            return false;
        threeQubitCutOrder = order;
        return true;
    }

    int getThreeQubitCutOrder() const
    {
        return threeQubitCutOrder;
    }

    void setUseGramSplit(bool enable)
    {
        useGramSplit = enable;
    }

    bool getUseGramSplit() const
    {
        return useGramSplit;
    }

    void setStageIndependentGates(bool enable)
    {
        stageIndependentGates = enable;
    }

    bool getStageIndependentGates() const
    {
        return stageIndependentGates;
    }

    template <class Apply> size_t DrawKraus(Apply &&apply, const bool *committed = nullptr)
    {
        const auto previous = rng;
        try
        {
            // Postcommit observers may draw again or reseed the simulator.
            return apply(uniformZeroOne(rng));
        }
        catch (...)
        {
            if (!committed || !*committed)
                rng = previous;
            throw;
        }
    }

    size_t ApplyKrausOperatorSeeded(const std::vector<MatrixClass> &kraus, IndexType qubit)
    {
        return DrawKraus([&](double draw) { return ApplyKrausOperator(kraus, draw, qubit); });
    }

    size_t ApplyKrausOperatorSeeded(const std::vector<MatrixClass> &kraus, IndexType qubit, IndexType other)
    {
        return DrawKraus([&](double draw) { return ApplyKrausOperator(kraus, draw, qubit, other); });
    }

    size_t ApplyKrausOperatorSeeded(const CompiledKraus &kraus, IndexType qubit)
    {
        return DrawKraus([&](double draw) { return ApplyKrausOperator(kraus, draw, qubit); });
    }

    size_t ApplyKrausOperatorSeeded(const CompiledKraus &kraus, IndexType qubit, IndexType other)
    {
        return DrawKraus([&](double draw) { return ApplyKrausOperator(kraus, draw, qubit, other); });
    }

    size_t GetEnvironmentCacheUsageBytes() const
    {
        const auto bytes = [](const auto &blocks) {
            size_t total = 0;
            for (const auto &block : blocks)
                total += static_cast<size_t>(block.size()) * sizeof(std::complex<double>);
            return total;
        };
        const std::lock_guard<std::mutex> guard(weakReads.mutex);
        size_t used = bytes(leftEnv) + bytes(rightEnv);
        if (weakReads.blocks)
            used += bytes(weakReads.blocks->left) + bytes(weakReads.blocks->right);
        return used;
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

    // The largest rank along the chain that a wide diagonal or multiplexed table may have
    // here: between two sites the tensors grow by that factor before they are cut again.
    static constexpr IndexType maxChainOperatorRank = 64;

    // The chain operator of a diagonal or multiplexed gate on more than three qubits (see
    // TableTrain.h). siteOf gives the site of a qubit. A diagonal must be unitary, as every
    // gate applied in place on the canonical path.
    template <class SiteOf>
    static ChainOperator WideTableOperator(const Gates::StructuredGate &gate, const SiteOf &siteOf)
    {
        ValidateUnitaryTable(gate);
        return MakeChainOperator(gate, siteOf, maxChainOperatorRank);
    }

    static void ValidateUnitaryTable(const Gates::StructuredGate &gate)
    {
        if (gate.kind == Gates::StructuredGate::Kind::Diagonal)
            for (const auto &value : gate.diagonal)
                if (std::abs(value.real()) > 1. + 1E-12 || std::abs(value.imag()) > 1. + 1E-12 ||
                    !(std::abs(std::norm(value) - 1.) <= 1E-12))
                    throw std::invalid_argument("MPS applies a diagonal on more than three qubits only when it is "
                                                "unitary");
    }

    int BasisBit(IndexType site) const
    {
        const auto &gamma = gammas[site];
        int bit = -1;
        for (IndexType r = 0; r < gamma.dimension(2); ++r)
            for (int p = 0; p < 2; ++p)
                if (bit != p)
                    for (IndexType l = 0; l < gamma.dimension(0); ++l)
                        if (gamma(l, p, r) != std::complex<double>{})
                        {
                            if (bit >= 0)
                                return -1;
                            bit = p;
                            break;
                        }
        return bit;
    }

    template <class SiteOf>
    ChainOperator SupportedWideTable(const Gates::StructuredGate &gate, const SiteOf &siteOf) const
    {
        ValidateUnitaryTable(gate);
        return MakeUnitaryTable(gate, siteOf, maxChainOperatorRank, [this](IndexType q) { return BasisBit(q); });
    }

    // A compact gate. A multi-controlled one-qubit unitary is applied in place for any number
    // of controls at any sites (see ApplyMultiControlledSites). A diagonal or a multiplexed
    // rotation on more than three qubits is applied in place as the chain operator of its
    // table, whose cost is set by how strongly the table couples the chain (ApplyChainOperator).
    // Every other compact gate is expanded to its matrix, on at most three qubits, which must
    // then be consecutive sites as for every local gate here.
    void ApplyStructuredGate(const Gates::StructuredGate &gate)
    {
        gate.Validate(gammas.size());
        if (gate.kind == Gates::StructuredGate::Kind::Controlled && !gate.qubits.empty())
        {
            MatrixClass u(2, 2);
            u << gate.matrix[0], gate.matrix[1], gate.matrix[2], gate.matrix[3];
            if (gate.Arity() > 3 || ThreeSiteIsUnitary(u))
            {
                std::vector<IndexType> controls;
                std::vector<bool> values;
                for (size_t k = 0; k < gate.qubits.size(); ++k)
                {
                    controls.push_back(static_cast<IndexType>(gate.qubits[k]));
                    values.push_back(gate.controlState == std::numeric_limits<size_t>::max() ||
                                     ((gate.controlState >> k) & 1));
                }
                ApplyMultiControlledSites(u, static_cast<IndexType>(gate.target), controls, values);
                return;
            }
            if (InactiveControl(gate, [this](size_t q) { return BasisBit(static_cast<IndexType>(q)); }))
                return;
        }
        if (gate.Arity() > 3)
        {
            if (gate.kind == Gates::StructuredGate::Kind::Controlled)
                throw std::invalid_argument("MPS applies a multi-controlled gate in place only for a unitary target");
            ApplyChainOperator(SupportedWideTable(gate, [](size_t qubit) { return static_cast<IndexType>(qubit); }));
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

    // A unitary given as a chain of site matrices (see TableTrain.h), from its first site to
    // its last. Each tensor takes the matrices of its site, which multiplies its two bonds by
    // the ranks of the operator; then, as for a multi-controlled gate, one sweep back makes
    // those sites orthonormal from the right and one sweep forward cuts every bond again, by
    // its left lambda and with the limits the user has set. Nothing outside the sites changes.
    void ApplyChainOperator(const ChainOperator &chain)
    {
        if (!chain.local.empty())
        {
            for (const auto &[q, matrix] : chain.local)
                ApplySingleQubitUnitary(q, matrix);
            return;
        }
        const IndexType first = chain.first, last = first + static_cast<IndexType>(chain.sites.size()) - 1;
        if (chain.sites.empty() || first < 0 || last >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        PrepareInterval(first, last);
        InvalidateTensorReads();
        for (IndexType site = first; site <= last; ++site)
        {
            const ChainOperator::Site &operators = chain.sites[static_cast<size_t>(site - first)];
            IndexType leftRank = 0, rightRank = 0;
            for (const auto &part : operators)
                if (part.size())
                {
                    leftRank = part.rows();
                    rightRank = part.cols();
                }
            const GammaType &gamma = gammas[site];
            const IndexType L = gamma.dimension(0), R = gamma.dimension(2);
            GammaType product(L * leftRank, 2, R * rightRank);
            product.setZero();
            for (IndexType out = 0; out < 2; ++out)
                for (IndexType in = 0; in < 2; ++in)
                {
                    const auto &part = operators[static_cast<size_t>(2 * out + in)];
                    if (!part.size())
                        continue;
                    for (IndexType b = 0; b < rightRank; ++b)
                        for (IndexType a = 0; a < leftRank; ++a)
                        {
                            const std::complex<double> factor = part(a, b);
                            if (factor == std::complex<double>(0.))
                                continue;
                            for (IndexType r = 0; r < R; ++r)
                                for (IndexType l = 0; l < L; ++l)
                                    product(a * L + l, out, b * R + r) += factor * gamma(l, in, r);
                        }
                }
            gammas[site] = std::move(product);
            if (site < last)
            {
                lambdas[site] = LambdaType::Ones(gammas[site].dimension(2));
                bondDimensions.Update(site, lambdas[site].size());
            }
        }
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            for (IndexType site = last; site > first; --site)
                RightCanonicalizeSite(site);
            for (IndexType bond = first; bond < last; ++bond)
            {
                const MatrixClass theta = ReshapeTheta(ContractTwoQubits(bond));
                DecomposeAndSetGammasImpl(theta, bond, bond + 1);
            }
        });
    }

    // A one-qubit unitary on `target`, applied where every control holds its value:
    // O = 1 + (product of the control projectors) (x) (U - 1). The two terms make O an operator
    // of bond dimension two along the chain, whatever the number of controls and wherever they
    // sit, so it is applied in place: no swaps, no ancillas and no 2^k matrix. Between the first
    // and the last of its sites each tensor becomes the direct sum of what the two terms make of
    // it; one sweep back makes those sites orthonormal from the right and one sweep forward cuts
    // every bond again, by its left lambda and with the limits the user has set, as a two-qubit
    // gate does. A unitary leaves the Schmidt values of the bonds outside its sites as they were,
    // so nothing outside is touched. The sites are positions in the chain.
    void ApplyMultiControlledSites(const MatrixClass &u, IndexType target, const std::vector<IndexType> &controls,
                                   const std::vector<bool> &controlValues)
    {
        const IndexType sites = static_cast<IndexType>(gammas.size());
        if (u.rows() != 2 || u.cols() != 2 || !u.allFinite())
            throw std::invalid_argument("A multi-controlled target matrix must be a finite 2x2 matrix");
        if (!ThreeSiteIsUnitary(u))
            throw std::invalid_argument("MPS applies a multi-controlled gate in place only for a unitary target");
        if (controls.size() != controlValues.size())
            throw std::invalid_argument("Each control needs its value");
        if (target < 0 || target >= sites)
            throw std::invalid_argument("Qubit index out of bounds");
        // -1: the operator is the identity there; 0 or 1: a control with that value; 2: the target
        std::vector<int> role(static_cast<size_t>(sites), -1);
        role[target] = 2;
        IndexType first = target, last = target;
        for (size_t k = 0; k < controls.size(); ++k)
        {
            const IndexType control = controls[k];
            if (control < 0 || control >= sites)
                throw std::invalid_argument("Qubit index out of bounds");
            if (role[control] != -1)
                throw std::invalid_argument("Controls must be distinct and differ from the target");
            role[control] = controlValues[k] ? 1 : 0;
        }
        if (controls.empty())
        {
            ApplySingleQubitUnitary(target, u);
            return;
        }
        if (u(0, 0) == 1. && u(1, 1) == 1. && u(0, 1) == 0. && u(1, 0) == 0.)
            return;

        // Only a completely empty physical slice certifies a control.
        // Validate every argument above before a mismatch can return early.
        size_t freeControls = 0;
        IndexType freeSite = 0;
        for (const auto control : controls)
        {
            const int bit = BasisBit(control);
            if (bit < 0)
            {
                ++freeControls;
                freeSite = control;
                first = std::min(first, control);
                last = std::max(last, control);
            }
            else if (role[control] != bit)
                return;
            else
                role[control] = -1;
        }
        if (first == last)
        {
            ApplySingleQubitUnitary(target, u);
            return;
        }
        const int bit = BasisBit(target);
        if (bit >= 0 && u(1 - bit, bit) == 0.)
        {
            if (u(bit, bit) == 1.)
                return;
            if (freeControls == 1)
            {
                MatrixClass phase = MatrixClass::Identity(2, 2);
                phase(role[freeSite], role[freeSite]) = u(bit, bit);
                ApplySingleQubitUnitary(freeSite, phase);
                return;
            }
        }

        PrepareInterval(first, last);
        InvalidateTensorReads();
        const MatrixClass difference = u - MatrixClass::Identity(2, 2);
        for (IndexType site = first; site <= last; ++site)
        {
            const GammaType &gamma = gammas[site];
            const IndexType L = gamma.dimension(0), R = gamma.dimension(2);
            const IndexType rowOffset = site == first ? 0 : L, colOffset = site == last ? 0 : R;
            GammaType sum(site == first ? L : 2 * L, 2, site == last ? R : 2 * R);
            sum.setZero();
            for (IndexType r = 0; r < R; ++r)
                for (IndexType p = 0; p < 2; ++p)
                    for (IndexType l = 0; l < L; ++l)
                    {
                        const std::complex<double> value = gamma(l, p, r);
                        // the first term: the tensor as it is
                        sum(l, p, r) = value;
                        // the second: the projector, U - 1, or the tensor again
                        if (role[site] == 2)
                        {
                            sum(rowOffset + l, 0, colOffset + r) += difference(0, p) * value;
                            sum(rowOffset + l, 1, colOffset + r) += difference(1, p) * value;
                        }
                        else if (role[site] == -1 || role[site] == p)
                            sum(rowOffset + l, p, colOffset + r) = value;
                    }
            gammas[site] = std::move(sum);
            if (site < last)
            {
                lambdas[site] = LambdaType::Ones(gammas[site].dimension(2));
                bondDimensions.Update(site, lambdas[site].size());
            }
        }
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            for (IndexType site = last; site > first; --site)
                RightCanonicalizeSite(site);
            for (IndexType bond = first; bond < last; ++bond)
            {
                const MatrixClass theta = ReshapeTheta(ContractTwoQubits(bond));
                DecomposeAndSetGammasImpl(theta, bond, bond + 1);
            }
        });
    }

    // The matrix of a one-qubit gate is 2x2 and that of a two-qubit gate 4x4. The number of qubits of a gate built
    // on a matrix comes from its rows alone, and the tensor updates read the entries of the size they expect: a
    // matrix of another shape (2x1, 3x3, 4x2) was read past its end, or applied as its upper left block.
    static void RequireGateMatrixSize(const MatrixClass &matrix, size_t gateQubits)
    {
        const IndexType size = gateQubits == 1 ? 2 : 4;
        if (matrix.rows() != size || matrix.cols() != size)
            throw std::invalid_argument(gateQubits == 1 ? "The matrix of a one-qubit gate must be 2x2"
                                                        : "The matrix of a two-qubit gate must be 4x4");
    }

    // A one- or two-qubit operator that is not unitary, as the one operator of a channel. One that leaves nothing of
    // the state throws std::domain_error and leaves the chain as it was, just like a refused channel.
    void ApplyFilter(const MatrixClass &matrix, size_t gateQubits, IndexType qubit, IndexType controllingQubit1)
    {
        // Construct the singleton directly. An initializer list would copy
        // the dense matrix twice before the trajectory calculation starts.
        const std::vector<MatrixClass> channel(1, matrix);
        if (gateQubits == 1)
            ApplyKrausOperator(channel, 0., qubit);
        else
            ApplyKrausOperator(channel, 0., qubit, controllingQubit1);
    }

    // Two- and three-qubit gates need to act on consecutive sites.
    // don't try to apply a gate that doesn't satisfy these conditions
    // use swap gates to move qubits around
    // this is wrapped up into a higher level simulator that swaps the qubits for you and maps them to minimize swaps
    // so this should not be used directly
    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t gateQubits = gate.getQubitsNumber();
        if (gateQubits < 1 || gateQubits > 2)
            throw std::invalid_argument("This MPS overload requires a one- or two-qubit gate");
        else if ((qubit < 0 || qubit >= static_cast<IndexType>(gammas.size())) ||
                 (gateQubits == 2 &&
                  (controllingQubit1 < 0 || controllingQubit1 >= static_cast<IndexType>(gammas.size()))))
            throw std::invalid_argument("Qubit index out of bounds");
        else if (gateQubits == 2 && std::abs(static_cast<int>(qubit) - static_cast<int>(controllingQubit1)) != 1)
            throw std::invalid_argument("Two qubit gates need to act on adjacent qubits");
        const auto &matrix = gate.getRawOperatorMatrix();
        RequireGateMatrixSize(matrix, gateQubits);
        if (!matrix.allFinite())
            throw std::invalid_argument("Gate matrix contains a non-finite value");

        // A matrix that is not unitary is no gate of the canonical path: it leaves the tensor of its site off the
        // orthonormal form and the Schmidt values of the other bonds stale, so that what was read, measured or
        // sampled after it on another qubit came from a state the chain no longer held (a qubit of a Bell pair whose
        // other qubit had been projected was still measured as 1 half the time), and it left the chain off its norm
        // where a two-qubit update did not happen to restore it. It is a filter, the one operator of a channel, and
        // is applied as one: weighed on the state, normalized, with the environments kept from there on (see
        // ApplyKrausOperator), as the three-qubit gates already apply theirs. Named gates declare unitarity
        // and AppliedGate tests its matrix once (see QuantumGate::isUnitary). Reusing one-site environments
        // requires a stricter check in ApplySingleQubitUnitary. A caller that knows its operator is a filter
        // can also call ApplyKrausOperator with it directly.
        if (!gate.isUnitary())
        {
            ApplyFilter(matrix, gateQubits, qubit, controllingQubit1);
            return;
        }

        if (gateQubits == 1)
        {
            ApplySingleQubitUnitary(qubit, matrix);
            return;
        }
        // A read must not switch an ordinary pair split to the environment-weighted algorithm.
        if (gaugeForReads)
            LeaveGaugeMode();
        ApplyTwoQubitGate(gate, qubit, controllingQubit1);
    }

    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1,
                   IndexType controllingQubit2) override
    {
        if (gate.getQubitsNumber() != 3)
        {
            ApplyGate(gate, qubit, controllingQubit1);
            return;
        }
        const auto &matrix = gate.getRawOperatorMatrix();
        ThreeSite::Validate(matrix, static_cast<IndexType>(gammas.size()), qubit, controllingQubit1, controllingQubit2,
                            true);
        const bool unitary = ThreeSite::IsUnitary(matrix);
        if (unitary)
            ApplyThreeQubitGate(gate, qubit, controllingQubit1, controllingQubit2, true);
        else
        {
            if ((matrix.array() == std::complex<double>(0.)).all())
                throw std::domain_error("A zero three-qubit operator cannot produce a normalized MPS");
            WithRollback([&]() { ApplyThreeQubitGate(gate, qubit, controllingQubit1, controllingQubit2, false); });
        }
    }

    void ApplyGates(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) override
    {
        for (size_t i = 0; i < gates.size();)
        {
            const size_t count = stageIndependentGates ? StagePairs(gates, i, nullptr) : 0;
            if (count)
                i += count;
            else
                ApplyGate(gates[i++]);
        }
    }

    // Both paths use the represented state's weights. By default the gate brings just its
    // exteriors into canonical form. With refresh enabled it uses orthonormal exteriors
    // and keeps explicit environments after a cut, as it does on a trajectory.
    void setThreeQubitEnvironmentRefresh(bool enable)
    {
        refreshThreeSiteEnvironments = enable;
    }

    bool getThreeQubitEnvironmentRefresh() const
    {
        return refreshThreeSiteEnvironments;
    }

    // Walks over the chain and, wherever a bond dimension is bigger than the currently set
    // bond dimension limit, contracts the two neighbour sites and re-splits them with a
    // truncated SVD to bring the bond dimension down to the limit. No gate is applied.
    // Useful after lowering the bond dimension limit with setLimitBondDimension once the
    // bonds have already grown beyond the new limit.
    void Trim() override
    {
        if (!limitSize)
            return; // nothing to trim against
        EnsureCanonical();

        // Use the same contraction and split as an identity gate. A different
        // summation order can break a Schmidt tie in the opposite direction.
        const Gates::TwoQubitsGate<MatrixClass> identity(MatrixClass::Identity(4, 4));
        for (IndexType qubit1 = 0; qubit1 < static_cast<IndexType>(lambdas.size()); ++qubit1)
            if (lambdas[qubit1].size() > chi)
                ApplyTwoQubitGate(identity, qubit1, qubit1 + 1, true);
    }

    void ReCanonicalize() override
    {
        RestoreCanonicalForm(true);
    }

    void RepairGauge()
    {
        RestoreCanonicalForm(false);
    }

    // The body of ReCanonicalize. Without `compress` the state is left as it is: the sweeps only drop the directions
    // the decompositions find without weight, and none of the cuts the user asked for (bond limit, singular value
    // threshold) is applied. That is what a read needs, see EnsureCanonical.
    void RestoreCanonicalForm(bool compress)
    {
        if (activeRollback.tensors)
            activeRollback.tensors->SaveRest(*this);
        // The sweeps below rebuild everything from the tensors: they need no environment and leave none stale.
        LeaveGaugeMode();
        if (lambdas.empty())
        {
            canonicalFormExact = true;
            weakBranchThreshold = 0.;
            return;
        }

        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            bool applyUserCompression = compress;
            bool reduced;
            do
            {
                const auto previousDimensions = getBondDimensions();
                // Repair the basis without trusting old Schmidt weights or dropping directions.
                for (IndexType site = static_cast<IndexType>(gammas.size()) - 1; site > 0; --site)
                    if (!IsSparseRightIsometry(gammas[site]))
                        RightCanonicalizeSite(site);

                // The right block is isometric, so adjoining the next tensor would
                // leave the nonzero singular values unchanged. Split just this site
                // and use its new Schmidt weights at the following bond.
                const auto purpose = applyUserCompression ? SplitPurpose::Update : SplitPurpose::Gauge;
                for (IndexType bond = 0; bond < static_cast<IndexType>(lambdas.size()); ++bond)
                    AdvanceLeftSpectrum(bond, purpose);

                // Truncation can stale earlier Schmidt spectra. Refresh until a pass
                // changes no dimensions; no bond can grow, so this terminates.
                reduced = getBondDimensions() != previousDimensions;
                // A relative cutoff must also hold for the refreshed spectra. Discarded
                // weight is a per-compression budget: do not spend it again on refresh.
                applyUserCompression = compress && truncationMode == TruncationMode::RelativeToMax;
            } while (reduced);
        });
        // The last pass changed no dimension, so it discarded nothing: every lambda is the Schmidt spectrum of its
        // bond and every tensor to the right of a bond is orthonormal.
        canonicalFormExact = true;
        weakBranchThreshold = 0.;
    }

    // false if measured 0, true if measured 1
    bool MeasureQubit(IndexType qubit) override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");

        const double rndVal = 1. - uniformZeroOne(rng);
        // After a cut or a Kraus step, use both exteriors for the draw and update
        // the projected site locally. Further measurements reuse these environments.
        if (!canonicalFormExact || (gaugeMode && !gaugeForReads))
            return ApplyOneSiteChannel({zeroProjection.getRawOperatorMatrix(), oneProjection.getRawOperatorMatrix()},
                                       rndVal, qubit, true) == 1;

        return MeasureCanonicalQubit(qubit, rndVal, static_cast<IndexType>(lambdas.size()));
    }

    std::unordered_map<IndexType, bool> MeasureQubits(const std::set<IndexType> &qubits) override
    {
        if (qubits.empty())
            return {};
        if (*qubits.begin() < 0 || *qubits.rbegin() >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");

        std::unordered_map<IndexType, bool> res;
        auto it = qubits.begin();
        // On an otherwise canonical chain a weak draw can require a check
        // against the tensors. Keep DrawCanonicalMeasurement for that case.
        // Noncanonical and persistent trajectories use certified suffix
        // Grams instead, including when a numerical cut set the weak guard.
        if (qubits.size() > 1 && qubits.size() == gammas.size() &&
            (gaugeMode || !canonicalFormExact || weakBranchThreshold == 0.))
            return MeasureRegister();
        if (qubits.size() > 1 && canonicalFormExact && !gaugeMode)
        {
            const auto last = --qubits.end();
            while (it != last)
            {
                const IndexType q = *it++;
                res[q] = MeasureCanonicalQubit(q, 1. - uniformZeroOne(rng), *it);
            }
        }
        // The last canonical measurement restores all remaining weights.
        for (; it != qubits.end(); ++it)
            res[*it] = MeasureQubit(*it);
        return res;
    }

  private:
    // A fully measured prefix has rank one. Contract its row into the next
    // site and weigh both outcomes against the same suffix Gram. An empty
    // Gram denotes an orthonormal suffix. Normalize the carried row by its
    // own norm since a common scale cancels in the next conditional draw.
    std::unordered_map<IndexType, bool> MeasureRegister()
    {
        if (gaugeMode || !canonicalFormExact)
            PrepareSampling();
        std::unordered_map<IndexType, bool> result;
        result.reserve(gammas.size());
        std::vector<bool> bits(gammas.size());
        Eigen::RowVectorXcd prefix = Eigen::RowVectorXcd::Ones(1), branches;
        for (IndexType q = 0; q < static_cast<IndexType>(gammas.size()); ++q)
        {
            const auto &site = gammas[q];
            const IndexType rank = site.dimension(2);
            branches.noalias() = prefix * Eigen::Map<const MatrixClass>(site.data(), site.dimension(0), 2 * rank);
            // Columns interleave the physical index with the outgoing bond.
            const Eigen::Map<const MatrixClass> pair(branches.data(), 2, rank);
            MatrixClass scratch;
            const auto *metric = SamplingEnvironment(q, scratch);
            const auto weight = [&](IndexType s) {
                if (!metric)
                    return pair.row(s).squaredNorm();
                return SuffixWeight(q, *metric, pair.row(s));
            };
            const double weights[] = {weight(0), weight(1)};
            const double total = weights[0] + weights[1];
            if (!(total > 0.) || !std::isfinite(total))
                throw std::domain_error("MPS measurement has no finite nonzero norm");
            const double draw = 1. - uniformZeroOne(rng);
            // Match the corresponding single-site draw, including its tie convention.
            size_t selected = 0;
            const bool close = std::abs(draw * total - weights[0]) <= DensityRounding * total;
            if (close)
                selected = ResolveCloseDraw(q, prefix, draw).first;
            else if (gaugeMode)
                DrawOperator(weights, 2, total, 0., draw, selected);
            else
                selected = !PickZeroMeasurement(draw, weights[0] / total);
            const bool bit = selected != 0;
            bits[q] = bit;
            result.emplace(q, bit);
            if (close)
            {
                // The initial product can have rounded the selected row to
                // zero. Carry the same compensated row used for the draw.
                Eigen::RowVectorXcd next(rank);
                TransferSite(Eigen::Map<MatrixClass>(next.data(), 1, rank), prefix, Slice(site, bit), true);
                prefix = next / next.stableNorm();
            }
            else
                prefix = pair.row(bit) / std::sqrt(metric ? pair.row(bit).squaredNorm() : weights[selected]);
        }
        const bool discarded = schmidtValuesDiscarded;
        setToBasisState(bits);
        schmidtValuesDiscarded = discarded;
        gammas.back()(0, bits.back(), 0) = prefix[0];
        return result;
    }

    bool WeakIncomingBond(IndexType site) const
    {
        return site > 0 && lambdas[site - 1].tail(1)[0] < std::sqrt(std::numeric_limits<double>::epsilon());
    }

    // Projecting orthonormal rows onto the columns of V loses a positive
    // semidefinite Gram matrix. Its diagonal bounds every off-diagonal.
    // A weak incoming Schmidt value can hide this loss in the weighted norm.
    bool LostRightIsometry(IndexType site) const
    {
        if (!WeakIncomingBond(site))
            return false;
        const auto &b = gammas[site];
        const Eigen::Map<const MatrixClass> rows(b.data(), b.dimension(0), 2 * b.dimension(2));
        return (rows.rowwise().squaredNorm().array() - 1.).abs().maxCoeff() > DensityRounding;
    }

    bool MeasureCanonicalQubit(IndexType qubit, double rndVal, IndexType next)
    {
        const auto [zeroMeasured, probability] = DrawCanonicalMeasurement(qubit, rndVal);
        const auto &projection =
            zeroMeasured ? zeroProjection.getRawOperatorMatrix() : oneProjection.getRawOperatorMatrix();
        MatrixClass projMat = projection / std::sqrt(probability);
        const QC::Gates::SingleQubitGate projOp(std::move(projMat));

        InvalidateTensorReads();
        ApplySingleQubitGate(projOp, qubit);

        // A local projection cannot grow any Schmidt rank. Propagate its
        // conditional weights up to the next requested site without spending
        // a compression budget or applying a newly lowered cap.
        const auto refresh = [&](IndexType q, SplitPurpose purpose = SplitPurpose::Projection) {
            DecomposeAndSetGammasImpl(ConstructTheta(projOp, q, true, false, false), q, q + 1, purpose,
                                      lambdas[q].size());
        };
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            IndexType repair = qubit;
            for (IndexType q = qubit; q < next && lambdas[q].size() > 1; ++q)
            {
                refresh(q);
                if (q > qubit && LostRightIsometry(q))
                    repair = q;
            }
            // Rebuild these rows as right singular vectors. A gauge pass
            // preserves support and never applies a second rank cutoff.
            for (IndexType q = repair; q > qubit; --q)
                if (lambdas[q - 1].size() > 1)
                    refresh(q - 1, SplitPurpose::Gauge);
            for (IndexType q = qubit; q > 0 && lambdas[q - 1].size() > 1; --q)
                refresh(q - 1);
        });

        return !zeroMeasured;
    }

  public:
    // One-site operator products may be non-Hermitian, so the result is complex.
    // Only the affected physical interval is contracted.
    std::complex<double> ExpectationValue(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) override
    {
        return ExpectationValueImpl(gates, nullptr);
    }

    std::vector<std::complex<double>> ExpectationValues(const std::vector<std::string> &paulis) const
    {
        if (paulis.empty())
            return {};
        std::vector<std::complex<double>> result;
        RunMaybeSingleThreaded(enableMultithreading, [&]() { result = ExpectationValuesImpl(paulis); });
        return result;
    }

    // Sampling needs the block to the right of every site. On an exact canonical form it is orthonormal; otherwise
    // its environments are computed once and serve every sample until the chain changes (see EnvironmentsForRead).
    std::unordered_map<IndexType, bool> MeasureNoCollapse() override
    {
        return SampleAllSites(nullptr);
    }

    // Brings every right environment up to date, where the chain keeps or needs them, inside the threading guard:
    // the samples then only read them.
    void PrepareSampling()
    {
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            EnvironmentsForRead(0);
            if (gaugeMode && !lambdas.empty() && !BoundedEnvironments())
            {
                MatrixClass scratch;
                DenseRightEnvironment(0, scratch);
#ifndef NDEBUG
                // The sample loop accesses the remaining right blocks directly. Check them once per batch.
                for (IndexType b = 1; b < static_cast<IndexType>(lambdas.size()); ++b)
                    assert(CheckRightGram(b));
#endif
            }
        });
    }

    std::unordered_map<IndexType, bool> MeasureNoCollapse(const std::set<IndexType> &qubits) override
    {
        return SampleSubset(qubits, nullptr);
    }

    // The base class answers from the canonical form: the squared lambdas to the left of the site, orthonormal
    // tensors to its right. When the chain keeps explicit environments, or when gates have left that form
    // approximate by discarding Schmidt values, the probability is taken from the environments of the site instead.
    double GetProbability(IndexType qubit, bool zeroVal = true) const override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        if (!gaugeMode && canonicalFormExact)
        {
            const double p = MPSSimulatorBase::GetProbability(qubit, zeroVal);
            if (!WeakPopulation(p))
                return p;
            const IndexType bit = zeroVal ? 0 : 1;
            double resolved;
            RunMaybeSingleThreaded(enableMultithreading,
                                   [&]() { resolved = DensityFromTensors(qubit)(bit, bit).real(); });
            return ClampProbability(resolved);
        }

        MPSSimulatorImpl *const self = const_cast<MPSSimulatorImpl *>(this);
        Eigen::Matrix2cd rho;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            self->EnvironmentsForRead(qubit);
            rho = self->SiteDensity(qubit);
        });
        return ClampProbability(rho(zeroVal ? 0 : 1, zeroVal ? 0 : 1).real());
    }

    VectorClass getRegisterStorage() const override
    {
        if (gammas.size() >= 32 || gammas.size() > sizeof(size_t) * 4 || !HasWeakPair())
            return MPSSimulatorBase::getRegisterStorage();
        return ReadFilteredState(nullptr);
    }

    using MPSSimulatorBase::getBasisStateAmplitude;

    std::complex<double> getBasisStateAmplitude(std::vector<bool> &state) const override
    {
        if (!HasWeakPair())
            return MPSSimulatorBase::getBasisStateAmplitude(state);
        state.resize(gammas.size(), false);
        return ReadFilteredState(&state)[0];
    }

    // Saving must not switch the live trajectory to a different gauge. A
    // read-only cache can be dropped on restore, while a persistent gauge
    // needs explicit Grams rebuilt from the stored tensors.
    std::shared_ptr<MPSSimulatorStateInterface> getState() const override
    {
        auto state = std::static_pointer_cast<MPSSimulatorBaseState>(MPSSimulatorBase::getState());
        state->persistentGauge = gaugeMode && !gaugeForReads;
        state->filteredGauge = localTrajectory == LocalTrajectory::Filtered;
        return state;
    }

    void setState(const std::shared_ptr<MPSSimulatorStateInterface> &state) override
    {
        if (state)
            LeaveGaugeMode();
        MPSSimulatorBase::setState(state);
        RestoreGaugeMode(state);
    }

    void setStateDestructive(std::shared_ptr<MPSSimulatorStateInterface> &state) override
    {
        if (state)
            LeaveGaugeMode();
        MPSSimulatorBase::setStateDestructive(state);
        RestoreGaugeMode(state);
    }

    void Clear() override
    {
        LeaveGaugeMode();
        MPSSimulatorBase::Clear();
    }

    void InitOnesState() override
    {
        LeaveGaugeMode();
        MPSSimulatorBase::InitOnesState();
    }

    // setToQubitState and setToBasisState are not overridden: the base class resets the chain through Clear(), which
    // ends the gauge mode above, and only once it has accepted its argument. A basis state that does not fit the
    // register is refused (or ignored) before anything changes, and the chain then keeps its environments too.

    // -----------------------------------------------------------------------------------------------------------------
    // Quantum trajectories: one Kraus operator of a channel, drawn with the probability the state gives it.
    //
    // A non-unitary one-site operator takes the chain out of the canonical form every other operation here relies on:
    // the tensor it acts on is no longer right-orthonormal, and the stored lambdas no longer describe the blocks to
    // the left of the bonds on its right. Restoring the form costs a sweep of decompositions over the chain, as a
    // measurement does, and a noisy circuit applies such an operator after every gate.
    //
    // Instead, from the first such operator on, the chain keeps its environments explicitly ('gauge mode'): for each
    // bond the Gram matrix of the block to its left and of the block to its right, cached and recomputed only across
    // the sites that changed since they were last used. Then
    //  - the reduced density matrix of a site, which gives the probability of every Kraus operator, costs a few
    //    matrix products, and applying the operator drawn leaves all the other tensors as they are;
    //  - a two-qubit gate weighs its decomposition by the two environments instead of the left lambda, so that its
    //    singular values are the Schmidt values of the bond and cutting them is the optimal truncation, exactly as
    //    in the canonical form (see DecomposeWithEnvironments);
    //  - a unitary one-qubit gate changes no environment.
    // Measurements and expectation values can use these environments directly. A snapshot stores the
    // persistent gauge marker, and a restored chain rebuilds these environments lazily.

    // Reduced density matrix of one site: rho(s, s') = <s| rho |s'>. The state is not changed. On a chain whose gates
    // have discarded Schmidt values the canonical form no longer gives the environments of the site: they are
    // computed from the tensors and kept for the reads that follow, as for the other reads (see
    // EnvironmentsForRead), so the gates after this one are those of a chain that was not read.
    MatrixClass LocalDensityMatrix(IndexType qubit)
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        Eigen::Matrix2cd rho;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            EnvironmentsForRead(qubit);
            rho = SiteDensity(qubit);
            if (!gaugeMode && (WeakPopulation(rho(0, 0).real()) || WeakPopulation(rho(1, 1).real())))
                rho = DensityFromTensors(qubit);
        });
        return rho;
    }

    static void RequireKrausDraw(double random)
    {
        if (!(random >= 0. && random < 1.))
            throw std::invalid_argument("A Kraus draw must be in [0, 1)");
    }

    // One step of a trajectory through the channel rho -> sum_k E_k rho E_k^dagger on one site: applies one of the
    // 2x2 operators, chosen with the probability the state gives it, and renormalizes. `random` is uniform in
    // [0, 1). Trace preservation is not checked: the weights are taken relative to their sum. Returns the index of
    // the operator applied.
    //
    // Precision, as for the statevector (QubitRegister::ApplyKrausOperator). A weight that is a small part of what
    // its terms add up to is read again from the tensors, on the canonical form, and one below (64 epsilon)^2
    // times the bound on those terms counts as none: it is what the rounding of amplitudes that cancel leaves.
    // Such an operator is never drawn, and when none is left the call throws std::domain_error with the largest
    // weight found and the bound it fell below. This refuses, too, a branch that small which is exact.
    size_t ApplyKrausOperator(const std::vector<MatrixClass> &kraus, double random, IndexType qubit)
    {
        RequireKrausDraw(random);
        if (CanUseCappedUnitary(qubit))
        {
            double weight = 0.;
            const size_t selected = detail::MPSKrausPlan::TryLocalDraw(kraus, random, weight);
            if (selected < kraus.size())
            {
                ApplyLocalTrajectory(qubit, kraus[selected] / std::sqrt(weight));
                return selected;
            }
        }
        return ApplyOneSiteChannel(kraus, random, qubit);
    }

    size_t ApplyKrausOperator(const CompiledKraus &kraus, double random, IndexType qubit)
    {
        RequireKrausDraw(random);
        kraus.RequireArity(1);
        const size_t selected = kraus.TryConstantDraw(random);
        if (selected < kraus.size() && ((!limitSize && !limitEntanglement) || CanUseCappedUnitary(qubit)))
        {
            ApplyLocalTrajectory(qubit, kraus.MPSPlan().unitaries[selected]);
            return selected;
        }
        return ApplyOneSiteChannel(kraus.Operators(), random, qubit, false, &kraus);
    }

  private:
    // A rescaling by a few ulps can change the numerical rank of a
    // later split and hence the meeting point for a routed gate. Keep
    // the original normalization until the allowed ranks are filled
    // and the smallest retained singular values are well resolved.
    bool CanUseCappedUnitary(IndexType site) const
    {
        // At cap two a later jump can collapse the only nontrivial
        // direction. Even a few ulps from a fresh split can then change
        // the next rank and route. Retain the density normalization there.
        return localTrajectory == LocalTrajectory::Unitary && ResolvedCappedSite(site) &&
               (leftValid <= rightValid || (chi > 2 && HasSplitBond(site)));
    }

    bool ResolvedCappedSite(IndexType site) const
    {
        if (!limitSize || chi == 1 || limitEntanglement || keepNonzeroSingularValues || site < 0 ||
            site >= static_cast<IndexType>(gammas.size()) || WeakPhysicalSlices(gammas[site]))
            return false;
        // Walk from both ends. At depth d the physical dimension bounds
        // the rank by 2^d, even if the configured cap is larger.
        IndexType rank = 1;
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        for (IndexType i = 0; i < (bonds + 1) / 2; ++i)
        {
            rank = rank <= chi / 2 ? 2 * rank : chi;
            for (IndexType b : {i, bonds - i - 1})
                if (lambdas[b].size() != rank ||
                    !(lambdas[b][rank - 1] >= std::sqrt(std::numeric_limits<double>::epsilon())))
                    return false;
        }
        return true;
    }

    // A normalized pair split leaves both Grams on the middle bond
    // implicit. Neither the stored dimensions nor overlapping cache
    // ranges alone certify that property.
    bool HasSplitBond(IndexType site) const
    {
        for (IndexType bond : {site - 1, site})
            if (rightValid <= bond && bond < leftValid && ImplicitGram(leftEnv[bond]) && ImplicitGram(rightEnv[bond]) &&
                std::abs(lambdas[bond].squaredNorm() - 1.) <= DensityRounding)
                return true;
        return false;
    }

    void ApplyLocalTrajectory(IndexType site, const MatrixClass &unitary)
    {
        if (site < 0 || site >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        // The physical unitary cancels against its adjoint in both
        // environments, including the implicit pair just produced.
        ApplySingleQubitUnitary(site, unitary);
    }

    void ApplyTrajectoryGate(IndexType site, const MatrixClass &matrix)
    {
        gaugeForReads = false;
        ApplySingleQubitGate(gammas[site], matrix);
        leftValid = std::min(leftValid, site);
        rightValid = std::max(rightValid, site);
    }

    // Drawing can start an environment cache. Discard it on refusal so the next gate takes
    // the original path. Existing read caches become persistent only after a successful draw.
    // Only the rare recheck on a recanonicalized chain needs a tensor backup.
    template <class Operation> void RunKrausStep(Operation &&operation)
    {
        const bool hadEnvironments = gaugeMode;
        const auto previousTrajectory = localTrajectory;
        try
        {
            RunMaybeSingleThreaded(enableMultithreading, operation);
        }
        catch (...)
        {
            if (!hadEnvironments)
            {
                if (gaugeMode)
                    LeaveGaugeMode();
                localTrajectory = previousTrajectory;
            }
            throw;
        }
    }

    template <int D>
    static bool InspectChannel(const std::vector<MatrixClass> &operators, const CompiledKraus *compiled = nullptr)
    {
        if (compiled)
        {
            compiled->RequireArity(D == 2 ? 1 : 2);
            return compiled->HasExtremeColumns(detail::MPSKrausPlan::ColumnLimit<D>);
        }
        if (operators.empty())
            throw std::invalid_argument("A channel must contain at least one Kraus operator");
        bool extreme = false;
        for (const auto &op : operators)
            extreme |= detail::MPSKrausPlan::ExtremeChannelColumn<D>(op);
        return extreme;
    }

    // Only the reach depends on column norms. Retain the original
    // E rho E^dagger evaluation for weights, including at a draw boundary.
    template <int D>
    static double ChannelReach(const Eigen::Matrix<std::complex<double>, D, D> &op,
                               const Eigen::Matrix<std::complex<double>, D, D> &rho, double weight, size_t k,
                               const CompiledKraus *compiled)
    {
        double reach = 0.;
        if (compiled && compiled->HasSafeEffects())
        {
            const auto &columns = compiled->ColumnWeights(k);
            for (int a = 0; a < D; ++a)
                reach += columns[a] * rho(a, a).real();
            // The cached Gram diagonal can round differently from Eigen's
            // column norm. Use the latter for every potentially doubtful
            // weight so the threshold and its uncertainty remain unchanged.
            if (weight > 2. * UnresolvedWeight * D * reach)
                return D * reach;
            reach = 0.;
        }
        for (int a = 0; a < D; ++a)
            reach += op.col(a).squaredNorm() * rho(a, a).real();
        return D * reach;
    }

    // Only a common positive scale cancels from the trajectory draw, its
    // cancellation bound and the normalized output (including its phase).
    template <class Absent>
    static std::vector<MatrixClass> BalancedChannel(const std::vector<MatrixClass> &operators, Absent absent)
    {
        auto result = operators;
        double maximum = 0., smallest = std::numeric_limits<double>::max();
        for (const auto &op : result)
            for (IndexType col = 0; col < op.cols(); ++col)
            {
                const auto column = op.col(col);
                const double size = std::max(column.real().cwiseAbs().maxCoeff(), column.imag().cwiseAbs().maxCoeff());
                maximum = std::max(maximum, size);
                if (size > 0.)
                    smallest = std::min(smallest, size);
            }
        // Preserve the rank of a scaled full-rank operator. Only widely
        // separated scales need exact support to keep the smaller columns
        // from disappearing when a large, unused column sets the scale.
        if (smallest < maximum * 0x1p-240)
        {
            maximum = 0.;
            for (IndexType col = 0; col < result.front().cols(); ++col)
                if (absent(col))
                    for (auto &op : result)
                        op.col(col).setZero();
            for (const auto &op : result)
                maximum = std::max({maximum, op.real().cwiseAbs().maxCoeff(), op.imag().cwiseAbs().maxCoeff()});
        }
        int exponent = 0;
        std::frexp(maximum, &exponent);
        for (auto &op : result)
            ThreeSite::ScalePowerOfTwo(op, -exponent);
        return result;
    }

    // At a zero draw the first positive weight wins, even if its square
    // is below double range. Also recheck a family made entirely of weak
    // branches before dividing by a rounded subnormal weight.
    static bool NeedsScaledDraw(double total, double first, double draw)
    {
        return total < 0x1p-970 || (draw == 0. && first < 0x1p-970);
    }

    size_t ScaledChannelDraw(const std::vector<MatrixClass> &ops, double draw, IndexType site, bool reversed = false,
                             bool centerPair = false)
    {
        if (centerPair)
        {
            // Orthogonalize the exteriors before any SVD can mix a tiny amplitude
            // with a large one. A full boundary transfers its rows directly. The
            // pair now carries both exterior scales and its incoming lambda is I.
            LeaveGaugeMode();
            for (IndexType i = 0; i < site; ++i)
                LeftCanonicalizeSite(i, true);
            for (IndexType i = static_cast<IndexType>(gammas.size()) - 1; i > site + 1; --i)
                RightCanonicalizeSite(i, true);
        }
        else if (gaugeMode || !CanReuseCanonicalGrams())
            RestoreCanonicalForm(false);
        const IndexType dim = ops.front().rows(), left = gammas[site].dimension(0);
        const IndexType right = gammas[site + (dim == 4)].dimension(2);
        MatrixClass input(left * right, dim);
        const auto row = [&](int a) { return (reversed ? a % 2 : a / 2) * left; };
        const auto col = [&](int a) { return (reversed ? a / 2 : a % 2) * right; };
        const MatrixClass theta = dim == 4 ? ReshapeTheta(ContractTwoQubits(site)) : MatrixClass{};
        int shifts[4]{};
        for (IndexType a = 0; a < dim; ++a)
        {
            Eigen::Map<MatrixClass> slice(input.col(a).data(), left, right);
            if (dim == 2)
                slice = Slice(gammas[site], a);
            else
                slice = theta.block(row(a), col(a), left, right);
            std::frexp(std::max(slice.real().cwiseAbs().maxCoeff(), slice.imag().cwiseAbs().maxCoeff()), shifts + a);
            ThreeSite::ScalePowerOfTwo(slice, -shifts[a]);
        }

        // Balance each map at the scale of its occupied input terms.
        // Include all terms in the reach, so lifting never turns
        // cancellation below the existing relative floor into a branch.
        const auto evaluate = [&](const MatrixClass &op, MatrixClass &out, int &exponent) {
            exponent = -4096;
            for (IndexType a = 0; a < dim; ++a)
            {
                const double peak =
                    std::max(op.col(a).real().cwiseAbs().maxCoeff(), op.col(a).imag().cwiseAbs().maxCoeff());
                if (peak && !EmptyPhysicalSlice(input.col(a)))
                    exponent = std::max(exponent, shifts[a] + std::ilogb(peak));
            }
            if (exponent == -4096)
                return 0.;
            out.setZero(left * right, dim);
            double reach = 0., norm = 0.;
            for (IndexType a = 0; a < dim; ++a)
            {
                if (EmptyPhysicalSlice(input.col(a)))
                    continue;
                MatrixClass column = op.col(a);
                ThreeSite::ScalePowerOfTwo(column, shifts[a] - exponent);
                for (IndexType b = 0; b < dim; ++b)
                    if (column(b, 0) != std::complex<double>{})
                        for (IndexType j = 0; j < input.rows(); ++j)
                        {
                            const auto term = column(b, 0) * input(j, a);
                            out(j, b) += term;
                            const double lambda = site ? lambdas[site - 1][j % left] : 1.;
                            reach = std::hypot(reach, lambda * std::abs(term));
                        }
            }
            for (IndexType b = 0; b < dim; ++b)
                for (IndexType j = 0; j < input.rows(); ++j)
                    norm = std::hypot(norm, (site ? lambdas[site - 1][j % left] : 1.) * std::abs(out(j, b)));
            return norm >= AmplitudeRounding * std::sqrt(double(dim)) * reach ? norm : 0.;
        };
        MatrixClass out;
        std::vector<int> exponents(ops.size());
        std::vector<double> weights(ops.size());
        int common = -4096;
        size_t chosen = ops.size();
        double selectedNorm = 0.;
        for (size_t k = 0; k < ops.size(); ++k)
        {
            const double norm = evaluate(ops[k], out, exponents[k]);
            if (!(norm > 0.))
                continue;
            if (chosen == ops.size())
                chosen = k;
            if (draw == 0. || ops.size() == 1)
            {
                selectedNorm = norm;
                break;
            }
            int shift = 0;
            const double fraction = std::frexp(norm, &shift);
            weights[k] = fraction * fraction;
            exponents[k] += shift;
            common = std::max(common, exponents[k]);
        }
        if (chosen == ops.size())
            ThrowNoProbability(0., 0.);
        if (selectedNorm == 0.)
        {
            double total = 0.;
            for (size_t k = 0; k < ops.size(); ++k)
                total += weights[k] = std::ldexp(weights[k], 2 * (exponents[k] - common));
            DrawOperator(weights.data(), ops.size(), total, 0., draw, chosen);
            int exponent = 0;
            selectedNorm = evaluate(ops[chosen], out, exponent);
        }
        out /= selectedNorm;
        if (!out.allFinite())
            throw std::domain_error("Kraus branch normalization exceeds the tensor range");
        MatrixClass applied;
        if (dim == 4)
            applied.resize(2 * left, 2 * right);
        for (IndexType a = 0; a < dim; ++a)
        {
            const Eigen::Map<const MatrixClass> slice(out.col(a).data(), left, right);
            if (dim == 2)
                Eigen::Map<MatrixClass, 0, Eigen::OuterStride<>>(gammas[site].data() + a * left, left, right,
                                                                 Eigen::OuterStride<>(2 * left)) = slice;
            else
                applied.block(row(a), col(a), left, right) = slice;
        }
        if (dim == 4)
            DecomposeAndSetGammasImpl(applied, site, site + 1);
        RestoreCanonicalForm(false);
        return chosen;
    }

    // With at most one input per output row, K^dagger K is diagonal.
    // Dimensions and finiteness have already been checked by InspectChannel.
    template <int D> static bool UsesOnlyPopulations(const std::vector<MatrixClass> &ops, const CompiledKraus *compiled)
    {
        if (compiled)
            return compiled->IsRowSparse();
        for (const auto &op : ops)
            for (int r = 0; r < D; ++r)
            {
                bool occupied = false;
                for (int c = 0; c < D; ++c)
                    if (op(r, c) != 0.)
                    {
                        if (occupied)
                            return false;
                        occupied = true;
                    }
            }
        return true;
    }

    // MeasureQubit draws 1 - uniformZeroOne(rng), so its internal draw may equal one.
    size_t ApplyOneSiteChannel(const std::vector<MatrixClass> &operators, double random, IndexType qubit,
                               bool measurement = false, const CompiledKraus *compiled = nullptr)
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        std::vector<MatrixClass> balanced;
        if (InspectChannel<2>(operators, compiled))
        {
            balanced = BalancedChannel(operators,
                                       [&](IndexType col) { return EmptyPhysicalSlice(Slice(gammas[qubit], col)); });
            compiled = nullptr; // Occupied columns and their scale can differ from the original family.
        }
        const auto &kraus = balanced.empty() ? operators : balanced;
        size_t chosen = 0;
        RunKrausStep([&]() {
            // A projector can amplify a numerical cut even when its weight is well resolved
            // relative to its reach. Establish the full Grams before the first draw. Use the
            // unscaled weights: dividing the chosen operator by sqrt(weight) normalizes the
            // resulting state and avoids rescaling a site before the draw can be refused.
            if (!gaugeMode && !CanReuseCanonicalGrams())
            {
                // A just-completed canonical pair split still certifies
                // its exteriors. Avoid sweeping them again on first entry.
                const bool fresh = localTrajectory == LocalTrajectory::CanonicalPair && !measurement &&
                                   (qubit == canonicalBond || qubit == canonicalBond + 1) &&
                                   weakBranchThreshold == 0. && ResolvedCappedSite(qubit);
                EnterGaugeMode();
                if (fresh)
                {
                    leftValid = canonicalBond + 1;
                    rightValid = canonicalBond;
                }
            }
            // Compute both populations independently. Subtracting one
            // from unity loses weak branches and shifts close draws.
            const bool populations = limitSize && !limitEntanglement && !measurement && balanced.empty() && gaugeMode &&
                                     !gaugeForReads && HasSplitBond(qubit) && UsesOnlyPopulations<2>(kraus, compiled);
            Eigen::Matrix2cd rho = SiteDensity(qubit, populations);
            // Stack storage for the usual few operators: the weight of each, and its reach when it is in doubt.
            double fewWeights[16], fewReaches[16];
            std::vector<double> manyValues(kraus.size() > 16 ? 2 * kraus.size() : 0);
            double *const weights = kraus.size() > 16 ? manyValues.data() : fewWeights;
            double *const reaches = kraus.size() > 16 ? manyValues.data() + kraus.size() : fewReaches;
            double total = 0., doubt = 0.;
            for (size_t k = 0; k < kraus.size(); ++k)
            {
                const Eigen::Matrix2cd e = kraus[k];
                const double weight = (e * rho * e.adjoint()).trace().real();
                // The bound on the terms of that trace, 2 sum_a |column a of E|^2 rho(a, a): see UnresolvedWeight.
                const double reach = ChannelReach(e, rho, weight, k, compiled);
                weights[k] = weight > 0. ? weight : 0.;
                if (weight >= UnresolvedWeight * reach)
                    reaches[k] = -1.; // resolved
                else
                {
                    reaches[k] = reach;
                    doubt += DensityRounding * reach;
                }
                total += weights[k];
            }

            if (NeedsScaledDraw(total, weights[0], random))
            {
                WithRollback([&]() { chosen = ScaledChannelDraw(operators, random, qubit); });
                return;
            }
            // Whether the weights were read on the canonical form, which the draw below then leaves to be applied.
            bool canonical = false;
            if (doubt == 0.)
            {
                if (!std::isfinite(total) || total <= 0.)
                    throw std::domain_error("No Kraus operator has any probability on this state");
                if (measurement && std::abs(random * total - weights[0]) <= DensityRounding * total)
                {
                    const auto [bit, weight] = ResolveCloseDraw(qubit, BoundaryQR(qubit - 1, true, true), random);
                    chosen = bit;
                    weights[chosen] = weight;
                }
                else
                    DrawOperator(weights, kraus.size(), total, 0., random, chosen);
            }
            else if (!(std::isfinite(total) && total > 0. &&
                       DrawOperator(weights, kraus.size(), total, doubt, random, chosen) && reaches[chosen] < 0.))
            {
                // A weight in doubt decides the draw, or is the one drawn. The environments are Gram matrices: they
                // hold a weight to the rounding of their largest entry, and the norm of what a nearly orthogonal
                // operator leaves is below that. The canonical form is restored instead, where the weights are
                // sums of squares of the tensor of the site (see CanonicalSiteWeight); they are all read there
                // before anything is drawn, so that a weight that is there is found whatever the rounding made of
                // it, and one that is not there is not drawn.
                WithRollback([&]() {
                    RestoreCanonicalForm(false);
                    total = 0.;
                    double largest = 0., cutoffOfLargest = 0.;
                    for (size_t k = 0; k < kraus.size(); ++k)
                    {
                        double reach = 0.;
                        const double weight = CanonicalSiteWeight(qubit, kraus[k], reach);
                        const double cutoff = AmplitudeRounding * AmplitudeRounding * reach;
                        if (weight > largest)
                        {
                            largest = weight;
                            cutoffOfLargest = cutoff;
                        }
                        weights[k] = weight >= cutoff ? weight : 0.;
                        total += weights[k];
                    }
                    if (!std::isfinite(total) || total <= 0.)
                        ThrowNoProbability(largest, cutoffOfLargest);
                    DrawOperator(weights, kraus.size(), total, 0., random, chosen);
                });
                canonical = true;
            }

            const MatrixClass scaled = kraus[chosen] / std::sqrt(weights[chosen]);
            const Eigen::Matrix2cd drawn = kraus[chosen];
            // Read from the density matrix the weights came from; after the weights were read again on the canonical
            // form the branch below is taken whatever the operator.
            // A jump, reset or basis projector with a zero output row fixes the bit
            // exactly. The draw has already established a nonzero branch.
            const bool fixedBit = (drawn(0, 0) == 0. && drawn(0, 1) == 0.) || (drawn(1, 0) == 0. && drawn(1, 1) == 0.);
            const bool projects = fixedBit || ProjectionLike(drawn);
            const double gain = scaled.squaredNorm();
            const auto &gamma = gammas[qubit];
            // Rank tests can require coherences. So can the determinant
            // used to rebalance a large tensor. For gain <= 4 a row-sparse
            // update of entries <= 8 cannot exceed the balancing limit.
            if (populations && !fixedBit &&
                (projects ||
                 (gain <= 4. &&
                  Eigen::Map<const Eigen::VectorXcd>(gamma.data(), gamma.size()).cwiseAbs2().maxCoeff() > 8. * 8.)))
                rho = SiteDensity(qubit);
            const bool rankOne =
                !canonical && (fixedBit || (projects && (!keepNonzeroSingularValues || drawn.determinant() == 0.) &&
                                            LeavesOneState(drawn, rho, weights[chosen])));
            if (canonical || (!rankOne && projects))
            {
                // A near-null operator, of which what was a small part of the state is now most, or one that nearly
                // projects without leaving the site in one state: the lambdas know a small weight only to the
                // rounding of the largest, and explicit environments would go on from Gram matrices that have all
                // but lost their rank. The canonical form is rebuilt from the tensors, which also normalizes the
                // state from them; the scale applied here only keeps the numbers in range.
                ApplySingleQubitGate(gammas[qubit], scaled);
                NormalizeLoneSite();
                RestoreCanonicalForm(false);
                return;
            }
            // The environments are taken from the canonical form the first time, before the site changes. Those
            // kept for reads serve as well: from here on the chain holds a Kraus operator.
            EnterGaugeMode();
            const bool strong = gain > 16. * 16. && (gamma.dimension(0) > 1 || gamma.dimension(2) > 1);
            const auto update = [&]() {
                ApplyTrajectoryGate(qubit, scaled);
                if (strong || (!rankOne && (gain > 4. || rho.determinant().real() <= DensityRounding)))
                    BalanceAmplifiedSite(qubit);
                // Several moderate filters can produce the same contrast
                // as a single strong attenuation. Inspect the stored slices.
                if (!strong && !rankOne &&
                    ((drawn(0, 0) == 0. && drawn(1, 1) == 0.) || (drawn(0, 1) == 0. && drawn(1, 0) == 0.)) &&
                    WeakPhysicalSlices(gammas[qubit]) && !ExposeFilteredNeighbor(qubit, qubit + 1))
                    ExposeFilteredNeighbor(qubit, qubit - 1);
                // A projection leaves the site in one state. Split again
                // where the projection left it, after any large transfer.
                if (rankOne)
                    RegaugeSite(qubit, drawn);

                // Only a run of local unitaries can reuse this normalization.
                // A filter can change remote spectra without changing their
                // stored dimensions, even if it leaves both rows occupied.
                if (localTrajectory != LocalTrajectory::Filtered)
                {
                    const Eigen::Matrix2cd effect = drawn.adjoint() * drawn;
                    const bool scalar = !rankOne && CompiledKraus::ScalarEffect(effect);
                    localTrajectory = scalar ? LocalTrajectory::Unitary : LocalTrajectory::Filtered;
                }
            };
            if (!strong)
            {
                update();
                return;
            }
            // A large gain can magnify a rounding error in the original
            // weight. Check the actual state in its rebalanced basis. Only
            // the center and its two neighbors can have changed.
            WithRollback(
                [&]() {
                    update();
                    const double norm = SiteDensity(qubit).trace().real();
                    if (!(norm > DensityRounding) || !std::isfinite(norm))
                        throw std::domain_error("Unresolved norm after a strong MPS filter");
                    auto &gamma = gammas[qubit];
                    Eigen::Map<Eigen::VectorXcd>(gamma.data(), gamma.size()) /= std::sqrt(norm);
                },
                qubit ? qubit - 1 : 0, qubit + 2);
        });
        return chosen;
    }

  public:
    // The operators of a two-qubit channel: at least one, each a finite 4x4 matrix. The wrapper asks before it brings
    // the two qubits together, so that operators refused for what they are leave the chain as it was.
    static void RequireTwoQubitKrausOperators(const std::vector<MatrixClass> &kraus)
    {
        InspectChannel<4>(kraus);
    }

    static bool MayLeaveNothing(const MatrixClass *kraus, size_t count)
    {
        return detail::MPSKrausPlan::MayLeaveNothing(kraus, count);
    }

    // The same step for 4x4 operators on two neighbouring sites, `qubit` the low bit of the matrix index and
    // `controllingQubit1` the high one. The two-site tensor is built once. With the environments around it, it
    // gives the reduced density matrix of the pair, and so the probability of every operator; the operator drawn
    // is applied to that same tensor, which is then split in one decomposition weighed by the environments, as
    // for a two-qubit gate. The step costs what a gate costs, whatever the number of operators. The precision of
    // the weights, and what is refused for want of one, are those of the one-site step.
    size_t ApplyKrausOperator(const std::vector<MatrixClass> &operators, double random, IndexType qubit,
                              IndexType controllingQubit1)
    {
        return ApplyTwoSiteChannel(operators, random, qubit, controllingQubit1, nullptr);
    }

    size_t ApplyKrausOperator(const CompiledKraus &kraus, double random, IndexType qubit, IndexType controllingQubit1)
    {
        return ApplyTwoSiteChannel(kraus.Operators(), random, qubit, controllingQubit1, &kraus);
    }

  private:
    size_t ApplyTwoSiteChannel(const std::vector<MatrixClass> &operators, double random, IndexType qubit,
                               IndexType controllingQubit1, const CompiledKraus *compiled)
    {
        const IndexType sites = static_cast<IndexType>(gammas.size());
        if (qubit < 0 || qubit >= sites || controllingQubit1 < 0 || controllingQubit1 >= sites)
            throw std::invalid_argument("Qubit index out of bounds");
        if (std::abs(qubit - controllingQubit1) != 1)
            throw std::invalid_argument("Two-qubit Kraus operators need to act on adjacent qubits");
        RequireKrausDraw(random);
        const bool extreme = InspectChannel<4>(operators, compiled);
        if (extreme)
            compiled = nullptr; // Recompute the reach after balancing on the active input columns.
        const IndexType qubit1 = std::min(qubit, controllingQubit1), qubit2 = qubit1 + 1;
        // The left site is the high bit of the operators' index, unless it is `qubit`.
        const bool reversed = qubit < controllingQubit1;
        size_t chosen = 0;
        Eigen::Matrix4cd drawnOp;
        bool decomposed = false, projects = false;
        RunKrausStep([&]() {
            const bool canonicalInput = !gaugeMode && CanReuseCanonicalGrams();
            EnterGaugeMode();
            const IndexType bonds = static_cast<IndexType>(lambdas.size());
            // theta(j * szl + l, k * szr + r), with j and k the states of the left and of the right site
            const MatrixClass theta = ReshapeTheta(ContractTwoQubits(qubit1));
            const IndexType szl = theta.rows() / 2, szr = theta.cols() / 2;
            MatrixClass weighted = theta;
            MatrixClass scratch;
            bool explicitExterior = false;
            if (qubit1 > 0)
            {
                const MatrixClass *left = DenseLeftEnvironment(qubit1 - 1, scratch);
                explicitExterior = left != nullptr;
                for (IndexType j = 0; j < 2; ++j)
                {
                    auto rows = weighted.middleRows(j * szl, szl);
                    if (left)
                        rows.noalias() = *left * theta.middleRows(j * szl, szl);
                    else
                        rows = lambdas[qubit1 - 1].cwiseAbs2().asDiagonal() * theta.middleRows(j * szl, szl);
                }
            }
            if (const auto *right = qubit2 < bonds ? DenseRightEnvironment(qubit2, scratch) : nullptr)
            {
                explicitExterior = true;
                for (IndexType k = 0; k < 2; ++k)
                {
                    const MatrixClass block = weighted.middleCols(k * szr, szr) * right->transpose();
                    weighted.middleCols(k * szr, szr) = block;
                }
            }
            // Where the block of one state of the pair starts, the state given in the index of the operators.
            const auto row = [&](int index) { return (reversed ? index % 2 : index / 2) * szl; };
            const auto col = [&](int index) { return (reversed ? index / 2 : index % 2) * szr; };
            std::vector<MatrixClass> balanced;
            if (extreme)
                balanced = BalancedChannel(operators, [&](int index) {
                    return EmptyPhysicalSlice(theta.block(row(index), col(index), szl, szr));
                });
            const auto &kraus = extreme ? balanced : operators;

            // rho(a, b) = <a| rho |b> = sum conj(theta_b) (G theta_a H^T), with G and H the environments
            // With at most one input per output row the trace uses
            // only populations, even if several rows use the same input.
            const bool populationsOnly =
                (compiled || (limitSize && !limitEntanglement && !extreme)) && UsesOnlyPopulations<4>(kraus, compiled);
            Eigen::Matrix4cd rho;
            if (populationsOnly)
                rho.setZero();
            for (int a = 0; a < 4; ++a)
                for (int b = populationsOnly ? a : 0; b < (populationsOnly ? a + 1 : 4); ++b)
                    rho(a, b) = theta.block(row(b), col(b), szl, szr)
                                    .conjugate()
                                    .cwiseProduct(weighted.block(row(a), col(a), szl, szr))
                                    .sum();

            // The weight of each operator, and its reach when the weight is in doubt (see UnresolvedWeight).
            std::vector<double> weights(kraus.size()), reaches(kraus.size());
            double total = 0., doubt = 0.;
            for (size_t k = 0; k < kraus.size(); ++k)
            {
                const Eigen::Matrix4cd e = kraus[k];
                const double w = (e * rho * e.adjoint()).trace().real();
                const double reach = ChannelReach(e, rho, w, k, compiled);
                weights[k] = w > 0. ? w : 0.;
                if (w >= UnresolvedWeight * reach)
                    reaches[k] = -1.; // resolved
                else
                {
                    reaches[k] = reach;
                    doubt += DensityRounding * reach;
                }
                total += weights[k];
            }

            // A Gram can erase an entire populated slice before computing the
            // operator's reach. Test the original slice as well. A small draw or
            // a low-weight family can then require all weights in one basis.
            if (explicitExterior)
            {
                bool weak = false;
                for (int a = 0; a < 4 && !weak; ++a)
                    weak = rho(a, a).real() <= DensityRounding &&
                           !EmptyPhysicalSlice(theta.block(row(a), col(a), szl, szr));
                if (weak &&
                    (random <= DensityRounding || total <= DensityRounding ||
                     !DrawOperator(weights.data(), kraus.size(), total, DensityRounding * total, random, chosen) ||
                     weights[chosen] <= DensityRounding * kraus[chosen].squaredNorm()))
                {
                    WithRollback([&]() { chosen = ScaledChannelDraw(operators, random, qubit1, reversed, true); });
                    decomposed = true;
                    return;
                }
            }
            if (NeedsScaledDraw(total, weights[0], random))
            {
                // Merely opening the Gram cache has not changed the tensors.
                // A gratuitous QR here can round a tiny physical slice to zero.
                if (canonicalInput)
                    LeaveGaugeMode();
                WithRollback([&]() { chosen = ScaledChannelDraw(operators, random, qubit1, reversed); });
                decomposed = true;
                return;
            }
            if (doubt == 0.)
            {
                if (!std::isfinite(total) || total <= 0.)
                    throw std::domain_error("No Kraus operator has any probability on this state");
                DrawOperator(weights.data(), kraus.size(), total, 0., random, chosen);
            }
            else if (!(std::isfinite(total) && total > 0. &&
                       DrawOperator(weights.data(), kraus.size(), total, doubt, random, chosen) &&
                       reaches[chosen] < 0.))
            {
                // A weight in doubt decides the draw, or is the one drawn: as for one site, the canonical form is
                // restored and every weight read there, as a sum of squares of what the operator leaves of the
                // two-site tensor, before anything is drawn. The operator drawn is applied as it is, and the
                // canonical decomposition normalizes by the singular values of what it left.
                WithRollback([&]() {
                    RestoreCanonicalForm(false);
                    const MatrixClass exact = ReshapeTheta(ContractTwoQubits(qubit1));
                    const IndexType exactL = exact.rows() / 2, exactR = exact.cols() / 2;
                    const auto exactRow = [&](int index) { return (reversed ? index % 2 : index / 2) * exactL; };
                    const auto exactCol = [&](int index) { return (reversed ? index / 2 : index % 2) * exactR; };
                    // The squared norm of a matrix of the shape of theta, its rows weighed by the left lambdas.
                    const auto squaredNorm = [&](const MatrixClass &matrix) {
                        double sum = 0.;
                        for (IndexType j = 0; j < 2; ++j)
                            for (IndexType l = 0; l < exactL; ++l)
                            {
                                const double lambda = qubit1 == 0 ? 1. : lambdas[qubit1 - 1][l];
                                sum += lambda * lambda * matrix.row(j * exactL + l).squaredNorm();
                            }
                        return sum;
                    };
                    const auto applyTo = [&](const Eigen::Matrix4cd &op) {
                        MatrixClass applied = MatrixClass::Zero(exact.rows(), exact.cols());
                        for (int a = 0; a < 4; ++a)
                            for (int b = 0; b < 4; ++b)
                                if (op(a, b) != std::complex<double>{})
                                    applied.block(exactRow(a), exactCol(a), exactL, exactR) +=
                                        op(a, b) * exact.block(exactRow(b), exactCol(b), exactL, exactR);
                        return applied;
                    };
                    double populations[4];
                    for (int a = 0; a < 4; ++a)
                    {
                        MatrixClass part = MatrixClass::Zero(exact.rows(), exact.cols());
                        part.block(exactRow(a), exactCol(a), exactL, exactR) =
                            exact.block(exactRow(a), exactCol(a), exactL, exactR);
                        populations[a] = squaredNorm(part);
                    }
                    total = 0.;
                    double largest = 0., cutoffOfLargest = 0.;
                    for (size_t k = 0; k < kraus.size(); ++k)
                    {
                        const Eigen::Matrix4cd e = kraus[k];
                        double reach = 0.;
                        for (int a = 0; a < 4; ++a)
                            reach += e.col(a).squaredNorm() * populations[a];
                        reach *= 4.;
                        const double w = squaredNorm(applyTo(e));
                        const double cutoff = AmplitudeRounding * AmplitudeRounding * reach;
                        if (w > largest)
                        {
                            largest = w;
                            cutoffOfLargest = cutoff;
                        }
                        weights[k] = w >= cutoff ? w : 0.;
                        total += weights[k];
                    }
                    if (!std::isfinite(total) || total <= 0.)
                        ThrowNoProbability(largest, cutoffOfLargest);
                    DrawOperator(weights.data(), kraus.size(), total, 0., random, chosen);
                    const Eigen::Matrix4cd drawn = kraus[chosen] / std::sqrt(weights[chosen]);
                    DecomposeAndSetGammasImpl(applyTo(drawn), qubit1, qubit2);
                    // What was a small part of the state may now be most of it, and the lambdas knew it only to the
                    // rounding of the largest: the form is rebuilt once more, which normalizes from the tensors.
                    RestoreCanonicalForm(false);
                    decomposed = true;
                });
                return;
            }
            drawnOp = kraus[chosen] / std::sqrt(weights[chosen]);
            MatrixClass applied = MatrixClass::Zero(theta.rows(), theta.cols());
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    if (drawnOp(a, b) != std::complex<double>{})
                        applied.block(row(a), col(a), szl, szr) +=
                            drawnOp(a, b) * theta.block(row(b), col(b), szl, szr);
            const Eigen::Matrix4cd effect = drawnOp.adjoint() * drawnOp;
            decomposed =
                DecomposeWithEnvironments(applied, qubit1, qubit2, effect.isIdentity(1e-10)) == PairSplit::Complete;
            if (!effect.isIdentity(32. * std::numeric_limits<double>::epsilon()))
                localTrajectory = LocalTrajectory::Filtered;
            gaugeForReads = false;
            projects = ProjectionLike(Eigen::Matrix4cd(kraus[chosen]));
        });
        if (!decomposed)
        {
            // An environment has lost rank: the gate path restores the canonical form for this update.
            const Gates::AppliedGate<MatrixClass> gate(MatrixClass(drawnOp), qubit, controllingQubit1);
            ApplyTwoQubitGate(gate, qubit, controllingQubit1);
        }
        // As for one site: after an operator that nearly projects, the canonical form is rebuilt from the tensors.
        if (projects)
            RestoreCanonicalForm(false);
        return chosen;
    }

  public:
    // Whether the chain keeps explicit environments instead of the canonical form (see above).
    bool InGaugeMode() const
    {
        return gaugeMode;
    }

    // Contract the actual tensors, including any scale error. This diagnostic
    // neither trusts nor updates environments and needs only one running Gram.
    double SquaredNorm() const
    {
        if (gammas.empty())
            return 0.; // Matches the amplitude and ProjectOnZero for an empty snapshot.
        MatrixClass gram;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            for (IndexType site = 0; site < static_cast<IndexType>(gammas.size()); ++site)
                gram = ComputeLeftGram(site, &gram);
        });
        return gram(0, 0).real();
    }

    // Computes <0|Psi> by contracting the current MPS chain with the zero state
    // useful for maestro/composer for checking some stuff
    std::complex<double> ProjectOnZero() const override
    {
        const size_t nrQubits = getNrQubits();
        if (nrQubits == 0)
            return 0.;

        static const Indexes product_dims{IntIndexPair(1, 0)};
        MatrixTensorType res = gammas[0].chip(0, 1);

        // the lambdas are already included in the B tensors
        for (size_t q = 1; q < nrQubits; ++q)
        {
            // why? Needs this intermediary variable here, not even calling eval() works if assigning directly to res
            MatrixTensorType tmp = res.contract(gammas[q].chip(0, 1), product_dims);
            res = std::move(tmp);
        }

        return res(0, 0);
    }

  private:
    using ScalarAction = detail::MPSKrausPlan::ScalarAction;

    static ScalarAction ClassifyScalarAction(const MatrixClass &matrix)
    {
        return detail::MPSKrausPlan::ClassifyScalarAction(matrix);
    }

    // A one-site unitary cancels against its adjoint in every Gram containing the site. A matrix accepted
    // by the looser gate tolerance (or marked unitary by the caller) can still accumulate a norm error.
    void ApplySingleQubitUnitary(IndexType site, const MatrixClass &matrix)
    {
        InvalidateTensorReads();
        if (gaugeMode)
        {
            const Eigen::Matrix2cd u = matrix;
            constexpr double tolerance = 32. * std::numeric_limits<double>::epsilon();
            if (!(u.adjoint() * u).isIdentity(tolerance))
            {
                // A common scale error cancels on normalization. Recheck the scaled matrix before
                // reusing the Grams. Unequal weights can change even a remote partner's probability.
                if (!gaugeForReads)
                {
                    const double scaleSquared = .5 * u.squaredNorm();
                    if (std::abs(scaleSquared - 1.) <= 1E-12)
                    {
                        const Eigen::Matrix2cd normalized = u / std::sqrt(scaleSquared);
                        if ((normalized.adjoint() * normalized).isIdentity(tolerance))
                        {
                            ApplySingleQubitGate(gammas[site], normalized);
                            return;
                        }
                    }
                    ApplyFilter(matrix, 1, site, 0);
                    return;
                }
                LeaveGaugeMode();
            }
        }
        ApplySingleQubitGate(gammas[site], matrix);
    }

    static bool ThreeSiteIsUnitary(const MatrixClass &matrix)
    {
        return matrix.allFinite() && (matrix.adjoint() * matrix).isIdentity(1E-12);
    }

    // The wrapper owns this immutable SWAP and supplies adjacent physical
    // sites. Reuse the normal update without revalidating its known matrix at
    // every routing step; reads still leave gauge mode exactly as for a gate.
    bool ApplyRoutingSwap(const Gates::SwapGate<MatrixClass> &gate, IndexType first, IndexType second)
    {
        assert(first >= 0 && first < static_cast<IndexType>(gammas.size()));
        assert(second >= 0 && second < static_cast<IndexType>(gammas.size()));
        assert(std::abs(first - second) == 1);
        if (gaugeForReads)
            LeaveGaugeMode();
        return ApplyTwoQubitGate(gate, first, second);
    }

    // Translate indices in place while finding the interval, without copying every operator matrix.
    std::complex<double> ExpectationValueImpl(const std::vector<Gates::AppliedGate<MatrixClass>> &gates,
                                              const std::vector<IndexType> *placement)
    {
        if (gates.empty())
            return 1.;
        const auto site = [&](size_t q) { return placement ? (*placement)[q] : static_cast<IndexType>(q); };
        IndexType first = static_cast<IndexType>(gammas.size()), last = 0;
        for (const auto &gate : gates)
        {
            if (gate.getQubit1() >= gammas.size())
                throw std::invalid_argument("Qubit index out of bounds");
            if (!gate.hasOperatorMatrix())
                throw std::invalid_argument("MPS expectations require dense one-qubit operators");
            const auto &matrix = gate.getRawOperatorMatrix();
            RequireGateMatrixSize(matrix, 1);
            if (!matrix.allFinite())
                throw std::invalid_argument("Observable matrix contains a non-finite value");
            const IndexType q = site(gate.getQubit1());
            first = std::min(first, q);
            last = std::max(last, q);
        }
        std::complex<double> result;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            EnvironmentsForRead(first);
            std::vector<Eigen::Matrix2cd> operators(last - first + 1, Eigen::Matrix2cd::Identity());
            // Repeated operators at a site retain the caller's application order.
            for (const auto &gate : gates)
            {
                auto &op = operators[site(gate.getQubit1()) - first];
                op = gate.getRawOperatorMatrix() * op;
            }
            ExpectationWorkspace workspace;
            for (IndexType q = first; q < last; ++q)
                ContractExpectationSite(q, operators[q - first], q == first, false, workspace);
            result = ContractExpectationSite(last, operators[last - first], last == first, true, workspace);
        });
        return result;
    }

    std::vector<std::complex<double>> ExpectationValuesImpl(const std::vector<std::string> &paulis) const
    {
        struct Query
        {
            size_t index;
            IndexType first, last;
            std::string pauli;
        };

        std::vector<Query> queries;
        std::vector<std::complex<double>> result(paulis.size(), 1.);
        for (size_t i = 0; i < paulis.size(); ++i)
        {
            ValidatePauliString(paulis[i], gammas.size());
            std::string pauli = paulis[i];
            for (char &p : pauli)
                p = CanonicalPauli(p);
            const auto first = pauli.find_first_not_of('I');
            if (first == std::string::npos)
                continue;
            const auto last = pauli.find_last_not_of('I');
            queries.push_back({i, static_cast<IndexType>(first), static_cast<IndexType>(last), std::move(pauli)});
        }
        std::sort(queries.begin(), queries.end(), [](const Query &a, const Query &b) {
            return a.first != b.first ? a.first < b.first : a.pauli < b.pauli;
        });
        if (!queries.empty())
            const_cast<MPSSimulatorImpl *>(this)->EnvironmentsForRead(queries.front().first);
        ExpectationWorkspace workspace;
        std::vector<MatrixClass> prefixes;
        IndexType groupFirst = -1, validUntil = 0;
        for (size_t i = 0; i < queries.size(); ++i)
        {
            const auto &query = queries[i];
            if (i != 0 && query.pauli == queries[i - 1].pauli)
            {
                result[query.index] = result[queries[i - 1].index];
                continue;
            }
            if (query.first != groupFirst)
            {
                prefixes.clear();
                groupFirst = query.first;
                validUntil = groupFirst;
            }
            IndexType start = query.first;
            if (i != 0 && queries[i - 1].first == query.first)
                while (start < std::min(validUntil, query.last) && query.pauli[start] == queries[i - 1].pauli[start])
                    ++start;
            if (start != query.first)
                workspace.left = prefixes[start - query.first - 1];

            // Cache only prefixes that the next query will actually reuse.
            IndexType keepUntil = query.first;
            if (i + 1 < queries.size() && queries[i + 1].first == query.first)
                while (keepUntil < std::min(query.last, queries[i + 1].last) &&
                       query.pauli[keepUntil] == queries[i + 1].pauli[keepUntil])
                    ++keepUntil;
            size_t bytes = 0;
            IndexType boundedUntil = query.first;
            while (boundedUntil < keepUntil)
            {
                const size_t R = static_cast<size_t>(gammas[boundedUntil].dimension(2));
                const size_t available = ObservableCacheBytes - bytes;
                if (available < sizeof(MatrixClass) ||
                    R > (available - sizeof(MatrixClass)) / sizeof(std::complex<double>) / R)
                    break;
                bytes += sizeof(MatrixClass) + R * R * sizeof(std::complex<double>);
                ++boundedUntil;
            }
            // Drop deeper old environments before growing a different prefix.
            prefixes.resize(static_cast<size_t>(boundedUntil - query.first));
            for (IndexType q = start; q < query.last; ++q)
            {
                ContractExpectationSite(q, PauliOperator(query.pauli[q]), q == query.first, false, workspace);
                if (q < boundedUntil)
                    prefixes[q - query.first] = workspace.left;
            }
            result[query.index] = ContractExpectationSite(query.last, PauliOperator(query.pauli[query.last]),
                                                          query.last == query.first, true, workspace);
            validUntil = boundedUntil;
        }
        return result;
    }

    struct ExpectationWorkspace
    {
        MatrixClass left, next, ket0, ket1, work0, work1;
    };

    std::complex<double> ContractExpectationSite(IndexType q, const Eigen::Matrix2cd &op, bool first, bool last,
                                                 ExpectationWorkspace &w) const
    {
        const auto &g = gammas[q];
        const IndexType L = g.dimension(0), R = g.dimension(2);
        using Slice = Eigen::Map<const MatrixClass, 0, Eigen::OuterStride<>>;
        const Slice zero(g.data(), L, R, Eigen::OuterStride<>(2 * L));
        const Slice one(g.data() + L, L, R, Eigen::OuterStride<>(2 * L));
        const auto a = op(0, 0), b = op(0, 1), c = op(1, 0), d = op(1, 1);
        // With explicit environments the interval is closed by the Gram matrices of the blocks around it, where the
        // canonical form has the squared lambdas on its left and nothing to add on its right.
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        MPSSimulatorImpl *const self = const_cast<MPSSimulatorImpl *>(this);
        if (first && last && !gaugeMode)
        {
            std::complex<double> value = 0.;
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                {
                    const double weight = q == 0 ? 1. : lambdas[q - 1][l] * lambdas[q - 1][l];
                    const auto z = zero(l, r), o = one(l, r);
                    value += weight * (std::conj(z) * (a * z + b * o) + std::conj(o) * (c * z + d * o));
                }
            return value;
        }
        if (b == std::complex<double>{} && c == std::complex<double>{})
        {
            w.ket0 = a * zero;
            w.ket1 = d * one;
        }
        else if (a == std::complex<double>{} && d == std::complex<double>{})
        {
            w.ket0 = b * one;
            w.ket1 = c * zero;
        }
        else
        {
            w.ket0 = a * zero + b * one;
            w.ket1 = c * zero + d * one;
        }
        if (first)
        {
            MatrixClass scratch;
            if (const auto *left = q != 0 && gaugeMode ? self->DenseLeftEnvironment(q - 1, scratch) : nullptr)
            {
                w.work0.noalias() = *left * w.ket0;
                w.work1.noalias() = *left * w.ket1;
                w.ket0.swap(w.work0);
                w.ket1.swap(w.work1);
            }
            else if (q != 0)
                for (IndexType r = 0; r < R; ++r)
                    for (IndexType l = 0; l < L; ++l)
                    {
                        const double weight = lambdas[q - 1][l] * lambdas[q - 1][l];
                        w.ket0(l, r) *= weight;
                        w.ket1(l, r) *= weight;
                    }
        }
        else
        {
            w.work0.noalias() = w.left * w.ket0;
            w.work1.noalias() = w.left * w.ket1;
            w.ket0.swap(w.work0);
            w.ket1.swap(w.work1);
        }
        if (last)
        {
            MatrixClass scratch;
            if (const auto *right = gaugeMode && q < bonds ? self->DenseRightEnvironment(q, scratch) : nullptr)
            {
                w.work0.noalias() = w.ket0 * right->transpose();
                w.work1.noalias() = w.ket1 * right->transpose();
                w.ket0.swap(w.work0);
                w.ket1.swap(w.work1);
            }
            return (zero.conjugate().cwiseProduct(w.ket0)).sum() + (one.conjugate().cwiseProduct(w.ket1)).sum();
        }
        w.next.noalias() = zero.adjoint() * w.ket0;
        w.next.noalias() += one.adjoint() * w.ket1;
        w.left.swap(w.next);
        return 0.;
    }

    // Draws the operator for `random` among the weights. Returns whether the threshold is clear of the two ends of
    // its interval by more than twice `doubt`, which is what the weights in doubt can move them by.
    static bool DrawOperator(const double *weights, size_t count, double total, double doubt, double random,
                             size_t &chosen)
    {
        const double threshold = random * total;
        double accumulated = 0., lower = 0.;
        for (size_t k = 0; k < count; ++k)
        {
            if (weights[k] <= 0.)
                continue;
            chosen = k; // also the fallback if rounding leaves the threshold above the last sum
            lower = accumulated;
            accumulated += weights[k];
            if (threshold < accumulated)
                break;
        }
        return threshold - lower > 2. * doubt && accumulated - threshold > 2. * doubt;
    }

    // A small determinant can encode a completely resolved second direction, as in
    // diag(1, 2^-55). Neither a rank-one replacement nor a global numerical rank
    // cut is safe there: a later conditional filter can recover both directions.
    // Only treat the determinant as zero within the rounding of its own products.
    static bool ProjectionLike(const Eigen::Matrix2cd &op)
    {
        const auto first = op(0, 0) * op(1, 1), second = op(0, 1) * op(1, 0);
        const double determinant = std::abs(first - second);
        return determinant <= 1e-14 * op.squaredNorm() &&
               determinant <= AmplitudeRounding * (std::abs(first) + std::abs(second));
    }

    // Repeated postselection can grow a site's entries while shrinking the
    // weight in its neighbors. Before the next split sees this ill-conditioned
    // basis, absorb the adjacent transfers into the site without a rank cut.
    void BalanceAmplifiedSite(IndexType site)
    {
        const auto &gamma = gammas[site];
        const bool left = gamma.dimension(0) > 1, right = gamma.dimension(2) > 1;
        if ((!left && !right) ||
            Eigen::Map<const Eigen::VectorXcd>(gamma.data(), gamma.size()).cwiseAbs2().maxCoeff() <= 16. * 16.)
            return;
        if (left)
        {
            LeftCanonicalizeSite(site - 1, true);
            leftValid = std::min(leftValid, site - 1);
        }
        if (right)
        {
            RightCanonicalizeSite(site + 1, true);
            rightValid = std::max(rightValid, site + 1);
        }
    }

    // The state a rank-one operator |a><b| leaves the site in: its column of larger norm, normalized (the columns
    // are multiples of each other). Zero for the zero operator.
    static Eigen::Vector2cd KeptDirection(const Eigen::Matrix2cd &op)
    {
        Eigen::Vector2cd a = op.col(0).squaredNorm() >= op.col(1).squaredNorm() ? op.col(0) : op.col(1);
        const double length = a.norm();
        if (length > 0.)
            a /= length;
        else
            a.setZero();
        return a;
    }

    // Whether an operator leaves the site in one state whatever the rest holds, so that the site can be split again
    // around that state (see RegaugeSite). An operator of rank one does, on any state. One that has rank one only
    // to rounding need not on a state that holds little of what it keeps: what it leaves outside
    // its larger direction is then part of the result, or all of it. So the test is on the state. `rho` is the
    // density matrix of the site before the operator and `weight` = tr(op rho op^dagger); the part of that weight
    // outside the direction kept has to be below the rounding of the amplitudes.
    static bool LeavesOneState(const Eigen::Matrix2cd &op, const Eigen::Matrix2cd &rho, double weight)
    {
        const Eigen::Vector2cd a = KeptDirection(op);
        // <a_perp| op, with a_perp = (-conj(a1), conj(a0)) the state orthogonal to a
        const Eigen::RowVector2cd outside = -a[1] * op.row(0) + a[0] * op.row(1);
        const double left = (outside * rho * outside.adjoint())(0, 0).real();
        return left <= AmplitudeRounding * AmplitudeRounding * weight;
    }

    // A chain of one qubit has no bond, so the sweeps that normalize from the tensors have nothing to do there: its
    // tensor is divided by its own norm.
    void NormalizeLoneSite()
    {
        if (!lambdas.empty() || gammas.empty())
            return;
        Eigen::Map<Eigen::ArrayXcd> values(gammas[0].data(), gammas[0].size());
        const double norm = std::sqrt(values.abs2().sum());
        if (norm > 0. && std::isfinite(norm))
            values /= norm;
    }

    // No operator is left to draw. When the weights were read from the tensors and the largest is positive, it is
    // reported with the cutoff it fell below: such a weight is not told from the rounding of amplitudes that cancel.
    [[noreturn]] static void ThrowNoProbability(double largest, double cutoff)
    {
        if (!(largest > 0.))
            throw std::domain_error("No Kraus operator has any probability on this state");
        std::ostringstream message;
        message << "No Kraus operator has any probability on this state: the largest weight found, "
                << std::setprecision(3) << largest << ", is below " << cutoff
                << ", the rounding of amplitudes that cancel, and counts as none";
        throw std::domain_error(message.str());
    }

    // After an operator |a><b| on `site`, in gauge mode: every slice of the tensor is a multiple of one matrix,
    // T(l, s, r) = a(s) m(l, r), and the site is in the state a whatever the rest holds. With m = U S V^dagger, U goes
    // into the tensor on the left, V^dagger into the one on the right, and the site keeps a(s) S: the same state,
    // with the two bonds of the site at the rank the projection left them and in bases in which their
    // environments are graded by S instead of having lost their rank. This is the local form of what the sweeps of
    // a measurement do on the canonical path, and costs one decomposition of a bond-sized matrix. The new
    // lambdas here only record dimensions. Invalidate both bonds so neither placeholder supplies a left Gram.
    void RegaugeSite(IndexType site, const Eigen::Matrix2cd &op)
    {
        const IndexType sites = static_cast<IndexType>(gammas.size());
        const GammaType &gamma = gammas[site];
        // a: the state the operator leaves the site in. The caller has checked that it does (see LeavesOneState).
        const Eigen::Vector2cd a = KeptDirection(op);
        if (!(a.squaredNorm() > 0.))
            return;
        const MatrixClass m = std::conj(a[0]) * Slice(gamma, 0) + std::conj(a[1]) * Slice(gamma, 1);
        Eigen::BDCSVD<MatrixClass, Eigen::ComputeThinU | Eigen::ComputeThinV> svd(m);
        if (svd.info() != Eigen::Success)
            return; // left as it is: a gate that meets the environments restores the canonical form
        const IndexType rank = std::max<IndexType>(1, SolverRank(svd, m));
        const auto U = svd.matrixU().leftCols(rank), V = svd.matrixV().leftCols(rank);
        const auto S = svd.singularValues().head(rank);

        GammaType middle(rank, 2, rank);
        middle.setZero();
        for (IndexType s = 0; s < 2; ++s)
            for (IndexType k = 0; k < rank; ++k)
                middle(k, s, k) = a[s] * S[k];
        if (site > 0)
        {
            const GammaType &left = gammas[site - 1];
            const IndexType leftL = left.dimension(0);
            GammaType updated(leftL, 2, rank);
            for (IndexType s = 0; s < 2; ++s)
                Eigen::Map<MatrixClass, 0, Eigen::OuterStride<>>(updated.data() + s * leftL, leftL, rank,
                                                                 Eigen::OuterStride<>(2 * leftL))
                    .noalias() = Slice(left, s) * U;
            gammas[site - 1] = std::move(updated);
            lambdas[site - 1] = LambdaType::Ones(rank);
            bondDimensions.Update(site - 1, rank);
        }
        if (site + 1 < sites)
        {
            const GammaType &right = gammas[site + 1];
            const IndexType rightR = right.dimension(2);
            GammaType updated(rank, 2, rightR);
            for (IndexType s = 0; s < 2; ++s)
                Eigen::Map<MatrixClass, 0, Eigen::OuterStride<>>(updated.data() + s * rank, rank, rightR,
                                                                 Eigen::OuterStride<>(2 * rank))
                    .noalias() = V.adjoint() * Slice(right, s);
            gammas[site + 1] = std::move(updated);
            lambdas[site] = LambdaType::Ones(rank);
            bondDimensions.Update(site, rank);
        }
        // At an end of the chain the missing side has dimension one and its factor is a phase: it stays in the site.
        if (site == 0)
            for (IndexType s = 0; s < 2; ++s)
                for (IndexType k = 0; k < rank; ++k)
                    middle(k, s, k) *= U(0, k);
        if (site + 1 == sites)
            for (IndexType s = 0; s < 2; ++s)
                for (IndexType k = 0; k < rank; ++k)
                    middle(k, s, k) *= std::conj(V(0, k));
        gammas[site] = std::move(middle);
        // The two bonds have new bases: their environments, and those that contain the site, are computed again.
        leftValid = std::min(leftValid, std::max<IndexType>(site - 1, 0));
        rightValid = std::max(rightValid, std::min<IndexType>(site + 1, static_cast<IndexType>(lambdas.size())));
    }

    static bool ProjectionLike(const Eigen::Matrix4cd &op)
    {
        const double mean = op.squaredNorm() / 4.;
        return !(std::abs(op.determinant()) > 1e-2 * mean * mean);
    }

    // On an exact canonical form the block to the left of a site has the squared lambdas of its left bond as weights
    // and the block to its right is orthonormal, so the squared norm of the state after a one-site operator is
    // sum lambda(l)^2 |sum_a op(s, a) B(l, a, r)|^2: a sum of squares of what the operator leaves of the tensor, which
    // holds down to the rounding of the tensor itself. `reach` receives the bound on the terms of the same weight
    // taken from the density matrix of the site, 2 sum_a |column a of op|^2 rho(a, a).
    double CanonicalSiteWeight(IndexType site, const Eigen::Matrix2cd &op, double &reach) const
    {
        const GammaType &gamma = gammas[site];
        const IndexType L = gamma.dimension(0), R = gamma.dimension(2);
        double weight = 0., zeroPopulation = 0., onePopulation = 0.;
        for (IndexType r = 0; r < R; ++r)
            for (IndexType l = 0; l < L; ++l)
            {
                const double lambda2 = site == 0 ? 1. : lambdas[site - 1][l] * lambdas[site - 1][l];
                const std::complex<double> zero = gamma(l, 0, r), one = gamma(l, 1, r);
                weight += lambda2 *
                          (std::norm(op(0, 0) * zero + op(0, 1) * one) + std::norm(op(1, 0) * zero + op(1, 1) * one));
                zeroPopulation += lambda2 * std::norm(zero);
                onePopulation += lambda2 * std::norm(one);
            }
        reach = 2. * (op.col(0).squaredNorm() * zeroPopulation + op.col(1).squaredNorm() * onePopulation);
        return weight;
    }

    // Test the entries themselves. A tolerance or even a squared norm could erase a real rare outcome.
    template <class Derived> static bool EmptyPhysicalSlice(const Eigen::MatrixBase<Derived> &block)
    {
        return block(0, 0) == std::complex<double>{} && (block.array() == std::complex<double>{}).all();
    }

    // A tall exterior can still fit the incoming bond without mixing rows. If
    // at most that many basis rows are occupied, their coordinate vectors
    // form an exact isometry. A Householder rotation here can contaminate a
    // weak row with rounding from a different physical sector.
    template <class Derived>
    static bool DirectRowTransfer(const Eigen::MatrixBase<Derived> &matrix, MatrixClass &transfer,
                                  MatrixClass *basis = nullptr)
    {
        if (matrix.rows() <= matrix.cols())
            return false;
        IndexType active = 0;
        for (IndexType i = 0; i < matrix.rows(); ++i)
            if (!EmptyPhysicalSlice(matrix.row(i)) && ++active > matrix.cols())
                return false;
        if (!active)
            return false;

        transfer.resize(active, matrix.cols());
        if (basis)
            basis->setZero(matrix.rows(), active);
        IndexType row = 0;
        for (IndexType i = 0; i < matrix.rows(); ++i)
            if (!EmptyPhysicalSlice(matrix.row(i)))
            {
                transfer.row(row) = matrix.row(i);
                if (basis)
                    (*basis)(i, row) = 1.;
                ++row;
            }
        return true;
    }

    // The two physical slices occupy consecutive groups of rows. If one is absent, factor only the
    // other and embed Q back into its original rows. A full QR can introduce rounding noise or complete
    // a rank-deficient basis in the absent slice. Clearing that part of Q afterwards would lose orthogonality.
    template <class Derived>
    MatrixClass SiteQR(const Eigen::MatrixBase<Derived> &matrix, MatrixClass &transfer, bool direct) const
    {
        const IndexType half = matrix.rows() / 2;
        const bool zero = EmptyPhysicalSlice(matrix.topRows(half)), one = EmptyPhysicalSlice(matrix.bottomRows(half));
        const IndexType rows = zero != one ? half : matrix.rows();
        const IndexType start = zero && !one ? half : 0;
        const IndexType rank = std::min(matrix.cols(), rows);
        // A full bond already spans the entire local basis. While balancing
        // a strong filter we can transfer the matrix directly against I,
        // avoiding QR roundoff in the weak component to be amplified.
        if (direct && rows == matrix.rows() && rows == matrix.cols())
        {
            transfer = matrix;
            return MatrixClass::Identity(rows, rows);
        }
        if (direct)
        {
            MatrixClass basis;
            if (DirectRowTransfer(matrix, transfer, &basis))
                return basis;
        }
#ifdef QCSIM_USE_LAPACKE
        // The usual transfer is tall and needs all its columns. Reuse the
        // factorization buffer for Q and the same worker policy as the SVD.
        // Leave exact support handling and wide matrices to the thin QR below.
        if (rank >= 16 && rank == matrix.cols() && rows == matrix.rows() &&
            rows <= std::numeric_limits<lapack_int>::max() && TensorBondSVD::UseLapack(matrix, enableMultithreading))
        {
            MatrixClass Q = matrix;
            Eigen::VectorXcd tau(rank);
            const auto m = static_cast<lapack_int>(rows), n = static_cast<lapack_int>(rank);
            auto *data = reinterpret_cast<lapack_complex_double *>(Q.data());
            auto *factors = reinterpret_cast<lapack_complex_double *>(tau.data());
            if (LAPACKE_zgeqrf(LAPACK_COL_MAJOR, m, n, data, m, factors) == 0)
            {
                transfer = Q.topRows(rank).template triangularView<Eigen::Upper>();
                if (LAPACKE_zungqr(LAPACK_COL_MAJOR, m, n, n, data, m, factors) == 0)
                    return Q;
            }
        }
#endif
        Eigen::HouseholderQR<MatrixClass> qr(matrix.middleRows(start, rows));
        transfer = qr.matrixQR().topRows(rank).template triangularView<Eigen::Upper>();
        if (rows == matrix.rows())
            return qr.householderQ() * MatrixClass::Identity(rows, rank);
        MatrixClass Q = MatrixClass::Zero(matrix.rows(), rank);
        Q.middleRows(start, rows) = qr.householderQ() * MatrixClass::Identity(rows, rank);
        return Q;
    }

    // Contracting a strongly amplified site can subtract nearly equal
    // products. A fused last multiply-add alone leaves the rounding of the
    // first product in the weak sector. Retain both product and sum errors
    // for the small transfers where cancellation is most pronounced.
    template <class Left, class Right>
    static void TransferSite(Eigen::Map<MatrixClass> output, const Left &left, const Right &right, bool balance)
    {
        if (!balance || left.cols() > 32)
        {
            output.noalias() = left * right;
            return;
        }

        struct Sum
        {
            double value = 0., error = 0.;

            void Add(double a, double b)
            {
                const double product = a * b;
                const double next = value + product;
                const double delta = next - value;
                error += std::fma(a, b, -product) + ((value - (next - delta)) + (product - delta));
                value = next;
            }
        };

        for (IndexType j = 0; j < output.cols(); ++j)
            for (IndexType i = 0; i < output.rows(); ++i)
            {
                Sum real, imag;
                for (IndexType k = 0; k < left.cols(); ++k)
                {
                    const auto a = left(i, k), b = right(k, j);
                    real.Add(a.real(), b.real());
                    real.Add(-a.imag(), b.imag());
                    imag.Add(a.real(), b.imag());
                    imag.Add(a.imag(), b.real());
                }
                output(i, j) = {real.value + real.error, imag.value + imag.error};
            }
    }

    // After attenuation, an entangled neighbor can hold a small physical
    // population in the difference of two large virtual contributions.
    // Contract that bond before rounding the exterior against a prefix.
    // Keep an orthonormal exterior and transfer the small amplitudes to
    // the neighbor. The branch draw and the update then see the same rows.
    bool ExposeFilteredNeighbor(IndexType site, IndexType target)
    {
        if (target < 0 || target >= static_cast<IndexType>(gammas.size()))
            return false;
        const bool left = site < target;
        const IndexType begin = std::min(site, target);
        auto &a = gammas[begin], &b = gammas[begin + 1];
        const IndexType rows = 2 * a.dimension(0), cols = 2 * b.dimension(2);
        if (a.dimension(2) != 2 || rows <= 2 || cols <= 2)
            return false;
        Eigen::Map<MatrixClass> first(a.data(), rows, 2), second(b.data(), 2, cols);
        MatrixClass pair(rows, cols);
        TransferSite(Eigen::Map<MatrixClass>(pair.data(), rows, cols), first, second, true);
        if (!left)
            pair.transposeInPlace();

        // Start with the largest column. Choose the most independent
        // second column by angle so a small magnitude does not hide it.
        IndexType pivot = 0;
        Eigen::VectorXd norms(pair.cols());
        double peak[2]{};
        for (IndexType j = 0; j < pair.cols(); ++j)
        {
            const int bit = left ? j % 2 : j >= pair.cols() / 2;
            norms[j] = pair.col(j).stableNorm();
            if (!std::isfinite(norms[j]))
                return false;
            peak[bit] = std::max(peak[bit], norms[j]);
            if (norms[j] > norms[pivot])
                pivot = j;
        }
        if (!(std::min(peak[0], peak[1]) > 0. && std::min(peak[0], peak[1]) <= 0x1p-8 * std::max(peak[0], peak[1])))
            return false;
        MatrixClass basis(pair.rows(), 2);
        basis.col(0) = pair.col(pivot) / norms[pivot];
        double largest = 0.;
        VectorClass direction(pair.rows());
        for (IndexType j = 0; j < pair.cols(); ++j)
            if (j != pivot && norms[j] > 0.)
            {
                direction = pair.col(j) / norms[j];
                direction -= basis.col(0).dot(direction) * basis.col(0);
                const double length = direction.norm();
                if (length > largest)
                {
                    basis.col(1) = direction;
                    largest = length;
                }
            }
        if (!(largest > .125))
            return false;
        basis.col(1) /= largest;
        MatrixClass transfer = basis.adjoint() * pair;
        for (IndexType j = 0; j < pair.cols(); ++j)
        {
            const double residual = (basis * transfer.col(j) - pair.col(j)).stableNorm();
            if (!(residual <= 64. * std::numeric_limits<double>::epsilon() * norms[j]))
                return false;
        }
        if (left)
        {
            first = basis;
            second = transfer;
        }
        else
        {
            first = transfer.transpose();
            second = basis.transpose();
        }
        leftValid = std::min(leftValid, begin);
        rightValid = std::max(rightValid, begin + 1);
        return true;
    }

    // An attenuated physical slice on a two-dimensional bond can be
    // smaller than a residual from a fused multiply-add in a dense read.
    // Use the same compensated contraction as the next filter. The
    // contrast only selects arithmetic and never drops a component.
    static bool WeakPhysicalSlices(const GammaType &g)
    {
        if (g.dimension(0) != 2 && g.dimension(2) != 2)
            return false;
        const auto peak = [&](int bit) {
            const auto slice = Slice(g, bit);
            return std::max(slice.real().cwiseAbs().maxCoeff(), slice.imag().cwiseAbs().maxCoeff());
        };
        const double a = peak(0), b = peak(1);
        return a && b && std::min(a, b) <= 0x1p-16 * std::max(a, b);
    }

    bool HasWeakPair() const
    {
        if (!gaugeMode || gaugeForReads)
            return false;
        for (const auto &g : gammas)
            if (WeakPhysicalSlices(g))
                return true;
        return false;
    }

    VectorClass ReadFilteredState(const std::vector<bool> *state) const
    {
        MatrixClass prefix = MatrixClass::Ones(1, 1), next;
        for (size_t q = 0; q < gammas.size(); ++q)
        {
            const auto &g = gammas[q];
            const IndexType L = g.dimension(0), R = g.dimension(2), rows = prefix.rows();
            next.resize(state ? rows : 2 * rows, R);
            Eigen::Map<MatrixClass> output(next.data(), rows, state ? R : 2 * R);
            if (state)
                TransferSite(output, prefix, Slice(g, (*state)[q]), L == 2);
            else
                TransferSite(output, prefix, Eigen::Map<const MatrixClass>(g.data(), L, 2 * R), L == 2);
            prefix.swap(next);
        }
        return prefix;
    }

    // Householder reconstruction can round a tiny entry of an already isometric
    // tensor to zero. Disjoint row support certifies orthogonality without a Gram
    // product. Dense sites usually fail on the second entry of the first column.
    static bool IsSparseRightIsometry(const GammaType &gamma)
    {
        const Eigen::Map<const MatrixClass> rows(gamma.data(), gamma.dimension(0), 2 * gamma.dimension(2));
        for (IndexType j = 0; j < rows.cols(); ++j)
        {
            bool occupied = false;
            for (IndexType i = 0; i < rows.rows(); ++i)
                if (rows(i, j) != std::complex<double>{})
                {
                    if (occupied)
                        return false;
                    occupied = true;
                }
        }
        return (rows.rowwise().squaredNorm().array() == 1.).all();
    }

    // M = B_i reshaped as (L, 2R). QR of M^dagger gives M = R^dagger Q^dagger:
    // keep Q^dagger at this site and move R^dagger left. No lambda or rank cutoff.
    void RightCanonicalizeSite(IndexType site, bool direct = false)
    {
        const GammaType &gamma = gammas[site];
        const IndexType L = gamma.dimension(0);
        const IndexType R = gamma.dimension(2);
        MatrixClass adjoint(2 * R, L);
        for (IndexType physical = 0; physical < 2; ++physical)
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                    adjoint(physical * R + r, l) = std::conj(gamma(l, physical, r));

        MatrixClass transfer;
        const MatrixClass Q = SiteQR(adjoint, transfer, direct);
        const IndexType rank = Q.cols();
        const GammaType &previous = gammas[site - 1];
        const IndexType previousL = previous.dimension(0);
        const Eigen::Map<const MatrixClass> previousMatrix(previous.data(), 2 * previousL, L);
        GammaType newLeft(previousL, 2, rank);
        TransferSite(Eigen::Map<MatrixClass>(newLeft.data(), 2 * previousL, rank), previousMatrix, transfer.adjoint(),
                     direct);
        GammaType newRight(rank, 2, R);
        for (IndexType physical = 0; physical < 2; ++physical)
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < rank; ++l)
                    newRight(l, physical, r) = std::conj(Q(physical * R + r, l));
        gammas[site - 1] = std::move(newLeft);
        gammas[site] = std::move(newRight);
        lambdas[site - 1] = LambdaType::Ones(rank); // dimensions only until the forward sweep
        bondDimensions.Update(site - 1, lambdas[site - 1].size());
    }

    // Brings a measurement probability into [0, 1]. One that is outside by more than rounding is reported on cerr,
    // with its value and what the settings say of the cause, and the simulation goes on with the clamped value.
    double ValidMeasurementProbability(double probability) const
    {
        constexpr double toleranceLow = 1E-9;
        constexpr double toleranceHigh = 1E-5;
        if (probability < -toleranceLow || probability > 1. + toleranceHigh)
            ReportInvalidProbability(probability);

        return ClampProbability(std::clamp(probability, 0., 1.));
    }

    // Report the probability and active limits without triggering another contraction.
    void ReportInvalidProbability(double probability) const
    {
        std::ostringstream message;
        message << "Invalid measurement probability produced by the MPS state: " << std::setprecision(12) << probability
                << std::setprecision(3);
        if (probability > 1.)
            message << " (above 1 by " << probability - 1. << "). ";
        else
            message << " (below 0 by " << -probability << "). ";
        if (schmidtValuesDiscarded)
        {
            message << "Schmidt values have been discarded (";
            if (limitSize)
                message << "bond limit " << chi << ", ";
            if (limitEntanglement)
                message << "singular value threshold " << singularValueThreshold
                        << (truncationMode == TruncationMode::RelativeToMax ? " relative to the largest, "
                                                                            : " of discarded weight, ");
            message << "largest bond " << getMaxBondDimension() << ").";
        }
        else
            message << "no Schmidt value has been discarded (largest bond " << getMaxBondDimension() << ").";
        std::cerr << message.str() << std::endl;
    }

    // A draw needs absolute accuracy for the decision, but division by the selected
    // amplitude needs relative accuracy. Reuse the same random number if that branch
    // is weak. There is no need to contract a tiny probability for an outcome we skip.
    std::pair<bool, double> DrawCanonicalMeasurement(IndexType site, double draw)
    {
        const bool local = !gaugeMode && canonicalFormExact;
        const double p0 =
            ValidMeasurementProbability(local ? MPSSimulatorBase::GetProbability(site) : GetProbability(site));
        if (gaugeForReads)
            LeaveGaugeMode();
        if (std::abs(draw - p0) <= DensityRounding)
        {
            const auto [bit, weight] = ResolveCloseDraw(site, BoundaryQR(site - 1, true, true), draw);
            return {!bit, weight};
        }
        const bool zero = PickZeroMeasurement(draw, p0);
        const double probability = zero ? p0 : 1. - p0;
        // For a selected one, subtraction can hide a tiny population in the rounding of p0.
        if (!local || weakBranchThreshold == 0. ||
            (probability >= weakBranchThreshold && (zero || probability > DensityRounding)))
            return {zero, probability};

        Eigen::Matrix2cd rho;
        RunMaybeSingleThreaded(enableMultithreading, [&]() { rho = DensityFromTensors(site); });
        // Use the same bounded weights for the decision and the projection. Keep the
        // small diagonal directly, since subtracting its complement can round it away.
        if (!rho.diagonal().allFinite())
            throw std::domain_error("Non-finite MPS measurement probability");
        const double resolved0 = ValidMeasurementProbability(rho(0, 0).real());
        const double resolved1 = ValidMeasurementProbability(rho(1, 1).real());
        if (resolved0 == 0. && resolved1 == 0.)
            throw std::domain_error("Neither MPS measurement outcome has positive weight");
        const bool resolvedZero = resolved1 == 0. || PickZeroMeasurement(draw, resolved0);
        return {resolvedZero, resolvedZero ? resolved0 : resolved1};
    }

    static bool PickZeroMeasurement(double rndVal, double prob0)
    {
        if (prob0 <= 0.)
            return false;
        if (prob0 >= 1.)
            return true;

        return rndVal < prob0;
    }

    // Contract the two B tensors as a single (2L x M) (M x 2R) product. Each
    // pair of physical bits selects an L x R block. Pack the output directly
    // for the Hastings split, copying blocks for permutations such as SWAP and CNOT.
    MatrixClass ConstructTheta(const GateClass &gate, IndexType first, bool skip, bool swap, bool reversed) const
    {
        const auto &a = gammas[first], &b = gammas[first + 1];
        const IndexType L = a.dimension(0), M = a.dimension(2), R = b.dimension(2);
        const MatrixClass pair =
            Eigen::Map<const MatrixClass>(a.data(), 2 * L, M) * Eigen::Map<const MatrixClass>(b.data(), M, 2 * R);
        MatrixClass theta(2 * L, 2 * R);
        const auto &op = gate.getRawOperatorMatrix();
        const auto index = [&](int bits) { return reversed ? ((bits & 1) << 1) + (bits >> 1) : bits; };
        for (int out = 0; out < 4; ++out)
        {
            auto block = theta.block((out >> 1) * L, (out & 1) * R, L, R);
            const auto input = [&](int bits) {
                return SliceMap(pair.data() + (bits >> 1) * L + (bits & 1) * 2 * L, L, R, Eigen::OuterStride<>(4 * L));
            };
            if (skip || swap)
            {
                block = input(swap ? (out >> 1) + ((out & 1) << 1) : out);
                continue;
            }
            bool empty = true;
            for (int in = 0; in < 4; ++in)
            {
                const auto value = op(index(out), index(in));
                if (value == std::complex<double>{})
                    continue;
                if (!empty)
                    block += value * input(in);
                else if (value == 1.)
                    block = input(in);
                else
                    block = value * input(in);
                empty = false;
            }
            if (empty)
                block.setZero();
        }
        return theta;
    }

    // The solver owns the spectrum and usually V until the next split. Only an exactly absent
    // physical slice needs a separate V, stored in the caller's expandedV.
    struct SplitFactors
    {
        const MatrixClass &V;
        const LambdaType &values;
        IndexType rank;
    };

    template <class Solver>
    IndexType SolverRank(const Solver &solver, const MatrixClass &input, bool preserveSupport = false,
                         IndexType rankBound = std::numeric_limits<IndexType>::max()) const
    {
        if (!preserveSupport && !keepNonzeroSingularValues)
            return SupportedRank(input, solver.singularValues(), solver.rank(), rankBound);
        const auto &values = solver.singularValues();
        IndexType rank = values.size();
        while (rank > 0 && values[rank - 1] == 0.)
            --rank;
        return rank;
    }

    // rankBound limits the support check only. See SupportBound.
    SplitFactors ComputeSplitSVD(const MatrixClass &input, bool preserveSupport = false,
                                 IndexType rankBound = std::numeric_limits<IndexType>::max())
    {
#ifdef USE_FAST_SVD
        if (input.rows() >= blockSizeLimit || input.cols() >= blockSizeLimit)
        {
            ComputeTensorBondSVD(SVD, input, enableMultithreading);
            if (SVD.info() != Eigen::Success)
                throw std::runtime_error("MPS bond SVD failed (non-finite or numerically invalid input)");
            return {SVD.matrixV(), SVD.singularValues(), SolverRank(SVD, input, preserveSupport, rankBound)};
        }
#endif
        jacobiSVD.compute(input);
        if (jacobiSVD.info() != Eigen::Success)
            throw std::runtime_error("MPS bond SVD failed (non-finite or numerically invalid input)");
        return {jacobiSVD.matrixV(), jacobiSVD.singularValues(),
                SolverRank(jacobiSVD, input, preserveSupport, rankBound)};
    }

    // Removing structurally zero directions must not lower the numerical
    // cutoff. Test weak support in the original metric after applying it.
    IndexType CompactRank(const MatrixClass &input, const SplitFactors &split, IndexType extent, IndexType bound) const
    {
        IndexType rank = split.rank;
        const double cutoff = std::max(extent * std::numeric_limits<double>::epsilon() * split.values[0],
                                       std::numeric_limits<double>::min());
        if (!keepNonzeroSingularValues && rank > 0 && split.values[rank - 1] < cutoff)
        {
            while (rank > 0 && split.values[rank - 1] < cutoff)
                --rank;
            rank = SupportedRank(input, split.values, rank, bound);
        }
        return rank;
    }

    // Measurement or routing can leave one physical slice of the right site exactly zero. The left
    // product theta * V preserves zero rows, but an SVD of the full matrix can mix roundoff into the
    // rows of V for zero columns. A later projection would then normalize this noise. Factor just the
    // occupied columns and embed V with exact zeros, preserving orthogonality even for small singular
    // values. The metric factors never mix the two physical slices.
    SplitFactors SplitWithSupport(const MatrixClass &theta, const MatrixClass &weighted, MatrixClass &expandedV,
                                  bool interleaved = false, bool preserveSupport = false,
                                  IndexType rankBound = std::numeric_limits<IndexType>::max())
    {
        // Pair splits pack columns as s*R+r. Three-site splits use s+2*r.
        const IndexType R = theta.cols() / 2, stride = interleaved ? 2 : 1;
        const auto slice = [&](const MatrixClass &m, IndexType start) {
            return SliceMap(m.data() + start * m.rows(), m.rows(), R, Eigen::OuterStride<>(stride * m.rows()));
        };
        const IndexType second = interleaved ? 1 : R;
        const bool absent0 = EmptyPhysicalSlice(slice(theta, 0)), absent1 = EmptyPhysicalSlice(slice(theta, second));
        if (absent0 == absent1)
            return ComputeSplitSVD(weighted, preserveSupport, rankBound);

        const IndexType start = absent0 ? second : 0;
        const MatrixClass compact = slice(weighted, start);
        auto factors = ComputeSplitSVD(compact, preserveSupport, rankBound);
        expandedV.setZero(2 * R, factors.V.cols());
        for (IndexType r = 0; r < R; ++r)
            expandedV.row(start + stride * r) = factors.V.row(r);

        if (!preserveSupport)
            factors.rank = CompactRank(compact, factors, std::min(theta.rows(), theta.cols()), rankBound);
        return {expandedV, factors.values, factors.rank};
    }

    ThreeSite::Split SplitThreeSite(const MatrixClass &theta, IndexType leftDimension, const LambdaType *leftLambda,
                                    double &required, double *retained = nullptr, TensorCut *cut = nullptr)
    {
        // A rare postselected branch can be far below sqrt(DBL_MIN). Normalize
        // its common scale before the SVD and squared-weight rank decisions.
        // Apply the same exact power-of-two scale to the unweighted tensor so
        // the Hastings reconstruction still avoids inverse Schmidt values.
        const double maximum = std::max(theta.real().cwiseAbs().maxCoeff(), theta.imag().cwiseAbs().maxCoeff());
        if (!(maximum > 0.) || !std::isfinite(maximum))
            throw std::domain_error("Three-qubit operator has no finite nonzero MPS output");
        int exponent = 0;
        std::frexp(maximum, &exponent);
        MatrixClass scaledTheta;
        const MatrixClass *unweighted = &theta;
        if (exponent < -256 || exponent > 256)
        {
            scaledTheta = theta;
            ThreeSite::ScalePowerOfTwo(scaledTheta, -exponent);
            unweighted = &scaledTheta;
        }
        MatrixClass weighted;
        if (leftLambda)
            weighted = ThreeSite::Weighted(*unweighted, leftLambda, leftDimension);
        MatrixClass expandedV;
        const auto [V, values, rank] =
            SplitWithSupport(theta, leftLambda ? weighted : *unweighted, expandedV, true, false, SupportBound(true));
        const IndexType kept = KeptBondDimension(values, rank, true);
        if (cut)
            *cut = MakeTensorCut(0, theta.rows(), theta.cols(), values, rank, kept);
        ThreeSite::Split result;
        result.lambda = values.head(kept);
        const double norm = result.lambda.stableNorm();
        if (!(norm > 0.) || !std::isfinite(norm))
            throw std::domain_error("Three-qubit operator has no finite nonzero MPS output");
        if (retained)
        {
            const double ratio = norm / values.stableNorm();
            *retained = ratio * ratio;
        }
        result.left.noalias() = (*unweighted) * V.leftCols(kept);
        result.right = V.leftCols(kept).adjoint();
        result.lambda /= norm;
        result.left /= norm;
        result.truncated = kept < rank;
        required = RequiredExteriorWeight(values, kept);
        return result;
    }

    // After the first projection the weighted left block has orthogonal
    // columns with lengths lambda. Split the remaining pair in that metric.
    // This leaves the center on the second bond and avoids reconstructing
    // the whole block and factoring the first site again.
    bool TryLeftFirst(const MatrixClass &theta, IndexType L, const LambdaType *weights, double currentMass,
                      ThreeSite::Split &left, ThreeSite::Split &last, double &leftRequired, double &lastRequired,
                      TensorCut *cuts)
    {
        const MatrixClass block = Eigen::Map<const MatrixClass>(theta.data(), 2 * L, 2 * theta.cols());
        const bool compare = getOptimizeThreeQubitCuts();
        TensorCut trialCuts[2]{};
        double initialRequired, trialRequired, initialMass = 1., trialMass = 1.;
        auto initial = SplitThreeSite(block, L, weights, initialRequired, compare ? &initialMass : nullptr,
                                      cuts ? trialCuts : nullptr);
        if (compare && initialMass <= currentMass)
            return false; // the second projection cannot increase the retained mass
        const double tolerance = 64. * std::numeric_limits<double>::epsilon();
        for (IndexType j = 0; j < block.cols(); ++j)
            if (EmptyPhysicalSlice(block.col(j)))
                initial.right.col(j).setZero();
        const IndexType bond = initial.lambda.size();
        initial.right.resize(2 * bond, theta.cols());
        auto tail = SplitThreeSite(initial.right, bond, bond == 1 ? nullptr : &initial.lambda, trialRequired,
                                   compare ? &trialMass : nullptr, cuts ? trialCuts + 1 : nullptr);
        if (compare && initialMass * trialMass <= currentMass * (1. + tolerance))
            return false;
        if (cuts)
        {
            trialCuts[1].bond = 1;
            std::copy_n(trialCuts, 2, cuts);
        }
        initial.right = std::move(tail.left);
        left = std::move(initial);
        last = std::move(tail);
        leftRequired = initialRequired;
        lastRequired = trialRequired;
        return true;
    }

    void LeftCanonicalizeSite(IndexType site, bool direct = false)
    {
        const auto &gamma = gammas[site];
        const IndexType L = gamma.dimension(0), R = gamma.dimension(2);
        const Eigen::Map<const MatrixClass> matrix(gamma.data(), 2 * L, R);
        MatrixClass transfer;
        const MatrixClass Q = SiteQR(matrix, transfer, direct);
        const IndexType rank = Q.cols();
        const auto &next = gammas[site + 1];
        const IndexType nextR = next.dimension(2);
        const Eigen::Map<const MatrixClass> nextMatrix(next.data(), R, 2 * nextR);
        GammaType newLeft(L, 2, rank), newRight(rank, 2, nextR);
        std::copy(Q.data(), Q.data() + Q.size(), newLeft.data());
        TransferSite(Eigen::Map<MatrixClass>(newRight.data(), rank, 2 * nextR), transfer, nextMatrix, direct);
        LambdaType placeholder = LambdaType::Ones(rank);
        gammas[site] = std::move(newLeft);
        gammas[site + 1] = std::move(newRight);
        lambdas[site] = std::move(placeholder);
        bondDimensions.Update(site, rank);
    }

    enum class SplitPurpose
    {
        Update,
        Gauge,
        Projection,
        Transport
    };

    // If diag(lambda) B = U S V*, store B V and pass V* to the next site. When
    // the bond dimension stays fixed V is square, so even the weakest row keeps
    // its norm. Moving across a skipped site keeps the entire thin basis.
    void AdvanceLeftSpectrum(IndexType site, SplitPurpose purpose = SplitPurpose::Transport)
    {
        const auto &gamma = gammas[site];
        const IndexType L = gamma.dimension(0), R = gamma.dimension(2);
        const Eigen::Map<const MatrixClass> B(gamma.data(), 2 * L, R);
        MatrixClass weighted(2 * L, R);
        if (site == 0)
            weighted = B;
        else
        {
            const auto &scale = lambdas[site - 1];
            for (IndexType s = 0; s < 2; ++s)
                weighted.middleRows(s * L, L) = scale.asDiagonal() * B.middleRows(s * L, L);
        }
        const auto &next = gammas[site + 1];
        const IndexType nextR = next.dimension(2);
        const bool update = purpose == SplitPurpose::Update;
        const bool transport = purpose == SplitPurpose::Transport;
        detail::ScaledBondQR qr;
        MatrixClass rightBasis;
        const auto split = ComputeSplitSVD(qr.Reduce(weighted, std::sqrt(std::numeric_limits<double>::min())), true);
        const auto &values = split.values;
        const auto &vectors = qr.RightVectors(split.V, R, rightBasis);
        const IndexType rank =
            update ? CompactRank(weighted, split, std::min(2 * L, 2 * nextR), SupportBound(true, R)) : split.rank;
        const IndexType kept = transport ? values.size() : KeptBondDimension(values, rank, update, R);
        const auto V = vectors.leftCols(kept);
        LambdaType newLambda = values.head(kept);
        const double norm = transport ? 1. : newLambda.stableNorm();
        if (!(norm > 0.) || !std::isfinite(norm))
            throw std::domain_error("MPS split has no finite nonzero norm");
        if (norm != 1.)
            newLambda /= norm;
        GammaType left(L, 2, kept), right(kept, 2, nextR);
        Eigen::Map<MatrixClass> leftB(left.data(), 2 * L, kept);
        leftB.noalias() = B * V;
        if (norm != 1.)
            leftB /= norm;
        Eigen::Map<MatrixClass>(right.data(), kept, 2 * nextR).noalias() =
            V.adjoint() * Eigen::Map<const MatrixClass>(next.data(), R, 2 * nextR);
        gammas[site] = std::move(left);
        gammas[site + 1] = std::move(right);
        lambdas[site] = std::move(newLambda);
        bondDimensions.Update(site, kept);
        if (!transport)
            canonicalBond = site;
        if (update)
        {
            if (kept < rank)
            {
                canonicalFormExact = false;
                schmidtValuesDiscarded = true;
            }
            if (cutObserver)
            {
                // The observer sees the physical two-site cut. Its spectrum may
                // include zeros beyond the thin basis, except for an absent slice.
                auto cut = MakeTensorCut(site, 2 * L, 2 * nextR, values, rank, kept);
                if (kept == values.size() && kept < std::min(2 * L, 2 * nextR) &&
                    (kept < nextR || (!EmptyPhysicalSlice(Slice(gammas[site + 1], 0)) &&
                                      !EmptyPhysicalSlice(Slice(gammas[site + 1], 1)))))
                    cut.gap = values[kept - 1] / values[0];
                ReportTensorCut(cutObserver, cut);
            }
        }
    }

    // At the last split, with an isometry to its left, B already has orthogonal
    // columns of lengths lambda. The QR transfer is diagonal. Use it directly
    // only when the inverse scale is bounded by 100. Weak directions always
    // take the Householder path, which never divides by a small Schmidt value.
    bool TransferCenter(IndexType site)
    {
        auto &scale = lambdas[site];
        const IndexType rank = scale.size();
        if (rank < 16 || !(scale.minCoeff() >= .01))
            return false;
        auto &a = gammas[site], &b = gammas[site + 1];
        Eigen::Map<MatrixClass> left(a.data(), 2 * a.dimension(0), rank);
        Eigen::Map<MatrixClass> right(b.data(), rank, 2 * b.dimension(2));
        for (IndexType j = 0; j < rank; ++j)
            left.col(j) *= 1. / scale[j];
        right.array().colwise() *= scale.array();
        scale.setOnes();
        return true;
    }

    // After a cut, left Grams through canonicalBond are diagonal with the stored
    // weights, and right blocks starting after it are isometries. Adjacent steps in
    // either direction already have both exteriors. Move only across skipped sites,
    // before constructing theta since the virtual bases at its edges can change.
    bool PrepareInterval(IndexType first, IndexType last)
    {
        EnsureCanonical();
        if (canonicalFormExact || (canonicalBond + 1 >= first && canonicalBond <= last))
            return false;
        if (activeRollback.tensors)
            activeRollback.tensors->SaveRest(*this);
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            // QR is cheaper than an SVD when the preceding left block is
            // already orthonormal. Look back at most as far as the gap, so
            // a local update never triggers a sweep from a distant edge.
            if (canonicalBond + 1 < first)
            {
                IndexType start = canonicalBond + 1;
                const IndexType stop = std::max<IndexType>(0, canonicalBond - (first - canonicalBond - 1));
                while (start > stop && !lambdas[start - 1].isOnes(0.))
                    --start;
                if (start == 0 || lambdas[start - 1].isOnes(0.))
                {
                    for (IndexType site = start; site < first; ++site)
                    {
                        if (gammas[site].dimension(0) == 1 && gammas[site].dimension(2) == 1)
                            lambdas[site][0] = 1.;
                        else if (site != canonicalBond || !TransferCenter(site))
                            LeftCanonicalizeSite(site);
                    }
                    canonicalBond = first - 1;
                }
            }
            while (canonicalBond + 1 < first)
            {
                AdvanceLeftSpectrum(canonicalBond + 1);
                ++canonicalBond;
            }
            while (canonicalBond > last)
            {
                RightCanonicalizeSite(canonicalBond);
                --canonicalBond;
            }
        });
        return true;
    }

    template <class T> struct SavedRange
    {
        SavedRange(const std::vector<T> &source, size_t begin, size_t end)
            : first(std::min(begin, source.size())), originalSize(source.size()),
              values(source.begin() + first, source.begin() + std::min(end, source.size()))
        {
        }

        void SaveRest(const std::vector<T> &source)
        {
            if (values.size() == originalSize)
                return;
            assert(source.size() == originalSize);
            std::vector<T> all(originalSize);
            const size_t after = first + values.size();
            std::copy_n(source.begin(), first, all.begin());
            std::copy(source.begin() + after, source.end(), all.begin() + after);
            std::move(values.begin(), values.end(), all.begin() + first);
            values.swap(all);
            first = 0;
        }

        void Restore(std::vector<T> &destination)
        {
            if (values.size() == originalSize)
                destination.swap(values);
            else
                std::move(values.begin(), values.end(), destination.begin() + first);
        }

        size_t first, originalSize;
        std::vector<T> values;
    };

    struct SavedTensors
    {
        SavedTensors(const MPSSimulatorImpl &mps, size_t first, size_t end)
            : gammas(mps.gammas, first, end), lambdas(mps.lambdas, first, end), left(mps.leftEnv, first, end),
              right(mps.rightEnv, first, end)
        {
        }

        void SaveRest(const MPSSimulatorImpl &mps)
        {
            gammas.SaveRest(mps.gammas);
            lambdas.SaveRest(mps.lambdas);
            SaveEnvironments(mps);
        }

        void SaveEnvironments(const MPSSimulatorImpl &mps)
        {
            left.SaveRest(mps.leftEnv);
            right.SaveRest(mps.rightEnv);
        }

        SavedRange<GammaType> gammas;
        SavedRange<LambdaType> lambdas;
        SavedRange<MatrixClass> left, right;
    };

    struct ActiveRollback
    {
        SavedTensors *tensors = nullptr;
        ActiveRollback() = default;

        // A simulator copied by a meeting callback owns its subsequent operations.
        ActiveRollback(const ActiveRollback &) noexcept
        {
        }

        ActiveRollback &operator=(const ActiveRollback &) = delete;
    } activeRollback;

    // Two-site routing writes tensors within [first, end). Beyond it, environment lookups can fill
    // previously invalid cache entries. Restoring the validity bounds makes those entries unreachable
    // again. A canonical sweep must save the rest before it can change any tensor or clear the caches.
    template <class Operation>
    void WithRollback(Operation &&operation, size_t first = 0, size_t end = std::numeric_limits<size_t>::max())
    {
        TryWithRollback(
            [&]() {
                operation();
                return true;
            },
            first, end);
    }

    template <class Operation> bool TryWithRollback(Operation &&operation, size_t first, size_t end)
    {
        auto *parent = activeRollback.tensors;
        if (parent)
            parent->SaveRest(*this);
        SavedTensors saved(*this, first, end);
        const auto previousLeftValid = leftValid, previousRightValid = rightValid;
        const auto previousCheckpoints = checkpoints;
        const bool previousGauge = gaugeMode, previousReads = gaugeForReads;
        const auto previousTrajectory = localTrajectory;
        const bool previousCanonical = canonicalFormExact, previousDiscarded = schmidtValuesDiscarded;
        const auto previousCenter = canonicalBond;
        const double previousWeakThreshold = weakBranchThreshold;
        const auto restore = [&]() {
            activeRollback.tensors = parent;
            InvalidateTensorReads(); // a callback may have read the tentative state
            saved.gammas.Restore(gammas);
            saved.lambdas.Restore(lambdas);
            saved.left.Restore(leftEnv);
            saved.right.Restore(rightEnv);
            leftValid = previousLeftValid;
            rightValid = previousRightValid;
            checkpoints = previousCheckpoints;
            gaugeMode = previousGauge;
            gaugeForReads = previousReads;
            localTrajectory = previousTrajectory;
            canonicalFormExact = previousCanonical;
            canonicalBond = previousCenter;
            schmidtValuesDiscarded = previousDiscarded;
            weakBranchThreshold = previousWeakThreshold;
            bondDimensions.Refresh(lambdas);
        };
        activeRollback.tensors = &saved;
        try
        {
            if (operation())
            {
                activeRollback.tensors = parent;
                return true;
            }
        }
        catch (...)
        {
            restore();
            throw;
        }
        restore();
        return false;
    }

    void ApplyThreeQubitGate(const GateClass &gate, IndexType target, IndexType control1, IndexType control2,
                             bool unitary)
    {
        const IndexType first = std::min({target, control1, control2});
        const auto &op = gate.getRawOperatorMatrix();
        // The entry points already reject the zero operator. A unitary has
        // a norm-one vector in each column, so only filters need this scan.
        const bool extremeScale = !unitary && ThreeSite::NeedsColumnScaling(op, 256);
        InvalidateTensorReads();
        // Environments kept only for reads end with them, as for a two-qubit gate,
        // unless this update is asked to refresh its own (see below).
        if (gaugeForReads && unitary && !refreshThreeSiteEnvironments)
            LeaveGaugeMode();
        // A trajectory or filter needs orthonormal exteriors. For ordinary gates it
        // suffices to restore the left spectrum and the right isometry at this block.
        const bool canonicalWeights =
            !gaugeMode && unitary && (CanReuseCanonicalGrams() || !refreshThreeSiteEnvironments);
        if (canonicalWeights)
            PrepareInterval(first, first + 2);
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            if (!canonicalWeights)
            {
                EnterGaugeMode();
                gaugeForReads = false;
                canonicalFormExact = false;
                // Reuse exteriors established by a preceding three-site update.
                // Only a valid implicit Gram certifies the canonical form.
                const auto leftIdentity = [&](IndexType b) {
                    return ImplicitGram(leftEnv[b]) && lambdas[b].isOnes(0.);
                };
                const bool leftOrthonormal = first == 0 || (leftValid >= first && leftIdentity(first - 1));
                const bool rightOrthonormal = first + 2 == static_cast<IndexType>(lambdas.size()) ||
                                              (rightValid <= first + 2 && ImplicitGram(rightEnv[first + 2]));
                if (!leftOrthonormal)
                {
                    IndexType boundary = std::min(first, leftValid);
                    while (boundary > 0 && !leftIdentity(boundary - 1))
                        --boundary;
                    for (IndexType site = boundary; site < first; ++site)
                        LeftCanonicalizeSite(site);
                    for (IndexType bond = boundary; bond < first; ++bond)
                        leftEnv[bond].resize(0, 0);
                }
                if (!rightOrthonormal)
                    OrthogonalizeRight(first + 2, RightBoundary(first + 2));
                leftValid = first;
                rightValid = first + 2;
            }
            const IndexType L = gammas[first].dimension(0), R = gammas[first + 2].dimension(2);
            MatrixClass theta = ThreeSite::Contract<2>(gammas[first], gammas[first + 1], gammas[first + 2]);
            auto ordered = ThreeSite::OrderedGate(op, first, target, control1, control2);
            if (extremeScale)
                ThreeSite::ScaleOnInputSupport<2>(ordered, theta, L, R, 0);
            ThreeSite::ApplyOrdered<2>(theta, ordered, L, R);
            const LambdaType *weights = canonicalWeights && first > 0 ? &lambdas[first - 1] : nullptr;
            // Preserve the usual right-first sweep unless explicitly overridden.
            // With a fixed cap either outside dimension can prove that
            // one of the two projections must be exact. Save the norm
            // reductions as well as the trial when this is known up front.
            const bool compare =
                getOptimizeThreeQubitCuts() &&
                (limitEntanglement || (limitSize && (!keepNonzeroSingularValues || chi < 2 * std::min(L, R))));
            TensorCut cuts[2]{};
            ThreeSite::Split last, left;
            double lastRequired = 0., leftRequired = 0., lastMass = 1., leftMass = 1.;
            if (threeQubitCutOrder != 1)
            {
                last = SplitThreeSite(theta, L, weights, lastRequired, compare ? &lastMass : nullptr,
                                      cutObserver ? cuts : nullptr);
                cuts[0].bond = 1;
                last.left.resize(2 * L, 2 * last.lambda.size());
                left = SplitThreeSite(last.left, L, weights, leftRequired, compare ? &leftMass : nullptr,
                                      cutObserver ? cuts + 1 : nullptr);
            }
            // If only one projection drops weight and fills the cap, it
            // attains the best rank-chi approximation of the original
            // block across that cut, whichever projection came first.
            const bool optimal = limitSize && ((last.lambda.size() == chi && !left.truncated && leftRequired == 0.) ||
                                               (left.lambda.size() == chi && !last.truncated && lastRequired == 0.));
            bool leftFirst = false;
            if (threeQubitCutOrder == 1 || (compare && !optimal && (left.truncated || last.truncated)))
                leftFirst = TryLeftFirst(theta, L, weights, lastMass * leftMass, left, last, leftRequired, lastRequired,
                                         cutObserver ? cuts : nullptr);
            const IndexType lastBond = last.lambda.size();
            const IndexType firstBond = left.lambda.size();
            GammaType a(L, 2, firstBond), b(firstBond, 2, lastBond), c(lastBond, 2, R);
            std::copy(left.left.data(), left.left.data() + left.left.size(), a.data());
            std::copy(left.right.data(), left.right.data() + left.right.size(), b.data());
            std::copy(last.right.data(), last.right.data() + last.right.size(), c.data());
            gammas[first] = std::move(a);
            gammas[first + 1] = std::move(b);
            gammas[first + 2] = std::move(c);
            lambdas[first] = std::move(left.lambda);
            lambdas[first + 1] = std::move(last.lambda);
            bondDimensions.Update(first, firstBond);
            bondDimensions.Update(first + 1, lastBond);
            // The second split can also invalidate the first split's spectrum. Keep numerical
            // cuts separate from the history of user-requested truncations.
            const double secondRequired = leftFirst ? lastRequired : leftRequired;
            const bool previousChanged =
                (leftFirst ? last.truncated : left.truncated) ||
                (secondRequired > 0. && lambdas[first + (leftFirst ? 0 : 1)].cwiseAbs2().minCoeff() < secondRequired);
            const bool refresh = previousChanged || left.truncated || last.truncated ||
                                 (canonicalWeights && canonicalFormExact &&
                                  NeedsExteriorRefresh(first, first + 2, lastRequired + leftRequired));
            if (left.truncated || last.truncated)
            {
                schmidtValuesDiscarded = true;
                canonicalFormExact = false;
            }
            else if (canonicalWeights && refresh)
                RecordNumericalCut(lastRequired + leftRequired);
            if (canonicalWeights && !canonicalFormExact)
                canonicalBond = first + (leftFirst ? 1 : 0);
            if (!canonicalWeights || (refresh && refreshThreeSiteEnvironments))
            {
                // On first entry both unchanged exteriors already have implicit canonical Grams.
                EnterGaugeMode();
                if (!unitary)
                    localTrajectory = LocalTrajectory::Filtered;
                // Both left Grams are known after a left-first sweep, both
                // right Grams after a right-first sweep. A binding second
                // projection can invalidate the opposite Gram at the first cut.
                leftEnv[first].resize(0, 0);
                rightEnv[first + 1].resize(0, 0);
                leftValid = first + 1;
                rightValid = first + 1;
                if (leftFirst || !previousChanged)
                {
                    leftEnv[first + 1].resize(0, 0);
                    leftValid = first + 2;
                }
                if (!leftFirst || !previousChanged)
                {
                    rightEnv[first].resize(0, 0);
                    rightValid = first;
                }
            }
            if (cutObserver)
                for (auto &cut : cuts)
                {
                    cut.bond += first;
                    ReportTensorCut(cutObserver, cut);
                }
        });
    }

    // Skip only a certified orthonormal exterior. Missing checkpoints
    // and dense Grams both require a transfer through that bond.
    IndexType RightBoundary(IndexType last) const
    {
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        IndexType boundary = std::max(last, rightValid);
        while (boundary < bonds && !ImplicitGram(rightEnv[boundary]))
            ++boundary;
        return boundary;
    }

    void OrthogonalizeRight(IndexType last, IndexType boundary)
    {
        for (IndexType site = boundary; site > last; --site)
        {
            RightCanonicalizeSite(site);
            rightEnv[site - 1].resize(0, 0);
        }
    }

    // A projection may have removed support far from the next gate.
    // Unless both exterior maps have full column rank on every bond,
    // a canonical sweep could still shorten a bond and change routing.
    template <bool Left> bool ResolvedExteriorRanks() const
    {
        const IndexType count = static_cast<IndexType>(lambdas.size());
        MatrixClass scratch;
        const MatrixClass *previous = nullptr;
        for (IndexType i = 0; i < count; ++i)
        {
            const IndexType b = Left ? i : count - 1 - i;
            const auto &gram = Left ? leftEnv[b] : rightEnv[b];
            if ((Left ? b < leftValid : b >= rightValid) && !MissingGram(gram))
            {
                previous = &gram;
                if (ImplicitGram(gram))
                {
                    // An implicit spectrum stores amplitudes directly,
                    // without first squaring the condition number.
                    if (Left && !(lambdas[b].minCoeff() > std::sqrt(std::numeric_limits<double>::epsilon())))
                        return false;
                    continue;
                }
            }
            else
            {
                scratch = Left ? ComputeLeftGram(b, previous) : ComputeRightGram(b, previous);
                previous = &scratch;
            }
            MatrixClass shifted = *previous;
            const double scale = shifted.diagonal().real().maxCoeff();
            if (!(scale > 0.) || !shifted.allFinite())
                return false;
            shifted.diagonal().array() -= DensityRounding * scale;
            if (Eigen::LLT<Eigen::Ref<MatrixClass>>(shifted).info() != Eigen::Success)
                return false;
        }
        return true;
    }

    // Keep the canonical sweep while the chain is growing, or when
    // several cuts are short. A change of basis there can change a
    // later numerical rank and the meeting point of a routed gate.
    // Permit a single loss of support in the taper to the right.
    bool IsolatedRightLoss(IndexType last) const
    {
        if (!limitSize || limitEntanglement || keepNonzeroSingularValues ||
            localTrajectory != LocalTrajectory::Filtered || weakBranchThreshold != 0.)
            return false;
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        IndexType rank = 1;
        bool shortened = false;
        for (IndexType i = 0; i < (bonds + 1) / 2; ++i)
        {
            rank = rank <= chi / 2 ? 2 * rank : chi;
            if (lambdas[i].size() != rank)
                return false;
            const IndexType b = bonds - i - 1;
            if (lambdas[b].size() != rank)
            {
                if (shortened || b < last || rank == chi || lambdas[b].size() > rank)
                    return false;
                shortened = true;
            }
        }
        return shortened && rank == chi;
    }

    enum class PairSplit
    {
        Complete,
        SingularRight,
        Unresolved
    };

    // Returns true if a canonicalization sweep may have changed bonds outside the pair.
    bool ApplyTwoQubitGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1,
                           bool dontApplyGate = false)
    {
        // it's more complex than the single qubit gate
        // very shortly:
        // contract tensors for the two qubits (the B tensors already contain the lambdas, except the left one)
        // shape the gate into a tensor
        // contract the gate tensor with the two qubit tensor
        // apply SVD (with the left lambda multiplied in) to separate out the resulting tensor into the two qubit
        // tensors and the lambda between them

        IndexType qubit1 = controllingQubit1;
        IndexType qubit2 = qubit;
        bool reversed = false;

        if (qubit1 > qubit2)
        {
            std::swap(qubit1, qubit2);
            reversed = true;
        }

        InvalidateTensorReads();
        const bool isSwapGate = gate.isSwapGate();
        // For long jumps to saturated bonds, transfer Grams across the gap
        // without changing the basis of every skipped site. The distance is
        // a cost heuristic only. Short moves and runs of routing swaps can
        // reuse the center, and layer boundaries usually have tapered bonds.
        constexpr IndexType jumpDistance = 8;
        if (!gaugeMode && !dontApplyGate && !isSwapGate && std::abs(qubit1 - canonicalBond) >= jumpDistance &&
            SaturatedCut(qubit1))
        {
            EnterGaugeMode();
            if (weakBranchThreshold == 0.)
            {
                leftValid = canonicalBond + 1;
                rightValid = canonicalBond;
            }
        }
        const bool moved = !gaugeMode && !canonicalFormExact && PrepareInterval(qubit1, qubit2);
        if (!gaugeMode && !dontApplyGate && isSwapGate && TrySwapProductSites(qubit1))
        {
            canonicalBond = qubit1;
            return moved;
        }
        // Both the contraction and the decomposition may start Eigen workers.
        const auto split = [&]() {
            DecomposeAndSetGammasImpl(ConstructTheta(gate, qubit1, dontApplyGate, isSwapGate, reversed), qubit1,
                                      qubit2);
        };
        if (gaugeMode)
        {
            const auto &op = gate.getRawOperatorMatrix();
            const bool unitary = dontApplyGate || isSwapGate ||
                                 (op.adjoint() * op).isIdentity(32. * std::numeric_limits<double>::epsilon());
            bool decomposed = false, repaired = false;
            RunMaybeSingleThreaded(enableMultithreading, [&]() {
                const auto attempt = [&]() {
                    const MatrixClass theta = ConstructTheta(gate, qubit1, dontApplyGate, isSwapGate, reversed);
                    return DecomposeWithEnvironments(theta, qubit1, qubit2, unitary,
                                                     unitary && !dontApplyGate && SaturatedCut(qubit1));
                };
                const auto result = attempt();
                decomposed = result == PairSplit::Complete;
                if (result != PairSplit::SingularRight || dontApplyGate || !unitary || !IsolatedRightLoss(qubit2))
                    return;

                // Move the deficient transfer into the pair without
                // inverting it. Retry the original gate on the new basis
                // only if no other bond still needs a rank reduction.
                const IndexType boundary = RightBoundary(qubit2);
                // Keep this a local repair. If rebuilding the pair and
                // suffix would touch most of the chain, prefer the full
                // sweep and its usual basis for later routing decisions.
                if (boundary - qubit1 + 1 > static_cast<IndexType>(gammas.size()) / 2)
                    return;
                repaired = TryWithRollback(
                    [&]() {
                        OrthogonalizeRight(qubit1, boundary);
                        rightValid = qubit1;
                        leftValid = std::min(leftValid, qubit1);
                        return ResolvedExteriorRanks<true>() && ResolvedExteriorRanks<false>() &&
                               attempt() == PairSplit::Complete;
                    },
                    qubit1, boundary + 1);
            });
            if (decomposed || repaired)
                return repaired;
            // An environment has lost rank (a projection was applied). The canonical form is restored for this
            // update, whose own environments are then exact, and the explicit ones go on from it. The update may
            // truncate, which leaves the left site off the canonical form; but the form was exact until then, so
            // it still describes the left blocks up to the bond of the update and the right blocks from it on.
            // The others, which contain the two sites, are recomputed.
            RestoreCanonicalForm(false);
            RunMaybeSingleThreaded(enableMultithreading, split);
            EnterGaugeMode();
            leftValid = qubit1 + 1;
            rightValid = qubit1;
            return true;
        }

        bool repaired = false;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            split();
            if (dontApplyGate || !canonicalFormExact || !LostRightIsometry(qubit1))
                return;
            // Make the affected site the right factor of its incoming
            // bond. Only continue left if transferring the defect exposes
            // another weak basis. No user compression or gate is repeated.
            if (activeRollback.tensors)
                activeRollback.tensors->SaveRest(*this);
            IndexType q = qubit1;
            do
            {
                --q;
                DecomposeAndSetGammasImpl(ConstructTheta(gate, q, true, false, false), q, q + 1, SplitPurpose::Gauge,
                                          lambdas[q].size());
            } while (LostRightIsometry(q));
            repaired = true;
        });
        if (limitSize && !repaired && !dontApplyGate && !canonicalFormExact && weakBranchThreshold == 0.)
            localTrajectory = LocalTrajectory::CanonicalPair;
        return moved || repaired;
    }

    // ---- gauge mode (see ApplyKrausOperator) ----

    using SliceMap = Eigen::Map<const MatrixClass, 0, Eigen::OuterStride<>>;

    // The matrix of a site tensor for one value of its physical index.
    static SliceMap Slice(const GammaType &gamma, IndexType physical)
    {
        const IndexType L = gamma.dimension(0);
        return SliceMap(gamma.data() + physical * L, L, gamma.dimension(2), Eigen::OuterStride<>(2 * L));
    }

    // The canonical form describes the same state: restoring it changes no observable. None of the cuts the user
    // asked for is applied here, so that reading a state (a probability, an expectation value, a saved state) leaves
    // it as it is; the gates and the measurements that follow apply them as they do on a chain that never left the
    // form.
    //
    // This is for what needs the chain on its canonical path, such as trimming. It ends the gauge mode by
    // restoring the form, or by dropping the environments when they were only kept for reads. It does not repair a
    // form that gates have left approximate by discarding Schmidt values (see canonicalFormExact): what reads such a
    // chain takes the environments from the tensors instead (see EnvironmentsForRead), which costs matrix products
    // where a repair costs a decomposition per site.
    void EnsureCanonical()
    {
        if (!gaugeMode)
            return;
        if (gaugeForReads)
            LeaveGaugeMode();
        else
            RestoreCanonicalForm(false);
    }

    // Makes the environments available to a read that does not change the chain (a probability, an expectation
    // value, a sample), with `site` one of the sites read. On an exact canonical form the lambdas and the
    // orthonormal tensors are the environments, and nothing is done. On a form that truncations have left
    // approximate they are computed from the tensors and kept across reads and one-site unitaries. An ordinary
    // pair split or routing swap drops this read-only cache. A Kraus step can reuse it and make it persistent.
    void EnvironmentsForRead(IndexType site)
    {
        if (gaugeMode || canonicalFormExact)
            return;
        EnterReadEnvironments(site);
        gaugeForReads = true;
    }

    void LeaveGaugeMode()
    {
        InvalidateTensorReads();
        if (gaugeMode && activeRollback.tensors)
            activeRollback.tensors->SaveEnvironments(*this);
        gaugeMode = false;
        gaugeForReads = false;
        localTrajectory = LocalTrajectory::Unchecked;
        leftEnv.clear();
        rightEnv.clear();
        leftValid = rightValid = 0;
    }

    // Implicit Grams carried into a trajectory need relative accuracy even in weak directions.
    // A numerical cut can therefore require explicit blocks here while plain reads stay local.
    bool CanReuseCanonicalGrams() const
    {
        return canonicalFormExact && weakBranchThreshold == 0.;
    }

    void EnterGaugeMode()
    {
        if (gaugeMode)
            return;
        InvalidateTensorReads();
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        leftEnv.resize(bonds);
        rightEnv.resize(bonds);
        PlanCheckpoints();
        leftValid = CanReuseCanonicalGrams() ? bonds : 0;
        rightValid = CanReuseCanonicalGrams() ? 0 : bonds;
        gaugeMode = true;
    }

    void RestoreGaugeMode(const std::shared_ptr<MPSSimulatorStateInterface> &state)
    {
        const auto saved = std::static_pointer_cast<MPSSimulatorBaseState>(state);
        if (!saved || !saved->persistentGauge)
            return;
        EnterGaugeMode();
        if (saved->filteredGauge)
            localTrajectory = LocalTrajectory::Filtered;
        leftValid = 0;
        rightValid = static_cast<IndexType>(lambdas.size());
    }

    // A read must not rescale an arbitrary site within the certified exteriors.
    // The split already normalized the state. Check its weight when building the cache.
    void EnterReadEnvironments(IndexType site)
    {
        EnterGaugeMode();
        const double norm = SiteDensity(site).trace().real();
        if (!(norm > 0.) || !std::isfinite(norm))
        {
            LeaveGaugeMode();
            throw std::domain_error("MPS state has no finite nonzero norm");
        }
    }

    // G(r', r) = <L_r'|L_r> for the block of the sites up to `bond`: G_j = sum_s M_s^dagger G_(j-1) M_s.
    MatrixClass ComputeLeftGram(IndexType b, const MatrixClass *previous = nullptr) const
    {
        const GammaType &gamma = gammas[b];
        const IndexType R = gamma.dimension(2);
        MatrixClass env = MatrixClass::Zero(R, R);
        for (IndexType s = 0; s < 2; ++s)
        {
            const SliceMap m = Slice(gamma, s);
            if (b == 0)
                env.noalias() += m.adjoint() * m;
            else
            {
                MatrixClass weighted;
                const MatrixClass &left = previous ? *previous : leftEnv[b - 1];
                if (left.size() == 0)
                    weighted = lambdas[b - 1].cwiseAbs2().asDiagonal() * m;
                else
                    weighted.noalias() = left * m;
                env.noalias() += m.adjoint() * weighted;
            }
        }
        return env;
    }

    // H(l', l) = <R_l'|R_l> for the block of the sites after `bond`: H_(j-1) = sum_s conj(M_s) H_j M_s^T.
    MatrixClass ComputeRightGram(IndexType b, const MatrixClass *next = nullptr) const
    {
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        if (!next && b + 1 < bonds)
            next = &rightEnv[b + 1];
        const GammaType &gamma = gammas[b + 1];
        const IndexType L = gamma.dimension(0);
        MatrixClass env = MatrixClass::Zero(L, L);
        for (IndexType s = 0; s < 2; ++s)
        {
            const SliceMap m = Slice(gamma, s);
            if (!next || next->size() == 0)
                env.noalias() += m.conjugate() * m.transpose();
            else
            {
                const MatrixClass weighted = m.conjugate() * (*next);
                env.noalias() += weighted * m.transpose();
            }
        }
        return env;
    }

    // Thin QR of the exterior amplitudes, keeping only R. Unlike a Gram
    // factorization this does not square the condition number. The outer
    // isometry drops out of all local inner products.
    MatrixClass BoundaryQR(IndexType bond, bool prefix, bool direct = false) const
    {
        MatrixClass R = MatrixClass::Ones(1, 1);
        const IndexType last = static_cast<IndexType>(gammas.size()) - 1;
        for (IndexType site = prefix ? 0 : last; prefix ? site <= bond : site > bond; site += prefix ? 1 : -1)
        {
            const auto &gamma = gammas[site];
            MatrixClass block(2 * R.rows(), gamma.dimension(prefix ? 2 : 0));
            for (IndexType s = 0; s < 2; ++s)
            {
                auto rows = block.middleRows(s * R.rows(), R.rows());
                if (!prefix)
                    rows.noalias() = R * Slice(gamma, s).transpose();
                else
                    rows.noalias() = R * Slice(gamma, s);
            }
            // A square boundary already fits. Using Q = I here avoids
            // mixing a tiny supported row with the rounding of a large
            // one. Callers solving triangular systems still need QR.
            if (direct && block.rows() <= block.cols())
            {
                R.swap(block);
                continue;
            }
            if (direct && DirectRowTransfer(block, R))
                continue;
            Eigen::HouseholderQR<MatrixClass> qr(block);
            R = qr.matrixQR().topRows(std::min(block.rows(), block.cols())).template triangularView<Eigen::Upper>();
        }
        return R;
    }

    template <class Row> double SuffixWeight(IndexType bond, const MatrixClass &gram, const Row &row) const
    {
        const double weight = (row * gram.transpose()).dot(row).real();
        // A rotated weak sector can cancel most of the diagonal contribution
        // even above the absolute rounding floor. Check the size of those
        // terms only for rare outcomes. A small row alone needs no extra QR.
        constexpr double rare = 1E-3;
        if (weight >= rare ||
            (weight > DensityRounding && weight >= rare * row.cwiseAbs2().dot(gram.diagonal().real())) ||
            EmptyPhysicalSlice(row))
            return std::max(weight, 0.);
        // A small residual of a quadratic form need not resolve the actual
        // branch. Accumulate the amplitudes first, then square them.
        return (BoundaryQR(bond, false, true) * row.transpose()).squaredNorm();
    }

#ifndef NDEBUG
    // A numerical rank cut can change a Gram by order one in a direction with negligible weight
    // on the other side. On a failed local check, measure the error it induces in the opposite
    // block's reduced density matrix. Do not trust (or refresh) the opposite cache during a check.
    bool CheckGramResidual(IndexType bond, bool left, const MatrixClass &residual) const
    {
        constexpr double tolerance = 1E-8;
        if (!residual.allFinite())
            return false;
        if (residual.cwiseAbs().maxCoeff() < tolerance)
            return true;
        const MatrixClass R = BoundaryQR(bond, !left);
        return (R * residual.transpose() * R.adjoint()).norm() < tolerance;
    }

    // Verify an implicit Gram by one transfer from the adjoining valid block.
    bool CheckLeftGram(IndexType b) const
    {
        assert(b >= 0 && b < leftValid);
        if (leftEnv[b].size())
            return true;
        MatrixClass residual = ComputeLeftGram(b);
        if (residual.rows() != lambdas[b].size())
            return false;
        residual.diagonal().real() -= lambdas[b].cwiseAbs2();
        return CheckGramResidual(b, true, residual);
    }

    bool CheckRightGram(IndexType b) const
    {
        assert(b >= rightValid && b < static_cast<IndexType>(lambdas.size()));
        if (rightEnv[b].size())
            return true;
        MatrixClass residual = ComputeRightGram(b);
        if (residual.rows() != lambdas[b].size())
            return false;
        residual.diagonal().array() -= 1.;
        return CheckGramResidual(b, false, residual);
    }
#endif

    // The full cache uses empty (0 x 0) matrices for exact implicit Grams.
    // A 0 x 1 matrix is a *gap* between checkpoints. It owns no storage and
    // must never be treated as an identity or as a diagonal Schmidt metric.
    static bool ImplicitGram(const MatrixClass &gram)
    {
        return gram.cols() == 0;
    }

    static bool MissingGram(const MatrixClass &gram)
    {
        return gram.rows() == 0 && gram.cols() != 0;
    }

    bool BoundedEnvironments() const
    {
        return environmentCacheBytes != std::numeric_limits<size_t>::max();
    }

    // Divide the budget evenly between the two directions. Fix the slot
    // positions and capacity for this gauge lifetime, so a later rank increase
    // can skip an oversized checkpoint without evicting valid neighbours.
    void PlanCheckpoints()
    {
        if (!BoundedEnvironments() || lambdas.empty())
            return;
        const size_t rank = std::max<size_t>(1, static_cast<size_t>(getMaxBondDimension()));
        const size_t elements = environmentCacheBytes / (2 * sizeof(std::complex<double>));
        const size_t slots = std::min(lambdas.size(), elements / rank / rank);
        checkpoints.stride = slots ? 1 + (lambdas.size() - 1) / slots : lambdas.size() + 1;
        checkpoints.capacity = slots ? elements / slots : 0;
    }

    // The validity boundaries still describe the longest unchanged prefix
    // and suffix. Re-enter at the nearest retained checkpoint within them.
    template <bool Left> const MatrixClass *CheckpointGram(IndexType bond, MatrixClass &scratch)
    {
        auto &blocks = Left ? leftEnv : rightEnv;
        const IndexType count = static_cast<IndexType>(blocks.size());
        constexpr IndexType step = Left ? 1 : -1;
        const IndexType end = Left ? -1 : count;
        IndexType b = Left ? std::min(bond, leftValid - 1) : std::max(bond, rightValid);
        while (b != end && MissingGram(blocks[b]))
            b -= step;
        const MatrixClass *last = b == end ? nullptr : &blocks[b];
        while (b != bond)
        {
            b += step;
            scratch = Left ? ComputeLeftGram(b, last) : ComputeRightGram(b, last);
            const size_t distance = static_cast<size_t>(Left ? b + 1 : count - b);
            if (distance % checkpoints.stride == 0 && static_cast<size_t>(scratch.size()) <= checkpoints.capacity)
            {
                blocks[b] = std::move(scratch);
                last = &blocks[b];
            }
            else
            {
                blocks[b].resize(0, 1);
                last = &scratch;
            }
        }
        if (Left)
            leftValid = std::max(leftValid, bond + 1);
        else
            rightValid = std::min(rightValid, bond);
        return last && last->size() ? last : nullptr;
    }

    const MatrixClass *SamplingEnvironment(IndexType bond, MatrixClass &scratch)
    {
        if (!gaugeMode || bond >= static_cast<IndexType>(lambdas.size()))
            return nullptr;
        if (BoundedEnvironments())
            return DenseRightEnvironment(bond, scratch);
        return rightEnv[bond].size() ? &rightEnv[bond] : nullptr;
    }

    // Check the requested entry on a hit, or the boundary that seeds the sweep on a miss. Refresh before
    // deciding the representation. A null result denotes the implicit canonical Gram.
    const MatrixClass *DenseLeftEnvironment(IndexType bond, MatrixClass &scratch)
    {
        if (BoundedEnvironments())
            return CheckpointGram<true>(bond, scratch);
        assert(leftValid == 0 || CheckLeftGram(std::min(bond, leftValid - 1)));
        for (IndexType b = leftValid; b <= bond; ++b)
            leftEnv[b] = ComputeLeftGram(b);
        leftValid = std::max(leftValid, bond + 1);
        return leftEnv[bond].size() ? &leftEnv[bond] : nullptr;
    }

    const MatrixClass *DenseRightEnvironment(IndexType bond, MatrixClass &scratch)
    {
        if (BoundedEnvironments())
            return CheckpointGram<false>(bond, scratch);
        assert(rightValid == static_cast<IndexType>(lambdas.size()) || CheckRightGram(std::max(bond, rightValid)));
        for (IndexType b = rightValid - 1; b >= bond; --b)
            rightEnv[b] = ComputeRightGram(b);
        rightValid = std::min(rightValid, bond);
        return rightEnv[bond].size() ? &rightEnv[bond] : nullptr;
    }

    // A weak population needs relative accuracy, even on a chain whose ordinary reads are
    // local. These blocks contain only explicit contractions of the unchanged tensors. They
    // never put the chain into gauge mode, rescale a tensor or seed a persistent environment.
    struct WeakReadCache
    {
        struct Blocks
        {
            // Both vectors grow from their respective ends. Their sizes are the valid extents.
            std::vector<MatrixClass> left, right;
            std::unordered_map<IndexType, Eigen::Matrix2cd> densities;
        };

        std::unique_ptr<Blocks> blocks;
        std::mutex mutex;

        WeakReadCache() = default;

        // A simulator copy starts without any of the original's cached reads.
        WeakReadCache(const WeakReadCache &) noexcept
        {
        }

        // Tensor writes require exclusive access to the simulator. Only concurrent const
        // reads need to synchronize with each other, and only on the rare path.
        void Clear()
        {
            if (blocks)
                blocks.reset();
        }
    };

    mutable WeakReadCache weakReads;

    void InvalidateTensorReads()
    {
        weakReads.Clear();
        if (localTrajectory == LocalTrajectory::CanonicalPair)
            localTrajectory = LocalTrajectory::Unchecked;
    }

    Eigen::Matrix2cd DensityFromTensors(IndexType site) const
    {
        assert(!gaugeMode && canonicalFormExact);
        if (BoundedEnvironments())
        {
            MatrixClass left, right;
            const auto bonds = static_cast<IndexType>(lambdas.size());
            for (IndexType b = 0; b < site; ++b)
                left = ComputeLeftGram(b, &left);
            for (IndexType b = bonds - 1; b >= site; --b)
                right = ComputeRightGram(b, &right);
            Eigen::Matrix2cd rho = ContractSiteDensity(site, site ? &left : nullptr, site < bonds ? &right : nullptr);
            const double norm = rho.trace().real();
            if (norm > 0. && std::isfinite(norm))
                rho /= norm;
            return rho;
        }
        const std::lock_guard<std::mutex> guard(weakReads.mutex);
        if (!weakReads.blocks)
            weakReads.blocks = std::make_unique<WeakReadCache::Blocks>();
        auto &[left, right, densities] = *weakReads.blocks;
        const auto found = densities.find(site);
        if (found != densities.end())
            return found->second;

        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        for (IndexType b = static_cast<IndexType>(left.size()); b < site; ++b)
            left.push_back(ComputeLeftGram(b, left.empty() ? nullptr : &left.back()));
        for (IndexType b = bonds - static_cast<IndexType>(right.size()) - 1; b >= site; --b)
            right.push_back(ComputeRightGram(b, right.empty() ? nullptr : &right.back()));
        Eigen::Matrix2cd rho = ContractSiteDensity(site, site ? &left[site - 1] : nullptr,
                                                   site < bonds ? &right[bonds - site - 1] : nullptr);
        const double norm = rho.trace().real();
        if (norm > 0. && std::isfinite(norm))
        {
            rho /= norm;
            densities.emplace(site, rho);
        }
        return rho;
    }

    Eigen::Matrix2cd SiteDensity(IndexType site, bool populationsOnly = false)
    {
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        MatrixClass leftScratch, rightScratch;
        const auto *left = gaugeMode && site > 0 ? DenseLeftEnvironment(site - 1, leftScratch) : nullptr;
        const auto *right = gaugeMode && site < bonds ? DenseRightEnvironment(site, rightScratch) : nullptr;
        return ContractSiteDensity(site, left, right, populationsOnly);
    }

    // Both branches use the same exterior basis. Compensate short
    // contractions before squaring, particularly at a rotated weak bond.
    template <class Left> std::array<MatrixClass, 2> SiteAmplitudes(IndexType site, const Left &left) const
    {
        const auto &gamma = gammas[site];
        const auto right = BoundaryQR(site, false, true);
        std::array<MatrixClass, 2> amplitudes;
        MatrixClass product(left.rows(), gamma.dimension(2));
        for (IndexType s = 0; s < 2; ++s)
        {
            TransferSite(Eigen::Map<MatrixClass>(product.data(), product.rows(), product.cols()), left, Slice(gamma, s),
                         true);
            amplitudes[s].resize(left.rows(), right.rows());
            TransferSite(Eigen::Map<MatrixClass>(amplitudes[s].data(), left.rows(), right.rows()), product,
                         right.transpose(), true);
        }
        return amplitudes;
    }

    template <class Left>
    std::pair<bool, double> ResolveCloseDraw(IndexType site, const Left &prefix, double draw) const
    {
        const auto amplitudes = SiteAmplitudes(site, prefix);
        const double zero = amplitudes[0].squaredNorm(), one = amplitudes[1].squaredNorm();
        const double total = zero + one;
        if (!(total > 0.) || !std::isfinite(total))
            throw std::domain_error("MPS measurement has no finite nonzero norm");
        // Compare the smaller side directly. Equality selects one, except
        // when that branch has no support and the draw rounded to one.
        const bool bit = zero <= one ? draw * total >= zero : one > 0. && (1. - draw) * total <= one;
        return {bit, bit ? one : zero};
    }

    // rho(s, s') = sum conj(M_s'(l', r')) (G M_s H^T)(l', r'), with G and H the environments of the site.
    Eigen::Matrix2cd ContractSiteDensity(IndexType site, const MatrixClass *left, const MatrixClass *right,
                                         bool populationsOnly = false) const
    {
        const GammaType &gamma = gammas[site];
        Eigen::Matrix2cd rho = Eigen::Matrix2cd::Zero();
        MatrixClass weighted, product;
        for (IndexType s = 0; s < 2; ++s)
        {
            const SliceMap m = Slice(gamma, s);
            if (site == 0)
                weighted = m;
            else if (left)
                weighted.noalias() = *left * m;
            else
                weighted = lambdas[site - 1].cwiseAbs2().asDiagonal() * m;
            if (right)
            {
                product.noalias() = weighted * right->transpose();
                weighted.swap(product);
            }
            if (populationsOnly)
                rho(s, s) = m.conjugate().cwiseProduct(weighted).sum();
            else
                for (IndexType s2 = 0; s2 < 2; ++s2)
                    rho(s, s2) = Slice(gamma, s2).conjugate().cwiseProduct(weighted).sum();
        }
        // A Gram can round two nearly dependent columns to identical values.
        // Only revisit a weak population that has actual physical support.
        const auto weak = [&](int bit) {
            const double population = rho(bit, bit).real();
            if (population >= UnresolvedWeight)
                return false;
            const auto m = Slice(gamma, bit);
            if (EmptyPhysicalSlice(m))
                return false;
            if (population <= DensityRounding)
                return true;
            // Estimate cancellation against diagonal terms only on rare
            // populations. A weak row alone does not require a second pass.
            double reach = 0.;
            for (IndexType j = 0; j < m.cols(); ++j)
            {
                double column = 0.;
                for (IndexType i = 0; i < m.rows(); ++i)
                    column += std::norm(m(i, j)) * (left   ? (*left)(i, i).real()
                                                    : site ? std::norm(lambdas[site - 1][i])
                                                           : 1.);
                reach += column * (right ? (*right)(j, j).real() : 1.);
            }
            return population < UnresolvedWeight * reach;
        };
        if ((left || right) && (weak(0) || weak(1)))
        {
            const auto amplitudes = SiteAmplitudes(site, BoundaryQR(site - 1, true, true));
            for (IndexType s = 0; s < 2; ++s)
                for (IndexType t = 0; t < 2; ++t)
                    rho(s, t) = amplitudes[t].conjugate().cwiseProduct(amplitudes[s]).sum();
        }
        return rho;
    }

    // A unitary followed by a numerical rank cut removes a positive contribution of trace
    // sum(discarded sigma^2) from each exterior reduced state, before renormalization. It is
    // negligible in every direction if this is below epsilon times the smallest exterior
    // Schmidt weight. Positive transfers preserve that relative bound all the way to the end.
    // This test affects cache reuse only, never which singular values or outcomes survive.
    static double RequiredExteriorWeight(const LambdaType &values, IndexType kept)
    {
        if (kept >= values.size() || values[kept] == 0.)
            return 0.;
        const double scale = 1. / std::sqrt(std::numeric_limits<double>::epsilon());
        return (values.tail(values.size() - kept) * scale).squaredNorm();
    }

    // RequiredExteriorWeight is the discarded squared mass divided by epsilon. Accumulate
    // the population below which that mass could exceed the relative accuracy of a density
    // read. This is a threshold for recomputation only. No small outcome is rejected.
    void RecordNumericalCut(double required)
    {
        weakBranchThreshold += required * (std::numeric_limits<double>::epsilon() / DensityRounding);
    }

    bool WeakPopulation(double p) const
    {
        return p > 0. && p < weakBranchThreshold;
    }

    // The smallest eigenvalue of G^(1/2) H^T G^(1/2) is at least the product of the
    // two smallest Gram eigenvalues. For a dense block use a conservative Gershgorin
    // bound. If it is inconclusive, refresh the affected side on demand.
    bool ExteriorResolved(IndexType bond, double required) const
    {
        assert(!gaugeMode || (bond < leftValid && bond >= rightValid));
        if (gaugeMode && (MissingGram(leftEnv[bond]) || MissingGram(rightEnv[bond])))
            return false;
        const auto lowerBound = [](const MatrixClass &gram) {
            double bound = std::numeric_limits<double>::infinity();
            for (IndexType j = 0; j < gram.cols(); ++j)
            {
                double lower = gram(j, j).real();
                for (IndexType i = 0; i < gram.rows(); ++i)
                    if (i != j)
                        lower -= std::abs(gram(i, j).real()) + std::abs(gram(i, j).imag());
                if (!(lower > 0.))
                    return 0.;
                bound = std::min(bound, lower);
            }
            return bound;
        };
        const double left =
            gaugeMode && leftEnv[bond].size() ? lowerBound(leftEnv[bond]) : lambdas[bond].cwiseAbs2().minCoeff();
        const double right = gaugeMode && rightEnv[bond].size() ? lowerBound(rightEnv[bond]) : 1.;
        return left * right >= required;
    }

    bool NeedsExteriorRefresh(IndexType first, IndexType last, double required) const
    {
        return required > 0. && ((first > 0 && !ExteriorResolved(first - 1, required)) ||
                                 (last < static_cast<IndexType>(lambdas.size()) && !ExteriorResolved(last, required)));
    }

    // DecomposeAndSetGammasImpl for a chain in gauge mode: theta is weighed by factors of both environments instead of
    // the left lambda. With G = A^dagger A to the left and H = D^dagger D to the right, the norm of the state is the
    // Frobenius norm of theta' = (1 (x) A) theta (1 (x) D)^T, so the singular values of theta' are the Schmidt
    // values of the middle bond and cutting them is the optimal truncation. With theta' = U S W^dagger, the new
    // tensors are X = theta (1 (x) D)^T W, which is (1 (x) A)^-1 U S computed without inverting A, and
    // Y = W^dagger (1 (x) D)^-T. In the canonical form A is the diagonal of the left lambdas and D the identity,
    // and this is Hastings' update.
    //
    // The factors come from the environments, which are Gram matrices, and a Gram matrix holds a weight only to the
    // rounding of its entries. This update is therefore used only where its factors are as good as the canonical
    // ones. On failure it leaves the tensors unchanged and reports whether a right repair can be tried.
    //  - An environment still in its canonical form (the diagonal of the squared lambdas, the identity) is used as
    //    it is: its square root is the lambdas themselves.
    //  - A left environment accumulated through products is factored after scaling to a unit diagonal. A Gram
    //    matrix is graded like the weights of its bond, and its entries are known relative to the diagonal ones on
    //    their row and column, so the scaling takes the grading out exactly and what is left says how well the
    //    directions are told apart: a direction of small weight is as accurate as a large one, and the pivots of the
    //    scaled matrix fall only when the vectors of the left block have become nearly dependent, which is what a
    //    projection (a jump, a reset) does. Below ScaledPivotLimit use direct QR.
    //  - The right factor is also inverted. An accumulated right environment is scaled in the same way, the
    //    grading going into a diagonal that is inverted exactly; when the pivots of the scaled matrix spread beyond
    //    RightPivotLimit or a direction has no weight at all, verify the column
    //    pivots using direct QR before falling back to a gauge sweep.
    // No singular value is dropped beyond the numerical rank of the decomposition, as in the canonical form: when
    // the factors are accepted they resolve the small ones too.
    //
    // `unitary` says that theta holds a unitary gate (or none): without truncation the other environments then keep
    // their values.
    PairSplit DecomposeWithEnvironments(const MatrixClass &thetaMatrix, IndexType qubit1, IndexType qubit2,
                                        bool unitary, bool tryCapped = false)
    {
        const IndexType bonds = static_cast<IndexType>(lambdas.size());
        const IndexType szl = thetaMatrix.rows() / 2, szr = thetaMatrix.cols() / 2;

        MatrixClass weighted = thetaMatrix;
        MatrixClass leftScratch, rightScratch;
        const auto *leftGram = qubit1 > 0 ? DenseLeftEnvironment(qubit1 - 1, leftScratch) : nullptr;
        const auto *rightGram = qubit2 < bonds ? DenseRightEnvironment(qubit2, rightScratch) : nullptr;
        // At the bonds of a short chain the fixed costs of this update exceed its arithmetic, so it keeps them low:
        // the reals of a bond are on the stack (BondReals), a factorization takes the place of the matrix it factors,
        // and the products with half of the tensor share one buffer. The real diagonals multiply the complex matrices
        // as they are: cast to complex first, such a product is several times slower with MSVC.
        MatrixClass product;
        if (qubit1 > 0 && !leftGram)
        {
            const auto &scale = lambdas[qubit1 - 1];
            for (IndexType j = 0; j < 2; ++j)
                weighted.middleRows(j * szl, szl) = scale.asDiagonal() * thetaMatrix.middleRows(j * szl, szl);
        }
        else if (leftGram)
        {
            const auto weightByGram = [&]() {
                // G = S C S with S the square roots of its diagonal and C = P^T L D L^dagger P, so A = sqrt(D) L^dagger
                // P S
                const MatrixClass &gram = *leftGram;
                BondReals reals(szl);
                Eigen::Map<Eigen::VectorXd> diagonal(reals.Part(0), szl), inverse(reals.Part(1), szl),
                    scale(reals.Part(2), szl);
                diagonal = gram.diagonal().real();
                if (!diagonal.allFinite())
                    return false;
                for (IndexType i = 0; i < szl; ++i)
                {
                    if (diagonal[i] > 0.)
                    {
                        diagonal[i] = std::sqrt(diagonal[i]);
                        inverse[i] = 1. / diagonal[i];
                    }
                    else
                        return false; // the rounding of a cancellation, not a weight
                }
                MatrixClass scaled = inverse.asDiagonal() * gram * inverse.asDiagonal();
                // in place: `scaled` holds the factors from here on
                const Eigen::LDLT<Eigen::Ref<MatrixClass>> factor(scaled);
                if (factor.info() != Eigen::Success)
                    return false;
                const auto pivots = factor.vectorD().real();
                if (!pivots.allFinite() || !(pivots.minCoeff() > ScaledPivotLimit * pivots.maxCoeff()))
                    return false;
                scale = pivots.cwiseSqrt();
                for (IndexType j = 0; j < 2; ++j)
                {
                    auto rows = weighted.middleRows(j * szl, szl);
                    rows = diagonal.asDiagonal() * thetaMatrix.middleRows(j * szl, szl);
                    rows = factor.transpositionsP() * rows;
                    product.noalias() = factor.matrixU() * rows;
                    rows = scale.asDiagonal() * product;
                }
                return true;
            };
            if (!weightByGram())
            {
                // A singular prefix need not be inverted. Recover its action
                // directly, padding a rectangular factor with exact zeros.
                const MatrixClass R = BoundaryQR(qubit1 - 1, true);
                if (!R.allFinite())
                    return PairSplit::Unresolved;
                for (IndexType j = 0; j < 2; ++j)
                {
                    auto rows = weighted.middleRows(j * szl, szl);
                    rows.topRows(R.rows()).noalias() = R * thetaMatrix.middleRows(j * szl, szl);
                    rows.bottomRows(szl - R.rows()).setZero();
                }
            }
        }
        MatrixClass rightFactor; // D, upper triangular; left empty for a canonical right environment, the identity
        if (rightGram)
        {
            const auto factorGram = [&]() {
                // H = S C S with S the square roots of its diagonal and C = U^dagger U, so D = U S, still upper
                // triangular. The grading goes into S, which is inverted exactly; a direction without weight cannot be.
                BondReals reals(szr);
                Eigen::Map<Eigen::VectorXd> diagonal(reals.Part(0), szr), inverse(reals.Part(1), szr);
                diagonal = rightGram->diagonal().real();
                if (!diagonal.allFinite() || !(diagonal.minCoeff() > 0.))
                    return false;
                diagonal = diagonal.cwiseSqrt();
                inverse = diagonal.cwiseInverse();
                // C, which its factorization replaces by U in the upper triangle
                rightFactor = inverse.asDiagonal() * (*rightGram) * inverse.asDiagonal();
                if (Eigen::LLT<Eigen::Ref<MatrixClass>, Eigen::Upper>(rightFactor).info() != Eigen::Success)
                    return false;
                rightFactor.template triangularView<Eigen::StrictlyLower>().setZero();
                const auto pivots = rightFactor.diagonal().real();
                if (!rightFactor.allFinite() || !(pivots.minCoeff() > RightPivotLimit * pivots.maxCoeff()))
                    return false;
                rightFactor = rightFactor * diagonal.asDiagonal();
                return true;
            };
            if (!factorGram())
            {
                // The right factor is solved against below. Direct QR can
                // recover graded columns. A short or ill-conditioned
                // finite factor can instead be absorbed into the pair.
                rightFactor = BoundaryQR(qubit2, false);
                if (!rightFactor.allFinite())
                    return PairSplit::Unresolved;
                if (rightFactor.rows() != szr)
                    return PairSplit::SingularRight;
                for (IndexType j = 0; j < szr; ++j)
                    if (!(std::abs(rightFactor(j, j)) > RightPivotLimit * rightFactor.col(j).stableNorm()))
                        return PairSplit::SingularRight;
            }
            for (IndexType k = 0; k < 2; ++k)
            {
                product.noalias() = weighted.middleCols(k * szr, szr) * rightFactor.transpose();
                weighted.middleCols(k * szr, szr) = product;
            }
        }

        MatrixClass expandedV;
        LambdaType retained;
        const bool capped = tryCapped && !cutObserver && TryCappedSpectrum(weighted, expandedV, retained);
        // The capped solver returns only the retained vectors, and succeeds
        // only if it also found a resolved discarded direction.
        const auto [VmatrixFull, SvaluesFull, numericalRank] =
            capped ? SplitFactors{expandedV, retained, retained.size()}
                   : SplitWithSupport(thetaMatrix, weighted, expandedV, false, false, SupportBound(true));
        const IndexType sz = KeptBondDimension(SvaluesFull, numericalRank, true);

        LambdaType newLambda = SvaluesFull.head(sz);
        const double norm = newLambda.norm();
        if (!(norm > 0.) || !std::isfinite(norm))
            throw std::domain_error("MPS split has no finite nonzero norm");
        newLambda /= norm;

        // mixed = (1 (x) D)^T W and rows = W^dagger (1 (x) D)^-T
        MatrixClass mixed = VmatrixFull.leftCols(sz);
        MatrixClass rows = mixed.adjoint();
        if (rightFactor.size() != 0)
        {
            const MatrixClass lower = rightFactor.transpose();
            for (IndexType k = 0; k < 2; ++k)
            {
                product.noalias() = lower * mixed.middleRows(k * szr, szr);
                mixed.middleRows(k * szr, szr) = product;
                auto columns = rows.middleCols(k * szr, szr);
                lower.template triangularView<Eigen::Lower>().template solveInPlace<Eigen::OnTheRight>(columns);
            }
            if (!rows.allFinite())
                return PairSplit::Unresolved;
        }

        // Build everything first, then commit together, as the canonical decomposition does.
        GammaType newLeft(szl, 2, sz), newRight(sz, 2, szr);
        Eigen::Map<MatrixClass> leftB(newLeft.data(), 2 * szl, sz);
        leftB.noalias() = thetaMatrix * mixed;
        if (norm > 0 && norm != 1.)
            leftB /= norm;
        for (IndexType k = 0; k < szr; ++k)
            for (IndexType j = 0; j < 2; ++j)
            {
                const IndexType jind = j * szr + k;
                for (IndexType i = 0; i < sz; ++i)
                    newRight(i, j, k) = rows(i, jind);
            }

        lambdas[qubit1] = std::move(newLambda);
        bondDimensions.Update(qubit1, lambdas[qubit1].size());
        gammas[qubit1] = std::move(newLeft);
        gammas[qubit2] = std::move(newRight);

        // In the new basis of the middle bond the two environments are those of the canonical form.
        leftEnv[qubit1].resize(0, 0);
        rightEnv[qubit1].resize(0, 0);
        const bool discarded = capped || sz < numericalRank;
        if (discarded)
            schmidtValuesDiscarded = true;
        if (unitary && !discarded)
        {
            // A later postselection can amplify a numerical cut on a weak exterior direction.
            const double required = RequiredExteriorWeight(SvaluesFull, sz);
            if (required > 0.)
            {
                if (leftValid > qubit2 && !ExteriorResolved(qubit2, required))
                    leftValid = qubit2;
                if (rightValid < qubit1 && !ExteriorResolved(qubit1 - 1, required))
                    rightValid = qubit1;
            }
            leftValid = std::max(leftValid, qubit1 + 1);
            rightValid = std::min(rightValid, qubit1);
        }
        else
        {
            leftValid = qubit1 + 1;
            rightValid = qubit1;
        }
        ReportTensorCut(cutObserver, qubit1, thetaMatrix.rows(), thetaMatrix.cols(), SvaluesFull, numericalRank, sz);
        return PairSplit::Complete;
    }

    // The reals of a bond that a decomposition needs while it runs (the diagonal of an environment, its inverse, the
    // roots of the pivots), in up to three parts: on the stack up to SmallBond, where allocating them costs more than
    // the work on them, and allocated above it.
    class BondReals
    {
      public:
        explicit BondReals(IndexType bond)
            : size(bond), allocated(bond > SmallBond ? static_cast<size_t>(Parts * bond) : size_t(0))
        {
        }

        double *Part(int part)
        {
            return (allocated.empty() ? onStack.data() : allocated.data()) + part * size;
        }

      private:
        static constexpr IndexType SmallBond = 64;
        static constexpr int Parts = 3;
        const IndexType size;
        std::array<double, Parts * SmallBond> onStack;
        std::vector<double> allocated;
    };

    // See setThreeQubitEnvironmentRefresh.
    bool refreshThreeSiteEnvironments = false;
    int threeQubitCutOrder = 0;
    bool useGramSplit = true;
    bool stageIndependentGates = false;
    detail::CutObserver cutObserver;
    // Explicit environments: leftEnv[bond] is current for bond < leftValid, rightEnv[bond] for bond >= rightValid.
    bool gaugeMode = false;
    // The gauge mode was entered by a read on a chain whose canonical form is approximate, and no Kraus operator
    // has been applied in it: the tensors are still those of the canonical path (see EnvironmentsForRead).
    bool gaugeForReads = false;
    // Pay for one density contraction on entry or restore. A caller
    // can supply tensors or gates with a scale error, and a later
    // filter can make distant stored spectra unreliable.
    enum class LocalTrajectory
    {
        Unchecked,
        CanonicalPair,
        Unitary,
        Filtered
    };
    LocalTrajectory localTrajectory = LocalTrajectory::Unchecked;
    // On a VALID bond only, a 0 x 0 matrix denotes diag(lambdas[bond]^2) on the left or I on the right.
    // Read the spectrum by index, never through a saved reference. A change of basis or rank must reset
    // the corresponding entries along with the spectrum, or invalidate them (as RegaugeSite does).
    // Invalid entries may still own old data. Only the validity bounds authorize their use.
    std::vector<MatrixClass> leftEnv, rightEnv;
    size_t environmentCacheBytes = std::numeric_limits<size_t>::max();

    struct CheckpointLayout
    {
        size_t stride = 1, capacity = 0;
    } checkpoints;

    IndexType leftValid = 0, rightValid = 0;
    // The smallest pivot, relative to the largest, of an accumulated left environment scaled to a unit diagonal for
    // which DecomposeWithEnvironments still uses it: the relative error of the weight of a direction is the rounding
    // of the environment over its pivot.
    static constexpr double ScaledPivotLimit = 1e-4;
    // The same for the pivots of the factor of an accumulated right environment, scaled likewise, which is inverted:
    // the rounding of the new right tensor grows as the inverse of this.
    static constexpr double RightPivotLimit = 1e-2;

    // The weight tr(E rho E^dagger) of a Kraus operator is in doubt when it is below this fraction of its reach, the
    // bound on the terms it sums, d sum_a |column a of E|^2 rho(a, a): it is then what their cancellation left, and
    // its relative error is the rounding of rho over this fraction. The usual operators of a noise channel
    // (diagonal, a single entry per column, a multiple of a unitary) have a weight of half or a quarter of their
    // reach on any state, so only an operator nearly orthogonal to the state is concerned.
    static constexpr double UnresolvedWeight = 1e-3;
    // The relative rounding assumed in the entries of a density matrix taken through the environments: times the
    // reach of an operator, how far the weight computed from it can be from the true one.
    static constexpr double DensityRounding = detail::MPSKrausPlan::DensityRounding;
    // The relative rounding of a tensor entry after a local operator. A weight read on the canonical form that is
    // below its square times the reach is the rounding of entries that cancel exactly, and counts as none.
    static constexpr double AmplitudeRounding = 64. * 2.220446049250313e-16;

    // For L = middle = R = 1, SWAP turns a * b^T into b * a^T. Split that
    // rank-one matrix directly, including the normalization done by the SVD path.
    // The middle lambda is already absorbed in a; it need not equal one.
    bool TrySwapProductSites(IndexType first)
    {
        auto &left = gammas[first];
        auto &right = gammas[first + 1];
        if (left.dimension(0) != 1 || left.dimension(2) != 1 || right.dimension(0) != 1 || right.dimension(2) != 1 ||
            lambdas[first].size() != 1)
            return false;

        const Eigen::Map<const Eigen::Vector2cd> a(left.data()), b(right.data());
        const double aNorm = a.norm(), bNorm = b.norm();
        const double leftWeight = first == 0 ? 1. : std::abs(lambdas[first - 1][0]);
        const double singularValue = leftWeight * aNorm * bNorm;
        // Retain the usual decomposition/error handling for zero or extreme data.
        const double squaredValue = singularValue * singularValue;
        if (!(aNorm > 0.) || !std::isnormal(squaredValue))
            return false;

        const double leftScale = aNorm / singularValue, rightScale = 1. / aNorm;
        const Eigen::Vector2cd newLeft = b * leftScale, newRight = a * rightScale;
        if (!newLeft.allFinite() || !newRight.allFinite())
            return false;

        // All potentially failing work precedes the commit. Tensor moves exchange
        // storage, and the existing bond vector and dimension summary stay size one.
        std::swap(left, right);
        if (leftScale != 1.)
            Eigen::Map<Eigen::Vector2cd>(left.data()) = newLeft;
        if (rightScale != 1.)
            Eigen::Map<Eigen::Vector2cd>(right.data()) = newRight;
        lambdas[first][0] = 1.;
        return true;
    }

    // On a product pair with one occupied column, V is the corresponding basis vector.
    // No rank or storage changes are needed. Keep the usual SVD path for extreme scales.
    bool TrySplitProductColumn(const MatrixClass &theta, IndexType first)
    {
        const bool zero = EmptyPhysicalSlice(theta.col(0)), one = EmptyPhysicalSlice(theta.col(1));
        if (zero == one)
            return false;
        const IndexType occupied = zero ? 1 : 0;
        const Eigen::Vector2cd column = theta.col(occupied);
        const double weight = first == 0 ? 1. : lambdas[first - 1][0];
        const double squared = (weight * column).squaredNorm();
        if (!std::isnormal(squared))
            return false;
        const Eigen::Vector2cd left = column / std::sqrt(squared);
        if (!left.allFinite())
            return false;

        Eigen::Map<Eigen::Vector2cd>(gammas[first].data()) = left;
        gammas[first + 1](0, occupied, 0) = 1.;
        gammas[first + 1](0, 1 - occupied, 0) = 0.;
        lambdas[first][0] = 1.;
        canonicalBond = first;
        return true;
    }

    // Consecutive disjoint pairs have independent decompositions only while
    // their input exteriors remain valid. Stage factors without touching the
    // chain, then commit in program order through the first significant cut.
    // The caller resumes the ordinary path at the next uncommitted gate.
    size_t StagePairs(const std::vector<Gates::AppliedGate<MatrixClass>> &gates, size_t offset,
                      const std::vector<IndexType> *placement)
    {
#ifndef _OPENMP
        return 0;
#else
        if (!enableMultithreading || gaugeMode || !CanReuseCanonicalGrams() || cutObserver ||
            gates.size() - offset < 2 || omp_in_parallel())
            return 0;
#if defined(QCSIM_LAPACKE_OPENBLAS)
        if (openblas_get_num_threads() != 1)
            return 0;
#elif defined(QCSIM_USE_LAPACKE) && !defined(QCSIM_LAPACKE_SINGLE_THREADED)
        return 0;
#endif
        constexpr int maxPairs = 8;
        const int capacity = std::min(maxPairs, omp_get_max_threads());
        if (capacity < 2)
            return 0;

        struct Pair
        {
            IndexType first, rank;
            bool reversed;
            MatrixClass theta, V;
            LambdaType values;
            std::exception_ptr failure;
        };

        std::array<Pair, maxPairs> pairs;
        int count = 0;
        while (count < capacity && offset + count < gates.size())
        {
            const auto &gate = gates[offset + count];
            if (gate.getStructuredGate() || gate.getQubitsNumber() != 2 || gate.isSwapGate())
                break;
            const auto &m = gate.getRawOperatorMatrix();
            if (m.rows() != 4 || m.cols() != 4 || !m.allFinite() || !gate.isUnitary())
                break;
            const size_t target = gate.getQubit1(), control = gate.getQubit2();
            if (target >= gammas.size() || control >= gammas.size())
                break;
            const IndexType a = placement ? (*placement)[target] : static_cast<IndexType>(target);
            const IndexType b = placement ? (*placement)[control] : static_cast<IndexType>(control);
            const IndexType first = std::min(a, b);
            // A logical permutation changes the placement. A weak incoming
            // bond may need a gauge repair outside its pair. Both go through
            // the serial path before staging any more independent splits.
            MatrixClass factors[3];
            if ((placement && (ClassifyScalarAction(m) != ScalarAction::Other || detail::DropSpectator(m, 0, nullptr) ||
                               detail::DropSpectator(m, 1, nullptr) || detail::ExactLocalProduct(m, factors))) ||
                WeakIncomingBond(first))
                break;
            if (std::abs(a - b) != 1 || std::any_of(pairs.begin(), pairs.begin() + count,
                                                    [&](const Pair &p) { return std::abs(p.first - first) < 2; }))
                break;
            pairs[count].first = first;
            pairs[count++].reversed = a < b;
        }
        if (count < 2)
            return 0;
        const IndexType rankBound = SupportBound(true);
#pragma omp parallel for num_threads(count) schedule(static)
        for (int i = 0; i < count; ++i)
        {
            auto &p = pairs[i];
            try
            {
                // Only the solver workspace is local. The tensors and
                // exterior spectra remain read-only until all workers finish.
                MPSSimulatorImpl worker(1, 1);
                worker.keepNonzeroSingularValues = keepNonzeroSingularValues;
                worker.enableMultithreading = false;
                p.theta = ConstructTheta(gates[offset + i], p.first, false, false, p.reversed);
                MatrixClass expanded;
                const MatrixClass weighted = WeightBySchmidt(p.theta, p.first);
                const auto split =
                    worker.SplitWithSupport(p.theta, p.first ? weighted : p.theta, expanded, false, false, rankBound);
                p.rank = split.rank;
                p.values = split.values;
                p.V = split.V.leftCols(std::max<IndexType>(1, split.rank));
            }
            catch (...)
            {
                p.failure = std::current_exception();
            }
        }
        InvalidateTensorReads();
        for (int i = 0; i < count; ++i)
        {
            if (!CanReuseCanonicalGrams())
                return static_cast<size_t>(i);
            const auto &p = pairs[i];
            if (p.failure)
                std::rethrow_exception(p.failure);
            FinishSplit(p.theta, p.first, p.first + 1, true, std::numeric_limits<IndexType>::max(),
                        {p.V, p.values, p.rank});
        }
        return static_cast<size_t>(count);
#endif
    }

    MatrixClass WeightBySchmidt(const MatrixClass &theta, IndexType first) const
    {
        if (first == 0)
            return {};
        const LambdaType &spectrum = lambdas[first - 1];
        MatrixClass weighted(theta.rows(), theta.cols());
        for (IndexType c = 0; c < theta.cols(); ++c)
            for (IndexType j = 0; j < 2; ++j)
            {
                const IndexType offset = j * spectrum.size();
                for (IndexType i = 0; i < spectrum.size(); ++i)
                    weighted(offset + i, c) = theta(offset + i, c) * spectrum[i];
            }
        return weighted;
    }

    // SVD the (already built) theta matrix and write back the two new B tensors and the lambda
    // in between. Shared by two-qubit gates, Trim and local repairs. User-requested
    // cuts are applied only to updates.
    //
    // This is Hastings' method: theta = B1 B2 (with the gate applied) does not contain the left lambda.
    // The SVD is done on lambda_left * theta = U S V^dagger, which is the two site tensor in the Schmidt basis of the
    // left bond, so the singular values are the Schmidt values of the middle bond. Then the new right B is V^dagger and
    // the new left B is theta * V (which is lambda_left^-1 * U * S, but computed without dividing). U is not needed at
    // all.
    void DecomposeAndSetGammasImpl(const MatrixClass &thetaMatrix, IndexType qubit1, IndexType qubit2,
                                   SplitPurpose purpose = SplitPurpose::Update,
                                   IndexType maxBondDimension = std::numeric_limits<IndexType>::max())
    {
        const bool applyUserCompression = purpose == SplitPurpose::Update;
        const IndexType szl = qubit1 == 0 ? 1 : lambdas[qubit1 - 1].size();
        const IndexType szr = qubit2 == static_cast<IndexType>(lambdas.size()) ? 1 : lambdas[qubit2].size();

        assert(2 * szl == thetaMatrix.rows());
        assert(2 * szr == thetaMatrix.cols());

        if (szl == 1 && szr == 1 && lambdas[qubit1].size() == 1 && !cutObserver &&
            TrySplitProductColumn(thetaMatrix, qubit1))
            return;

        // the rows are (physical index, left bond index) = j * szl + i
        const MatrixClass weightedTheta = WeightBySchmidt(thetaMatrix, qubit1);
        MatrixClass expandedV;
        // Only a saturated, fixed-cap sweep needs just the leading subspace. Exact
        // evolution, thresholds, gauge repair and Kraus splits retain the full SVD.
        if (applyUserCompression && !cutObserver && maxBondDimension == std::numeric_limits<IndexType>::max() &&
            SaturatedCut(qubit1))
        {
            LambdaType kept;
            if (TryCappedSpectrum(weightedTheta, expandedV, kept))
            {
                CommitSplit(thetaMatrix, expandedV, std::move(kept), qubit1, qubit2);
                schmidtValuesDiscarded = true;
                return;
            }
        }
        // A gauge change preserves positive support up to the old bond.
        // Projection can remove entire sectors. Apply the configured rank
        // policy there so numerical null vectors do not spoil the next basis.
        FinishSplit(thetaMatrix, qubit1, qubit2, applyUserCompression, maxBondDimension,
                    SplitWithSupport(thetaMatrix, qubit1 == 0 ? thetaMatrix : weightedTheta, expandedV, false,
                                     purpose == SplitPurpose::Gauge,
                                     SupportBound(applyUserCompression, maxBondDimension)));
    }

    void FinishSplit(const MatrixClass &thetaMatrix, IndexType qubit1, IndexType qubit2, bool applyUserCompression,
                     IndexType maxBondDimension, SplitFactors split)
    {
        const auto [VmatrixFull, SvaluesFull, numericalRank] = split;
        const IndexType sz = KeptBondDimension(SvaluesFull, numericalRank, applyUserCompression, maxBondDimension);

        assert(sz <= VmatrixFull.cols());
        assert(thetaMatrix.cols() == VmatrixFull.rows());

        // Discarding Schmidt values here leaves the lambdas of the other bonds, and the tensors to the left of this
        // one, only approximately canonical.
        if (applyUserCompression && sz < numericalRank)
        {
            canonicalFormExact = false;
            schmidtValuesDiscarded = true;
        }
        else if (canonicalFormExact)
        {
            const double required = RequiredExteriorWeight(SvaluesFull, sz);
            if (NeedsExteriorRefresh(qubit1, qubit2, required))
                RecordNumericalCut(required);
        }

        CommitSplit(thetaMatrix, VmatrixFull, SvaluesFull.head(sz), qubit1, qubit2);
        if (applyUserCompression)
            ReportTensorCut(cutObserver, qubit1, thetaMatrix.rows(), thetaMatrix.cols(), SvaluesFull, numericalRank,
                            sz);
    }

    bool SaturatedCut(IndexType bond) const
    {
        return limitSize && !limitEntanglement && !canonicalFormExact && chi >= 16 && bond > 0 &&
               bond + 1 < static_cast<IndexType>(lambdas.size()) && lambdas[bond - 1].size() == chi &&
               lambdas[bond].size() == chi && lambdas[bond + 1].size() == chi;
    }

    // The leading right singular vectors are eigenvectors of C^dagger C. Forming
    // this Gram squares the condition number, so never use its tail for a numerical
    // rank decision. Require a resolved discarded direction and a gap at the
    // cut. Weak, tied or effectively rank-deficient cuts go to the direct SVD.
    bool TryCappedSpectrum(const MatrixClass &weighted, MatrixClass &vectors, LambdaType &kept) const
    {
        if (!useGramSplit)
            return false;
        const IndexType n = weighted.cols(), cap = n / 2;
        // A fixed physical bit on either side bounds the rank by the
        // cap. The Gram solver would always reject its first omitted value.
        if (EmptyPhysicalSlice(weighted.leftCols(cap)) || EmptyPhysicalSlice(weighted.rightCols(cap)) ||
            EmptyPhysicalSlice(weighted.topRows(cap)) || EmptyPhysicalSlice(weighted.bottomRows(cap)))
            return false;
#ifdef QCSIM_USE_LAPACKE
        if (n <= std::numeric_limits<lapack_int>::max() && TensorBondSVD::UseLapack(weighted, enableMultithreading))
        {
            MatrixClass gram = MatrixClass::Zero(n, n);
            gram.selfadjointView<Eigen::Upper>().rankUpdate(weighted.adjoint());
            LambdaType weights(n);
            const auto size = static_cast<lapack_int>(n);
            if (LAPACKE_zheevd(LAPACK_COL_MAJOR, 'V', 'U', size, reinterpret_cast<lapack_complex_double *>(gram.data()),
                               size, weights.data()) != 0)
                return false;
            return KeepResolvedSubspace(gram, weights, vectors, kept);
        }
#endif
        // Eigen's self-adjoint solver loses its speed advantage over the
        // divide-and-conquer SVD for large matrices.
        if (n > 256)
            return false;
        MatrixClass gram = MatrixClass::Zero(n, n);
        gram.selfadjointView<Eigen::Lower>().rankUpdate(weighted.adjoint());
        const Eigen::SelfAdjointEigenSolver<MatrixClass> solver(gram);
        return solver.info() == Eigen::Success &&
               KeepResolvedSubspace(solver.eigenvectors(), solver.eigenvalues(), vectors, kept);
    }

    static bool KeepResolvedSubspace(const MatrixClass &basis, const LambdaType &weights, MatrixClass &vectors,
                                     LambdaType &kept)
    {
        if (!weights.allFinite())
            return false;
        const IndexType n = weights.size(), cap = n / 2;
        // Eigenvalues are ascending. A resolved first discarded weight proves
        // the cap binds. Scale the gap by the singular value at the cut since
        // it multiplies the subspace error in the reconstructed state. This
        // requires a singular-value gap of at least 5e-5 times sigma_max.
        const double largest = weights[n - 1];
        constexpr double eps = std::numeric_limits<double>::epsilon();
        const double noise = 64. * n * eps * largest;
        const double tolerance = std::max(noise, std::sqrt(eps) * largest);
        if (!(largest > std::numeric_limits<double>::min()) || weights[0] < -noise || !(weights[cap - 1] > tolerance) ||
            !(weights[cap] - weights[cap - 1] >
              std::max(tolerance, 1E-4 * std::sqrt(weights[cap]) * std::sqrt(largest))))
            return false;
        kept = weights.tail(cap).reverse().cwiseSqrt();
        vectors = basis.rightCols(cap).rowwise().reverse();
        return true;
    }

    // Build both tensors before replacing the old representation.
    void CommitSplit(const MatrixClass &thetaMatrix, const MatrixClass &VmatrixFull, LambdaType newLambda,
                     IndexType qubit1, IndexType qubit2)
    {
        // the norm of the kept singular values is the norm of the state after truncation
        // the lambdas are normalized, and the left B has to be scaled the same way to keep the state normalized
        const double norm = newLambda.norm();
        if (!(norm > 0.) || !std::isfinite(norm))
            throw std::domain_error("MPS split has no finite nonzero norm");
        newLambda /= norm;

        GammaType newLeft, newRight;
        SetNewGammas(thetaMatrix, VmatrixFull, 1. / norm, thetaMatrix.rows() / 2, newLambda.size(),
                     thetaMatrix.cols() / 2, newLeft, newRight);
        lambdas[qubit1] = std::move(newLambda);
        bondDimensions.Update(qubit1, lambdas[qubit1].size());
        gammas[qubit1] = std::move(newLeft);
        gammas[qubit2] = std::move(newRight);
        canonicalBond = qubit1;
    }

    // The budget counts the full physical tail independently of supported
    // rank. Only observers need the precise rank beyond the cap.
    IndexType SupportBound(bool applyUserCompression,
                           IndexType maxBondDimension = std::numeric_limits<IndexType>::max()) const
    {
        if (applyUserCompression && cutObserver)
            return std::numeric_limits<IndexType>::max();
        return applyUserCompression && limitSize ? std::min(maxBondDimension, chi) : maxBondDimension;
    }

    // Apply the threshold to the entire physical spectrum before imposing a cap.
    // A gauge-only sweep disables user cuts but can still bound the dimension by
    // the incoming bond to prevent growth through roundoff.
    IndexType KeptBondDimension(const LambdaType &values, IndexType rank, bool applyUserCompression,
                                IndexType maxBondDimension = std::numeric_limits<IndexType>::max()) const
    {
        if (applyUserCompression && limitEntanglement)
            rank = ComputeCompressedRank(values, rank, truncationMode, singularValueThreshold, maxBondDimension);
        if (applyUserCompression && limitSize)
            maxBondDimension = std::min(maxBondDimension, chi);
        return std::min(maxBondDimension, std::max<IndexType>(1, rank));
    }

    // Both thresholds keep ties. The singular values are sorted in descending order.
    static IndexType ComputeCompressedRank(const LambdaType &sortedDescendingSVs, IndexType rank, TruncationMode mode,
                                           double threshold, IndexType extent)
    {
        if (rank <= 1 || threshold == 0.)
            return rank;

        if (mode == TruncationMode::RelativeToMax)
        {
            const double premultipliedThreshold =
                std::max(threshold * sortedDescendingSVs[0], std::numeric_limits<double>::min());
            IndexType i = rank - 1;
            while (i > 0 && sortedDescendingSVs[i] < premultipliedThreshold)
                --i;
            return i + 1;
        }

        return RankWithinDiscardedWeight(sortedDescendingSVs, rank, threshold, extent);
    }

    // the left B is (theta * V) * scale, the right B is V^dagger
    // V is the full V from the SVD, only the first sz columns are used
    static void SetNewGammas(const MatrixClass &thetaMatrix, const MatrixClass &Vmatrix, double scale, IndexType szl,
                             IndexType sz, IndexType szr, GammaType &newLeft, GammaType &rightB)
    {
        // left site: the (szl, 2, sz) tensor has the same memory layout as the (2 * szl) x sz matrix with the rows j *
        // szl + i so the product can be written directly into it
        newLeft.resize(szl, 2, sz);
        Eigen::Map<MatrixClass> leftB(newLeft.data(), 2 * szl, sz);
        leftB.noalias() = thetaMatrix * Vmatrix.leftCols(sz);
        if (scale != 1.)
            leftB *= scale;

        // right site: the columns of V^dagger are (physical index, right bond index) = j * szr + k
        rightB.resize(sz, 2, szr);
        for (IndexType k = 0; k < szr; ++k)
            for (IndexType j = 0; j < 2; ++j)
            {
                const IndexType jind = j * szr + k;
                for (IndexType i = 0; i < sz; ++i)
                    rightB(i, j, k) = std::conj(Vmatrix(jind, i));
            }
    }

    // the B tensors already contain the lambdas: the middle one is in the left B, the right one in the right B
    // the left lambda is not included, it's needed only for the SVD (see DecomposeAndSetGammasImpl)
    Eigen::Tensor<std::complex<double>, 4> ContractTwoQubits(IndexType qubit1) const
    {
        const IndexType qubit2 = qubit1 + 1;

        static const Indexes product_dims_int{IntIndexPair(2, 0)};

        assert(gammas[qubit1].dimension(2) == gammas[qubit2].dimension(0));

        // contract the first B with the next one
        // the resulting tensor has four legs, 1 and 2 are the physical ones

        return gammas[qubit1].contract(gammas[qubit2], product_dims_int);
    }

    static MatrixClass ReshapeTheta(const Eigen::Tensor<std::complex<double>, 4> &theta)
    {
        // get it into a matrix for SVD - use JacobiSVD
        IndexType sz0 = theta.dimension(0);
        assert(sz0 > 0);

        assert(2 == theta.dimension(1));
        assert(2 == theta.dimension(2));

        IndexType sz3 = theta.dimension(3);
        assert(sz3 > 0);

        MatrixClass thetaMatrix(2 * sz0, 2 * sz3);

        for (IndexType l = 0; l < sz3; ++l)
            for (IndexType k = 0; k < 2; ++k)
            {
                const IndexType ksz3l = k * sz3 + l;
                for (IndexType j = 0; j < 2; ++j)
                {
                    const IndexType jsz0 = j * sz0;
                    for (IndexType i = 0; i < sz0; ++i)
                        // j & k from theta are the physical indexes
                        thetaMatrix(jsz0 + i, ksz3l) = theta(i, j, k, l);
                }
            }

        return thetaMatrix;
    }

    template <class Emit> void ForEachSampleUpTo(size_t sites, size_t shots, Emit emit)
    {
        PrepareSampling();
        using Row = Eigen::RowVectorXcd;
        using Slice = Eigen::Map<const MatrixClass, 0, Eigen::OuterStride<>>;
        const auto slice = [&](size_t site, bool one) {
            const auto &g = gammas[site];
            const auto L = g.dimension(0);
            return Slice(g.data() + (one ? L : 0), L, g.dimension(2), Eigen::OuterStride<>(2 * L));
        };
        MatrixClass scratch;
        size_t previous = sites;
        const MatrixClass *metric = nullptr;
        const auto weight = [&](size_t site, const Row &row) {
            // Share the temporary suffix across shots visiting the same site.
            if (site != previous)
            {
                metric = SamplingEnvironment(static_cast<IndexType>(site), scratch);
                previous = site;
            }
            if (metric)
                return SuffixWeight(static_cast<IndexType>(site), *metric, row);
            return row.squaredNorm();
        };
        const auto branches = [&](size_t site, const Row &left, Row &zero, Row &) {
            zero.noalias() = left * slice(site, false);
            return ValidMeasurementProbability(weight(site, zero));
        };
        // A numerical cut can affect a weak branch. Use the row we already computed
        // to normalize it directly, avoiding cancellation in 1 - prob0.
        const bool weighOne = gaugeMode || weakBranchThreshold > 0.;
        const auto normalize = [&](size_t site, bool bit, double prob0, const Row &left, Row &next) {
            if (site + 1 == sites)
                return; // No later decision consumes this prefix.
            double probability = prob0;
            if (bit)
            {
                next.noalias() = left * slice(site, true);
                probability = weighOne && site < lambdas.size() ? weight(site, next) : 1. - prob0;
            }
            if (!(probability > 0.))
            {
                // A close draw can select a branch whose first estimate
                // rounded to zero. Rebuild its prefix with the same accuracy.
                TransferSite(Eigen::Map<MatrixClass>(next.data(), 1, next.size()), left, slice(site, bit), true);
                probability = SiteAmplitudes(site, left)[bit].squaredNorm();
                if (!(probability > 0.) || !std::isfinite(probability))
                    throw std::domain_error("Cannot normalize an unresolved MPS sample");
            }
            next /= std::sqrt(probability);
        };
        ForEachTensorSample<Row>(
            sites, shots, [&](size_t site) { return size_t(gammas[site].dimension(2)); }, branches, normalize, rng,
            [&](auto &engine) { return 1. - uniformZeroOne(engine); },
            [&](double sample, double prob0, size_t site, const Row &prefix) {
                // Both inputs are in [0,1], so away from a tie this
                // comparison handles deterministic branches too.
                const double margin = sample - prob0;
                if (std::abs(margin) > DensityRounding)
                    return margin > 0.;
                return ResolveCloseDraw(static_cast<IndexType>(site), prefix, sample).first;
            },
            emit);
    }

    // Emit directly in logical order without constructing an intermediate map.
    std::unordered_map<IndexType, bool> SampleAllSites(const std::vector<IndexType> *physicalToLogical)
    {
        if (gammas.empty())
            return {};
        std::unordered_map<IndexType, bool> result;
        ForEachSampleUpTo(gammas.size(), 1, [&](const auto &bits) {
            result.reserve(bits.size());
            for (size_t q = 0; q < bits.size(); ++q)
                result.emplace(physicalToLogical ? (*physicalToLogical)[q] : static_cast<IndexType>(q), bits[q] != 0);
        });
        return result;
    }

    // Draw the same physical prefix as a full prefix measurement, but only allocate the requested map entries.
    std::unordered_map<IndexType, bool> SampleSubset(const std::set<IndexType> &qubits,
                                                     const std::vector<IndexType> *placement)
    {
        if (qubits.empty())
            return {};
        if (*qubits.begin() < 0 || *qubits.rbegin() >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        const auto site = [&](IndexType q) { return placement ? (*placement)[q] : q; };
        IndexType last = 0;
        for (const IndexType q : qubits)
            last = std::max(last, site(q));
        std::unordered_map<IndexType, bool> result;
        result.reserve(qubits.size());
        ForEachSampleUpTo(static_cast<size_t>(last) + 1, 1, [&](const auto &bits) {
            for (const IndexType q : qubits)
                result.emplace(q, bits[site(q)] != 0);
        });
        return result;
    }

    // with Hastings' method the U matrix from the SVD is not needed, only V
#ifdef USE_FAST_SVD
    constexpr static IndexType blockSizeLimit = 16;
    TensorBondSVD SVD;
#endif
    Eigen::JacobiSVD<MatrixClass, Eigen::DecompositionOptions::ComputeThinV> jacobiSVD;
};

} // namespace TensorNetworks
} // namespace QC
