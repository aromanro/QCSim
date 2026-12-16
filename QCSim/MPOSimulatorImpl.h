#pragma once

#include "MPOSimulatorBase.h"
#include "StructuredGateOperations.h"
#include "TableTrain.h"
#include "TensorBondSVD.h"
#include "TensorCut.h"
#include "ThreeSiteTensor.h"

#include <iostream>

#define USE_FAST_SVD 1

namespace QC
{

namespace TensorNetworks
{

// The actual MPO simulator working on adjacent qubits.
// Two qubit gates need to act on adjacent qubits; the MPOSimulator decorator
// (see MPOSimulator.h) takes care of swapping non adjacent qubits together.
// If compression is enabled, the SVD split below truncates the operator-space
// MPO, not a positivity-preserving purification. Therefore the result remains
// an approximation to the density matrix, but it is not guaranteed to be a valid
// density matrix after truncation.
class MPOSimulatorImpl : public MPOSimulatorBase,
                         public StructuredGateOperations<MPOSimulatorImpl, MPOSimulatorInterface::MatrixClass>
{
  public:
    friend class MPOSimulator;

    void setCutObserver(TensorCutObserver observer)
    {
        cutObserver.callback = std::move(observer);
    }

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

    void setOptimizeThreeQubitCuts(bool enable)
    {
        threeQubitCutOrder = enable ? 3 : 0;
    }

    bool getOptimizeThreeQubitCuts() const
    {
        return threeQubitCutOrder == 3;
    }

    // The usual relative numerical rank filter also removes the small diagonal of
    // a weakly entangled projector before a later filter can select it. Retaining
    // every positive singular value avoids that loss but can retain roundoff too.
    void setKeepNonzeroSingularValues(bool enable)
    {
        keepNonzeroSingularValues = enable;
    }

    bool getKeepNonzeroSingularValues() const
    {
        return keepNonzeroSingularValues;
    }

    MPOSimulatorImpl(size_t N, unsigned int addseed = 0) : MPOSimulatorBase(N, addseed)
    {
#if defined(USE_FAST_SVD) && !defined(QCSIM_USE_LAPACKE)
        SVD.setSwitchSize(blockSizeLimit); // lower sizes will use Jacobi
#endif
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

    // A compact gate. A multi-controlled one-qubit operator is applied in place for any number
    // of controls at any sites (see ApplyMultiControlledSites). A diagonal or multiplexed gate
    // on at most three qubits is expanded to its matrix, on sites that must then be consecutive
    // as for every local operator here; on more qubits it is applied in place as the chain
    // operator of its table, whose cost is set by how strongly the table couples the chain.
    void ApplyStructuredGate(const Gates::StructuredGate &gate)
    {
        gate.Validate(gammas.size());
        if (gate.kind == Gates::StructuredGate::Kind::Controlled && !gate.qubits.empty())
        {
            MatrixClass u(2, 2);
            u << gate.matrix[0], gate.matrix[1], gate.matrix[2], gate.matrix[3];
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
        if (gate.Arity() > 3)
        {
            // A wide diagonal or multiplexed table is applied in place as the chain operator
            // of the table (see ApplyChainOperator).
            ApplyWideTable(gate, [](size_t qubit) { return static_cast<IndexType>(qubit); });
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

    // The largest rank along the chain that a wide diagonal or multiplexed table may have
    // here. The operator acts on the ket and on the bra side, so between two sites the tensors
    // grow by the square of that rank before they are cut again.
    static constexpr IndexType maxChainOperatorRank = 16;

    // The chain operator of a diagonal or multiplexed gate on more than three qubits (see
    // TableTrain.h); siteOf gives the site of a qubit.
    template <class SiteOf>
    static ChainOperator WideTableOperator(const Gates::StructuredGate &gate, const SiteOf &siteOf)
    {
        return MakeChainOperator(gate, siteOf, maxChainOperatorRank, 0, 0, true);
    }

    // A multiplexed rotation is unitary; a diagonal is when every entry has modulus one.
    static bool WideTableIsUnitary(const Gates::StructuredGate &gate)
    {
        if (gate.kind == Gates::StructuredGate::Kind::Diagonal)
            for (const auto &value : gate.diagonal)
            {
                // Reject extreme scales before squaring either component.
                const double largest = std::max(std::abs(value.real()), std::abs(value.imag()));
                if (largest < .5 || largest > 1. + 1E-12 || !(std::abs(std::norm(value) - 1.) <= 1E-12))
                    return false;
            }
        return true;
    }

    // rho -> O rho O^dagger for an operator given as a chain of site matrices (see
    // TableTrain.h), from its first site to its last. Each tensor takes the matrices of its
    // site on the ket leg and their conjugates on the bra leg, which multiplies its two bonds
    // by the squared ranks of the operator; the bonds are then cut again as after a
    // multi-controlled gate.
    void ApplyChainOperator(const ChainOperator &chain, bool unitary)
    {
        if (!chain.local.empty())
        {
            for (const auto &[q, matrix] : chain.local)
                ApplyValidatedOperator(matrix, 1, q, 0);
            return;
        }
        const IndexType first = chain.first, last = first + static_cast<IndexType>(chain.sites.size()) - 1;
        if (chain.sites.empty() || first < 0 || last >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        if (first == last)
        {
            // Removing idle arguments can leave a single active site, including
            // a scalar diagonal. Use the same range handling as a local filter.
            MatrixClass local = MatrixClass::Zero(2, 2);
            for (int p = 0; p < 4; ++p)
            {
                const auto &part = chain.sites.front()[p];
                if (part.size())
                    local(p / 2, p % 2) = part(0, 0);
            }
            ApplyValidatedOperator(local, 1, first, 0);
            return;
        }
        InvalidateTraceBoundaries();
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
            const TensorType &gamma = gammas[site];
            const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
            TensorType product(L * leftRank * leftRank, 2, 2, R * rightRank * rightRank);
            product.setZero();
            for (IndexType ketOut = 0; ketOut < 2; ++ketOut)
                for (IndexType ketIn = 0; ketIn < 2; ++ketIn)
                {
                    const auto &ketPart = operators[static_cast<size_t>(2 * ketOut + ketIn)];
                    if (!ketPart.size())
                        continue;
                    for (IndexType braOut = 0; braOut < 2; ++braOut)
                        for (IndexType braIn = 0; braIn < 2; ++braIn)
                        {
                            const auto &braPart = operators[static_cast<size_t>(2 * braOut + braIn)];
                            if (!braPart.size())
                                continue;
                            for (IndexType c = 0; c < rightRank; ++c)
                                for (IndexType c2 = 0; c2 < rightRank; ++c2)
                                    for (IndexType a = 0; a < leftRank; ++a)
                                        for (IndexType a2 = 0; a2 < leftRank; ++a2)
                                        {
                                            const std::complex<double> factor =
                                                ketPart(a, c) * std::conj(braPart(a2, c2));
                                            if (factor == std::complex<double>(0.))
                                                continue;
                                            const IndexType rowOffset = (a * leftRank + a2) * L,
                                                            colOffset = (c * rightRank + c2) * R;
                                            for (IndexType r = 0; r < R; ++r)
                                                for (IndexType l = 0; l < L; ++l)
                                                    product(rowOffset + l, ketOut, braOut, colOffset + r) +=
                                                        factor * gamma(l, ketIn, braIn, r);
                                        }
                        }
                }
            gammas[site] = std::move(product);
            if (site < last)
            {
                const IndexType cols = gammas[site].dimension(3);
                lambdas[site] = LambdaType::Ones(cols);
                bondDimensions.Update(site, cols);
            }
        }
        // As after a multi-controlled gate: a unitary keeps a canonical chain canonical.
        if (canonicalFormValid && unitary)
            RunMaybeSingleThreaded(enableMultithreading, [&]() {
                for (IndexType site = last; site > first; --site)
                    RightCanonicalizeSite(site);
            });
        else
            InvalidateCanonicalForm(first, last);
        bool truncated = false;
        for (IndexType bond = first; bond < last; ++bond)
            truncated = ResplitBond(bond) || truncated;
        ApplyPostTruncationPatches(truncated);
    }

    // Two- and three-qubit gates need to act on consecutive sites.
    // (the higher level MPOSimulator swaps qubits around to satisfy this)
    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t arity = ValidateOperator(gate);
        ValidateQubits(arity, qubit, controllingQubit1);
        ApplyValidatedOperator(gate.getRawOperatorMatrix(), arity, qubit, controllingQubit1, true);
    }

    void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1,
                   IndexType controllingQubit2) override
    {
        if (gate.getQubitsNumber() == 3)
        {
            ThreeSite::Validate(gate.getRawOperatorMatrix(), static_cast<IndexType>(gammas.size()), qubit,
                                controllingQubit1, controllingQubit2, true);
            const auto &matrix = gate.getRawOperatorMatrix();
            bool swap = false;
            if (IsScalarPermutation(matrix, swap, false))
                ApplyScalarChannel(matrix(0, 0), qubit);
            else
                ApplyThreeQubitGate(matrix, qubit, controllingQubit1, controllingQubit2);
            return;
        }
        ApplyGate(gate, qubit, controllingQubit1);
    }

    void ApplyGates(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) override
    {
        for (const auto &gate : gates)
            ApplyGate(gate);
    }

    // A one-qubit operator on `target`, applied where every control holds its value:
    // O = 1 + (product of the control projectors) (x) (U - 1), and rho -> O rho O^dagger.
    // The two terms make O an operator of bond dimension two along the chain, whatever the
    // number of controls and wherever they sit, so it is applied in place: no swaps, no
    // ancillas and no 2^k matrix. Between the first and the last of its sites each tensor
    // becomes the direct sum of what the four ket/bra combinations of the two terms make of
    // it, and one sweep brings the bonds down again, with the limits the user has set.
    // The sites are positions in the chain. A nonunitary filter can use
    // disjoint sectors below to avoid cancellation on an enabled branch.
    void ApplyMultiControlledSites(const MatrixClass &u, IndexType target, const std::vector<IndexType> &controls,
                                   const std::vector<bool> &controlValues)
    {
        const IndexType sites = static_cast<IndexType>(gammas.size());
        if (u.rows() != 2 || u.cols() != 2 || !u.allFinite())
            throw std::invalid_argument("A multi-controlled target matrix must be a finite 2x2 matrix");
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
            ApplyValidatedOperator(u, 1, target, 0);
            return;
        }
        if (u(0, 0) == 1. && u(1, 1) == 1. && u(0, 1) == 0. && u(1, 0) == 0.)
            return;

        const bool unitary = MaxAbs(u) <= 1. + 1E-12 && (u.adjoint() * u).isIdentity(1E-12);
        {
            // Only a single occupied diagonal slice fixes a bit on both legs.
            // A disabled filter must not recut bonds under a newly lowered cap.
            size_t freeControls = 0;
            IndexType freeSite = 0;
            for (const auto control : controls)
            {
                const int slice = ProjectedSlice(gammas[control]);
                if (slice < 0)
                {
                    ++freeControls;
                    freeSite = control;
                    first = std::min(first, control);
                    last = std::max(last, control);
                }
                else if (slice != 3 * role[control])
                    return;
                else
                    role[control] = -1;
            }
            if (!freeControls)
            {
                ApplyValidatedOperator(u, 1, target, 0);
                return;
            }
            const int targetSlice = ProjectedSlice(gammas[target]);
            if (targetSlice >= 0)
            {
                const int bit = targetSlice / 3;
                if (u(1 - bit, bit) == 0. && u(bit, bit) == 1.)
                    return;
                if (freeControls == 1 && u(1 - bit, bit) == 0.)
                {
                    MatrixClass diagonal = MatrixClass::Identity(2, 2);
                    diagonal(role[freeSite], role[freeSite]) = u(bit, bit);
                    ApplyValidatedOperator(diagonal, 1, freeSite, 0);
                    return;
                }
            }
            // Near identity the fast direct sum adds only a small diagonal
            // correction. Within a factor of two, subtracting one from its
            // real part is exact. Otherwise store U directly on a match.
            if (!unitary && (std::abs(u(0, 0) - 1.) > .5 || std::abs(u(1, 1) - 1.) > .5))
            {
                ApplyControlledFilter(u, target, role, first, last, targetSlice);
                return;
            }
        }

        InvalidateTraceBoundaries();
        const MatrixClass difference = u - MatrixClass::Identity(2, 2);
        for (IndexType site = first; site <= last; ++site)
        {
            const TensorType &gamma = gammas[site];
            const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
            // What the second term makes of the ket leg, of the bra leg, and of both;
            // where the operator is the identity, all of them are the tensor itself.
            TensorType ket, bra, both;
            const TensorType *blocks[4] = {&gamma, &gamma, &gamma, &gamma};
            if (role[site] != -1)
            {
                ket = TensorType(L, 2, 2, R);
                bra = TensorType(L, 2, 2, R);
                both = TensorType(L, 2, 2, R);
                blocks[1] = &ket;
                blocks[2] = &bra;
                blocks[3] = &both;
            }
            if (role[site] == 2)
            {
                ket.setZero();
                bra.setZero();
                both.setZero();
                for (IndexType r = 0; r < R; ++r)
                    for (IndexType q = 0; q < 2; ++q)
                        for (IndexType k = 0; k < 2; ++k)
                            for (IndexType l = 0; l < L; ++l)
                            {
                                const std::complex<double> value = gamma(l, k, q, r);
                                for (IndexType out = 0; out < 2; ++out)
                                {
                                    ket(l, out, q, r) += difference(out, k) * value;
                                    bra(l, k, out, r) += std::conj(difference(out, q)) * value;
                                    for (IndexType outBra = 0; outBra < 2; ++outBra)
                                        both(l, out, outBra, r) +=
                                            difference(out, k) * std::conj(difference(outBra, q)) * value;
                                }
                            }
            }
            else if (role[site] != -1)
            {
                const IndexType selected = role[site];
                ket.setZero();
                bra.setZero();
                both.setZero();
                for (IndexType r = 0; r < R; ++r)
                    for (IndexType l = 0; l < L; ++l)
                    {
                        for (IndexType q = 0; q < 2; ++q)
                            ket(l, selected, q, r) = gamma(l, selected, q, r);
                        for (IndexType k = 0; k < 2; ++k)
                            bra(l, k, selected, r) = gamma(l, k, selected, r);
                        both(l, selected, selected, r) = gamma(l, selected, selected, r);
                    }
            }
            const IndexType rows = site == first ? L : 4 * L, cols = site == last ? R : 4 * R;
            TensorType sum(rows, 2, 2, cols);
            sum.setZero();
            for (IndexType block = 0; block < 4; ++block)
                CopyGammaBlock(*blocks[block], sum, site == first ? 0 : block * L, site == last ? 0 : block * R);
            gammas[site] = std::move(sum);
            if (site < last)
            {
                lambdas[site] = LambdaType::Ones(cols);
                bondDimensions.Update(site, cols);
            }
        }

        // A unitary leaves the weights of the bonds outside its sites as they were, so a chain
        // on its canonical form stays on it: the sites after the first are made orthonormal
        // from the right, then every bond is cut with its left lambda as usual. Otherwise the
        // sites join the window that the sweep below moves along.
        if (canonicalFormValid && unitary)
            RunMaybeSingleThreaded(enableMultithreading, [&]() {
                for (IndexType site = last; site > first; --site)
                    RightCanonicalizeSite(site);
            });
        else
            InvalidateCanonicalForm(first, last);
        bool truncated = false;
        for (IndexType bond = first; bond < last; ++bond)
            truncated = ResplitBond(bond) || truncated;
        ApplyPostTruncationPatches(truncated);
    }

    // Compresses the current state using either or both configured limits, without a gate.
    void Trim() override
    {
        ApplyPostTruncationPatches(Compress());
    }

    void ReCanonicalize() override
    {
        InvalidateCanonicalForm();
        const IndexType nrBonds = static_cast<IndexType>(lambdas.size());

        // Prepare orthonormal left environments. On the way back, split
        // just the center site. Projecting a pair through a nearly singular
        // left spectrum can destroy the isometry of a measured site.
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            for (IndexType site = 0; site < nrBonds; ++site)
                LeftCanonicalizeSite(site);
            for (IndexType site = nrBonds; site > 0; --site)
                RestoreSchmidtBond(site);
        });
        canonicalFormValid = true;
        centerFirst = centerLast = 0;
    }

    void Hermitize() override
    {
        const bool wasApplying = applyingPostTruncationPatches;
        ScopedFlag patchGuard(applyingPostTruncationPatches);
        InvalidateCanonicalForm();

        // the operator is the product of the site tensors, so the adjoint is the product of the adjoint sites
        std::vector<TensorType> adjointGammas;
        adjointGammas.reserve(gammas.size());
        for (const auto &gamma : gammas)
            adjointGammas.emplace_back(AdjointSite(gamma));

        AddState(lambdas, gammas, adjointGammas);
        bondDimensions.Refresh(lambdas);
        ScaleSite(0, 0.5);

        ReCanonicalize();
        // The patches are suspended here, so the limits are applied without them. The trace is the one of
        // (rho + rho^dagger) / 2 unless this cut something: only then is there a trace to restore, as after
        // a gate. An operator that is deliberately not normalized keeps its trace otherwise.
        const bool truncated = Compress();

        if (truncated && restoreTraceAfterTruncation && !wasApplying)
            RestoreTraceIfSafe();
    }

    void ApplyOperator(const Gates::AppliedGate<MatrixClass> &op) override
    {
        if (const auto *compact = op.getStructuredGate())
        {
            ApplyStructuredGate(*compact);
            return;
        }
        const size_t operatorQubits = op.getQubitsNumber();
        if (operatorQubits == 3)
        {
            ApplyOperator(op, CheckedThreeSiteQubit(op.getQubit1()), CheckedThreeSiteQubit(op.getQubit2()),
                          CheckedThreeSiteQubit(op.getQubit3()));
            return;
        }
        ValidateOperator(op, operatorQubits);
        ValidateQubits(operatorQubits, op.getQubit1(), op.getQubit2());

        ApplyValidatedOperator(op.getRawOperatorMatrix(), operatorQubits, static_cast<IndexType>(op.getQubit1()),
                               operatorQubits > 1 ? static_cast<IndexType>(op.getQubit2()) : 0);
    }

    // Multi-site operators need to act on adjacent qubits
    // (the higher level MPOSimulator swaps qubits around to satisfy this)
    void ApplyOperator(const GateClass &op, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t operatorQubits = ValidateOperator(op);
        ValidateQubits(operatorQubits, qubit, controllingQubit1);

        ApplyValidatedOperator(op.getRawOperatorMatrix(), operatorQubits, qubit, controllingQubit1);
    }

    void ApplyOperators(const std::vector<Gates::AppliedGate<MatrixClass>> &ops) override
    {
        for (const auto &op : ops)
            ApplyOperator(op);
    }

    void ApplyOperator(const GateClass &op, IndexType qubit, IndexType controllingQubit1,
                       IndexType controllingQubit2) override
    {
        // ApplyGate's three-site path already implements A rho A^dagger and
        // validates the finite 8x8 matrix and all three consecutive sites.
        ApplyGate(op, qubit, controllingQubit1, controllingQubit2);
    }

    void ApplyOperatorAndNormalize(const Gates::AppliedGate<MatrixClass> &op) override
    {
        const size_t operatorQubits = op.getQubitsNumber();
        if (operatorQubits == 3)
        {
            ApplyOperatorAndNormalize(op, CheckedThreeSiteQubit(op.getQubit1()), CheckedThreeSiteQubit(op.getQubit2()),
                                      CheckedThreeSiteQubit(op.getQubit3()));
            return;
        }
        ValidateOperator(op, operatorQubits);
        ValidateQubits(operatorQubits, op.getQubit1(), op.getQubit2());

        ApplyValidatedOperatorAndNormalize(op.getRawOperatorMatrix(), operatorQubits,
                                           static_cast<IndexType>(op.getQubit1()),
                                           operatorQubits > 1 ? static_cast<IndexType>(op.getQubit2()) : 0);
    }

    void ApplyOperatorAndNormalize(const GateClass &op, IndexType qubit, IndexType controllingQubit1 = 0) override
    {
        const size_t operatorQubits = ValidateOperator(op);
        ValidateQubits(operatorQubits, qubit, controllingQubit1);

        ApplyValidatedOperatorAndNormalize(op.getRawOperatorMatrix(), operatorQubits, qubit, controllingQubit1);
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
        ThreeSite::Validate(matrix, static_cast<IndexType>(gammas.size()), qubit, controllingQubit1, controllingQubit2,
                            true);
        ApplyValidatedOperatorAndNormalize(matrix, 3, qubit, controllingQubit1, controllingQubit2);
    }

    void ApplyKrausOperators(const std::vector<Gates::AppliedGate<MatrixClass>> &ops) override
    {
        if (ops.empty())
            return;

        const size_t qubit = ops.front().getQubit1();
        const size_t controllingQubit1 = ops.front().getQubit2();
        const size_t operatorQubits = ValidateOperator(ops.front());

        // Validate the complete channel before changing any tensor.
        for (const auto &op : ops)
        {
            if (ValidateOperator(op) != operatorQubits)
                throw std::invalid_argument("All Kraus operators need to have the same arity");
        }

        ValidateQubits(operatorQubits, qubit, controllingQubit1);
        for (const auto &op : ops)
            if (op.getQubit1() != qubit || (operatorQubits > 1 && op.getQubit2() != controllingQubit1))
                throw std::invalid_argument("All Kraus operators need to act on the same qubits");

        ApplyKrausOperatorsImpl(ops, operatorQubits, static_cast<IndexType>(qubit),
                                operatorQubits > 1 ? static_cast<IndexType>(controllingQubit1) : 0);
    }

    void ApplyKrausOperators(const std::vector<MatrixClass> &ops, IndexType qubit,
                             IndexType controllingQubit1 = 0) override
    {
        if (ops.empty())
            return;

        const size_t operatorQubits = ValidateOperatorMatrix(ops.front());
        for (const auto &op : ops)
            if (ValidateOperatorMatrix(op) != operatorQubits)
                throw std::invalid_argument("All Kraus operators need to have the same arity");

        ValidateQubits(operatorQubits, qubit, controllingQubit1);
        ApplyKrausOperatorsImpl(ops, operatorQubits, qubit, controllingQubit1);
    }

    // A linear map on the operator space of one site, or of two neighbouring sites, given as a superoperator:
    // the 4x4 or 16x16 matrix that multiplies the local density blocks indexed ket + d * bra, with `qubit` the
    // low bit of both and `controllingQubit1` the high one. For Kraus operators E_k it is
    // sum_k conj(E_k) (x) E_k, and for a unitary U it is conj(U) (x) U. Maps applied one after another multiply
    // (later ones on the left), so a gate, its noise and the gates around them on the same sites cost one
    // update and one decomposition, where a gate followed by a two-qubit channel costs two. The matrix is
    // trusted: only its shape and its entries being finite are checked.
    void ApplySuperoperator(const MatrixClass &superoperator, IndexType qubit, IndexType controllingQubit1 = 0)
    {
        const size_t operatorQubits = superoperator.rows() == 4 ? 1 : superoperator.rows() == 16 ? 2 : 0;
        if (!operatorQubits || superoperator.cols() != superoperator.rows() || !superoperator.allFinite())
            throw std::invalid_argument("A superoperator must be a finite 4x4 or 16x16 matrix");
        ValidateQubits(operatorQubits, qubit, controllingQubit1);
        bool swap = false;
        if (IsScalarPermutation(superoperator, swap, false))
            ApplyScalarFactor({superoperator(0, 0), 0}, qubit);
        else
            ApplyValidatedSuperoperator(superoperator, qubit, controllingQubit1, NeedsMapScaling(superoperator));
    }

    // false if measured 0, true if measured 1
    bool MeasureQubit(IndexType qubit) override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");

        int64_t exponent;
        const auto weights = LocalWeights(qubit, exponent);
        const auto total = MeasurementTotal(weights);
        RequireMeasurementTrace(total, exponent);
        double excursion = 0.;
        const double prob0 = ResolvedProbability(ValidMeasurementProbability((weights[0] / total).real(), excursion));
        // Check before consuming a draw. All remaining operations are local
        // and allocation-free, including for a deterministic outcome.
        if ((prob0 > 0. && weights[0] == 0.) || (prob0 < 1. && weights[1] == 0.))
            throw std::runtime_error("Cannot collapse an MPO onto a zero-probability outcome");
        const bool bit = uniformZeroOne(rng) >= prob0 && prob0 < 1.;
        ProjectSite(gammas[qubit], bit, CollapseFactor(weights[bit], exponent));
        InvalidateCanonicalForm(qubit, qubit);
        lastSamplingExcursion = excursion;
        return bit;
    }

    std::unordered_map<IndexType, bool> MeasureQubits(const std::set<IndexType> &qubits) override
    {
        for (const IndexType qubit : qubits)
            if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
                throw std::invalid_argument("Qubit index out of bounds");

        std::unordered_map<IndexType, bool> result;
        if (qubits.empty())
            return result;
        const auto first = *qubits.begin(), last = *qubits.rbegin();
        if (qubits.size() == 1 && gammas.size() > 1)
        {
            auto &outcome = result[first];
            outcome = MeasureQubit(first);
            return result;
        }

        // Draw in physical order without touching the live tensors or RNG.
        // Each row represents all projections so far, with gaps traced out.
        // Its binary exponent also recovers the joint weight at the last
        // site, even when that outcome has probability below double range.
        auto nextRng = rng;
        result.reserve(qubits.size());
        const bool full = qubits.size() == gammas.size();
        std::vector<bool> bits(full ? gammas.size() : 0);
        auto guard = PrepareBoundaries(first, first + 1);
        MatrixClass left = boundaries.prefix[first].value, rows[2], gap;
        int64_t exponent = boundaries.prefix[first].exponent;
        IndexType current = first;
        ScaledScalar joint{};
        double excursion = 0.;
        for (const auto q : qubits)
        {
            for (; current < q; ++current)
            {
                const Eigen::Map<const Eigen::RowVectorXcd> prefix(left.data(), left.size());
                ContractPauliSite(gammas[current], 'I', prefix, gap);
                RescaleIfOutOfRange(gap, exponent);
                left.swap(gap);
            }
            current = q + 1;
            const auto &right = boundaries.suffix[q + 1];
            std::array<std::complex<double>, 2> weights;
            for (int b = 0; b < 2; ++b)
            {
                rows[b].noalias() = left * MapSiteSlice(gammas[q], b, b);
                weights[b] = (rows[b] * right.value)(0, 0);
            }
            const auto total = MeasurementTotal(weights);
            if (q == first)
                RequireMeasurementTrace(total, exponent + right.exponent);
            const double p0 = ResolvedProbability(ValidMeasurementProbability((weights[0] / total).real(), excursion));
            const bool bit = uniformZeroOne(nextRng) >= p0 && p0 < 1.;
            result.emplace(q, bit);
            if (full)
                bits[q] = bit;
            if (q == last)
                joint = {weights[bit], exponent + right.exponent};
            else
            {
                left.swap(rows[bit]);
                RescaleIfOutOfRange(left, exponent);
            }
        }
        guard.unlock();

        if (!IsFinite(joint.value) || joint.value == 0.)
            throw std::runtime_error("Cannot collapse an MPO onto a zero-probability outcome");
        if (full)
            setToBasisState(bits);
        else
        {
            // No later calculation can reject the branch. Apply all
            // projectors in place and normalize exactly once.
            const auto factor = CollapseFactor(joint.value, joint.exponent);
            for (const auto &[q, bit] : result)
                ProjectSite(gammas[q], bit, q == last ? factor : 1.);
            InvalidateCanonicalForm(first, last);
        }
        rng = nextRng;
        lastSamplingExcursion = excursion;
        return result;
    }

  private:
    // The global scale cancels. Put the inverse binary magnitude into
    // the MPO exponent and keep the remaining complex multiplier bounded
    // so the projection cannot overflow even on a large local tensor.
    std::complex<double> CollapseFactor(std::complex<double> weight, int64_t exponent)
    {
        const double peak = std::max(std::abs(weight.real()), std::abs(weight.imag()));
        const int e = std::ilogb(peak) - (weight.imag() != 0.);
        scaleExponent = -exponent - e;
        return 1. / ScaleByPowerOfTwo(weight, -e);
    }

    static void ProjectSite(TensorType &gamma, bool bit, std::complex<double> factor)
    {
        const IndexType L = gamma.dimension(0);
        for (IndexType r = 0; r < gamma.dimension(3); ++r)
        {
            auto *block = gamma.data() + 4 * L * r;
            std::fill_n(block + (bit ? 0 : L), 3 * L, std::complex<double>{});
            if (factor != 1.)
                Eigen::Map<VectorClass>(block + (bit ? 3 * L : 0), L) *= factor;
        }
    }

    class ScopedFlag
    {
        bool &flag;
        const bool previous;

      public:
        explicit ScopedFlag(bool &value) : flag(value), previous(value)
        {
            flag = true;
        }

        ~ScopedFlag()
        {
            flag = previous;
        }

        ScopedFlag(const ScopedFlag &) = delete;
        ScopedFlag &operator=(const ScopedFlag &) = delete;
    };

    void PrepareBond(IndexType bond, IndexType last = -1)
    {
        if (last < 0)
            last = bond + 1;
        InvalidateTraceBoundaries();
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            while (centerFirst < bond)
            {
                LeftCanonicalizeSite(centerFirst);
                ++centerFirst;
                centerLast = std::max(centerLast, centerFirst);
            }
            while (centerLast > last)
            {
                RightCanonicalizeSite(centerLast);
                --centerLast;
                centerFirst = std::min(centerFirst, centerLast);
            }
        });
    }

    // Detect a projector directly in (left, ket/bra, right) storage. In
    // particular, a nonzero subnormal entry is never proof of a structural zero.
    // The usual dense case needs only the first two nonzero entries.
    static int ProjectedSlice(const std::complex<double> *data, IndexType L, IndexType R)
    {
        int slice = -1;
        for (IndexType r = 0; r < R; ++r)
            for (int p = 0; p < 4; ++p)
            {
                if (slice == p)
                    continue;
                const auto *block = data + (4 * r + p) * L;
                for (IndexType l = 0; l < L; ++l)
                    if (block[l] != std::complex<double>{})
                    {
                        if (slice >= 0 || (p != 0 && p != 3))
                            return -1;
                        slice = p;
                        break;
                    }
            }
        return slice;
    }

    static int ProjectedSlice(const TensorType &gamma)
    {
        return ProjectedSlice(gamma.data(), gamma.dimension(0), gamma.dimension(3));
    }

    // On correlated bits a three-site diagonal may act as a single phase, even
    // when no bit is fixed. Check only narrow connected intervals where the
    // proof is inexpensive, and leave explicitly requested cuts unchanged.
    bool TryCorrelatedPhase(const MatrixClass &gate, const std::array<IndexType, 3> &sites)
    {
        if (threeQubitCutOrder || cutObserver || (limitEntanglement && singularValueThreshold > 0.))
            return false;
        for (int j = 0; j < 8; ++j)
            if (std::abs(std::norm(gate(j, j)) - 1.) > 8. * std::numeric_limits<double>::epsilon())
                return false;
        const auto bounds = std::minmax_element(sites.begin(), sites.end());
        const IndexType first = *bounds.first, last = *bounds.second;
        if (last - first >= 256 || gammas[first].dimension(0) > 4 || gammas[last].dimension(3) > 4)
            return false;
        for (IndexType q = first; q < last; ++q)
        {
            const IndexType width = gammas[q].dimension(3);
            if (width == 1 || width > 4 || (limitSize && width > chi))
                return false;
        }
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 8; ++i)
                if (i != j && gate(i, j) != std::complex<double>{})
                    return false;

        // Each virtual index carries sets of possible three-bit strings for
        // ket (low byte) and bra (high byte). Ignore cancellations and exterior
        // constraints: this can only enlarge the sets and force a fallback.
        std::array<unsigned, 4> paths{0xffff, 0xffff, 0xffff, 0xffff};
        for (IndexType q = first; q <= last; ++q)
        {
            const auto &gamma = gammas[q];
            const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
            const unsigned ones = q == sites[0] ? 0xaa : q == sites[1] ? 0xcc : q == sites[2] ? 0xf0 : 0;
            std::array<unsigned, 4> next{};
            for (int p = 0; p < 4; ++p)
            {
                const unsigned ket = (p & 1) ? ones : (ones ^ 255u);
                const unsigned bra = (p & 2) ? ones : (ones ^ 255u);
                const unsigned mask = ones ? ket | (bra << 8) : 0xffffu;
                for (IndexType r = 0; r < R; ++r)
                {
                    const auto *line = gamma.data() + (4 * r + p) * L;
                    for (IndexType l = 0; l < L; ++l)
                        if (line[l] != std::complex<double>{})
                            next[r] |= paths[l] & mask;
                }
            }
            paths = next;
        }
        const unsigned both = paths[0] | paths[1] | paths[2] | paths[3];
        const unsigned occupied = (both & 255u) | (both >> 8);
        if (!occupied || occupied == 255)
            return false;
        for (int j = 0; j < 3; ++j)
        {
            std::complex<double> phase[2]{1., 1.};
            bool seen[2]{}, matches = true;
            for (int i = 0; i < 8 && matches; ++i)
                if (occupied & (1u << i))
                {
                    const int bit = (i >> j) & 1;
                    matches = !seen[bit] || phase[bit] == gate(i, i);
                    phase[bit] = gate(i, i);
                    seen[bit] = true;
                }
            if (matches)
            {
                MatrixClass local(2, 2);
                local << phase[0], 0., 0., phase[1];
                ApplyValidatedOperator(local, 1, sites[j], 0, true);
                return true;
            }
        }
        return false;
    }

    // On either side of the target the bond is a mismatch flag propagated
    // inward from zero at the outer edge. At the target only (0,0) applies U.
    // This still uses rank two but never forms 1 + (U - 1) on an enabled path.
    void ApplyControlledFilter(const MatrixClass &u, IndexType target, const std::vector<int> &role, IndexType first,
                               IndexType last, int targetSlice)
    {
        ChainOperator chain;
        chain.first = first;
        chain.maxRank = 2;
        chain.sites.resize(static_cast<size_t>(last - first + 1));
        for (IndexType site = first; site <= last; ++site)
        {
            auto &parts = chain.sites[static_cast<size_t>(site - first)];
            const int rows = site == first ? 1 : 2, cols = site == last ? 1 : 2;
            for (int bit = 0; bit < 2; ++bit)
            {
                if (site == target)
                {
                    if (targetSlice >= 0 && targetSlice != 3 * bit)
                        continue;
                    for (int out = 0; out < 2; ++out)
                    {
                        auto &part = parts[2 * out + bit];
                        part = MatrixClass::Constant(rows, cols, out == bit ? 1. : 0.);
                        part(0, 0) = u(out, bit);
                    }
                    continue;
                }
                const int mismatch = role[site] >= 0 && role[site] != bit;
                auto &part = parts[3 * bit];
                part = MatrixClass::Zero(rows, cols);
                if (site < target)
                    for (int a = 0; a < rows; ++a)
                        part(a, a | mismatch) = 1.;
                else
                    for (int c = 0; c < cols; ++c)
                        part(c | mismatch, c) = 1.;
            }
        }
        ApplyChainOperator(chain, false);
    }

    template <class SiteOf> void ApplyWideTable(const Gates::StructuredGate &gate, const SiteOf &siteOf)
    {
        if (WideTableIsUnitary(gate))
        {
            const auto bitOf = [this](IndexType q) {
                const int slice = ProjectedSlice(gammas[q]);
                return slice < 0 ? -1 : slice / 3;
            };
            ApplyChainOperator(MakeUnitaryTable(gate, siteOf, maxChainOperatorRank, bitOf), true);
            return;
        }

        // For a diagonal filter, a site with just its 00 or 11 slice occupied
        // fixes the same input bit on both legs. Restrict before choosing the
        // scale or checking the operator rank. Never infer support from a marginal.
        const size_t all = gate.diagonal.size() - 1;
        size_t active = all, ones = 0;
        for (size_t bit = 0; bit < gate.qubits.size(); ++bit)
        {
            const int slice = ProjectedSlice(gammas[siteOf(gate.qubits[bit])]);
            if (slice < 0)
                continue;
            active &= ~(size_t{1} << bit);
            if (slice == 3)
                ones |= size_t{1} << bit;
        }

        Gates::StructuredGate reduced;
        const auto *table = &gate;
        if (active != all)
        {
            for (size_t bit = 0; bit < gate.qubits.size(); ++bit)
                if (active & (size_t{1} << bit))
                    reduced.qubits.push_back(gate.qubits[bit]);
            if (reduced.qubits.size() <= 1)
            {
                // With no free bit the two entries coincide: a scalar filter.
                const size_t qubit = active ? reduced.qubits.front() : gate.qubits.front();
                MatrixClass local = MatrixClass::Zero(2, 2);
                local(0, 0) = gate.diagonal[ones];
                local(1, 1) = gate.diagonal[ones | active];
                ApplyValidatedOperator(local, 1, siteOf(qubit), 0);
                return;
            }
            // Count over just the active bit positions in original table order.
            reduced.diagonal.reserve(size_t{1} << reduced.qubits.size());
            size_t index = 0;
            do
            {
                reduced.diagonal.push_back(gate.diagonal[ones | index]);
                index = (index - active) & active;
            } while (index);
            table = &reduced;
        }

        // Keep a common power of two outside both the table SVD and the
        // ket/bra products. Rank rejection must leave the MPO scale intact.
        const auto count = static_cast<IndexType>(table->diagonal.size());
        const int e = OutOfRangeExponent(MaxAbs(Eigen::Map<const Eigen::VectorXcd>(table->diagonal.data(), count)));
        if (e)
        {
            if (table == &gate)
                reduced = gate;
            Eigen::Map<Eigen::VectorXcd> values(reduced.diagonal.data(), count);
            ThreeSite::ScalePowerOfTwo(values, -e);
            table = &reduced;
        }
        const auto chain = WideTableOperator(*table, siteOf);
        scaleExponent += 2 * int64_t(e);
        ApplyChainOperator(chain, false);
    }

    void LeftCanonicalizeSite(IndexType site)
    {
        const auto &gamma = gammas[site];
        const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
        // A full QR can fill its null space with vectors on excluded outcomes.
        // Work only on the occupied physical slice and scatter Q back into zeros.
        const int slice = ProjectedSlice(gamma.data(), L, R);
        const IndexType rows = slice < 0 ? 4 * L : L;
        const IndexType rank = std::min(rows, R);
        const Eigen::Map<const MatrixClass, 0, Eigen::OuterStride<>> matrix(gamma.data() + (slice < 0 ? 0 : slice * L),
                                                                            rows, R, Eigen::OuterStride<>(4 * L));
        Eigen::HouseholderQR<MatrixClass> qr(matrix);
        const MatrixClass Q = qr.householderQ() * MatrixClass::Identity(rows, rank);
        MatrixClass transfer = qr.matrixQR().topRows(rank).template triangularView<Eigen::Upper>();
        // R carries the norm of the site into the next one: keep it in range (see scaleExponent)
        int64_t removed = 0;
        RescaleIfOutOfRange(transfer, removed);
        const auto &next = gammas[site + 1];
        const IndexType nextR = next.dimension(3);
        const Eigen::Map<const MatrixClass> nextMatrix(next.data(), R, 4 * nextR);
        const MatrixClass right = transfer * nextMatrix;
        TensorType newLeft(L, 2, 2, rank), newRight(rank, 2, 2, nextR);
        if (slice < 0)
            std::copy(Q.data(), Q.data() + Q.size(), newLeft.data());
        else
        {
            newLeft.setZero();
            Eigen::Map<MatrixClass, 0, Eigen::OuterStride<>>(newLeft.data() + slice * L, L, rank,
                                                             Eigen::OuterStride<>(4 * L)) = Q;
        }
        std::copy(right.data(), right.data() + right.size(), newRight.data());
        LambdaType placeholder = LambdaType::Ones(rank);
        gammas[site] = std::move(newLeft);
        gammas[site + 1] = std::move(newRight);
        lambdas[site] = std::move(placeholder);
        bondDimensions.Update(site, lambdas[site].size());
        scaleExponent += removed;
    }

    // Exact physical reordering for an overlap copy, without gate contractions,
    // user compression, trace patches, callbacks or a global SVD sweep.
    void SwapSitesForOverlap(IndexType first)
    {
        if (canonicalFormValid)
            InvalidateCanonicalForm(0, 0);
        PrepareBond(first);
        if (TrySwapProductSites(first, false))
            return;
        const Eigen::Tensor<std::complex<double>, 6> theta = ContractTwoQubits(first);
        DecomposeAndSetGammas(ReshapeSwappedTheta(theta), first, first + 1, false, false);
    }

    // Views into the reused solver, valid until the next split.
    struct RightSpectrum
    {
        const MatrixClass &vectors;
        const LambdaType &values;
        IndexType nonzero;
        double threshold;
    };

    RightSpectrum SolveRight(const MatrixClass &input)
    {
        const auto result = [](const auto &solver) -> RightSpectrum {
            if (solver.info() != Eigen::Success)
                throw std::runtime_error("MPO SVD failed (non-finite or numerically invalid input)");
            return {solver.matrixV(), solver.singularValues(), solver.nonzeroSingularValues(), solver.threshold()};
        };
#ifdef USE_FAST_SVD
        if (input.rows() >= blockSizeLimit || input.cols() >= blockSizeLimit)
        {
            ComputeTensorBondSVD(SVD, input, enableMultithreading);
            return result(SVD);
        }
#endif
        jacobiSVD.compute(input);
        return result(jacobiSVD);
    }

    // A rectangular SVD first reduces the tall orientation by QR. A
    // supported column can be normal while the squares used to build its
    // Householder reflector underflow. Stop scanning each ordinary column
    // on the first appreciable entry.
    template <class Matrix> static bool NeedsScaledQR(const Matrix &tall)
    {
        // Eigen divides by the matrix maximum first. Both the local
        // block and its optional Schmidt weights can reach the window.
        const double limit = std::ldexp(0x1p-511, 2 * scaleWindowExponent);
        for (IndexType j = 0; j < tall.cols(); ++j)
        {
            double peak = 0.;
            for (IndexType i = 0; i < tall.rows() && peak < limit; ++i)
            {
                const auto z = tall(i, j);
                peak = std::max({peak, std::abs(z.real()), std::abs(z.imag())});
            }
            if (peak > 0. && peak < limit)
                return true;
        }
        return false;
    }

    RightSpectrum FactorRight(const MatrixClass &input, MatrixClass &rightBasis)
    {
        const bool wide = input.rows() < input.cols();
        if (input.rows() == input.cols() || !(wide ? NeedsScaledQR(input.transpose()) : NeedsScaledQR(input)))
            return SolveRight(input);

        // Factor A D = Q R, then undo the column powers on R before
        // measuring singular values. The physical metric is unchanged.
        MatrixClass tall;
        if (wide)
            tall = input.adjoint();
        else
            tall = input;
        const IndexType n = tall.cols();
        std::vector<int> powers(n);
        for (IndexType j = 0; j < n; ++j)
        {
            auto column = tall.col(j);
            const double peak = MaxAbs(column);
            powers[j] = peak > 0. ? std::ilogb(peak) : 0;
            ThreeSite::ScalePowerOfTwo(column, -powers[j]);
        }
        const Eigen::HouseholderQR<MatrixClass> qr(tall);
        MatrixClass reduced = qr.matrixQR().topRows(n).template triangularView<Eigen::Upper>();
        for (IndexType j = 0; j < n; ++j)
        {
            auto column = reduced.col(j);
            ThreeSite::ScalePowerOfTwo(column, powers[j]);
        }
        if (!wide)
            return SolveRight(reduced);
        reduced.adjointInPlace();
        const auto spectrum = SolveRight(reduced);
        rightBasis = MatrixClass::Zero(tall.rows(), n);
        rightBasis.topRows(n) = spectrum.vectors;
        rightBasis.applyOnTheLeft(qr.householderQ());
        return {rightBasis, spectrum.values, spectrum.nonzero, spectrum.threshold};
    }

    // Both exteriors are isometries, so this site's singular values are
    // the Schmidt weights of the whole operator. Carry U*S to the left
    // as input*V. Neither a neighboring lambda nor its inverse is needed.
    void RestoreSchmidtBond(IndexType site)
    {
        const auto &gamma = gammas[site];
        const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
        const int slice = ProjectedSlice(gamma.data(), L, R);
        MatrixClass input(L, slice < 0 ? 4 * R : R);
        if (slice < 0)
            input = Eigen::Map<const MatrixClass>(gamma.data(), L, 4 * R);
        else
            input = MapSiteSlice(gamma, slice / 2, slice % 2);

        MatrixClass rightBasis;
        const auto spectrum = FactorRight(input, rightBasis);
        const auto &values = spectrum.values;
        const IndexType rank = std::max<IndexType>(1, PositiveRank(values, L));
        const auto V = spectrum.vectors.leftCols(rank);
        LambdaType weights = values.head(rank);
        const int e = OutOfRangeExponent(weights[0]);
        if (e)
            ThreeSite::ScalePowerOfTwo(weights, -e);

        MatrixClass transfer = input * V;
        int64_t removed = 0;
        RescaleIfOutOfRange(transfer, removed);
        const auto &previous = gammas[site - 1];
        const IndexType rows = 4 * previous.dimension(0);
        TensorType left(previous.dimension(0), 2, 2, rank), right(rank, 2, 2, R);
        Eigen::Map<MatrixClass>(left.data(), rows, rank).noalias() =
            Eigen::Map<const MatrixClass>(previous.data(), rows, L) * transfer;
        if (slice < 0)
            Eigen::Map<MatrixClass>(right.data(), rank, 4 * R) = V.adjoint();
        else
        {
            right.setZero();
            // The compact slice index uses ket*2+bra, while storage is column-major.
            const int physical = slice / 2 + 2 * (slice % 2);
            Eigen::Map<MatrixClass, 0, Eigen::OuterStride<>>(right.data() + physical * rank, rank, R,
                                                             Eigen::OuterStride<>(4 * rank)) = V.adjoint();
        }
        gammas[site - 1] = std::move(left);
        gammas[site] = std::move(right);
        lambdas[site - 1] = std::move(weights);
        bondDimensions.Update(site - 1, rank);
        scaleExponent += removed;
    }

    void RightCanonicalizeSite(IndexType site)
    {
        const TensorType &gamma = gammas[site];
        const IndexType L = gamma.dimension(0);
        const IndexType R = gamma.dimension(3);
        const int slice = ProjectedSlice(gamma.data(), L, R);
        const IndexType rows = slice < 0 ? 4 * R : R;
        const IndexType rank = std::min(L, rows);
        MatrixClass adjoint(rows, L);
        for (IndexType p = 0; p < (slice < 0 ? 4 : 1); ++p)
        {
            const IndexType physical = slice < 0 ? p : slice;
            adjoint.middleRows(p * R, R) = MapSiteSlice(gamma, physical / 2, physical % 2).adjoint();
        }

        Eigen::HouseholderQR<MatrixClass> qr(adjoint);
        const MatrixClass Q = qr.householderQ() * MatrixClass::Identity(rows, rank);
        const MatrixClass triangular = qr.matrixQR().topRows(rank).template triangularView<Eigen::Upper>();
        MatrixClass transfer = triangular.adjoint();
        // R^dagger carries the norm of the site into the previous one: keep it in range
        int64_t removed = 0;
        RescaleIfOutOfRange(transfer, removed);
        const TensorType &previous = gammas[site - 1];
        const IndexType previousL = previous.dimension(0);
        // Tensor storage groups (left, ket, bra) contiguously before the right bond.
        const Eigen::Map<const MatrixClass> previousMatrix(previous.data(), 4 * previousL, L);
        const MatrixClass left = previousMatrix * transfer;
        TensorType newLeft(previousL, 2, 2, rank);
        std::copy(left.data(), left.data() + left.size(), newLeft.data());
        TensorType newRight(rank, 2, 2, R);
        if (slice >= 0)
            newRight.setZero();
        for (IndexType p = 0; p < (slice < 0 ? 4 : 1); ++p)
        {
            const IndexType physical = slice < 0 ? p : slice;
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < rank; ++l)
                    newRight(l, physical / 2, physical % 2, r) = std::conj(Q(p * R + r, l));
        }
        LambdaType placeholder = LambdaType::Ones(rank);
        gammas[site - 1] = std::move(newLeft);
        gammas[site] = std::move(newRight);
        lambdas[site - 1] = std::move(placeholder);
        bondDimensions.Update(site - 1, lambdas[site - 1].size());
        scaleExponent += removed;
    }

    static IndexType CheckedThreeSiteQubit(size_t qubit)
    {
        if (qubit > static_cast<size_t>(std::numeric_limits<IndexType>::max()))
            throw std::invalid_argument("Qubit index out of bounds");
        return static_cast<IndexType>(qubit);
    }

    static size_t ValidateOperatorMatrix(const MatrixClass &matrix)
    {
        if (matrix.rows() <= 0 || matrix.cols() <= 0 || matrix.rows() != matrix.cols())
            throw std::invalid_argument("Operator matrix must be a non-empty square matrix");
        if (matrix.rows() != 2 && matrix.rows() != 4)
            throw std::invalid_argument("MPO operators must have dimensions 2x2 or 4x4");

        for (IndexType col = 0; col < matrix.cols(); ++col)
            for (IndexType row = 0; row < matrix.rows(); ++row)
                if (!IsFinite(matrix(row, col)))
                    throw std::invalid_argument("Operator matrix elements must be finite");

        return matrix.rows() == 2 ? 1 : 2;
    }

    static size_t ValidateOperator(const GateClass &op, size_t knownArity = 0)
    {
        const size_t matrixQubits = ValidateOperatorMatrix(op.getRawOperatorMatrix());
        if ((knownArity ? knownArity : op.getQubitsNumber()) != matrixQubits)
            throw std::invalid_argument("Operator matrix dimensions do not match its declared arity");
        return matrixQubits;
    }

    void ValidateQubits(size_t operatorQubits, IndexType qubit, IndexType controllingQubit1) const
    {
        const IndexType nrQubits = static_cast<IndexType>(gammas.size());
        if (qubit < 0 || qubit >= nrQubits ||
            (operatorQubits == 2 && (controllingQubit1 < 0 || controllingQubit1 >= nrQubits)))
            throw std::invalid_argument("Qubit index out of bounds");
        if (operatorQubits == 2 && qubit == controllingQubit1)
            throw std::invalid_argument("Two qubit operators require distinct qubits");
        if (operatorQubits == 2 && std::abs(qubit - controllingQubit1) != 1)
            throw std::invalid_argument("Two qubit operators need to act on adjacent qubits");
    }

    void ValidateQubits(size_t operatorQubits, size_t qubit, size_t controllingQubit1) const
    {
        const size_t nrQubits = gammas.size();
        if (qubit >= nrQubits || (operatorQubits == 2 && controllingQubit1 >= nrQubits))
            throw std::invalid_argument("Qubit index out of bounds");
        if (operatorQubits == 2 && qubit == controllingQubit1)
            throw std::invalid_argument("Two qubit operators require distinct qubits");
        if (operatorQubits == 2 && qubit + 1 != controllingQubit1 && controllingQubit1 + 1 != qubit)
            throw std::invalid_argument("Two qubit operators need to act on adjacent qubits");
    }

    static const MatrixClass &GetOperatorMatrix(const MatrixClass &op)
    {
        return op;
    }

    static const MatrixClass &GetOperatorMatrix(const GateClass &op)
    {
        return op.getRawOperatorMatrix();
    }

    static constexpr double traceTolerance = 8. * std::numeric_limits<double>::epsilon();

    // The channel validation mode may allow incomplete lists. Never infer
    // trace preservation from successful validation alone.
    template <class OperatorsContainer> bool PreservesLocalTrace(const OperatorsContainer &ops) const
    {
        if (boundaries.prefix.empty())
            return false;
        Eigen::Matrix2cd sum = Eigen::Matrix2cd::Zero();
        for (const auto &op : ops)
        {
            const auto &matrix = GetOperatorMatrix(op);
            if (MaxAbs(matrix) > 1. + traceTolerance)
                return false;
            sum.noalias() += matrix.adjoint() * matrix;
        }
        return sum.isIdentity(traceTolerance);
    }

    static void ScaleTensor(TensorType &gamma, std::complex<double> factor)
    {
        for (IndexType r = 0; r < gamma.dimension(3); ++r)
            for (IndexType bra = 0; bra < 2; ++bra)
                for (IndexType ket = 0; ket < 2; ++ket)
                    for (IndexType l = 0; l < gamma.dimension(0); ++l)
                        gamma(l, ket, bra, r) *= factor;
    }

    // Factor before squaring the coefficients. Keep tiny absolute weights
    // due to a common attenuation separate from cancellation residuals.
    static bool NeedsColumnScaling(double peak)
    {
        return peak >= 0x1p64 || (peak != 0. && peak < 0x1p-16);
    }

    static bool NeedsLocalScaling(const MatrixClass &op)
    {
        for (IndexType col = 0; col < op.cols(); ++col)
        {
            double peak = 0.;
            for (IndexType row = 0; row < op.rows(); ++row)
            {
                const auto z = op(row, col);
                const double x = std::max(std::abs(z.real()), std::abs(z.imag()));
                if (x != 0. && x < 0x1p-511)
                    return true; // Squaring even one coefficient can lose a population.
                peak = std::max(peak, x);
            }
            if (NeedsColumnScaling(peak))
                return true;
        }
        return false;
    }

    template <int Sites, class OperatorsContainer> static bool NeedsChannelScaling(const OperatorsContainer &ops)
    {
        constexpr int dim = 1 << Sites;
        std::array<double, dim> peaks{};
        for (const auto &op : ops)
        {
            const auto &matrix = GetOperatorMatrix(op);
            for (int col = 0; col < dim; ++col)
                for (int row = 0; row < dim; ++row)
                {
                    const auto z = matrix(row, col);
                    const double x = std::max(std::abs(z.real()), std::abs(z.imag()));
                    if (x != 0. && x < 0x1p-511)
                        return true;
                    peaks[col] = std::max(peaks[col], x);
                }
        }
        return std::any_of(peaks.begin(), peaks.end(), NeedsColumnScaling);
    }

    struct LocalUpdate
    {
        int64_t removed = 0;
        bool preservesGauge = false;
        bool preservesTrace = false;
    };

    // On an exactly fixed bit only its eigenvalue matters. The scalar
    // case applies even to an entangled target. Remove the binary part of
    // |c|^2 before multiplying anything, including for subnormal c.
    static bool ApplyScalarOnSupport(TensorType &gamma, const MatrixClass &op, LocalUpdate &update)
    {
        const bool eigen0 = op(1, 0) == std::complex<double>{}, eigen1 = op(0, 1) == std::complex<double>{};
        if (!eigen0 && !eigen1)
            return false;
        int bit = 0;
        if (!(eigen0 && eigen1 && op(0, 0) == op(1, 1)))
        {
            const int slice = ProjectedSlice(gamma);
            if (slice < 0 || !(slice ? eigen1 : eigen0))
                return false;
            bit = slice / 3;
        }
        const auto c = op(bit, bit);
        if (c == 0.)
        {
            gamma.setZero();
            return true;
        }
        const auto squared = SquaredGain(c);
        const double gain = squared.value.real();
        // The largest scaled component is in [1,2), so the squared
        // magnitude is in [1,8). Remove its last two possible bits.
        const int shift = gain < 2. ? 0 : (gain < 4. ? 1 : 2);
        const double residual = gain * (shift == 0 ? 1. : shift == 1 ? .5 : .25);
        update.removed = squared.exponent + shift;
        if (residual == 1.)
        {
            // Only the global exponent changes. The Schmidt bases and
            // cached trace transfers depend on the stored tensors alone.
            update.preservesGauge = update.preservesTrace = true;
            return true;
        }
        ScaleTensor(gamma, residual);
        return true;
    }

    LocalUpdate ApplyLocalOperator(TensorType &gamma, const MatrixClass &op, bool gate = false)
    {
        // Check a single fixed-size Gram for both the gauge and the stricter
        // trace-cache criterion. Do not square extreme operator coefficients.
        LocalUpdate update;
        const Eigen::Map<const Eigen::Matrix2cd> u(op.data());
        // A scalar outside the unitary range has no competing column
        // scales. Remove its exponent before inspecting individual entries.
        if (u(0, 0) == u(1, 1) && u(1, 0) == 0. && u(0, 1) == 0.)
        {
            const double peak = std::max(std::abs(u(0, 0).real()), std::abs(u(0, 0).imag()));
            if ((peak < .5 || peak > 1. + 1E-12) && ApplyScalarOnSupport(gamma, op, update))
            {
                if (!update.preservesGauge)
                    BalanceLocalResult(gamma, update.removed);
                return update;
            }
        }
        const bool balance = NeedsLocalScaling(op);
        if ((!balance || gate) && MaxAbs(u) <= 1. + 1E-12)
        {
            const Eigen::Matrix2cd gram = u.adjoint() * u;
            // A gate rotation can carry support in its coherences even
            // when its population rounds to zero. A raw filter can later
            // amplify that population, so even a rounded identity Gram
            // cannot exempt it from the range check.
            update.preservesGauge = balance ? gram == Eigen::Matrix2cd::Identity() : gram.isIdentity(1E-12);
            update.preservesTrace =
                !boundaries.prefix.empty() && update.preservesGauge && gram.isIdentity(traceTolerance);
        }
        if (update.preservesGauge || !ApplyScalarOnSupport(gamma, op, update))
        {
            if (!update.preservesGauge && balance)
            {
                TensorType result(gamma.dimensions());
                result.setZero();
                update.removed = BalancedChannelProduct<1>(std::array<MatrixClass, 1>{op}, gamma, true, result);
                gamma = std::move(result);
            }
            else if (limitSize || limitEntanglement)
                ApplySingleQubitGateConservative(gamma, op);
            else
                ApplySingleQubitGate(gamma, op);
        }
        if (!update.preservesGauge)
            BalanceLocalResult(gamma, update.removed);
        return update;
    }

    // Repeated moderate filters can shrink or grow the entire local block
    // even when gains on other sites keep the total trace near one.
    static void BalanceLocalResult(TensorType &gamma, int64_t &removed)
    {
        const Eigen::Map<const Eigen::VectorXd> components(reinterpret_cast<const double *>(gamma.data()),
                                                           2 * gamma.size());
        if (OutOfRangeExponent(components.cwiseAbs().maxCoeff()))
        {
            Eigen::Map<MatrixClass> values(gamma.data(), gamma.size(), 1);
            RescaleIfOutOfRange(values, removed);
        }
    }

    void ApplyValidatedOperator(const MatrixClass &op, size_t operatorQubits, IndexType qubit,
                                IndexType controllingQubit1, bool gate = false)
    {
        if (operatorQubits == 1)
        {
            const auto update = ApplyLocalOperator(gammas[qubit], op, gate);
            scaleExponent += update.removed;
            if (!update.preservesGauge)
                InvalidateCanonicalForm(qubit, qubit);
            else
                InvalidateTraceRange(qubit, qubit, update.preservesTrace);
            return;
        }
        bool swap = false;
        if (IsScalarPermutation(op, swap, false))
        {
            ApplyScalarChannel(op(0, 0), qubit);
            return;
        }
        if (!canonicalFormValid && NeedsLocalScaling(op))
            WithStateRollback([&] { ApplyTwoQubitGate(op, qubit, controllingQubit1); });
        else
            ApplyTwoQubitGate(op, qubit, controllingQubit1);
        if (!ThreeSite::IsUnitary(op))
            InvalidateCanonicalForm(std::min(qubit, controllingQubit1), std::max(qubit, controllingQubit1));
    }

    void ApplyValidatedOperatorAndNormalize(const MatrixClass &op, size_t operatorQubits, IndexType qubit,
                                            IndexType controllingQubit1, IndexType controllingQubit2 = 0)
    {
        if (operatorQubits == 1)
        {
            ApplySingleQubitOperatorAndNormalize(op, qubit);
            return;
        }
        bool swap = false;
        if (IsScalarPermutation(op, swap, false))
        {
            ApplyScalarChannel(op(0, 0), qubit, true);
            return;
        }
        WithStateRollback(
            [&]() { ApplyAndNormalizeWithoutBackup(op, operatorQubits, qubit, controllingQubit1, controllingQubit2); });
    }

    template <class Func> void WithStateRollback(Func &&apply)
    {
        auto originalLambdas = lambdas;
        auto originalGammas = gammas;
        const auto originalMetadata = GetCanonicalMetadata();
        const int64_t originalExponent = scaleExponent;

        try
        {
            apply();
        }
        catch (...)
        {
            lambdas.swap(originalLambdas);
            gammas.swap(originalGammas);
            scaleExponent = originalExponent;
            RestoreCanonicalMetadata(originalMetadata);
            throw;
        }
    }

    void ApplySingleQubitOperatorAndNormalize(const MatrixClass &op, IndexType qubit)
    {
        // Only the target tensor needs staging. Keep the chain and its metadata
        // untouched until the prospective trace has passed normalization checks.
        TensorType updatedGamma = gammas[qubit];
        const auto update = ApplyLocalOperator(updatedGamma, op);
        const auto traceBefore = LocalTrace(qubit, gammas[qubit]);
        const auto trace = LocalTrace(qubit, updatedGamma, update.removed);
        RequireResolvedWeight(trace, traceBefore);
        const int64_t normalizedExponent = scaleExponent + update.removed - trace.exponent;
        if (canonicalFormValid && update.preservesGauge)
        {
            gammas[qubit] = std::move(updatedGamma);
            InvalidateTraceRange(qubit, qubit, update.preservesTrace);
            ScaleSite(0, 1. / trace.value);
            scaleExponent = normalizedExponent;
            return;
        }

        // Balance a filter where it acts. Scaling a distant center instead makes
        // the two sites grow and shrink exponentially under repeated conditioning.
        ScaleTensor(updatedGamma, 1. / trace.value);
        int64_t removed = normalizedExponent;
        Eigen::Map<MatrixClass> values(updatedGamma.data(), updatedGamma.size(), 1);
        if (!values.allFinite())
            throw std::runtime_error("MPO normalization produced a non-finite tensor");
        RescaleIfOutOfRange(values, removed);
        gammas[qubit] = std::move(updatedGamma);
        scaleExponent = removed;
        InvalidateCanonicalForm(qubit, qubit);
    }

    void ApplyAndNormalizeWithoutBackup(const MatrixClass &op, size_t operatorQubits, IndexType qubit,
                                        IndexType controllingQubit1, IndexType controllingQubit2 = 0)
    {
        const auto traceBefore = TraceWithScale();
        std::array<TensorCut, 2> cuts{};
        bool truncated = false;
        {
            // The patches wait until the weight is judged: restoring the trace after a truncation would put a
            // trace of one in the place of what the operator left, and that would be compared with the trace
            // before it, refusing an ordinary operator on an operator of large trace and passing a weight that
            // is only rounding.
            ScopedFlag deferred(deferPostTruncationPatches);
            truncatedWhileDeferred = false;
            if (operatorQubits == 3)
                ApplyThreeQubitGate(op, qubit, controllingQubit1, controllingQubit2, &cuts);
            else
                ApplyValidatedOperator(op, operatorQubits, qubit, controllingQubit1);
            truncated = truncatedWhileDeferred;
        }
        auto trace = TraceWithScale();
        RequireResolvedWeight(trace, traceBefore);
        if (truncated && hermitizeAfterTruncation)
        {
            // Hermitization can compress again. Suppress its own trace
            // repair: the final normalization below covers both settings
            // of restoreTraceAfterTruncation without materializing a trace.
            ScopedFlag patchGuard(applyingPostTruncationPatches);
            Hermitize();
            trace = TraceWithScale();
            if (!IsFinite(trace.value) || !(trace.value.real() > 0.))
                throw std::runtime_error("Cannot normalize an MPO state: its truncation left no positive trace");
        }
        ScaleSite(canonicalFormValid ? 0 : centerFirst, 1. / trace.value);
        scaleExponent -= trace.exponent;
        if (operatorQubits == 3 && cutObserver)
            for (const auto &cut : cuts)
                ReportTensorCut(cutObserver, cut);
    }

    // Test the whole matrix exactly. A 16x16 map must exchange both ket
    // and bra indices. The physical simulator has no logical labels to
    // exchange and therefore only skips scalar identities.
    static bool IsScalarPermutation(const MatrixClass &matrix, bool &swap, bool allowSwap)
    {
        const auto c = matrix(0, 0);
        const IndexType dim = matrix.rows();
        swap = allowSwap && matrix(1, 1) != c;
        if (dim == 2)
            return matrix(1, 1) == c && matrix(0, 1) == 0. && matrix(1, 0) == 0.;
        if (matrix(dim - 1, dim - 1) != c || matrix(swap ? 2 : 1, 1) != c)
            return false;
        for (IndexType j = 0; j < dim; ++j)
        {
            const IndexType row = swap ? ((j & 5) << 1) | ((j & 10) >> 1) : j;
            for (IndexType i = 0; i < dim; ++i)
                if (matrix(i, j) != (i == row ? c : std::complex<double>{}))
                    return false;
        }
        return true;
    }

    // A direct superoperator contributes its scalar once, including its
    // phase. Remove even moderate powers before they can accumulate on
    // different sites or trip an absolute measurement threshold.
    void ApplyScalarFactor(ScaledScalar factor, IndexType site)
    {
        if (factor.value == 1.)
        {
            scaleExponent += factor.exponent;
            return;
        }
        const double peak = std::max(std::abs(factor.value.real()), std::abs(factor.value.imag()));
        if (!peak)
        {
            gammas[site].setZero();
            scaleExponent = 0;
            InvalidateCanonicalForm(site, site);
            return;
        }
        const int e = std::ilogb(peak);
        const auto residual = ScaleByPowerOfTwo(factor.value, -e);
        if ((factor.value.real() != 0. && residual.real() == 0.) ||
            (factor.value.imag() != 0. && residual.imag() == 0.))
            throw std::runtime_error("MPO scalar phase is outside the representable range");
        if (residual != 1.)
        {
            auto &gamma = gammas[site];
            ScaleTensor(gamma, residual);
            Eigen::Map<MatrixClass> values(gamma.data(), gamma.size(), 1);
            RescaleIfOutOfRange(values, factor.exponent);
            InvalidateCanonicalForm(site, site);
        }
        scaleExponent += factor.exponent + e;
    }

    static ScaledScalar SquaredGain(std::complex<double> c)
    {
        if (c.imag() == 0. && c.real() != 0.)
        {
            // Decompose once before squaring, even for subnormal gains.
            int exponent;
            const double mantissa = 2. * std::frexp(c.real(), &exponent);
            return {mantissa * mantissa, 2 * (exponent - 1)};
        }
        const double peak = std::max(std::abs(c.real()), std::abs(c.imag()));
        const int e = peak ? std::ilogb(peak) : 0;
        return {std::norm(ScaleByPowerOfTwo(c, -e)), 2 * e};
    }

    void ApplyScalarChannel(std::complex<double> c, IndexType site, bool normalize = false)
    {
        if (normalize)
        {
            // Use the ordinary prospective-weight checks, including on an
            // already normalized identity and on an annihilating operator.
            ApplySingleQubitOperatorAndNormalize(c * MatrixClass::Identity(2, 2), site);
            return;
        }
        if (std::abs(c.real()) > 1. || std::abs(c.imag()) > 1. || std::norm(c) != 1.)
            ApplyScalarFactor(SquaredGain(c), site);
    }

    template <class OperatorsContainer>
    bool TryScalarChannel(const OperatorsContainer &ops, IndexType site, bool &swap, bool allowSwap)
    {
        if (ops.size() == 1)
        {
            const auto &matrix = GetOperatorMatrix(ops.front());
            if (!IsScalarPermutation(matrix, swap, allowSwap))
                return false;
            ApplyScalarChannel(matrix(0, 0), site);
            return true;
        }
        ScaledScalar gain{};
        swap = false;
        for (const auto &op : ops)
        {
            const auto &matrix = GetOperatorMatrix(op);
            bool exchange = false;
            if (!IsScalarPermutation(matrix, exchange, allowSwap))
                return false;
            if (matrix(0, 0) == std::complex<double>{})
                continue;
            if (gain.value.real() && swap != exchange)
                return false;
            swap = exchange;
            const auto term = SquaredGain(matrix(0, 0));
            if (!gain.value.real())
            {
                gain = term;
                continue;
            }
            const auto exponent = std::max(gain.exponent, term.exponent);
            gain = {std::ldexp(gain.value.real(), static_cast<int>(gain.exponent - exponent)) +
                        std::ldexp(term.value.real(), static_cast<int>(term.exponent - exponent)),
                    exponent};
        }
        ApplyScalarFactor(gain, site);
        return true;
    }

    template <class OperatorsContainer>
    void ApplyKrausOperatorsImpl(const OperatorsContainer &ops, size_t operatorQubits, IndexType qubit,
                                 IndexType controllingQubit1)
    {
        CheckKrausCompleteness(ops);

        bool swap = false;
        if (TryScalarChannel(ops, qubit, swap, false))
            return;
        if (operatorQubits == 1)
            ApplySingleQubitChannel(ops, qubit);
        else
            ApplyTwoQubitChannel(ops, qubit, controllingQubit1, NeedsChannelScaling<2>(ops));
    }

    template <class OperatorsContainer> void CheckKrausCompleteness(const OperatorsContainer &ops) const
    {
        if (krausCompletenessCheck == KrausCompletenessCheck::Ignore)
            return;

        const MatrixClass &first = GetOperatorMatrix(ops.front());
        MatrixClass sum = MatrixClass::Zero(first.rows(), first.cols());
        for (const auto &op : ops)
        {
            const MatrixClass &K = GetOperatorMatrix(op);
            sum.noalias() += K.adjoint() * K;
        }

        const double residual = (sum - MatrixClass::Identity(sum.rows(), sum.cols())).norm();
        if (residual <= krausCompletenessTolerance)
            return;

        if (krausCompletenessCheck == KrausCompletenessCheck::Warn)
        {
            std::cerr << "Kraus operators do not satisfy the completeness relation (residual " << residual << ")"
                      << std::endl;
            return;
        }

        throw std::invalid_argument("Kraus operators do not satisfy the completeness relation");
    }

    template <class OperatorsContainer>
    bool ShouldAggregateChannel(const OperatorsContainer &ops, IndexType L, IndexType R) const
    {
        if (limitSize || limitEntanglement || L * R < 16 || ops.size() < 2)
            return false;
        if (ops.size() > 2)
            return true;
        // Two dense operators also save a full tensor pass. Sparse pairs
        // (for example amplitude damping) keep the zero-skipping loops.
        for (const auto &op : ops)
        {
            const auto &matrix = GetOperatorMatrix(op);
            for (IndexType i = 0; i < matrix.size(); ++i)
                if (matrix.data()[i] == std::complex<double>{})
                    return false;
        }
        return true;
    }

    // Keep superoperator setup and its stack storage out of the fallback
    // channel loops. Inlining this work can penalize even two-Kraus channels.
    template <class OperatorsContainer>
    static EIGEN_DONT_INLINE void AccumulateSingleQubitChannel(const OperatorsContainer &ops,
                                                               const TensorType &original, TensorType &result)
    {
        const IndexType L = original.dimension(0), R = original.dimension(3);
        Eigen::Matrix<std::complex<double>, 4, 4> channel;
        channel.setZero();
        for (const auto &op : ops)
        {
            const auto &E = GetOperatorMatrix(op);
            for (int out = 0; out < 4; ++out)
                for (int in = 0; in < 4; ++in)
                    channel(out, in) += E(out % 2, in % 2) * std::conj(E(out / 2, in / 2));
        }
        for (int out = 0; out < 4; ++out)
            for (int in = 0; in < 4; ++in)
            {
                const auto factor = channel(out, in);
                if (factor == std::complex<double>{})
                    continue;
                for (IndexType r = 0; r < R; ++r)
                    for (IndexType l = 0; l < L; ++l)
                        result(l, out % 2, out / 2, r) += factor * original(l, in % 2, in / 2, r);
            }
    }

    template <class OperatorsContainer>
    static EIGEN_DONT_INLINE void AccumulateTwoQubitChannel(const OperatorsContainer &ops, bool reversed,
                                                            const Eigen::Tensor<std::complex<double>, 6> &theta,
                                                            Eigen::Tensor<std::complex<double>, 6> &result)
    {
        const IndexType L = theta.dimension(0), R = theta.dimension(5);
        Eigen::Matrix<std::complex<double>, 16, 16> channel;
        channel.setZero();
        // out/in = (two-site ket)*4 + (two-site bra).
        for (const auto &op : ops)
        {
            const auto E = GetTwoQubitsGateTensor(GetOperatorMatrix(op), reversed);
            for (int out = 0; out < 16; ++out)
                for (int in = 0; in < 16; ++in)
                    channel(out, in) += E(out / 8, (out / 4) % 2, in / 8, (in / 4) % 2) *
                                        std::conj(E((out / 2) % 2, out % 2, (in / 2) % 2, in % 2));
        }
        for (int out = 0; out < 16; ++out)
            for (int in = 0; in < 16; ++in)
            {
                const auto factor = channel(out, in);
                if (factor == std::complex<double>{})
                    continue;
                for (IndexType r = 0; r < R; ++r)
                    for (IndexType l = 0; l < L; ++l)
                        result(l, r, out / 8, (out / 4) % 2, (out / 2) % 2, out % 2) +=
                            factor * theta(l, in / 8, (in / 2) % 2, (in / 4) % 2, in % 2, r);
            }
    }

    static bool NeedsMapScaling(const MatrixClass &channel)
    {
        // A small occupied column can coexist with a unit entry elsewhere.
        // Factor well before the absolute trace guard or the tensor window.
        for (IndexType i = 0; i < channel.size(); ++i)
        {
            const auto c = channel.data()[i];
            const double peak = std::max(std::abs(c.real()), std::abs(c.imag()));
            if (peak && (peak < 0x1p-32 || peak > 0x1p32))
                return true;
        }
        return false;
    }

    void ApplyValidatedSuperoperator(const MatrixClass &channel, IndexType first, IndexType second, bool balance)
    {
        if (channel.rows() == 4)
            ApplySingleSiteSuperoperator(channel, first, balance);
        else if (balance && !canonicalFormValid)
            // Preparing a noncanonical bond can move the center before the
            // occupied support is known. Undo that move on range failure.
            WithStateRollback([&]() { ApplyTwoSiteSuperoperator(channel, first, second, true); });
        else
            ApplyTwoSiteSuperoperator(channel, first, second, balance);
    }

    // Rare extreme maps only. Split the scale between the operands of
    // each occupied input column, then accumulate at one common power.
    // A huge coefficient on an empty column must not hide a small result.
    template <int Dim, class Input, class Output>
    static int64_t BalancedMapProduct(const MatrixClass &channel, IndexType count, Input input, Output output,
                                      const int *columnExponents = nullptr)
    {
        const auto magnitude = [](std::complex<double> z) { return std::max(std::abs(z.real()), std::abs(z.imag())); };
        constexpr int empty = std::numeric_limits<int>::min();
        int common = empty;
        std::array<int, Dim> powers;
        powers.fill(empty);
        for (int in = 0; in < Dim; ++in)
        {
            const double gain = MaxAbs(channel.col(in));
            if (!gain)
                continue;
            double peak = 0.;
            for (IndexType i = 0; i < count; ++i)
                peak = std::max(peak, magnitude(input(i, in)));
            if (peak)
            {
                powers[in] = std::ilogb(peak);
                common = std::max(common, powers[in] + (columnExponents ? columnExponents[in] : 0) + std::ilogb(gain));
            }
        }
        if (common == empty)
            return 0;
        for (int in = 0; in < Dim; ++in)
        {
            if (powers[in] == empty)
                continue;
            for (int out = 0; out < Dim; ++out)
            {
                const auto c = channel(out, in);
                if (c == std::complex<double>{})
                    continue;
                const auto factor =
                    ScaleByPowerOfTwo(c, powers[in] + (columnExponents ? columnExponents[in] : 0) - common);
                if ((c.real() != 0. && factor.real() == 0.) || (c.imag() != 0. && factor.imag() == 0.))
                    throw std::runtime_error("MPO map has unrepresentable relative coefficients on occupied inputs");
                for (IndexType i = 0; i < count; ++i)
                {
                    const auto x = input(i, in);
                    if (x == std::complex<double>{})
                        continue;
                    const auto term = factor * ScaleByPowerOfTwo(x, -powers[in]);
                    if (!std::isnormal(magnitude(term)) || !IsFinite(term))
                        throw std::runtime_error("MPO map product is outside the representable range");
                    output(i, out) += term;
                }
            }
        }
        return common;
    }

    // Scale each occupied ket/bra input independently. Forming a single
    // normalized K before including the input can underflow K x conj(K)
    // even when all physical products have normal magnitudes.
    template <int Sites, class OperatorsContainer, class Tensor>
    static int64_t BalancedChannelProduct(const OperatorsContainer &ops, const Tensor &block, bool targetFirst,
                                          Tensor &result)
    {
        constexpr int dim = 1 << Sites, slots = dim * dim;
        const IndexType L = [&]() {
            if constexpr (Sites == 3)
                return block.rows() / 16;
            else
                return block.dimension(0);
        }();
        const IndexType count = block.size() / slots;
        const auto first = [targetFirst](int k) { return targetFirst ? k & 1 : k >> 1; };
        const auto last = [targetFirst](int k) { return targetFirst ? k >> 1 : k & 1; };
        const auto input = [&](IndexType i, int p) {
            const int k = p % dim, b = p / dim;
            if constexpr (Sites == 1)
                return block(i % L, k, b, i / L);
            else if constexpr (Sites == 3)
                return block.data()[i % L + L * (ThreeSite::OperatorPhysicalIndex(k, b) + slots * (i / L))];
            else
                return block(i % L, first(k), first(b), last(k), last(b), i / L);
        };
        const auto output = [&](IndexType i, int p) -> auto & {
            const int k = p % dim, b = p / dim;
            if constexpr (Sites == 1)
                return result(i % L, k, b, i / L);
            else if constexpr (Sites == 3)
                return result.data()[i % L + L * (ThreeSite::OperatorPhysicalIndex(k, b) + slots * (i / L))];
            else
                return result(i % L, i / L, first(k), last(k), first(b), last(b));
        };
        MatrixClass map = MatrixClass::Zero(slots, slots);
        int shifts[slots]{};
        for (int p = 0; p < slots; ++p)
        {
            IndexType i = 0;
            while (i < count && input(i, p) == std::complex<double>{})
                ++i;
            if (i == count)
                continue;
            const int k = p % dim, b = p / dim;
            // Only a member with both columns present contributes to this
            // slot. All such members share the same scale before summation.
            constexpr int empty = std::numeric_limits<int>::min();
            int shift = empty;
            for (const auto &op : ops)
            {
                const auto &m = GetOperatorMatrix(op);
                const double x = MaxAbs(m.col(k)), y = MaxAbs(m.col(b));
                if (x && y)
                    shift = std::max(shift, std::ilogb(x) + std::ilogb(y));
            }
            if (shift == empty)
                continue;
            shifts[p] = shift;
            for (const auto &op : ops)
            {
                const auto &m = GetOperatorMatrix(op);
                for (int out = 0; out < slots; ++out)
                {
                    const auto x = m(out % dim, k), y = m(out / dim, b);
                    if (x == 0. || y == 0.)
                        continue;
                    const int ex = std::ilogb(std::max(std::abs(x.real()), std::abs(x.imag())));
                    const int ey = std::ilogb(std::max(std::abs(y.real()), std::abs(y.imag())));
                    const auto product = ScaleByPowerOfTwo(
                        ScaleByPowerOfTwo(x, -ex) * std::conj(ScaleByPowerOfTwo(y, -ey)), ex + ey - shift);
                    if (!std::isnormal(std::max(std::abs(product.real()), std::abs(product.imag()))))
                        throw std::runtime_error("MPO channel has unrepresentable relative weights on occupied inputs");
                    map(out, p) += product;
                }
            }
        }
        return BalancedMapProduct<slots>(map, count, input, output, shifts);
    }

    // The site index ket + 2 * bra is the one the channel accumulation above uses.
    void ApplySingleSiteSuperoperator(const MatrixClass &channel, IndexType qubit, bool balance)
    {
        const TensorType &original = gammas[qubit];
        const IndexType L = original.dimension(0), R = original.dimension(3);
        TensorType result(L, 2, 2, R);
        result.setZero();
        int64_t removed = 0;
        if (!balance)
        {
            for (int out = 0; out < 4; ++out)
                for (int in = 0; in < 4; ++in)
                {
                    const std::complex<double> factor = channel(out, in);
                    if (factor == std::complex<double>{})
                        continue;
                    for (IndexType r = 0; r < R; ++r)
                        for (IndexType l = 0; l < L; ++l)
                            result(l, out % 2, out / 2, r) += factor * original(l, in % 2, in / 2, r);
                }
            Eigen::Map<MatrixClass> values(result.data(), result.size(), 1);
            const double peak = MaxAbs(values);
            if (peak >= 0x1p64)
                RescaleIfOutOfRange(values, removed);
            // Repeated moderate gains can also cross the measurement floor.
            // Re-evaluate at the scale of the products, not their potentially
            // cancellation-dominated sum.
            balance = peak && peak < 0x1p-32;
        }
        if (balance)
        {
            result.setZero();
            removed = BalancedMapProduct<4>(
                channel, L * R, [&](IndexType i, int p) { return original(i % L, p % 2, p / 2, i / L); },
                [&](IndexType i, int p) -> auto & { return result(i % L, p % 2, p / 2, i / L); });
        }
        bool preservesTrace = !balance && !removed;
        for (int i = 0; i < 4 && preservesTrace; ++i)
            preservesTrace = std::abs(channel(0, i) + channel(3, i) - double(i == 0 || i == 3)) <= traceTolerance;
        gammas[qubit] = std::move(result);
        scaleExponent += removed;
        InvalidateCanonicalForm(qubit, qubit, preservesTrace);
    }

    // As a two-qubit channel, with the map given instead of built from Kraus operators.
    void ApplyTwoSiteSuperoperator(const MatrixClass &superoperator, IndexType qubit, IndexType controllingQubit1,
                                   bool balance)
    {
        const bool canonicalWeights = canonicalFormValid;
        if (!canonicalWeights)
            PrepareBond(std::min(qubit, controllingQubit1));
        IndexType qubit1 = controllingQubit1;
        IndexType qubit2 = qubit;
        bool reversed = false;
        if (qubit1 > qubit2)
        {
            std::swap(qubit1, qubit2);
            reversed = true;
        }

        // The accumulation below packs (two-site ket) * 4 + (two-site bra), the left site being the high bit of
        // each. Unless reversed the left site is controllingQubit1, the high bit of the caller's index too.
        const auto callerIndex = [reversed](int packed) {
            const int ket1 = packed / 8, ket2 = (packed / 4) % 2, bra1 = (packed / 2) % 2, bra2 = packed % 2;
            const int ketLow = reversed ? ket1 : ket2, ketHigh = reversed ? ket2 : ket1;
            const int braLow = reversed ? bra1 : bra2, braHigh = reversed ? bra2 : bra1;
            return ketLow + 2 * ketHigh + 4 * (braLow + 2 * braHigh);
        };
        int caller[16];
        for (int packed = 0; packed < 16; ++packed)
            caller[packed] = callerIndex(packed);

        const Eigen::Tensor<std::complex<double>, 6> theta = ContractTwoQubits(qubit1);
        const IndexType L = theta.dimension(0);
        const IndexType R = theta.dimension(5);
        // One matrix product: the bond indices are the rows, the sixteen states of the pair the columns.
        MatrixClass gathered(L * R, 16), packed(16, 16);
        for (int in = 0; in < 16; ++in)
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                    gathered(l + L * r, in) = theta(l, in / 8, (in / 2) % 2, (in / 4) % 2, in % 2, r);
        for (int out = 0; out < 16; ++out)
            for (int in = 0; in < 16; ++in)
                packed(in, out) = superoperator(caller[out], caller[in]);
        MatrixClass mapped;
        int64_t removed = 0;
        if (!balance)
        {
            RunMaybeSingleThreaded(enableMultithreading, [&]() { mapped.noalias() = gathered * packed; });
            balance = std::all_of(mapped.data(), mapped.data() + mapped.size(), [](std::complex<double> z) {
                return std::abs(z.real()) < 0x1p-32 && std::abs(z.imag()) < 0x1p-32;
            });
        }
        if (balance)
        {
            mapped = MatrixClass::Zero(L * R, 16);
            removed = BalancedMapProduct<16>(
                packed.transpose(), L * R, [&](IndexType i, int p) { return gathered(i, p); },
                [&](IndexType i, int p) -> auto & { return mapped(i, p); });
        }
        Eigen::Tensor<std::complex<double>, 6> result(L, R, 2, 2, 2, 2);
        for (int out = 0; out < 16; ++out)
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                    result(l, r, out / 8, (out / 4) % 2, (out / 2) % 2, out % 2) = mapped(l + L * r, out);

        const MatrixClass thetaMatrix = ReshapeThetaBar(result);
        const bool truncated = DecomposeAndSetGammas(thetaMatrix, qubit1, qubit2, true, canonicalWeights);
        scaleExponent += removed;
        ApplyPostTruncationPatches(truncated);
        InvalidateCanonicalForm(qubit1, qubit2);
    }

    template <class OperatorsContainer> void ApplySingleQubitChannel(const OperatorsContainer &ops, IndexType qubit)
    {
        if (ops.size() == 1)
        {
            ApplyValidatedOperator(GetOperatorMatrix(ops.front()), 1, qubit, 0);
            return;
        }
        const bool balance = NeedsChannelScaling<1>(ops);
        const bool preservesTrace = !balance && PreservesLocalTrace(ops);
        const TensorType &original = gammas[qubit];
        const IndexType L = original.dimension(0);
        const IndexType R = original.dimension(3);
        TensorType result(L, 2, 2, R);
        result.setZero();

        int64_t removed = 0;
        if (balance)
            removed = BalancedChannelProduct<1>(ops, original, true, result);
        else
            AccumulateSiteChannel(ops, original, result);
        if (!preservesTrace)
            BalanceLocalResult(result, removed);
        gammas[qubit] = std::move(result);
        scaleExponent += removed;
        InvalidateCanonicalForm(qubit, qubit, preservesTrace);
    }

    template <class OperatorsContainer>
    void AccumulateSiteChannel(const OperatorsContainer &ops, const TensorType &original, TensorType &result) const
    {
        const IndexType L = original.dimension(0), R = original.dimension(3);
        // Small tensors, sparse pairs and user-compressed evolution retain
        // the original arithmetic. Dense pairs can also amortize the setup.
        if (ShouldAggregateChannel(ops, L, R))
        {
            AccumulateSingleQubitChannel(ops, original, result);
            return;
        }

        for (const auto &op : ops)
        {
            const MatrixClass &E = GetOperatorMatrix(op);
            for (IndexType ketOut = 0; ketOut < 2; ++ketOut)
                for (IndexType braOut = 0; braOut < 2; ++braOut)
                    for (IndexType ketIn = 0; ketIn < 2; ++ketIn)
                        for (IndexType braIn = 0; braIn < 2; ++braIn)
                        {
                            const std::complex<double> factor = E(ketOut, ketIn) * std::conj(E(braOut, braIn));
                            if (factor == std::complex<double>(0., 0.))
                                continue;

                            for (IndexType r = 0; r < R; ++r)
                                for (IndexType l = 0; l < L; ++l)
                                    result(l, ketOut, braOut, r) += factor * original(l, ketIn, braIn, r);
                        }
        }
    }

    template <class OperatorsContainer>
    void ApplyTwoQubitChannel(const OperatorsContainer &ops, IndexType qubit, IndexType controllingQubit1, bool balance)
    {
        // Preparing a noncanonical bond can move the center before we know
        // whether its occupied columns admit a common scale.
        const auto apply = [&] { ApplyPairChannel(ops, qubit, controllingQubit1, balance); };
        if (balance && !canonicalFormValid)
            WithStateRollback(apply);
        else
            apply();
    }

    template <class OperatorsContainer>
    void ApplyPairChannel(const OperatorsContainer &ops, IndexType qubit, IndexType controllingQubit1, bool balance)
    {
        const bool canonicalWeights = canonicalFormValid;
        if (!canonicalWeights)
            PrepareBond(std::min(qubit, controllingQubit1));
        IndexType qubit1 = controllingQubit1;
        IndexType qubit2 = qubit;
        bool reversed = false;
        if (qubit1 > qubit2)
        {
            std::swap(qubit1, qubit2);
            reversed = true;
        }

        const Eigen::Tensor<std::complex<double>, 6> theta = ContractTwoQubits(qubit1);
        const IndexType L = theta.dimension(0);
        const IndexType R = theta.dimension(5);
        Eigen::Tensor<std::complex<double>, 6> result(L, R, 2, 2, 2, 2);
        result.setZero();

        int64_t removed = 0;
        if (balance)
            removed = BalancedChannelProduct<2>(ops, theta, reversed, result);
        else
            AccumulatePairChannel(ops, reversed, theta, result);

        const bool truncated = DecomposeAndSetGammas(ReshapeThetaBar(result), qubit1, qubit2, true, canonicalWeights);
        scaleExponent += removed;
        ApplyPostTruncationPatches(truncated);
        InvalidateCanonicalForm(qubit1, qubit2);
    }

    // A scaled permutation has one input per output. A pair of these
    // indices determines the entire ket/bra contribution of this member.
    // Read in physical site order and retain the Kraus summation order.
    static bool AccumulatePermutation(const MatrixClass &op, bool reversed,
                                      const Eigen::Tensor<std::complex<double>, 6> &theta,
                                      Eigen::Tensor<std::complex<double>, 6> &result)
    {
        int rows[4], seen = 0;
        std::complex<double> values[4];
        const auto physical = [reversed](int i) { return reversed ? i : ((i & 1) << 1) | (i >> 1); };
        for (int col = 0; col < 4; ++col)
        {
            int row = 0;
            while (row < 4 && op(row, col) == 0.)
                ++row;
            if (row == 4 || (seen & (1 << row)))
                return false;
            for (int i = row + 1; i < 4; ++i)
                if (op(i, col) != 0.)
                    return false;
            seen |= 1 << row;
            rows[physical(col)] = physical(row);
            values[physical(col)] = op(row, col);
        }
        const IndexType L = theta.dimension(0), R = theta.dimension(5);
        for (int k = 0; k < 4; ++k)
            for (int b = 0; b < 4; ++b)
            {
                const auto factor = values[k] * std::conj(values[b]);
                for (IndexType r = 0; r < R; ++r)
                    for (IndexType l = 0; l < L; ++l)
                        result(l, r, rows[k] & 1, rows[k] >> 1, rows[b] & 1, rows[b] >> 1) +=
                            factor * theta(l, k & 1, b & 1, k >> 1, b >> 1, r);
            }
        return true;
    }

    template <class OperatorsContainer>
    void AccumulatePairChannel(const OperatorsContainer &ops, bool reversed,
                               const Eigen::Tensor<std::complex<double>, 6> &theta,
                               Eigen::Tensor<std::complex<double>, 6> &result) const
    {
        const IndexType L = theta.dimension(0), R = theta.dimension(5);
        if (ShouldAggregateChannel(ops, L, R))
        {
            AccumulateTwoQubitChannel(ops, reversed, theta, result);
            return;
        }

        for (const auto &op : ops)
        {
            if (AccumulatePermutation(GetOperatorMatrix(op), reversed, theta, result))
                continue;
            const TwoQubitsGateTensor E = GetTwoQubitsGateTensor(GetOperatorMatrix(op), reversed);
            for (IndexType ket1Out = 0; ket1Out < 2; ++ket1Out)
                for (IndexType ket2Out = 0; ket2Out < 2; ++ket2Out)
                    for (IndexType ket1In = 0; ket1In < 2; ++ket1In)
                        for (IndexType ket2In = 0; ket2In < 2; ++ket2In)
                        {
                            // A zero ket entry removes all sixteen bra products.
                            // Keep the input summation order for every output.
                            const auto ket = E(ket1Out, ket2Out, ket1In, ket2In);
                            if (ket == 0.)
                                continue;
                            for (IndexType bra1Out = 0; bra1Out < 2; ++bra1Out)
                                for (IndexType bra2Out = 0; bra2Out < 2; ++bra2Out)
                                    for (IndexType bra1In = 0; bra1In < 2; ++bra1In)
                                        for (IndexType bra2In = 0; bra2In < 2; ++bra2In)
                                        {
                                            const std::complex<double> factor =
                                                ket * std::conj(E(bra1Out, bra2Out, bra1In, bra2In));
                                            if (factor == std::complex<double>(0., 0.))
                                                continue;

                                            for (IndexType r = 0; r < R; ++r)
                                                for (IndexType l = 0; l < L; ++l)
                                                    result(l, r, ket1Out, ket2Out, bra1Out, bra2Out) +=
                                                        factor * theta(l, ket1In, bra1In, ket2In, bra2In, r);
                                        }
                        }
        }
    }

    struct ThreeSiteSweep
    {
        ThreeSite::Split left, last;
        std::array<TensorCut, 2> cuts{};
        int64_t removed;
        double retained = 1.;
        bool leftFirst;

        bool Truncated() const
        {
            return left.truncated || last.truncated;
        }
    };

    // With one occupied row the exact right isometry is that row
    // normalized. SVD rotations can round a tiny entry to zero,
    // which a later inverse filter would amplify to a full error.
    static IndexType SingleOccupiedRow(const MatrixClass &theta)
    {
        IndexType row = -1;
        for (IndexType i = 0; i < theta.size(); ++i)
            if (theta.data()[i] != std::complex<double>{})
            {
                if (row >= 0 && row != i % theta.rows())
                    return -1;
                row = i % theta.rows();
            }
        return row;
    }

    ThreeSite::Split SplitThreeSite(const MatrixClass &theta, IndexType leftDimension, const LambdaType *leftLambda,
                                    ThreeSiteSweep &sweep, IndexType bond, int step, int outerSlice = -1)
    {
        MatrixClass weighted;
        if (leftLambda)
        {
            // Only relative Schmidt weights matter for V and rank selection.
            // Remove an extreme common scale before multiplying, so a perfectly
            // representable weighted tensor cannot vanish through underflow.
            const int weightExponent = OutOfRangeExponent(leftLambda->cwiseAbs().maxCoeff());
            if (weightExponent)
            {
                LambdaType weights = *leftLambda;
                ThreeSite::ScalePowerOfTwo(weights, -weightExponent);
                weighted = ThreeSite::Weighted(theta, &weights, leftDimension);
            }
            else
                weighted = ThreeSite::Weighted(theta, leftLambda, leftDimension);
        }
        // Three-site packing interleaves the right physical index with the
        // external bond. Factor only occupied columns after a projection.
        const auto &full = leftLambda ? weighted : theta;
        const auto R = theta.cols() / 4;
        const int slice = ProjectedSlice(theta.data(), theta.rows(), R);
        MatrixClass compact;
        const bool projected = slice >= 0 || outerSlice >= 0;
        const auto column = [=](IndexType i) -> IndexType {
            if (outerSlice < 0)
                return 4 * i + slice;
            if (slice >= 0)
                return 16 * i + 4 * outerSlice + slice;
            return 16 * (i / 4) + 4 * outerSlice + i % 4;
        };
        if (projected)
        {
            // In a left-first sweep the right block contains two physical
            // sites. Keep both support constraints when packing its columns.
            compact.resize(theta.rows(), slice >= 0 && outerSlice >= 0 ? R / 4 : R);
            for (IndexType i = 0; i < compact.cols(); ++i)
                compact.col(i) = full.col(column(i));
        }
        const MatrixClass &input = projected ? compact : full;
        MatrixClass rightBasis;
        const auto [V, raw, nonzero, threshold] = FactorRight(input, rightBasis);
        const int exponent = OutOfRangeExponent(raw.size() > 0 ? raw[0] : 0.);
        LambdaType scaled;
        if (exponent)
        {
            scaled = raw;
            ThreeSite::ScalePowerOfTwo(scaled, -exponent);
        }
        const auto &values = exponent ? scaled : raw;
        const IndexType rank =
            SupportedRank(input, values, NumericalRank(values, nonzero, threshold), SupportBound(true));
        IndexType kept =
            limitEntanglement ? ComputeCompressedRank(values, rank, truncationMode, singularValueThreshold) : rank;
        kept = std::max<IndexType>(1, limitSize ? std::min(chi, kept) : kept);
        if (cutObserver && values[0] > 0.)
            sweep.cuts[step] = MakeTensorCut(bond, input.rows(), input.cols(), values, rank, kept);
        // Multiply conditional retained fractions so rescaling between cuts
        // does not change the comparison of Hilbert-Schmidt weights.
        if (threeQubitCutOrder == 3 && kept < rank)
            sweep.retained *= values.head(kept).squaredNorm() / values.squaredNorm();
        ThreeSite::Split result;
        result.lambda = values.head(kept);
        const IndexType row = kept == 1 && rank == 1 && leftDimension == 1 ? SingleOccupiedRow(theta) : -1;
        if (row >= 0)
            result.right = theta.row(row) / theta.row(row).stableNorm();
        else if (!projected)
            result.right = V.leftCols(kept).adjoint();
        else
        {
            result.right = MatrixClass::Zero(kept, theta.cols());
            for (IndexType i = 0; i < compact.cols(); ++i)
                result.right.col(column(i)) = V.row(i).head(kept).adjoint();
        }
        result.left.noalias() = theta * result.right.adjoint();
        RescaleIfOutOfRange(result.left, sweep.removed);
        result.truncated = kept < rank;
        return result;
    }

    // A normwise accurate SVD can still mix a strong coherence into an
    // entry smaller by many orders of magnitude. Below sqrt(epsilon)
    // the smallest sector risks losing at least half the significand.
    static bool HasWeakSector(const LambdaType &spectrum)
    {
        return spectrum.size() > 1 &&
               spectrum[spectrum.size() - 1] < std::sqrt(std::numeric_limits<double>::epsilon()) * spectrum[0];
    }

    // The operator enters twice. Inspect the coefficients as well when
    // even the smallest nonzero singular value could have been lost.
    static bool HasWeakCoefficient(const MatrixClass &gate)
    {
        double smallest = std::numeric_limits<double>::max(), largest = 0.;
        for (IndexType i = 0; i < gate.size(); ++i)
        {
            const auto z = gate.data()[i];
            const double x = std::max(std::abs(z.real()), std::abs(z.imag()));
            if (x != 0.)
                smallest = std::min(smallest, x);
            largest = std::max(largest, x);
        }
        return smallest < largest * std::sqrt(std::sqrt(std::numeric_limits<double>::epsilon()));
    }

    // On a sparse block the occupied exterior indices can fit even when
    // the complete index does not. A singleton in the opposite unfolding
    // certifies an independent pivot. Peel these pivots before restoring
    // any directions the numerical solver rounded to zero.
    static std::vector<IndexType> PhysicalIndices(const MatrixClass &theta, IndexType extent, bool first,
                                                  IndexType kept, IndexType limit)
    {
        std::vector<IndexType> indices;
        std::vector<uint32_t> lines(theta.size() / extent);
        uint32_t occupied = 0;
        for (IndexType i = 0; i < theta.size(); ++i)
            if (theta.data()[i] != std::complex<double>{})
            {
                const IndexType line = first ? i / extent : i % lines.size();
                const IndexType index = first ? i % extent : i / lines.size();
                const auto bit = uint32_t{1} << index;
                lines[line] |= bit;
                if (!(occupied & bit))
                    indices.push_back(index);
                occupied |= bit;
            }
        if (indices.empty() || IndexType(indices.size()) > limit)
            return {};
        if (IndexType(indices.size()) > kept)
        {
            uint32_t remaining = occupied;
            while (remaining)
            {
                const auto before = remaining;
                for (auto line : lines)
                {
                    line &= remaining;
                    if ((line & (line - 1)) == 0)
                        remaining &= ~line;
                }
                if (before == remaining)
                    return {};
            }
        }
        for (IndexType i = 0; IndexType(indices.size()) < kept; ++i)
            if (!(occupied & (uint32_t{1} << i)))
                indices.push_back(i);
        return indices;
    }

    void ApplyThreeQubitGate(const MatrixClass &gate, IndexType target, IndexType control1, IndexType control2,
                             std::array<TensorCut, 2> *deferredCuts = nullptr)
    {
        std::array<TensorCut, 2> cuts{};
        const IndexType first = std::min({target, control1, control2});
        InvalidateTraceBoundaries();
        const bool canonicalWeights = canonicalFormValid;
        if (!canonicalWeights)
            PrepareBond(first, first + 2);
        bool truncated = false;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            const IndexType L = gammas[first].dimension(0), R = gammas[first + 2].dimension(3);
            // rho transforms with two factors of the operator. Keep their common
            // scale out of the contractions, even when its square is outside the
            // floating-point range; the existing MPO exponent stores it exactly.
            const bool extremeGate = NeedsLocalScaling(gate);
            MatrixClass theta = ThreeSite::Contract<4>(gammas[first], gammas[first + 1], gammas[first + 2]);
            auto ordered = ThreeSite::OrderedGate(gate, first, target, control1, control2);
            int64_t removed = 0;
            if (extremeGate)
            {
                MatrixClass result = MatrixClass::Zero(theta.rows(), theta.cols());
                removed = BalancedChannelProduct<3>(std::array<MatrixClass, 1>{ordered}, theta, true, result);
                theta.swap(result);
            }
            else
            {
                RescaleIfOutOfRange(theta, removed);
                ThreeSite::ApplyOrdered<4>(theta, ordered, L, R);
            }
            RescaleIfOutOfRange(theta, removed);
            const LambdaType *weights = canonicalWeights && first > 0 ? &lambdas[first - 1] : nullptr;
            auto split = [&](bool leftFirst, double best = 0.) {
                ThreeSiteSweep sweep;
                sweep.leftFirst = leftFirst;
                sweep.removed = removed;
                auto &left = sweep.left;
                auto &last = sweep.last;
                if (leftFirst)
                {
                    const int outerSlice = ProjectedSlice(theta.data(), 16 * L, R);
                    theta.resize(4 * L, 16 * R);
                    left = SplitThreeSite(theta, L, weights, sweep, first, 0, outerSlice);
                    // A second orthogonal projection can only lower this score.
                    if (sweep.retained <= best)
                        return sweep;
                    const IndexType bond = left.lambda.size();
                    left.right.resize(4 * bond, 4 * R);
                    last = SplitThreeSite(left.right, bond, &left.lambda, sweep, first + 1, 1);
                    left.right = std::move(last.left);
                }
                else
                {
                    last = SplitThreeSite(theta, L, weights, sweep, first + 1, 0);
                    last.left.resize(4 * L, 4 * last.lambda.size());
                    left = SplitThreeSite(last.left, L, weights, sweep, first, 1);
                }
                last.left.resize(0, 0);
                return sweep;
            };
            auto chosen = split(threeQubitCutOrder == 1);
            // A single binding cut that fills the cap already attains
            // the maximum Hilbert-Schmidt weight across that cut. This
            // also applies when the first projection is lossless.
            const bool optimal = limitSize && ((chosen.last.lambda.size() == chi && !chosen.left.truncated) ||
                                               (chosen.left.lambda.size() == chi && !chosen.last.truncated));
            if (threeQubitCutOrder == 3 && chosen.Truncated() && !optimal)
            {
                const double best = chosen.retained * (1. + 128. * std::numeric_limits<double>::epsilon());
                auto trial = split(true, best);
                if (trial.retained > best)
                    chosen = std::move(trial);
            }
            if (cutObserver)
                cuts = chosen.cuts;
            auto &left = chosen.left;
            auto &last = chosen.last;
            IndexType firstBond = left.lambda.size(), lastBond = last.lambda.size();
            // If both complete exterior indices fit in the selected
            // bonds, carry them unchanged. The center has precisely the
            // layout of the original block, including its weak entries.
            // A weak spectrum alone can occur on ordinary unitaries.
            // Preserve their usual gauge for any later capped cuts.
            const bool weak = !chosen.Truncated() && HasWeakCoefficient(gate);
            bool physicalBasis = weak && firstBond == 4 * L && lastBond == 4 * R;
            std::vector<IndexType> rows, cols;
            if (!physicalBasis && weak && (L > 1 || R > 1) && L <= 8 && R <= 8)
            {
                const auto limit = [&](IndexType kept, IndexType dim) {
                    if (limitEntanglement && singularValueThreshold > 0.)
                        return kept;
                    return limitSize ? chi : dim;
                };
                rows = PhysicalIndices(theta, 4 * L, true, firstBond, limit(firstBond, 4 * L));
                cols = PhysicalIndices(theta, 4 * R, false, lastBond, limit(lastBond, 4 * R));
                if (!rows.empty() && !cols.empty())
                {
                    physicalBasis = true;
                    firstBond = static_cast<IndexType>(rows.size());
                    lastBond = static_cast<IndexType>(cols.size());
                    // The basis is no longer Schmidt. Only the extents
                    // are used before the next canonicalization.
                    if (firstBond != left.lambda.size())
                        left.lambda.conservativeResizeLike(LambdaType::Zero(firstBond));
                    if (lastBond != last.lambda.size())
                        last.lambda.conservativeResizeLike(LambdaType::Zero(lastBond));
                    if (cutObserver)
                        for (auto &cut : cuts)
                        {
                            const auto extent = cut.bond == first ? firstBond : lastBond;
                            if (extent > cut.retainedRank)
                            {
                                cut.numericalRank = cut.retainedRank = extent;
                                cut.discardedWeight = cut.firstOmitted = cut.gap = 0.;
                            }
                        }
                }
            }
            TensorType a(L, 2, 2, firstBond), b(firstBond, 2, 2, lastBond), c(lastBond, 2, 2, R);
            if (physicalBasis && !rows.empty())
            {
                a.setZero();
                c.setZero();
                for (IndexType i = 0; i < firstBond; ++i)
                    a.data()[rows[i] + 4 * L * i] = 1.;
                for (IndexType j = 0; j < lastBond; ++j)
                {
                    c.data()[j + lastBond * cols[j]] = 1.;
                    for (IndexType p = 0; p < 4; ++p)
                        for (IndexType i = 0; i < firstBond; ++i)
                            b.data()[i + firstBond * (p + 4 * j)] = theta.data()[rows[i] + 4 * L * (p + 4 * cols[j])];
                }
            }
            else if (physicalBasis)
            {
                Eigen::Map<MatrixClass>(a.data(), firstBond, firstBond).setIdentity();
                std::copy_n(theta.data(), theta.size(), b.data());
                Eigen::Map<MatrixClass>(c.data(), lastBond, lastBond).setIdentity();
            }
            else
            {
                std::copy_n(left.left.data(), left.left.size(), a.data());
                std::copy_n(left.right.data(), left.right.size(), b.data());
                std::copy_n(last.right.data(), last.right.size(), c.data());
            }
            gammas[first] = std::move(a);
            gammas[first + 1] = std::move(b);
            gammas[first + 2] = std::move(c);
            lambdas[first] = std::move(left.lambda);
            lambdas[first + 1] = std::move(last.lambda);
            bondDimensions.Update(first, firstBond);
            bondDimensions.Update(first + 1, lastBond);
            scaleExponent += physicalBasis ? removed : chosen.removed;
            truncated = chosen.Truncated();
            // The final projection of a left-first sweep can disturb the
            // middle tensor's right isometry. Include it in center transport.
            const IndexType lastDirty = first + (physicalBasis || (chosen.leftFirst && last.truncated) ? 1 : 0);
            if (!canonicalWeights)
            {
                canonicalFormValid = false;
                centerFirst = first;
                centerLast = lastDirty;
            }
            else if (truncated || physicalBasis)
                InvalidateCanonicalForm(first, lastDirty);
            else if (extremeGate || !ThreeSite::IsBoundedUnitary(gate))
                InvalidateCanonicalForm(first, first);
        });
        // Both splits must be committed before hermitization/trace restoration.
        ApplyPostTruncationPatches(truncated);
        if (cutObserver)
        {
            if (deferredCuts)
                *deferredCuts = cuts;
            else
                for (const auto &cut : cuts)
                    ReportTensorCut(cutObserver, cut);
        }
    }

    void ApplyTwoQubitGate(const MatrixClass &gate, IndexType qubit, IndexType controllingQubit1)
    {
        const bool canonicalWeights = canonicalFormValid;
        if (!canonicalWeights)
            PrepareBond(std::min(qubit, controllingQubit1));
        // contract the tensors for the two qubits (the B tensors already contain the lambdas, except the left one)
        // apply the gate on the kets and its conjugate on the bras (rho -> U rho U^dagger)
        // SVD the result (with the left lambda multiplied in) to separate the two qubit tensors and the new lambda in
        // between. If the SVD is truncated, this is an operator-space approximation only; it does not preserve
        // positivity of the represented density matrix.

        IndexType qubit1 = controllingQubit1;
        IndexType qubit2 = qubit;
        bool reversed = false;

        if (qubit1 > qubit2)
        {
            std::swap(qubit1, qubit2);
            reversed = true;
        }

        // (4 * leftBond) x (4 * rightBond) matrix, the physical dimension per site is 4 = 2 (ket) x 2 (bra)
        MatrixClass thetaMatrix;
        int64_t removed = 0;
        if (IsExactSwapMatrix(gate))
        {
            if (TrySwapProductSites(qubit1, canonicalWeights))
                return;
            // SWAP exchanges both ket and bra legs, independently of argument order.
            // Keep the usual SVD/compression path, but skip the gate contractions.
            thetaMatrix = ReshapeSwappedTheta(ContractTwoQubits(qubit1));
        }
        else
        {
            const auto theta = ContractTwoQubits(qubit1);
            if (NeedsLocalScaling(gate))
            {
                Eigen::Tensor<std::complex<double>, 6> result(theta.dimension(0), theta.dimension(5), 2, 2, 2, 2);
                result.setZero();
                removed = BalancedChannelProduct<2>(std::array<MatrixClass, 1>{gate}, theta, reversed, result);
                thetaMatrix = ReshapeThetaBar(result);
            }
            else
            {
                const TwoQubitsGateTensor U = GetTwoQubitsGateTensor(gate, reversed);
                thetaMatrix = limitSize || limitEntanglement ? ReshapeThetaBar(ConstructThetaBarConservative(theta, U))
                                                             : ConstructThetaMatrix(theta, U);
            }
        }

        const bool truncated = DecomposeAndSetGammas(thetaMatrix, qubit1, qubit2, true, canonicalWeights,
                                                     std::numeric_limits<IndexType>::max(), &gate);
        scaleExponent += removed;
        ApplyPostTruncationPatches(truncated);
    }

    // Called with the same prepared environments as DecomposeAndSetGammas.
    // For L = middle = R = 1, the swapped matrix is b * a^T. Its right factor
    // is a / ||a|| and its left factor is b * ||a||: preserve the operator's
    // scale, including mixed/unnormalized states whose only singular value is not one.
    bool TrySwapProductSites(IndexType first, bool canonicalWeights)
    {
        auto &left = gammas[first];
        auto &right = gammas[first + 1];
        if (left.dimension(0) != 1 || left.dimension(3) != 1 || right.dimension(0) != 1 || right.dimension(3) != 1 ||
            lambdas[first].size() != 1)
            return false;

        const Eigen::Map<const Eigen::Vector4cd> a(left.data()), b(right.data());
        const double aNorm = a.norm(), bNorm = b.norm();
        const double leftWeight = canonicalWeights && first != 0 ? std::abs(lambdas[first - 1][0]) : 1.;
        const double singularValue = leftWeight * aNorm * bNorm;
        if (!(aNorm > 0.) || !(singularValue > 0.) || !std::isfinite(singularValue))
            return false;

        Eigen::Vector4cd newLeft = b * aNorm;
        const Eigen::Vector4cd newRight = a / aNorm;
        if (!newLeft.allFinite() || !newRight.allFinite())
            return false;
        int64_t removed = 0;
        RescaleIfOutOfRange(newLeft, removed);
        const int valuesExponent = OutOfRangeExponent(singularValue);
        const double newLambda = singularValue * std::ldexp(1., -valuesExponent);
        if (!newLeft.allFinite() || !std::isfinite(newLambda))
            return false;

        InvalidateTraceBoundaries();
        std::swap(left, right);
        if (aNorm != 1. || removed != 0)
            Eigen::Map<Eigen::Vector4cd>(left.data()) = newLeft;
        if (aNorm != 1.)
            Eigen::Map<Eigen::Vector4cd>(right.data()) = newRight;
        lambdas[first][0] = newLambda;
        scaleExponent += removed;
        // No dimension changes or user truncation: no summary update or patches.
        if (!canonicalWeights)
        {
            canonicalFormValid = false;
            centerFirst = centerLast = first;
        }
        return true;
    }

    bool ResplitBond(IndexType bond)
    {
        const bool canonicalWeights = canonicalFormValid;
        if (!canonicalWeights)
            PrepareBond(bond);
        const auto theta = ReshapeTheta(ContractTwoQubits(bond));
        return DecomposeAndSetGammas(theta, bond, bond + 1, true, canonicalWeights, gammas[bond].dimension(3));
    }

    // Applies the configured limits to every bond that needs it. Returns whether anything was cut.
    bool Compress()
    {
        // A zero cutoff requests no threshold cut. Even a sweep without
        // user cuts can change weak directions under numerical rank.
        const bool threshold = limitEntanglement && singularValueThreshold > 0.;
        if (!threshold && (!limitSize || getMaxBondDimension() <= chi))
            return false;

        bool truncated = false;
        for (IndexType qubit1 = 0; qubit1 < static_cast<IndexType>(lambdas.size()); ++qubit1)
        {
            // After a cut, update each intervening bond's environment even when it
            // already fits the cap; a later cut must not reuse its old Schmidt weights.
            if (!threshold && lambdas[qubit1].size() <= chi && !truncated)
                continue;

            truncated = ResplitBond(qubit1) || truncated;
        }
        return truncated;
    }

    void ApplyPostTruncationPatches(bool truncated)
    {
        if (!truncated || applyingPostTruncationPatches)
            return;
        if (deferPostTruncationPatches)
        {
            // a normalized operator applies them itself, once it has judged the weight (ApplyAndNormalizeWithoutBackup)
            truncatedWhileDeferred = true;
            return;
        }
        if (!hermitizeAfterTruncation && !restoreTraceAfterTruncation)
            return;

        ScopedFlag patchGuard(applyingPostTruncationPatches);
        if (hermitizeAfterTruncation)
            Hermitize();
        if (restoreTraceAfterTruncation)
            RestoreTraceIfSafe();
    }

    // SVD the (already built) theta matrix and write back the two new site tensors and the
    // lambda in between. Shared by two-qubit gates and Trim. Overlap
    // reordering bypasses user limits.
    // Returns true when a user-requested cut actually dropped singular values.
    //
    // This is Hastings' method: theta = B1 B2 (with the gate applied) does not contain the left lambda.
    // The SVD is done on lambda_left * theta = U S V^dagger (the two site tensor as it would be in the Vidal form),
    // then the new right B is V^dagger and the new left B is theta * V (which is lambda_left^-1 * U * S, but computed
    // without dividing by the lambdas). U is not needed at all.
    // Nothing is rescaled, so B1 B2 = theta exactly if nothing is cut, and Tr(rho) is preserved.
    bool DecomposeAndSetGammas(const MatrixClass &thetaMatrix, IndexType qubit1, IndexType qubit2,
                               bool applyUserCompression = true, bool canonicalWeights = true,
                               IndexType rankBound = std::numeric_limits<IndexType>::max(),
                               const MatrixClass *gate = nullptr)
    {
        // the SVD and the matrix product for the new left B are the parts Eigen parallelizes
        bool truncated = false;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            truncated = DecomposeAndSetGammasImpl(thetaMatrix, qubit1, qubit2, applyUserCompression, canonicalWeights,
                                                  rankBound, gate);
        });

        return truncated;
    }

    bool DecomposeAndSetGammasImpl(const MatrixClass &thetaMatrix, IndexType qubit1, IndexType qubit2,
                                   bool applyUserCompression, bool canonicalWeights, IndexType rankBound,
                                   const MatrixClass *gate)
    {
        InvalidateTraceBoundaries();
        const IndexType L = qubit1 == 0 ? 1 : lambdas[qubit1 - 1].size();
        const IndexType R = qubit2 == static_cast<IndexType>(lambdas.size()) ? 1 : lambdas[qubit2].size();

        assert(4 * L == thetaMatrix.rows());
        assert(4 * R == thetaMatrix.cols());

        // the rows are (physical index, left bond index) = p * L + l
        MatrixClass weightedTheta;
        if (canonicalWeights && qubit1 != 0)
        {
            const LambdaType &leftLambda = lambdas[qubit1 - 1];
            weightedTheta.resize(thetaMatrix.rows(), thetaMatrix.cols());
            for (IndexType c = 0; c < thetaMatrix.cols(); ++c)
                for (IndexType p = 0; p < 4; ++p)
                {
                    const IndexType pL = p * L;
                    for (IndexType l = 0; l < L; ++l)
                        weightedTheta(pL + l, c) = thetaMatrix(pL + l, c) * leftLambda[l];
                }
        }
        const auto &full = !canonicalWeights || qubit1 == 0 ? thetaMatrix : weightedTheta;
        // Excluded rows stay zero in theta * V. Excluded columns need an
        // explicit restriction because the SVD supplies new right vectors.
        const int slice = ProjectedSlice(thetaMatrix.data(), thetaMatrix.rows() * R, 1);
        MatrixClass compact;
        if (slice >= 0)
            compact = full.middleCols(slice * R, R);
        const MatrixClass &svdMatrix = slice < 0 ? full : compact;

        MatrixClass rightBasis;
        const auto [VmatrixFull, SvaluesFull, nonzeroValues, rankThreshold] = FactorRight(svdMatrix, rightBasis);
        // The singular values carry the norm of the operator (2^-n/2 for a maximally mixed
        // chain): squared weights and Eigen's DBL_MIN rank floor would fail far from 1. Rank
        // decisions use them scaled by a power of two, which changes nothing in ordinary ranges.
        const int valuesExponent = OutOfRangeExponent(SvaluesFull.size() > 0 ? SvaluesFull[0] : 0.);
        LambdaType Svalues = SvaluesFull;
        if (valuesExponent)
            ThreeSite::ScalePowerOfTwo(Svalues, -valuesExponent);

        const IndexType numericalRank =
            std::min<IndexType>(SupportedRank(svdMatrix, Svalues, NumericalRank(Svalues, nonzeroValues, rankThreshold),
                                              SupportBound(applyUserCompression, rankBound)),
                                rankBound);

        // If user-requested compression is enabled, further reduce the rank according to
        // the configured truncation mode, applied on the (still descending-sorted) singular values.
        IndexType szm = (applyUserCompression && limitEntanglement)
                            ? ComputeCompressedRank(Svalues, numericalRank, truncationMode, singularValueThreshold)
                            : numericalRank;

        if (szm == 0)
            szm = 1;

        const IndexType sz = (applyUserCompression && limitSize) ? std::min<IndexType>(chi, szm) : szm;
        const bool truncated = applyUserCompression && sz < numericalRank;

        assert(sz <= VmatrixFull.cols());
        assert(svdMatrix.cols() == VmatrixFull.rows());

        // the new lambda is the raw singular values: NOT normalized, like the B tensors they are not rescaled
        // (Tr(rho) is preserved when untruncated). Out of the window they are scaled by a power of two:
        // lambdas only weight later SVD inputs, so their common scale does not matter.
        // Everything is built first and committed with noexcept moves.
        LambdaType newLambda = Svalues.head(sz);
        TensorType newLeft, newRight;
        MatrixClass expanded;
        if (slice >= 0)
        {
            expanded = MatrixClass::Zero(4 * R, sz);
            expanded.middleRows(slice * R, R) = VmatrixFull.leftCols(sz);
        }
        else if (L == 1 && sz == 1 && numericalRank == 1)
        {
            const IndexType row = SingleOccupiedRow(thetaMatrix);
            if (row >= 0)
                expanded = thetaMatrix.row(row).adjoint() / thetaMatrix.row(row).stableNorm();
        }
        const auto &V = expanded.size() ? expanded : VmatrixFull;
        const bool physicalBasis = applyUserCompression && rankBound == std::numeric_limits<IndexType>::max() &&
                                   !truncated && sz == 4 * std::min(L, R) && HasWeakSector(newLambda) &&
                                   (!gate || HasWeakCoefficient(*gate) || !ThreeSite::IsUnitary(*gate));
        const int64_t removed =
            SetNewGammas(thetaMatrix, V, L, sz, R, newLeft, newRight, limitSize || limitEntanglement, physicalBasis);
        lambdas[qubit1] = std::move(newLambda);
        bondDimensions.Update(qubit1, lambdas[qubit1].size());
        gammas[qubit1] = std::move(newLeft);
        gammas[qubit2] = std::move(newRight);
        scaleExponent += removed;
        const IndexType lastDirty = physicalBasis && sz != 4 * R ? qubit2 : qubit1;
        if (!canonicalWeights)
        {
            canonicalFormValid = false;
            centerFirst = qubit1;
            centerLast = lastDirty;
        }
        else if (truncated || physicalBasis)
            InvalidateCanonicalForm(qubit1, lastDirty);
        if (cutObserver && applyUserCompression)
            ReportTensorCut(cutObserver, qubit1, svdMatrix.rows(), svdMatrix.cols(), Svalues, numericalRank, sz);
        return truncated;
    }

    // The structural bound precedes both reporting and threshold selection.
    // The user cap follows them, so it cannot hide supported weight from either.
    IndexType SupportBound(bool applyUserCompression, IndexType rankBound = std::numeric_limits<IndexType>::max()) const
    {
        if (!applyUserCompression || !limitSize || cutObserver ||
            (limitEntanglement && singularValueThreshold > 0. && truncationMode == TruncationMode::DiscardedWeight))
            return rankBound;
        return std::min<IndexType>(chi, rankBound);
    }

    static IndexType PositiveRank(const LambdaType &values, IndexType bound)
    {
        IndexType count = std::min<IndexType>(values.size(), bound);
        while (count > 0 && values[count - 1] == 0.)
            --count;
        return count;
    }

    // See MPSSimulatorImpl::ComputeCompressedRank for the full explanation of both modes -
    // identical logic, duplicated here per this codebase's per-file convention (no shared
    // header between the MPS and MPO impls today). Always keeps at least the largest
    // singular value.
    // Eigen's SVDBase::rank() on the given (possibly rescaled) singular values.
    IndexType NumericalRank(const LambdaType &sortedDescendingSVs, IndexType nonzero, double threshold) const
    {
        if (sortedDescendingSVs.size() == 0)
            return 0;
        if (keepNonzeroSingularValues)
            return PositiveRank(sortedDescendingSVs, sortedDescendingSVs.size());
        const double premultipliedThreshold =
            std::max(sortedDescendingSVs[0] * threshold, std::numeric_limits<double>::min());
        IndexType i = std::min<IndexType>(nonzero, sortedDescendingSVs.size()) - 1;
        while (i >= 0 && sortedDescendingSVs[i] < premultipliedThreshold)
            --i;
        return i + 1;
    }

    static IndexType ComputeCompressedRank(const LambdaType &sortedDescendingSVs, IndexType rank, TruncationMode mode,
                                           double threshold)
    {
        if (rank <= 1 || threshold == 0.)
            return rank;

        if (mode == TruncationMode::RelativeToMax)
        {
            const double premultipliedThreshold =
                std::max(threshold * sortedDescendingSVs[0], std::numeric_limits<double>::min());
            IndexType i = rank - 1;
            while (i >= 0 && sortedDescendingSVs[i] < premultipliedThreshold)
                --i;
            return i + 1;
        }

        const double total = sortedDescendingSVs.head(rank).squaredNorm();
        if (total <= 0.)
            return rank;

        double discarded = 0.;
        IndexType keep = rank;
        for (IndexType i = rank - 1; i > 0; --i)
        {
            const double sq = sortedDescendingSVs[i] * sortedDescendingSVs[i];
            if ((discarded + sq) / total >= threshold)
                break;

            discarded += sq;
            keep = i;
        }

        return keep;
    }

    static bool IsExactSwapMatrix(const MatrixClass &gate)
    {
        // Check coefficients, not gate metadata: operators may be scaled, phased
        // or nearly SWAP. Only the exact permutation permits a plain leg exchange.
        constexpr IndexType swappedIndex[4] = {0, 2, 1, 3};
        for (IndexType column = 0; column < 4; ++column)
            for (IndexType row = 0; row < 4; ++row)
                if (gate(row, column) != (row == swappedIndex[column] ? 1. : 0.))
                    return false;
        return true;
    }

    static TwoQubitsGateTensor GetTwoQubitsGateTensor(const MatrixClass &gateMat, bool reversed)
    {
        TwoQubitsGateTensor result;

        if (reversed)
            for (int q0l = 0; q0l < 2; ++q0l)
            {
                const int l0 = q0l << 1;
                for (int q0c = 0; q0c < 2; ++q0c)
                {
                    const int c0 = q0c << 1;
                    for (int q1l = 0; q1l < 2; ++q1l)
                        for (int q1c = 0; q1c < 2; ++q1c)
                            result(q1l, q0l, q1c, q0c) = gateMat(l0 | q1l, c0 | q1c);
                }
            }
        else
            for (int q0l = 0; q0l < 2; ++q0l) // ctrl qubit
            {
                const int l0 = q0l << 1;
                for (int q0c = 0; q0c < 2; ++q0c) // ctrl qubit
                {
                    const int c0 = q0c << 1;
                    for (int q1l = 0; q1l < 2; ++q1l)
                        for (int q1c = 0; q1c < 2; ++q1c)
                            result(q0l, q1l, q0c, q1c) = gateMat(l0 | q1l, c0 | q1c);
                }
            }

        return result;
    }

    // contracts the two adjacent sites into a rank-6 tensor
    // with leg order (leftBond, ket1, bra1, ket2, bra2, rightBond)
    // the B tensors already contain the lambdas: the middle one is in the left B, the right one in the right B
    // the left lambda is not included, it's needed only for the SVD (see DecomposeAndSetGammas)
    Eigen::Tensor<std::complex<double>, 6> ContractTwoQubits(IndexType qubit1) const
    {
        const IndexType qubit2 = qubit1 + 1;

        static const Indexes contractMid{IntIndexPair(3, 0)};

        assert(gammas[qubit1].dimension(3) == gammas[qubit2].dimension(0));

        return gammas[qubit1].contract(gammas[qubit2], contractMid);
    }

    // Preserve the original summation order when user compression is enabled.
    Eigen::Tensor<std::complex<double>, 6> ConstructThetaBarConservative(
        const Eigen::Tensor<std::complex<double>, 6> &theta, const TwoQubitsGateTensor &U)
    {
        const TwoQubitsGateTensor Uconj = U.conjugate();

        // contract the kets: theta(ket1=1, ket2=3) with U(in1=2, in2=3)
        // (leftBond, ket1, bra1, ket2, bra2, rightBond) -> (leftBond, bra1, bra2, rightBond, ket1', ket2')
        static const Indexes2 ketDims{IntIndexPair(1, 2), IntIndexPair(3, 3)};
        const Eigen::Tensor<std::complex<double>, 6> theta2 = theta.contract(U, ketDims);

        // contract the bras: theta2(bra1=1, bra2=2) with U*(in1=2, in2=3)
        // (leftBond, bra1, bra2, rightBond, ket1', ket2') -> (leftBond, rightBond, ket1', ket2', bra1', bra2')
        static const Indexes2 braDims{IntIndexPair(1, 2), IntIndexPair(2, 3)};
        return theta2.contract(Uconj, braDims);
    }

    // Apply the gate to each 4x4 physical block, writing the SVD layout
    // directly. This avoids two rank-six contraction results and a reshape.
    MatrixClass ConstructThetaMatrix(const Eigen::Tensor<std::complex<double>, 6> &theta, const TwoQubitsGateTensor &U)
    {
        const IndexType L = theta.dimension(0), R = theta.dimension(5);
        MatrixClass result(4 * L, 4 * R);
        const TwoQubitsGateTensor Uconj = U.conjugate();
        for (IndexType r = 0; r < R; ++r)
            for (IndexType l = 0; l < L; ++l)
            {
                std::complex<double> ketApplied[4][4];
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b)
                    {
                        ketApplied[a][b] = 0.;
                        for (int c = 0; c < 4; ++c)
                            ketApplied[a][b] += U(a / 2, a % 2, c / 2, c % 2) * theta(l, c / 2, b / 2, c % 2, b % 2, r);
                    }
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b)
                    {
                        std::complex<double> value = 0.;
                        for (int c = 0; c < 4; ++c)
                            value += ketApplied[a][c] * Uconj(b / 2, b % 2, c / 2, c % 2);
                        result((2 * (a / 2) + b / 2) * L + l, (2 * (a % 2) + b % 2) * R + r) = value;
                    }
            }
        return result;
    }

    // reshapes the rank-6 theta into a (4 * leftBond) x (4 * rightBond) matrix for the SVD
    // the combined physical index per site is p = ket * 2 + bra
    static MatrixClass ReshapeThetaBar(const Eigen::Tensor<std::complex<double>, 6> &theta)
    {
        // theta dims: 0=leftBond, 1=rightBond, 2=ket1, 3=ket2, 4=bra1, 5=bra2
        const IndexType L = theta.dimension(0);
        const IndexType R = theta.dimension(1);

        assert(L > 0);
        assert(R > 0);

        MatrixClass thetaMatrix(4 * L, 4 * R);

        for (IndexType ket1 = 0; ket1 < 2; ++ket1)
            for (IndexType bra1 = 0; bra1 < 2; ++bra1)
            {
                const IndexType p1L = (ket1 * 2 + bra1) * L;
                for (IndexType ket2 = 0; ket2 < 2; ++ket2)
                    for (IndexType bra2 = 0; bra2 < 2; ++bra2)
                    {
                        const IndexType p2R = (ket2 * 2 + bra2) * R;
                        for (IndexType r = 0; r < R; ++r)
                            for (IndexType l = 0; l < L; ++l)
                                thetaMatrix(p1L + l, p2R + r) = theta(l, r, ket1, ket2, bra1, bra2);
                    }
            }

        return thetaMatrix;
    }

    // reshapes the raw two-site contraction (leg order leftBond, ket1, bra1, ket2, bra2, rightBond,
    // as produced by ContractTwoQubits) into a (4 * leftBond) x (4 * rightBond) matrix for the SVD.
    // Same target layout as ReshapeThetaBar (physical index per site p = ket * 2 + bra), but for the
    // no-gate leg order used by Trim.
    static MatrixClass ReshapeTheta(const Eigen::Tensor<std::complex<double>, 6> &theta)
    {
        // theta dims: 0=leftBond, 1=ket1, 2=bra1, 3=ket2, 4=bra2, 5=rightBond
        const IndexType L = theta.dimension(0);
        const IndexType R = theta.dimension(5);

        assert(L > 0);
        assert(R > 0);

        MatrixClass thetaMatrix(4 * L, 4 * R);

        for (IndexType ket1 = 0; ket1 < 2; ++ket1)
            for (IndexType bra1 = 0; bra1 < 2; ++bra1)
            {
                const IndexType p1L = (ket1 * 2 + bra1) * L;
                for (IndexType ket2 = 0; ket2 < 2; ++ket2)
                    for (IndexType bra2 = 0; bra2 < 2; ++bra2)
                    {
                        const IndexType p2R = (ket2 * 2 + bra2) * R;
                        for (IndexType r = 0; r < R; ++r)
                            for (IndexType l = 0; l < L; ++l)
                                thetaMatrix(p1L + l, p2R + r) = theta(l, ket1, bra1, ket2, bra2, r);
                    }
            }

        return thetaMatrix;
    }

    // Fuse a physical SWAP into the SVD reshape: the old second site's ket/bra
    // pair becomes the row index, and the old first site's pair becomes the column.
    // This needs no gate multiplications or intermediate shuffled rank-6 tensor.
    static MatrixClass ReshapeSwappedTheta(const Eigen::Tensor<std::complex<double>, 6> &theta)
    {
        const IndexType L = theta.dimension(0);
        const IndexType R = theta.dimension(5);

        assert(L > 0);
        assert(R > 0);

        MatrixClass thetaMatrix(4 * L, 4 * R);
        for (IndexType ket1 = 0; ket1 < 2; ++ket1)
            for (IndexType bra1 = 0; bra1 < 2; ++bra1)
            {
                const IndexType p1R = (ket1 * 2 + bra1) * R;
                for (IndexType ket2 = 0; ket2 < 2; ++ket2)
                    for (IndexType bra2 = 0; bra2 < 2; ++bra2)
                    {
                        const IndexType p2L = (ket2 * 2 + bra2) * L;
                        for (IndexType r = 0; r < R; ++r)
                            for (IndexType l = 0; l < L; ++l)
                                thetaMatrix(p2L + l, p1R + r) = theta(l, ket1, bra1, ket2, bra2, r);
                    }
            }
        return thetaMatrix;
    }

    // the left B is theta * V, the right B is V^dagger
    // V is the full V from the SVD (4R x rank), only the first sz columns are used
    // Returns the power of two removed from the left B when it is out of range (see scaleExponent).
    static int64_t SetNewGammas(const MatrixClass &thetaMatrix, const MatrixClass &Vmatrix, IndexType L, IndexType sz,
                                IndexType R, TensorType &Btensor1, TensorType &Btensor2, bool conservative,
                                bool physicalBasis)
    {
        // (4L x sz), the rows are (physical index, left bond index) = p * L + l, with p = ket * 2 + bra
        int64_t removed = 0;
        if (physicalBasis)
        {
            // The narrower side fits without projection. Preserve the
            // operator entries exactly while unpacking the physical bits.
            const bool rightIdentity = sz == 4 * R;
            Btensor1.resize(L, 2, 2, sz);
            Btensor2.resize(sz, 2, 2, R);
            for (IndexType p = 0; p < 4; ++p)
                for (IndexType m = 0; m < sz; ++m)
                {
                    for (IndexType l = 0; l < L; ++l)
                        Btensor1(l, p / 2, p % 2, m) =
                            rightIdentity ? thetaMatrix(p * L + l, m) : double(m == p * L + l);
                    for (IndexType r = 0; r < R; ++r)
                        Btensor2(m, p / 2, p % 2, r) =
                            rightIdentity ? double(m == p * R + r) : thetaMatrix(m, p * R + r);
                }
            auto &center = rightIdentity ? Btensor1 : Btensor2;
            Eigen::Map<MatrixClass> block(center.data(), center.size(), 1);
            RescaleIfOutOfRange(block, removed);
            return removed;
        }
        if (conservative)
        {
            MatrixClass leftB = thetaMatrix * Vmatrix.leftCols(sz);
            RescaleIfOutOfRange(leftB, removed);

            Btensor1.resize(L, 2, 2, sz);
            for (IndexType m = 0; m < sz; ++m)
                for (IndexType bra = 0; bra < 2; ++bra)
                    for (IndexType ket = 0; ket < 2; ++ket)
                    {
                        const IndexType pL = (ket * 2 + bra) * L;
                        for (IndexType l = 0; l < L; ++l)
                            Btensor1(l, ket, bra, m) = leftB(pL + l, m);
                    }
        }
        else
        {
            Btensor1.resize(L, 2, 2, sz);
            Eigen::Map<MatrixClass> leftB(Btensor1.data(), 4 * L, sz);
            leftB.noalias() = thetaMatrix * Vmatrix.leftCols(sz);
            RescaleIfOutOfRange(leftB, removed);

            // SVD rows use 2*ket+bra; tensor memory uses ket+2*bra. Only the
            // two off-diagonal physical blocks need exchanging after the product.
            for (IndexType m = 0; m < sz; ++m)
                for (IndexType l = 0; l < L; ++l)
                    std::swap(leftB(L + l, m), leftB(2 * L + l, m));
        }

        // the columns of V^dagger are (physical index, right bond index) = p * R + r
        Btensor2.resize(sz, 2, 2, R);
        for (IndexType r = 0; r < R; ++r)
            for (IndexType bra = 0; bra < 2; ++bra)
                for (IndexType ket = 0; ket < 2; ++ket)
                {
                    const IndexType idx = (ket * 2 + bra) * R + r;
                    for (IndexType m = 0; m < sz; ++m)
                        Btensor2(m, ket, bra, r) = std::conj(Vmatrix(idx, m));
                }
        return removed;
    }

    // with Hastings' method the U matrix from the SVD is not needed, only V
#ifdef USE_FAST_SVD
    constexpr static IndexType blockSizeLimit = 16;
    TensorBondSVD SVD;
#endif
    constexpr static double krausCompletenessTolerance = 1E-10;
    Eigen::JacobiSVD<MatrixClass, Eigen::DecompositionOptions::ComputeThinV> jacobiSVD;
    bool keepNonzeroSingularValues = false;
    int threeQubitCutOrder = 0;
    detail::CutObserver cutObserver;
    bool applyingPostTruncationPatches = false;
    // Set while a normalized operator is applied: a truncation is then only recorded, see ApplyPostTruncationPatches.
    bool deferPostTruncationPatches = false;
    bool truncatedWhileDeferred = false;
};

} // namespace TensorNetworks
} // namespace QC
