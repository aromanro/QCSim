#pragma once

#include "MPSThreeSiteAuditTests.h"

namespace QC::MPSCompressionTests
{
using namespace TensorNetworkRegression;
using MPSThreeSiteAudit::ApplyDense;
using MPSThreeSiteAudit::Truncate;
using MPSThreeSiteAudit::Vector;
using TensorNetworks::MPSSimulator;

inline void CheckDisjointCuts()
{
    const Matrix identity = Matrix::Identity(4, 4);
    for (bool splitBranch : {false, true})
    {
        MPSSimulator mps(splitBranch ? 5 : 4);
        mps.SetMultithreading(false);
        mps.ApplyGate(Gates::RyGate<>(2. * std::asin(std::sqrt(splitBranch ? 0.4 : 0.2))), 0);
        for (int q = 1; q <= 3; ++q)
            mps.ApplyGate(Gates::CNOTGate<>(), q, q - 1);
        if (splitBranch)
        {
            // P(0) = P(20) = 0.3, P(15) = 0.4. The first cut removes 15,
            // which would still win the second cut with the original weights.
            mps.ApplyGate(Gates::PauliXGate<>(), 1);
            mps.ApplyGate(Gates::ControlledHadamardGate<>(), 2, 1);
            mps.ApplyGate(Gates::PauliXGate<>(), 1);
            mps.ApplyGate(Gates::CNOTGate<>(), 3, 2);
            mps.ApplyGate(Gates::CNOTGate<>(), 4, 3);
            mps.ApplyGate(Gates::CNOTGate<>(), 3, 2);
        }
        mps.setLimitBondDimension(1);
        mps.ApplyGate(Gate(identity, 0, 1));
        mps.ApplyGate(Gate(identity, 2, 3));
        // Inspect the raw contractions before any read that could normalize the chain.
        Close(mps.SquaredNorm(), 1., "Disjoint MPS cuts changed the contracted norm");
        Close(mps.getRegisterStorage().squaredNorm(), 1., "Disjoint MPS cuts changed the norm");
        if (splitBranch)
            Close(mps.getBasisStateProbability(15), 0., "Disjoint MPS cuts revived a discarded branch");
        else
            Close(mps.getBasisStateProbability(0), 1., "Disjoint MPS cuts rescaled the surviving branch");
    }
}

inline void CheckLongChain()
{
    TensorNetworks::MPSSimulatorImpl empty(1);
    empty.setState(std::make_shared<TensorNetworks::MPSSimulatorBaseState>());
    Close(empty.SquaredNorm(), 0., "Empty MPS snapshot has nonzero norm");

    // A diagnostic must reveal an off-norm tensor even if its cached spectrum
    // still describes the original state. It must leave the tensor untouched.
    TensorNetworks::MPSSimulatorImpl probe(2);
    auto state = std::static_pointer_cast<TensorNetworks::MPSSimulatorBaseState>(probe.getState());
    state->gammas[0](0, 0, 0) = 2.;
    probe.setState(state);
    Close(probe.SquaredNorm(), 4., "MPS norm diagnostic trusted the stored spectrum");
    Close(probe.getBasisStateAmplitude(0), 2., "MPS norm diagnostic changed a tensor");
    state->gammas[0](0, 0, 0) = 0.;
    probe.setState(state);
    Throws<std::domain_error>([&] { probe.ApplyGate(Gates::CNOTGate<>(), 1, 0); }, "MPS split accepted a zero state");

    TensorNetworks::MPSSimulatorImpl chain(512);
    chain.setLimitBondDimension(4);
    chain.SetMultithreading(false);
    const Gates::RyGate<> y(.735);
    const Gates::RzGate<> z(.261);
    const Gates::CNOTGate<> cx;
    for (int layer = 0; layer < 9; ++layer)
    {
        for (int q = 0; q < 512; ++q)
        {
            chain.ApplyGate(y, q);
            chain.ApplyGate(z, q);
        }
        for (int q = layer % 2; q + 1 < 512; q += 2)
            chain.ApplyGate(cx, q + 1, q);
        Close(chain.SquaredNorm(), 1., "MPS alternating layer lost normalization");
        Require(!chain.InGaugeMode(), "MPS norm diagnostic changed the evolution path");
    }
}

inline void CheckBulkCollapse()
{
    TensorNetworks::MPSSimulatorImpl batch(6);
    for (int q : {0, 3})
    {
        batch.ApplyGate(Gates::HadamardGate<>(), q);
        batch.ApplyGate(Gates::RyGate<>(1.3), q + 1);
        batch.ApplyGate(Gates::CNOTGate<>(), q + 2, q + 1);
        batch.ApplyGate(Gates::ControlledZGate<>(), q, q + 1);
    }
    // The first collapse can trigger the newly lowered cap. The second
    // measurement must then use the same path as an individual call.
    batch.setLimitBondDimension(1);
    batch.SetSeed(7);
    auto serial = batch;
    const auto bits = batch.MeasureQubits({0, 3, 5});
    for (int q : {0, 3, 5})
        Require(bits.at(q) == serial.MeasureQubit(q), "MPS batch collapse changed a measurement after a cut");
    Close(batch.getRegisterStorage(), serial.getRegisterStorage(), "MPS batch collapse changed the conditional state");
}

inline void CheckSaturatedCuts()
{
    // A zero threshold leaves every numerical direction for the cap to
    // select, but requires the direct SVD even on a saturated interior bond.
    TensorNetworks::MPSSimulatorImpl capped(12), reference(12);
    for (auto *chain : {&capped, &reference})
    {
        chain->SetMultithreading(false);
        chain->setLimitBondDimension(16);
    }
    reference.setLimitEntanglement(0.);
    for (int layer = 0; layer < 9; ++layer)
    {
        for (int q = 0; q < 11; ++q)
        {
            const Gate gate(Unitary(4, 931 + 11 * layer + q), q, q + 1);
            capped.ApplyGate(gate);
            reference.ApplyGate(gate);
        }
        Close(capped.SquaredNorm(), 1., "Saturated MPS sweep changed the norm");
        Close(capped.getRegisterStorage(), reference.getRegisterStorage(), "Capped MPS split disagrees with SVD");
    }
    // Re-splitting an already capped bond has no substantial tail to discard.
    const auto before = capped.getRegisterStorage();
    capped.ApplyGate(Gate(Matrix::Identity(4, 4), 5, 6));
    Close(capped.getRegisterStorage(), before, "A rank-deficient MPS split changed a saturated bond");

    // A cut on bond 4 followed by one on 6 can reuse the orthogonal columns
    // at the center. Check both against independent full-state Schmidt cuts.
    Vector state = before;
    for (int q : {4, 6})
    {
        const Matrix gate = Unitary(4, 1070 + q);
        capped.ApplyGate(Gate(gate, q, q + 1));
        state = Truncate(ApplyDense(state, gate, {q, q + 1}), q, 16, 0., false);
        Close(capped.getRegisterStorage(), state, "MPS transfer between saturated cuts changed the state");
    }
}

inline void CheckDistantCuts()
{
    // The reference moves the center on every jump, with a zero threshold
    // forcing the full SVD. Compare before any snapshot can repair the state.
    TensorNetworks::MPSSimulatorImpl jumping(24), reference(24);
    for (auto *chain : {&jumping, &reference})
    {
        chain->SetMultithreading(false);
        chain->setLimitBondDimension(16);
    }
    reference.setLimitEntanglement(0.);
    unsigned seed = 3911;
    const auto apply = [&](int bond) {
        const Gate gate(Unitary(4, seed++), bond, bond + 1);
        jumping.ApplyGate(gate);
        reference.ApplyGate(gate);
    };
    for (int layer = 0; layer < 6; ++layer)
        for (int q = 0; q < 23; ++q)
            apply(q);

    Close(jumping.GetProbability(12), reference.GetProbability(12), "MPS read before a distant jump disagrees");
    for (int q : {5, 17, 7, 18, 12, 4, 15, 14, 5})
    {
        apply(q);
        Close(jumping.SquaredNorm(), 1., "Distant MPS cut changed the contracted norm");
        Require(jumping.InGaugeMode(), "Distant MPS cuts did not reuse environments");
        for (int site : {0, q, q + 1, 23})
            Close(jumping.GetProbability(site), reference.GetProbability(site),
                  "Distant MPS cut disagrees with a full SVD");
    }
    jumping.setLimitEntanglement(1E-8);
    reference.setLimitEntanglement(1E-8);
    apply(16);
    Close(jumping.SquaredNorm(), 1., "MPS threshold after a jump changed the contracted norm");
    const auto saved = jumping.getState();
    jumping.setState(saved);
    apply(9);
    for (int q = 0; q < 24; ++q)
        Close(jumping.GetProbability(q), reference.GetProbability(q), "Snapshot after distant MPS cuts lost weights");
}

inline void CheckCappedCircuit()
{
    MPSSimulator mps(7);
    mps.SetMultithreading(false);
    for (int layer = 0; layer < 3; ++layer)
        for (int q = 0; q < 6; ++q)
            mps.ApplyGate(Gate(Unitary(4, 152 + layer * 6 + q), q, q + 1));

    // Recompute the Schmidt vectors from the complete state at every physical cut.
    Vector state = mps.getRegisterStorage();
    mps.setLimitBondDimension(3);
    const auto cut = [&](int bond) { state = Truncate(state, bond, 3, 0., false); };
    const auto check = [&](const char *message) {
        const Vector actual = mps.getRegisterStorage();
        Close(actual.squaredNorm(), 1., "Capped MPS circuit changed the norm");
        Close(actual, state, message);
    };
    for (int q : {1, 4, 1})
    {
        const Matrix gate = Unitary(4, 210 + q);
        mps.ApplyGate(Gate(gate, q, q + 1));
        state = ApplyDense(state, gate, {q, q + 1});
        cut(q);
        check("MPS pair cut used stale exterior weights");
    }

    mps.SaveState();
    auto restored = mps.Clone();
    restored->Clear();
    restored->RestoreStateDestructive();
    restored->Trim();
    mps.Trim();
    Close(restored->getRegisterStorage(), mps.getRegisterStorage(), "MPS snapshot lost the last certified bond");
    for (int q = 0; q < 6; ++q)
        cut(q);
    check("MPS Trim disagrees with sequential Schmidt cuts");

    const Matrix three = Unitary(8, 217);
    mps.ApplyGate(Gate(three, 4, 2, 3));
    state = ApplyDense(state, three, {4, 2, 3});
    cut(3);
    cut(2);
    check("MPS three-site update after Trim used stale weights");

    std::vector<Complex> phases(16);
    for (int i = 0; i < 16; ++i)
        phases[i] = std::polar(1., 0.11 * i * i);
    for (const Gate &gate :
         {Gate::Diagonal(phases, {1, 2, 3, 4}), Gate::MultiControlled(Gates::PauliXGate<>(), 1, {2, 3, 4})})
    {
        mps.ApplyGate(gate);
        state = ApplyDense(state, gate.getStructuredGate()->DenseMatrix<Matrix>(4), {1, 2, 3, 4});
        for (int q = 1; q < 4; ++q)
            cut(q);
        check("MPS wide gate used stale exterior weights");
    }

    // Meet at bond 3. Undo the physical permutation in the dense reference
    // without any additional cuts to compare the logical amplitudes.
    mps.SetMeetingPositionCallback([](const auto &) { return 3; });
    mps.ApplyGate(Gates::CNOTGate<>(), 0, 6);
    const Matrix swap = Gates::SwapGate<>().getRawOperatorMatrix();
    for (int q : {0, 1, 2, 5, 4})
    {
        state = ApplyDense(state, swap, {q, q + 1});
        cut(q);
    }
    state = ApplyDense(state, Gates::CNOTGate<>().getRawOperatorMatrix(), {3, 4});
    cut(3);
    for (int q : {4, 5, 2, 1, 0})
        state = ApplyDense(state, swap, {q, q + 1});
    check("MPS routed gate disagrees with compressed physical swaps");
}

inline bool Run()
{
    try
    {
        CheckDisjointCuts();
        CheckCappedCircuit();
        CheckLongChain();
        CheckBulkCollapse();
        CheckSaturatedCuts();
        CheckDistantCuts();
        return true;
    }
    catch (const std::exception &error)
    {
        std::cerr << "MPS sequential compression: " << error.what() << '\n';
        return false;
    }
}
} // namespace QC::MPSCompressionTests
