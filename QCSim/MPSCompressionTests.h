#pragma once

#include "MPSThreeSiteAuditTests.h"

namespace QC::MPSCompressionTests
{
using namespace TensorNetworkRegression;
using MPSThreeSiteAudit::ApplyDense;
using MPSThreeSiteAudit::Truncate;
using MPSThreeSiteAudit::Vector;
using TensorNetworks::MPSSimulator;

inline void CheckWeakDirections()
{
    // A weak row can be almost parallel to the dominant one. Resolve
    // its small rotation, then amplify the difference into a population.
    {
        MPSSimulator rotated(2);
        const double w = std::ldexp(1., -65), angle = std::ldexp(1., -28);
        rotated.ApplyGate(Gates::RyGate<>(2. * std::atan(w)), 0);
        rotated.ApplyGate(Gates::HadamardGate<>(), 1);
        rotated.ApplyGate(Gates::ControlledRyGate<>(angle), 1, 0);
        Require(rotated.getMaxBondDimension() == 2, "A resolved weak rotation was discarded");
        Matrix attenuate = Matrix::Identity(2, 2);
        attenuate(0, 0) = w;
        rotated.ApplyKrausOperator({attenuate}, .5, 0);
        rotated.ApplyGate(Gates::HadamardGate<>(), 1);
        attenuate(0, 0) = angle / 4.;
        rotated.ApplyKrausOperator({attenuate}, .5, 1);
        Vector expected(4);
        expected << 1., 1., 0., -2.;
        Require((rotated.getRegisterStorage() - expected.normalized()).norm() < 2E-6,
                "Amplifying a weak rotation did not recover its phase and amplitude");
    }
    constexpr double a = 1E-17;
    const auto prepare = [=](MPSSimulator &sim) {
        sim.ApplyGate(Gates::RyGate<>(2. * std::atan(a)), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    };
    const auto check = [=](const MPSSimulator &sim) {
        // Inspect the raw amplitude. An absolute tolerance would accept zero.
        const auto relative = sim.getBasisStateAmplitude(3) / a;
        Require(std::abs(relative - 1.) < 1E-12, "MPS lost a computed nonzero singular value");
    };
    MPSSimulator sim(2);
    Require(!sim.getKeepNonzeroSingularValues(), "MPS numerical rank should remain the default");
    prepare(sim);
    check(sim); // The two occupied entries have disjoint rows and columns.
    sim.Clear();
    sim.setKeepNonzeroSingularValues(true);
    prepare(sim);
    check(sim);
    sim.setLimitBondDimension(1);
    sim.RepairGauge();
    check(sim);
    auto clone = sim.Clone();
    Require(clone->getKeepNonzeroSingularValues(), "MPS clone forgot its rank policy");
    clone->Trim();
    Require(clone->getMaxBondDimension() == 1, "MPS nonzero rank mode ignored an explicit cap");
    sim.dontLimitBondDimension();
    Throws<std::domain_error>([&] { sim.ApplyKrausOperator({Matrix::Zero(2, 2)}, .5, 0); },
                              "An MPS accepted a null channel");
    check(sim);
    Matrix project = Matrix::Zero(2, 2);
    project(1, 1) = 1.;
    sim.ApplyKrausOperator({project}, .5, 0);
    Close(sim.getBasisStateProbability(3), 1., "MPS failed to select the weak branch");

    // A diagonal map with a computed second direction must not be rounded to
    // a rank-one projector before the opt-in solver sees the tensor.
    sim.Clear();
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    Matrix filter = Matrix::Identity(2, 2);
    filter(1, 1) = a;
    sim.ApplyKrausOperator({filter}, .5, 0);
    check(sim);
}

inline void CheckGaugeSupport()
{
    // Both rows and columns are large after the Hadamards. Numerical
    // compression could mistake the |--> component for roundoff.
    for (bool positive : {false, true})
    {
        MPSSimulator sim(2);
        sim.setKeepNonzeroSingularValues(true);
        sim.ApplyGate(Gates::RyGate<>(4.E-16), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        for (int q : {0, 1})
            sim.ApplyGate(Gates::HadamardGate<>(), q);
        sim.setKeepNonzeroSingularValues(positive);
        sim.setLimitBondDimension(1);
        sim.setLimitEntanglement(.1);
        int cuts = 0;
        sim.setCutObserver([&](const auto &) { ++cuts; });
        sim.RepairGauge();
        const auto v = sim.getRegisterStorage();
        const auto weak = ((v(0) - v(1)) + (v(3) - v(2))) * .5;
        Require(weak.real() > 0. && sim.getMaxBondDimension() == 2 && cuts == 0,
                "Gauge repair removed the weak MPS direction or reported a cut");
        Require(sim.getKeepNonzeroSingularValues() == positive, "Gauge repair changed the rank policy");
        sim.Trim();
        Require(sim.getMaxBondDimension() == 1 && cuts == 1, "An explicit MPS trim failed after repair");
    }
}

inline void CheckDisjointCuts()
{
    const Matrix identity = Matrix::Identity(4, 4);
    for (bool splitBranch : {false, true})
    {
        // A physical identity explicitly re-splits its bond. The mapped
        // simulator can apply a logical identity without any compression.
        TensorNetworks::MPSSimulatorImpl mps(splitBranch ? 5 : 4);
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
    // Neither individual nor batch projection may apply the newly lowered cap.
    batch.setLimitBondDimension(1);
    batch.SetSeed(7);
    auto serial = batch;
    const auto bits = batch.MeasureQubits({0, 3, 5});
    for (int q : {0, 3, 5})
        Require(bits.at(q) == serial.MeasureQubit(q), "MPS batch collapse changed a measurement with a lowered cap");
    Close(batch.getRegisterStorage(), serial.getRegisterStorage(), "MPS batch collapse changed the conditional state");
    Close(batch.GetProbability(1, false), std::pow(std::sin(.65), 2), "MPS batch collapse compressed another bond");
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

inline void CheckRectangularFilter()
{
    // The extra copy makes the filtered exterior 4 by 2. Test either
    // orientation and check the actual amplitudes before amplification.
    for (bool positive : {false, true})
        for (int witness : {1, 2})
            for (int exponent : {44, 52})
            {
                const int target = 3 - witness, copy = witness == 1 ? 0 : 3, other = 3 - copy;
                MPSSimulator sim(4);
                sim.setKeepNonzeroSingularValues(positive);
                sim.ApplyGate(Gates::HadamardGate<>(), witness);
                sim.ApplyGate(Gates::CNOTGate<>(), target, witness);
                sim.ApplyGate(Gates::HadamardGate<>(), witness);
                sim.ApplyGate(Gates::HadamardGate<>(), target);
                sim.ApplyGate(Gates::CNOTGate<>(), copy, witness);
                sim.ApplyGate(Gates::HadamardGate<>(), other);
                const double eta = std::ldexp(1., -exponent), draw = eta * eta;
                Matrix attenuate = Matrix::Identity(2, 2);
                attenuate(0, 0) = eta;
                sim.ApplyKrausOperator({attenuate}, .2, witness);
                const Vector before = sim.getRegisterStorage();
                const double weight = std::norm(before[0]) + std::norm(before[Eigen::Index{1} << other]);
                Close(weight / draw, 1., "Rectangular filter lost the weak input");
                Close(sim.GetProbability(target) / weight, 1., "Rectangular marginal disagrees with the stored state");

                // A dark output inside a sector is still dark. A failed
                // attempt must not consume the weak input or change its gauge.
                Matrix dark = Matrix::Zero(4, 4);
                dark(0, 0) = 1.;
                dark(0, 2) = -std::nextafter(1., 0.);
                bool refused = false;
                try
                {
                    sim.ApplyKrausOperator({dark}, .2, target, other);
                }
                catch (const std::domain_error &)
                {
                    refused = true;
                }
                Require(refused, "A cancellation residual became a rectangular branch");
                Close(sim.getRegisterStorage(), before, "A rejected rectangular branch changed the input");

                Matrix k = Matrix::Identity(4, 4), c = Matrix::Zero(4, 4);
                k(1, 1) = eta;
                k(3, 3) = -eta;
                c(1, 1) = c(3, 3) = std::sqrt(1. - draw);
                const Vector expected = ApplyDense(before, k, {target, other}).normalized();
                Require(sim.ApplyKrausOperator({k, c}, draw, target, other) == 0,
                        "A rectangular exterior changed the weak draw");
                Close(sim.getRegisterStorage(), expected, "A rectangular exterior changed the conditional state");
            }

    // The target pair is entangled. With a tilted copy the two
    // exterior states also overlap. Compare with the stored input
    // immediately before postselection, including preparation error.
    for (bool positive : {false, true})
        for (int witness : {1, 2})
            for (double angle : {0., .7})
                for (bool pair : {false, true})
                {
                    const int target = 3 - witness, copy = witness == 1 ? 0 : 3, other = 3 - copy;
                    MPSSimulator sim(4);
                    sim.setKeepNonzeroSingularValues(positive);
                    sim.ApplyGate(Gates::HadamardGate<>(), witness);
                    sim.ApplyGate(Gates::CNOTGate<>(), target, witness);
                    sim.ApplyGate(Gates::HadamardGate<>(), witness);
                    sim.ApplyGate(Gates::HadamardGate<>(), target);
                    if (angle)
                        sim.ApplyGate(Gates::RyGate<>(angle), copy);
                    sim.ApplyGate(Gates::CNOTGate<>(), copy, witness);
                    sim.ApplyGate(Gates::HadamardGate<>(), other);
                    sim.ApplyGate(Gates::ControlledZGate<>(), target, other);
                    const double eta = 0x1p-52, draw = eta * eta;
                    Matrix damp = Matrix::Identity(2, 2);
                    const int steps = positive ? 52 : 1;
                    damp(0, 0) = steps == 1 ? eta : .5;
                    for (int step = 0; step < steps; ++step)
                        sim.ApplyKrausOperator({damp}, .2, witness);
                    const Vector input = sim.getRegisterStorage();
                    double population = 0.;
                    for (int i = 0; i < 16; ++i)
                        if (!(i & (1 << target)))
                            population += std::norm(input[i]);
                    Close(sim.GetProbability(target) / population, 1., "Inconsistent weak marginal");
                    const int d = pair ? 4 : 2;
                    Matrix k = Matrix::Identity(d, d), c = Matrix::Zero(d, d);
                    for (int i = 1; i < d; i += 2)
                    {
                        k(i, i) = Complex(0, i == 1 ? eta : -eta);
                        c(i, i) = std::sqrt(1. - draw);
                    }
                    std::vector<int> sites{target};
                    if (pair)
                        sites.push_back(other);
                    const Vector expected = ApplyDense(input, k, sites).normalized();
                    const auto selected = pair ? sim.ApplyKrausOperator({k, c}, draw, target, other)
                                               : sim.ApplyKrausOperator({k, c}, draw, target);
                    Require(selected == 0, "Inconsistent weak branch choice");
                    Close(sim.getRegisterStorage(), expected, "Inconsistent weak conditional amplitudes");
                }
}

inline void CheckLogicalPermutations()
{
    // Exchanging sites to apply local factors would cut through three
    // independent Bell pairs even though the state fits this fixed cap.
    for (bool seeded : {false, true})
    {
        MPSSimulator chain(6);
        chain.setLimitBondDimension(2);
        for (int q : {0, 2, 4})
        {
            chain.ApplyGate(Gates::HadamardGate<>(), q);
            chain.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        }
        Matrix product = Matrix::Zero(4, 4);
        for (int j = 0; j < 4; ++j)
            product(j ^ 3, j) = (j & 2) ? Complex(0, 1) : Complex(1, 0);
        const auto initial = chain.getRegisterStorage();
        const auto placement = chain.getQubitsMap();
        int cuts = 0;
        chain.setCutObserver([&](const auto &) { ++cuts; });
        const Matrix identity = Matrix::Identity(4, 4);
        const std::vector<Matrix> ops{Matrix::Zero(4, 4), .6 * identity, Complex(0, -.8) * product};
        const auto chosen =
            seeded ? chain.ApplyKrausOperatorSeeded(ops, 5, 0) : chain.ApplyKrausOperator(ops, .55, 5, 0);
        Require(chosen == 2 || (seeded && chosen == 1), "Product trajectory chose the wrong index");
        const Vector expected = chosen == 1 ? initial : ApplyDense(initial, Complex(0, -1) * product, {5, 0});
        Close(chain.getRegisterStorage(), expected, "Product trajectory lost its phase or wire order");
        chain.ApplyKrausOperator({product}, 0., 5, 0);
        Close(chain.getRegisterStorage(), ApplyDense(expected, product, {5, 0}), "Singleton product used a split");
        Require(!cuts && chain.getQubitsMap() == placement, "Product trajectory routed logical wires");
    }

    // A scaled product is still local. Routing it through the middle
    // Bell pair would truncate a state that fits the original ordering.
    for (int n : {2, 3})
    {
        MPSSimulator chain(6);
        chain.setLimitBondDimension(2);
        for (int q : {0, 2, 4})
        {
            chain.ApplyGate(Gates::HadamardGate<>(), q);
            chain.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        }
        std::vector<int> sites{0, 5, 3};
        sites.resize(n);
        const auto placement = chain.getQubitsMap();
        int cuts = 0;
        chain.setCutObserver([&](const auto &) { ++cuts; });
        const int d = 1 << n;
        Matrix unit = Matrix::Zero(d, d);
        for (int j = 0; j < d; ++j)
            unit(j ^ (d - 1), j) = Complex(0, -1);
        for (const double gain : {.5, 0x1p-600, 0x1p600})
        {
            const auto expected = ApplyDense(chain.getRegisterStorage(), unit, sites);
            chain.ApplyGate(Gate(gain * unit, 0, 5, 3));
            Close(chain.getRegisterStorage(), expected, "A scaled product changed the conditional state");
            Require(!cuts && chain.getQubitsMap() == placement, "Scaled product routed logical wires");
        }
    }

    // Both cyclic shifts, padded single-site gates and full tensor products
    // should preserve old entanglement even when the new cap is lower.
    for (int kind = 0; kind < 4; ++kind)
    {
        MPSSimulator chain(4);
        chain.ApplyGate(Gates::HadamardGate<>(), 0);
        chain.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        chain.setLimitBondDimension(1);
        Matrix op = Matrix::Zero(8, 8);
        for (int i = 0; i < 8; ++i)
        {
            const int j = kind == 0   ? ((i << 1) & 7) | (i >> 2)
                          : kind == 1 ? (i >> 1) | ((i & 1) << 2)
                                      : i ^ (kind == 2 ? 2 : 7);
            op(j, i) = Complex(0., 1.);
        }
        const auto expected = ApplyDense(chain.getRegisterStorage(), op, {3, 0, 1});
        int cuts = 0, updates = 0;
        chain.setCutObserver([&](const auto &) { ++cuts; });
        chain.SetBondDimensionSummaryCallback([&](auto) { ++updates; });
        chain.ApplyGate(Gate(op, 3, 0, 1));
        Close(chain.getRegisterStorage(), expected, "Logical factorization changed the phase or wire order");
        Require(!cuts && updates == 1 && chain.getMaxBondDimension() == 2, "Unnecessary cut or notification");
    }

    for (bool positive : {false, true})
        for (bool entangling : {false, true})
        {
            MPSSimulator sim(4);
            sim.setKeepNonzeroSingularValues(positive);
            sim.ApplyGate(Gates::HadamardGate<>(), 0);
            sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
            sim.ApplyGate(Gates::HadamardGate<>(), 0);
            sim.ApplyGate(Gates::HadamardGate<>(), 1);
            sim.ApplyGate(Gates::HadamardGate<>(), 2);
            const double eta = std::ldexp(1., -44);
            Matrix a = Matrix::Identity(2, 2);
            a(0, 0) = eta;
            sim.ApplyKrausOperator({a}, .2, 0);
            Matrix k = Matrix::Identity(4, 4), c = Matrix::Zero(4, 4);
            k(1, 1) = eta;
            k(3, 3) = entangling ? -eta : eta;
            c(1, 1) = c(3, 3) = std::sqrt(1. - eta * eta);
            // The first branch has mass 2 eta^2 / (1 + eta^2).
            Require(sim.ApplyKrausOperator({k, c}, eta * eta, 1, 2) == 0, "Weak pair selected the wrong trajectory");
            Vector target = Vector::Zero(16);
            target[0] = target[3] = target[4] = .5;
            target[7] = entangling ? -.5 : .5;
            Close(sim.getRegisterStorage(), target, "Weak pair lost its conditional state");
        }

    const Matrix id = Matrix::Identity(4, 4), triple = Matrix::Identity(8, 8);
    const Matrix swap = Gates::SwapGate<>().getRawOperatorMatrix(), zero = Matrix::Zero(4, 4);
    const Complex phase(0., 1.);
    for (int other : {1, 4})
    {
        MPSSimulator sim(5);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        sim.setLimitBondDimension(1);
        const auto initial = sim.getRegisterStorage();
        const auto exchanged = ApplyDense(initial, swap, {0, other});
        const auto bonds = sim.getBondDimensions(), positions = sim.getQubitsMap();
        int cuts = 0, routes = 0, updates = 0;
        sim.setCutObserver([&](const auto &) { ++cuts; });
        sim.SetMeetingPositionCallback([&](const auto &) {
            ++routes;
            return 0;
        });
        sim.SetBondDimensionCallback([&](const auto &) { ++updates; });
        sim.ApplyGate(Gate(id, 0, other));
        sim.ApplyGate(Gate(triple, 0, other, 2));
        Require(sim.ApplyKrausOperator({id}, .7, 0, other) == 0 &&
                    sim.ApplyKrausOperator({.6 * id, .8 * id}, .7, 0, other) == 1,
                "Identity trajectory selected the wrong index");
        Close(sim.getRegisterStorage(), initial, "An identity applied the lowered bond cap");
        sim.ApplyGate(Gate(Matrix(-phase * swap), 0, other));
        Close(sim.getRegisterStorage(), Matrix(-phase * exchanged), "A scalar SWAP lost its phase or placement");
        sim.ApplyGate(Gates::SwapGate<>(), 0, other);
        sim.ApplyGate(Gate(Matrix(phase * std::ldexp(1., -700) * triple), 0, other, 2));
        Close(sim.getRegisterStorage(), initial, "A scaled three-site identity lost its phase");
        Require(sim.ApplyKrausOperator({zero, .6 * swap, .8 * phase * swap}, .7, 0, other) == 2,
                "SWAP trajectory selected the wrong phase");
        Close(sim.getRegisterStorage(), Matrix(phase * exchanged), "The sampled SWAP was not applied");
        Require(sim.ApplyKrausOperator({id, -phase * swap}, .5, other, 0) == 1,
                "A mixed permutation trajectory mishandled the exact boundary");
        Close(sim.getRegisterStorage(), initial, "Mixed permutations changed the normalized vector");
        Require(sim.ApplyKrausOperator({zero, std::ldexp(1., -900) * id, std::ldexp(1., 900) * swap}, 0., 0, other) ==
                    1,
                "A zero draw skipped a tiny positive coefficient");
        Throws<std::domain_error>([&] { sim.ApplyKrausOperator({zero, zero}, .4, 0, other); },
                                  "All-zero scalar channel was accepted");
        Throws<std::domain_error>([&] { sim.ApplyGate(Gate(zero, 0, other)); }, "Zero scalar gate was accepted");
        Matrix invalid = id;
        invalid(2, 1) = std::numeric_limits<double>::quiet_NaN();
        Throws<std::invalid_argument>([&] { sim.ApplyKrausOperator({id, invalid}, 0., 0, other); },
                                      "An invalid later operator escaped validation");
        Require(sim.getQubitsMap() == positions && sim.getBondDimensions() == bonds && !cuts && !routes && updates == 9,
                "A scalar permutation routed, cut or misreported an update");
    }

    // Test all positions of the spectator, in a nontrivial argument order.
    const int sites[] = {4, 0, 2};
    for (int a = 0; a < 2; ++a)
        for (int b = a + 1; b < 3; ++b)
        {
            MPSSimulator chain(5);
            chain.ApplyGate(Gates::HadamardGate<>(), 0);
            chain.ApplyGate(Gates::CNOTGate<>(), 1, 0);
            chain.ApplyGate(Gates::PauliXGate<>(), 4);
            chain.setLimitBondDimension(1);
            const auto before = chain.getRegisterStorage();
            const auto expected = ApplyDense(before, swap, {sites[a], sites[b]});
            auto positions = chain.getQubitsMap();
            std::swap(positions[sites[a]], positions[sites[b]]);
            Matrix op = Matrix::Zero(8, 8);
            for (int j = 0; j < 8; ++j)
            {
                const int different = ((j >> a) ^ (j >> b)) & 1;
                op(j ^ (different << a) ^ (different << b), j) = .5 * phase;
            }
            chain.ApplyGate(Gate(op, sites[0], sites[1], sites[2]));
            Close(chain.getRegisterStorage(), Matrix(phase * expected), "Three-site SWAP lost a phase or spectator");
            Require(chain.getQubitsMap() == positions && chain.getMaxBondDimension() == 2,
                    "Unconditional three-site SWAP changed the wrong labels or spent a cut");
        }

    MPSSimulator sim(4);
    sim.SetSeed(412);
    auto reference = sim.CloneWithRandomState();
    Throws<std::domain_error>([&] { sim.ApplyKrausOperatorSeeded({zero}, 0, 3); },
                              "A zero seeded trajectory was accepted");
    const Matrix local = Matrix::Identity(2, 2);
    for (int i = 0; i < 32; ++i)
        Require(sim.ApplyKrausOperatorSeeded({id, id}, 0, 3) == reference->ApplyKrausOperatorSeeded({local, local}, 0),
                "A seeded identity did not consume exactly one draw");

    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    sim.setStageIndependentGates(true);
    sim.setLimitBondDimension(1);
    const Vector before = sim.getRegisterStorage();
    sim.ApplyGates({Gate(id, 0, 1), Gate(Gates::ControlledZGate<>().getRawOperatorMatrix(), 2, 3)});
    Close(sim.getRegisterStorage(), before, "Staging spent a projection on an identity");
    Matrix almostIdentity = id;
    almostIdentity(3, 0) = 1E-14;
    MPSSimulator weak(2);
    weak.ApplyGate(Gate(almostIdentity, 0, 1));
    Require(std::abs(weak.getRegisterStorage()[3] - 1E-14) < 1E-20, "Near-identity was treated as exact");
}

inline void CheckStagedPairs()
{
    const Matrix phase = Gates::ControlledZGate<>().getRawOperatorMatrix();
    for (bool cap : {false, true})
    {
        MPSSimulator sim(8);
        sim.SetInitialQubitsMap({7, 6, 5, 4, 3, 2, 1, 0});
        sim.ApplyGate(Gates::RyGate<>(.9), 7);
        for (int q = 6; q >= 0; --q)
            sim.ApplyGate(Gates::CNOTGate<>(), q, q + 1);
        if (cap)
            sim.setLimitBondDimension(1);
        auto serial = sim.Clone();
        sim.setStageIndependentGates(true);
        const std::vector<Gate> gates{Gate(phase, 7, 6), Gate(phase, 3, 2), Gate(Unitary(4, 154), 4, 5),
                                      Gate(Unitary(4, 155), 0, 1), Gate(Unitary(4, 156), 0, 2)};
        sim.ApplyGates(gates);
        for (const auto &gate : gates)
            serial->ApplyGate(gate);
        Close(sim.getRegisterStorage(), serial->getRegisterStorage(), "MPS batch used stale exterior metrics");
        Close(sim.SquaredNorm(), 1., "Staged MPS split lost normalization");
        Require(sim.getQubitsMap() == serial->getQubitsMap(), "MPS staging changed routing");
    }
}

inline void CheckCappedWeakTail()
{
    // Swapping the inner halves of two Bell pairs makes the four filter
    // coefficients the Schmidt spectrum up to a common factor. The smallest
    // is below the global rank threshold but has an independent physical row.
    Matrix filter = Matrix::Zero(4, 4);
    filter(0, 0) = 1.;
    filter(1, 2) = filter(2, 1) = 0x1p-46;
    filter(3, 3) = 0x1p-52;
    // The two middle weights sum to 2^-91. Adding the last weight
    // (2^-104) crosses this budget, so a second direction must survive.
    constexpr double budget = 0x1p-91 + 0x1p-105;
    for (bool observe : {false, true})
        for (double cutoff : {0., budget})
        {
            MPSSimulator sim(4);
            for (int q : {0, 2})
            {
                sim.ApplyGate(Gates::HadamardGate<>(), q);
                sim.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
            }
            sim.setLimitBondDimension(2);
            sim.setLimitEntanglement(cutoff);
            std::vector<TensorNetworks::TensorCut> cuts;
            if (observe)
                sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
            sim.ApplyKrausOperator({filter}, .25, 1, 2);
            Require(sim.getBondDimensions()[1] == 2, "MPS discarded a supported weight before applying the cap");
            if (observe)
                Require(cuts.size() == 1 && cuts[0].numericalRank == 4 && cuts[0].retainedRank == 2 &&
                            cuts[0].discardedWeight < budget,
                        "MPS cap changed the supported rank or discarded weight");
        }
}

inline void CheckNumericalTailBudget()
{
    // On the inner halves of two Bell pairs this filter gives a Schmidt
    // matrix with blocks 1, a and [[a+b,a-b],[a-b,a+b]]/2. The b mode
    // has no weak row or column by which to detect independent support.
    constexpr double a = 0x1p-44, b = 0x1p-52;
    constexpr double budget = 2 * a * a + .5 * b * b;
    Matrix filter = Matrix::Zero(4, 4);
    filter(0, 0) = 1.;
    filter(2, 1) = a;
    filter(1, 2) = filter(3, 3) = (a + b) * .5;
    filter(1, 3) = filter(3, 2) = (a - b) * .5;
    Matrix tie = Matrix::Zero(4, 4);
    tie(0, 0) = 1.;
    tie(2, 1) = .5;
    for (bool positive : {false, true})
        for (int cap : {2, 3, 4})
        {
            const auto check = [&](const Matrix &op, double cutoff, int rank, int retained) {
                MPSSimulator sim(4);
                for (int q : {0, 2})
                {
                    sim.ApplyGate(Gates::HadamardGate<>(), q);
                    sim.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
                }
                sim.setKeepNonzeroSingularValues(positive);
                sim.setLimitBondDimension(cap);
                sim.setLimitEntanglement(cutoff);
                std::vector<TensorNetworks::TensorCut> cuts;
                sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
                sim.ApplyKrausOperator({op}, .25, 1, 2);
                Require(cuts.size() == 1 && cuts[0].numericalRank == rank && cuts[0].retainedRank == retained &&
                            sim.getBondDimensions()[1] == retained,
                        "MPS numerical tail changed the discarded-weight decision");
            };
            const int rank = positive ? 4 : 3;
            check(filter, budget, rank, 2);
            check(filter, .5 * b * b, rank, std::min(rank, cap));
            check(tie, .2, 2, 2);
            check(tie, std::nextafter(.2, 1.), 2, 1);
        }
}

inline void CheckCutObserver()
{
    MPSSimulator sim(2);
    sim.setLimitBondDimension(1);
    sim.ApplyGate(Gates::RyGate<>(2. * std::atan(.5)), 0);
    std::vector<TensorNetworks::TensorCut> cuts;
    sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
    auto clone = sim.Clone();
    clone->ApplyGate(Gates::CNOTGate<>(), 1, 0);
    Require(cuts.size() == 1 && cuts[0].bond == 0 && cuts[0].numericalRank == 2 && cuts[0].retainedRank == 1,
            "MPS observer omitted a capped split");
    Close(cuts[0].discardedWeight, .2, "MPS discarded weight diagnostic");
    Close(cuts[0].firstOmitted, .5, "MPS first omitted direction diagnostic");
    clone->RepairGauge();
    Require(cuts.size() == 1, "MPS gauge repair reported a user cut");
    sim.dontLimitBondDimension();
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    Require(cuts.size() == 2 && cuts[1].retainedRank == 2 && cuts[1].firstOmitted == 0. && cuts[1].gap == 0.,
            "A full-rank split reported a gap to a nonexistent value");
    Require(sim.getUseGramSplit(), "MPS guarded solver default changed");
    sim.setUseGramSplit(false);
    Require(!sim.Clone()->getUseGramSplit(), "MPS clone lost the direct solver selection");
}

inline void CheckRoutedObserverAssignment()
{
    using TensorNetworks::detail::CutObserver;
    using TensorNetworks::detail::RoutedCuts;
    std::vector<Eigen::Index> seen;
    CutObserver source, destination;
    source.callback = [&](const auto &cut) { seen.push_back(cut.bond); };
    const auto emit = [](const CutObserver &observer, Eigen::Index bond) {
        TensorNetworks::TensorCut cut{};
        cut.bond = bond;
        cut.retainedRank = 1;
        observer(cut);
    };
    {
        RoutedCuts active(source);
        destination = source;
        emit(destination, 1);
        emit(CutObserver(source), 2);
        emit(source, 3);
    }
    Require(seen == std::vector<Eigen::Index>{1, 2}, "Copy shared the source's tentative route");
    for (bool commit : {false, true})
    {
        RoutedCuts outer(destination);
        emit(destination, 4);
        {
            RoutedCuts inner(destination);
            destination = source;
            emit(destination, 5);
            inner.Commit();
        }
        emit(destination, 6);
        Require(seen.size() == 2, "Assignment published tentative cuts before outer commit");
        if (commit)
            outer.Commit();
    }
    emit(destination, 7);
    Require(seen == std::vector<Eigen::Index>{1, 2, 4, 5, 6, 7}, "Observer lost rollback or commit order");
}

inline void CheckMeetingPolicy()
{
    MPSSimulator sim(6);
    sim.ApplyGate(Gates::HadamardGate<>(), 4);
    sim.ApplyGate(Gates::CNOTGate<>(), 5, 4);
    Require(!sim.GetUseBondCostRouting(), "The MPS default routing policy changed");
    Require(sim.GetPairRoutingMode() == 0 && sim.SetPairRoutingMode(2) && !sim.SetPairRoutingMode(-1) &&
                !sim.SetPairRoutingMode(3) && sim.Clone()->GetPairRoutingMode() == 2,
            "The MPS cap-aware routing policy was not preserved");
    {
        MPSSimulator chain(6);
        for (int q = 0; q < 6; ++q)
            chain.ApplyGate(Gates::RyGate<>(.75 + .119 * q), q);
        for (int q = 0; q < 5; ++q)
            chain.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        Require(chain.SetPairRoutingMode(2) && chain.SetPairRoutingLookahead(0, 4) &&
                    !chain.SetPairRoutingLookahead(1, 1) && !chain.SetPairRoutingLookahead(-1, 0) &&
                    !chain.SetPairRoutingLookahead(0, 6),
                "Invalid MPS lookahead was accepted");
        auto planned = chain.Clone();
        Require(chain.SetPairRoutingLookahead(-1, -1), "Could not clear the MPS lookahead");
        auto batch = chain.Clone();
        using Gate = Gates::AppliedGate<>;
        batch->ApplyGates(
            {Gate(Gates::CNOTGate<>(), 0, 5), Gate(Gates::RyGate<>(0.), 2), Gate(Gates::CNOTGate<>(), 0, 4)});
        planned->ApplyGate(Gates::CNOTGate<>(), 0, 5);
        chain.ApplyGate(Gates::CNOTGate<>(), 0, 5);
        Require(planned->getQubitsMap()[0] == 4 && planned->getQubitsMap()[4] == 3 && chain.getQubitsMap()[0] == 0,
                "MPS routing did not place the following pair together");
        planned->SetPairRoutingLookahead(-1, -1);
        planned->ApplyGate(Gates::CNOTGate<>(), 0, 4);
        chain.ApplyGate(Gates::CNOTGate<>(), 0, 4);
        Require(batch->getQubitsMap() == planned->getQubitsMap(), "Batch missed the next MPS pair");
        Close(batch->getRegisterStorage(), planned->getRegisterStorage(), "Batch changed the planned MPS state");
        Close(planned->getRegisterStorage(), chain.getRegisterStorage(), "Lookahead changed an exact MPS state");
    }
    // The usual minimum-cost choice meets at 2. At 3 all swaps and
    // the final gate provably fit, using only the two exterior ranks.
    const int ranks[] = {2, 4, 2, 1, 1, 2, 1};
    const auto bond = [&](int i) -> double { return i < 0 || i >= 7 ? 1 : ranks[i]; };
    Require(TensorNetworks::detail::EstimateMeetingPosition(bond, 2, 7, 2, 4) == 3 &&
                TensorNetworks::detail::EstimateMeetingPosition(bond, 2, 7, 2, 2) == 2,
            "The MPS cost policy failed to prefer a route that fits or fall back when none fits");
    sim.SetUseBondCostRouting(false);
    auto smallest = sim.Clone();
    Require(!smallest->GetUseBondCostRouting(), "A MPS clone lost the routing policy");
    smallest->ApplyGate(Gates::CNOTGate<>(), 0, 5);
    Require(smallest->getQubitsMap()[5] == 1, "The leftmost minimum bond was skipped");
    sim.SetMeetingPositionCallback([](const auto &) { return 2; });
    sim.ApplyGate(Gates::CNOTGate<>(), 0, 5);
    Require(sim.getQubitsMap()[5] == 3, "The MPS routing policy overrode the callback");

    Close(smallest->getRegisterStorage(), sim.getRegisterStorage(),
          "Changing the MPS route altered the exact logical state");
}

inline bool Run()
{
    try
    {
        CheckDisjointCuts();
        CheckWeakDirections();
        CheckGaugeSupport();
        CheckRectangularFilter();
        CheckCappedWeakTail();
        CheckNumericalTailBudget();
        CheckCutObserver();
        CheckRoutedObserverAssignment();
        CheckLogicalPermutations();
        CheckStagedPairs();
        CheckMeetingPolicy();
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
