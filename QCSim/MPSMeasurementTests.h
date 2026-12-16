#pragma once

#include "MPSSimulator.h"
#include "TensorNetworkRegressionTests.h"

namespace QC::MPSMeasurementTests
{
using namespace TensorNetworkRegression;
using Simulator = TensorNetworks::MPSSimulatorImpl;
using Mode = Simulator::TruncationMode;

inline void CheckCheckpointProjection()
{
    for (bool persistent : {false, true})
        for (bool capped : {false, true})
        {
            TensorNetworks::MPSSimulator sim(3);
            sim.ApplyGate(Gates::HadamardGate<>(), 0);
            sim.ApplyGate(Gates::RyGate<>(1.3), 1);
            sim.ApplyGate(Gates::CNOTGate<>(), 2, 1);
            sim.ApplyGate(Gates::ControlledZGate<>(), 0, 1);
            if (persistent)
                sim.ApplyKrausOperator({Matrix::Identity(2, 2)}, .5, 0);
            if (capped)
                sim.setLimitBondDimension(1);
            else
                sim.setLimitEntanglement(.4);
            auto direct = sim.Clone();
            sim.SetSeed(5);
            direct->SetSeed(5);
            sim.SaveState();
            const bool bit = direct->MeasureQubit(0);
            Require(sim.MeasureQubit(0) == bit, "An MPS checkpoint changed a measurement");
            const double expected = std::pow(std::sin(.65), 2);
            Close(sim.GetProbability(1, false), expected, "MPS projection after save compressed an untouched bond");
            Close(direct->GetProbability(1, false), expected, "MPS projection compressed an untouched bond");
            Close(sim.getRegisterStorage(), direct->getRegisterStorage(), "MPS checkpoint changed a projection");
            auto copy = sim.Clone();
            copy->RestoreStateDestructive();
            copy->SetSeed(5);
            Require(copy->MeasureQubit(0) == bit, "MPS restored trajectory changed a seeded draw");
            Close(copy->getRegisterStorage(), sim.getRegisterStorage(), "MPS restored trajectory changed projection");
        }
}

inline void CompareWithSequential(Simulator batch, const std::set<Eigen::Index> &sites)
{
    batch.SetSeed(5);
    auto serial = batch;
    const auto bits = batch.MeasureQubits(sites);
    for (const auto q : sites)
        Require(bits.at(q) == serial.MeasureQubit(q), "MPS batch measurement changed a conditional draw");
    Close(batch.getRegisterStorage(), serial.getRegisterStorage(), "MPS batch measurement changed the projection");
    for (const auto q : sites)
    {
        batch.ApplyGate(Gates::HadamardGate<>(), q);
        serial.ApplyGate(Gates::HadamardGate<>(), q);
    }
    Require(batch.MeasureNoCollapse() == serial.MeasureNoCollapse(), "MPS batch measurement changed the next draw");
}

inline void CheckMappedFullCollapse()
{
    TensorNetworks::MPSSimulator sim(5);
    sim.SetInitialQubitsMap({4, 1, 3, 0, 2});
    const std::vector<int> order{3, 1, 4, 2, 0};
    for (int i = 1; i < 5; ++i)
        sim.ApplyGate(Gate(Unitary(4, 312 + i), order[i - 1], order[i]));
    Matrix filter = Matrix::Identity(2, 2);
    filter(0, 0) = Complex(.05, -.13);
    sim.ApplyKrausOperator({filter}, .5, 0);
    const auto prepared = sim.getRegisterStorage();
    sim.SaveState();
    for (auto seed : {2, 7, 51, 91})
    {
        sim.RestoreState();
        auto serial = sim.Clone();
        sim.SetSeed(seed);
        serial->SetSeed(seed);
        const auto bits = sim.MeasureQubits({0, 1, 2, 3, 4});
        size_t index = 0;
        for (const auto q : order)
        {
            Require(bits.at(q) == serial->MeasureQubit(q), "Mapped MPS full measurement changed a conditional draw");
            index |= size_t(bits.at(q)) << q;
        }
        Require(sim.getMaxBondDimension() == 1, "Mapped MPS collapse left an entangled bond");
        Close(sim.getBasisStateAmplitude(index), prepared[index] / std::abs(prepared[index]),
              "Mapped MPS collapse lost the conditional phase");
        for (int q : order)
        {
            sim.ApplyGate(Gates::HadamardGate<>(), q);
            serial->ApplyGate(Gates::HadamardGate<>(), q);
        }
        Require(sim.MeasureNoCollapse() == serial->MeasureNoCollapse(), "Mapped MPS collapse changed the next draw");
    }
}

inline void CheckWeakSuffix()
{
    Simulator source(3);
    source.ApplyGate(Gates::HadamardGate<>(), 0);
    source.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    source.ApplyGate(Gates::CNOTGate<>(), 2, 1);
    auto state = std::static_pointer_cast<TensorNetworks::MPSSimulatorBaseState>(source.getState());
    // The local weights at site 0 both read 1/2. A noncanonical suffix
    // changes them to 1/50 and 49/50. Force the weak guard on both outcomes.
    auto &last = state->gammas.back();
    for (Eigen::Index l = 0; l < last.dimension(0); ++l)
    {
        last(l, 0, 0) *= .2;
        last(l, 1, 0) *= 1.4;
    }
    state->weakBranchThreshold = 2.;
    for (const bool persistent : {false, true})
    {
        state->canonicalFormExact = persistent;
        state->persistentGauge = persistent;
        source.setState(state);
        CompareWithSequential(source, {0, 1, 2});
        Close(source.GetProbability(0), .02, "MPS read ignored a noncanonical suffix");
        CompareWithSequential(source, {0, 1, 2});
    }
}

inline void CheckEnvironmentBudget()
{
    using TensorNetworks::MPSSimulator;
    MPSSimulator reference(10);
    reference.setLimitBondDimension(4);
    for (int layer = 0; layer < 6; ++layer)
        for (int q = layer % 2; q + 1 < 10; q += 2)
            reference.ApplyGate(Gate(Unitary(4, 800 + layer * 10 + q), q, q + 1));
    Matrix filter = Matrix::Identity(2, 2);
    filter(1, 1) = .4;
    reference.ApplyKrausOperator({filter}, .5, 6);
    for (const size_t bytes : {0, 1024, 8192})
    {
        auto limited = reference.Clone();
        auto full = reference.Clone();
        limited->SetEnvironmentCacheBytes(bytes);
        const auto check = [&]() {
            for (const int q : {0, 9, 2, 7, 4, 6, 3})
                Close(limited->LocalDensityMatrix(q), full->LocalDensityMatrix(q), "MPS checkpoint density mismatch");
            Require(limited->GetEnvironmentCacheUsageBytes() <= bytes, "MPS environment budget exceeded");
            if (bytes)
                Require(limited->GetEnvironmentCacheUsageBytes() > 0, "MPS retained no available checkpoints");
            Close(limited->ExpectationValues({"IIYXIZIIII"})[0], full->ExpectationValues({"IIYXIZIIII"})[0],
                  "MPS checkpoint Pauli mismatch");
        };
        check();
        for (auto *sim : {limited.get(), full.get()})
        {
            sim->ApplyGate(Gate(Unitary(4, 987), 4, 5));
            sim->ApplyKrausOperator({filter}, .5, 1);
            sim->ApplyGate(Gate(Unitary(8, 999), 2, 3, 4));
            sim->SetSeed(75);
        }
        check();
        Require(limited->SampleCounts({7, 0, 2, 7, 9}, 48) == full->SampleCounts({7, 0, 2, 7, 9}, 48),
                "MPS checkpoint sample mismatch");
        auto copy = limited->Clone();
        Require(copy->GetEnvironmentCacheBytes() == bytes && copy->GetEnvironmentCacheUsageBytes() <= bytes,
                "MPS clone changed its environment budget");
        copy->SetSeed(85);
        full->SetSeed(85);
        const std::set<Eigen::Index> all{0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
        Require(copy->MeasureQubits(all) == full->MeasureQubits(all), "MPS checkpoint collapse changed a draw");
        Close(copy->getRegisterStorage(), full->getRegisterStorage(), "MPS checkpoint collapse changed phase");
    }
}

inline void CheckDependentExteriors()
{
    // Columns (1,0) and (1,d) have a double-precision Gram of all ones.
    // The branch (-1,1) therefore has zero quadratic form but true mass d².
    constexpr double d = 1E-10;
    for (bool prefix : {true, false})
    {
        Simulator sim(2);
        auto state = std::static_pointer_cast<TensorNetworks::MPSSimulatorBaseState>(sim.getState());
        state->persistentGauge = true;
        state->lambdas[0] = Simulator::LambdaType::Ones(2);
        auto &a = state->gammas[0], &b = state->gammas[1];
        a.resize(1, 2, 2);
        b.resize(2, 2, 1);
        a.setZero();
        b.setZero();
        a(0, 0, 0) = b(0, 0, 0) = 1.;
        if (prefix)
        {
            a(0, 0, 1) = 1.;
            a(0, 1, 1) = d;
            b(0, 1, 0) = -1.;
            b(1, 1, 0) = 1.;
        }
        else
        {
            b(1, 0, 0) = 1.;
            b(1, 1, 0) = d;
            a(0, 1, 0) = -1.;
            a(0, 1, 1) = 1.;
        }
        sim.setState(state);
        const int q = prefix ? 1 : 0;
        Require(std::abs(sim.GetProbability(q, false) / (d * d) - 1.) < 1E-12,
                "MPS lost a dependent exterior direction in the Gram");
        Require(std::abs(sim.LocalDensityMatrix(q)(1, 1).real() / (d * d) - 1.) < 1E-12,
                "MPS amplitude QR did not recover the local density");
    }
}

inline void CheckTrajectoryReplay()
{
    TensorNetworks::MPSSimulator sim(5);
    sim.SetSeed(73);
    for (int q = 0; q < 5; ++q)
        sim.ApplyGate(Gates::HadamardGate<>(), q);
    (void)sim.MeasureNoCollapse();
    auto replay = sim.CloneWithRandomState();
    const Matrix id = Matrix::Identity(2, 2);
    Throws<std::domain_error>([&] { sim.ApplyKrausOperatorSeeded({Matrix::Zero(2, 2)}, 2); },
                              "A seeded MPS trajectory accepted a zero operator");
    const std::vector<Matrix> one{id, Pauli('Z')};
    const std::vector<Matrix> pair{Matrix::Identity(4, 4), Gates::CNOTGate<>().getRawOperatorMatrix()};
    for (int step = 0; step < 7; ++step)
    {
        Require(sim.ApplyKrausOperatorSeeded(one, 2) == replay->ApplyKrausOperatorSeeded(one, 2),
                "A seeded one-site MPS trajectory changed the draw");
        Require(sim.ApplyKrausOperatorSeeded(pair, 0, 4) == replay->ApplyKrausOperatorSeeded(pair, 0, 4),
                "A seeded pair trajectory changed the draw");
    }
    Close(sim.getRegisterStorage(), replay->getRegisterStorage(), "MPS trajectory replay changed the state");
    Require(sim.MeasureNoCollapse() == replay->MeasureNoCollapse(), "MPS trajectory replay changed the next draw");
    for (int other : {1, 4})
        for (bool fail : {false, true})
        {
            TensorNetworks::MPSSimulator observed(5);
            observed.SetSeed(19);
            for (int q = 0; q < 5; ++q)
                observed.ApplyGate(Gates::HadamardGate<>(), q);
            auto reference = observed.CloneWithRandomState();
            reference->ApplyKrausOperatorSeeded(pair, 0, other);
            int calls = 0;
            observed.SetBondDimensionSummaryCallback([&](auto) {
                ++calls;
                (void)observed.MeasureNoCollapse();
                if (fail)
                    throw std::logic_error("Observer failed after commit");
            });
            const auto update = [&] { observed.ApplyKrausOperatorSeeded(pair, 0, other); };
            if (fail)
                Throws<std::logic_error>(update, "Seeded pair swallowed a postcommit exception");
            else
                update();
            Require(calls > 0, "Missing postcommit pair notification");
            for (int i = 0; i < calls; ++i)
                (void)reference->MeasureNoCollapse();
            for (int i = 0; i < 4; ++i)
                Require(observed.MeasureNoCollapse() == reference->MeasureNoCollapse(),
                        "A seeded trajectory discarded its observer's draws");
        }
}

inline bool Run()
{
    try
    {
        CheckCheckpointProjection();
        CheckMappedFullCollapse();
        CheckWeakSuffix();
        CheckEnvironmentBudget();
        CheckDependentExteriors();
        CheckTrajectoryReplay();
        Simulator chain(8);
        chain.SetMultithreading(false);
        for (int q = 0; q < 7; ++q)
            chain.ApplyGate(Gate(Unitary(4, 1024 + q), q, q + 1));
        // Check the complex phase of the surviving amplitude as well as the
        // projected bits. Hadamards make subsequent draws sensitive to the RNG.
        for (auto seed : {5, 37, 291})
        {
            auto batch = chain;
            batch.SetSeed(seed);
            auto individual = batch;
            const auto outcome = batch.MeasureQubits({0, 1, 2, 3, 4, 5, 6, 7});
            for (int q = 0; q < 8; ++q)
                Require(outcome.at(q) == individual.MeasureQubit(q), "Full MPS measurement changed a bit");
            Close(batch.getRegisterStorage(), individual.getRegisterStorage(), "Full MPS measurement lost the phase");
            Require(batch.getMaxBondDimension() == 1, "Full MPS collapse left an entangled bond");
            for (int q = 0; q < 8; ++q)
            {
                batch.ApplyGate(Gates::HadamardGate<>(), q);
                individual.ApplyGate(Gates::HadamardGate<>(), q);
            }
            Require(batch.MeasureNoCollapse() == individual.MeasureNoCollapse(), "Full MPS readout changed the RNG");
        }
        for (Mode mode : {Mode::DiscardedWeight, Mode::RelativeToMax})
        {
            chain.setTruncationMode(mode);
            for (double threshold : {0., 1E-12, 0.1})
            {
                chain.setLimitEntanglement(threshold);
                CompareWithSequential(chain, {0, 1, 2, 4, 6});
            }
        }

        // A persistent channel and a read cache after truncation both need
        // suffix weights. The full draw must agree with local projections,
        // including phase and the next random sample.
        for (bool persistent : {false, true})
        {
            auto weighted = chain;
            weighted.dontLimitEntanglement();
            if (persistent)
            {
                Matrix filter = Matrix::Identity(2, 2);
                filter(1, 1) = .25;
                weighted.ApplyKrausOperator({filter}, .5, 6);
            }
            else
            {
                weighted.setLimitBondDimension(2);
                weighted.ApplyGate(Gate(Unitary(4, 998), 4, 5));
                (void)weighted.GetProbability(3);
            }
            Require(weighted.InGaugeMode(), "MPS weighted measurement fixture needs explicit environments");
            CompareWithSequential(weighted, {0, 1, 2, 3, 4, 5, 6, 7});
        }

        // The conditional spectrum can cross a threshold after the first
        // projection. It still belongs in the state for subsequent draws.
        Simulator conditional(5);
        conditional.ApplyGate(Gates::HadamardGate<>(), 0);
        for (int q : {1, 3})
        {
            conditional.ApplyGate(Gates::RyGate<>(0.26), q);
            conditional.ApplyGate(Gates::ControlledRyGate<>(1.6), q, q - 1);
            conditional.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        }
        conditional.setLimitEntanglement(0.05);
        CompareWithSequential(conditional, {0, 2});

        // Numerical rank loss alone must preserve the weak-branch guard.
        Simulator weak(5);
        weak.ApplyGate(Gates::RyGate<>(2E-15), 1);
        weak.ApplyGate(Gates::CNOTGate<>(), 2, 1);
        weak.ApplyGate(Gates::ControlledRyGate<>(.4), 3, 2);
        weak.setLimitEntanglement(0.);
        CompareWithSequential(weak, {1, 2, 3});

        // A newly enabled threshold must not cut bond 1 after projecting site 0.
        Simulator pair(3);
        pair.ApplyGate(Gates::HadamardGate<>(), 0);
        pair.ApplyGate(Gates::RyGate<>(1.3), 1);
        pair.ApplyGate(Gates::CNOTGate<>(), 2, 1);
        pair.ApplyGate(Gates::ControlledZGate<>(), 0, 1);
        pair.setLimitEntanglement(0.4);
        CompareWithSequential(pair, {0, 1});
        pair.setTruncationMode(Mode::RelativeToMax);
        pair.setLimitEntanglement(0.9);
        CompareWithSequential(pair, {0, 1});

        // Full readout projects each prefix onto a single basis string.
        // Extra cuts of unmeasured bonds would bias the remaining draws.
        auto exact = pair;
        exact.dontLimitEntanglement();
        exact.SetSeed(5);
        pair.SetSeed(5);
        const auto all = pair.MeasureQubits({0, 1, 2});
        for (int q : {0, 1, 2})
            Require(all.at(q) == exact.MeasureQubit(q), "Full MPS readout compressed an unmeasured bond");
        Close(pair.getRegisterStorage(), exact.getRegisterStorage(), "Full MPS readout changed the projected state");
        return true;
    }
    catch (const std::exception &error)
    {
        std::cerr << "MPS batch measurement: " << error.what() << '\n';
        return false;
    }
}
} // namespace QC::MPSMeasurementTests
