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

inline bool Run()
{
    try
    {
        CheckCheckpointProjection();
        CheckMappedFullCollapse();
        CheckWeakSuffix();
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
