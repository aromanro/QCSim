#pragma once

#include "MPSSimulator.h"
#include "TensorNetworkRegressionTests.h"

namespace QC::MPSMeasurementTests
{
using namespace TensorNetworkRegression;
using Simulator = TensorNetworks::MPSSimulatorImpl;
using Mode = Simulator::TruncationMode;

inline void CompareWithSequential(Simulator batch, const std::set<Eigen::Index> &sites)
{
    batch.SetSeed(5);
    auto serial = batch;
    const auto bits = batch.MeasureQubits(sites);
    for (const auto q : sites)
        Require(bits.at(q) == serial.MeasureQubit(q), "MPS batch measurement changed a conditional draw");
    Close(batch.getRegisterStorage(), serial.getRegisterStorage(), "MPS batch measurement changed the projection");
    Require(batch.MeasureNoCollapse() == serial.MeasureNoCollapse(), "MPS batch measurement changed the next draw");
}

inline bool Run()
{
    try
    {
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

        // Every prepared bond satisfies this threshold. Projecting 0 onto
        // zero makes the weak branch at bond 1 too small. The sweep must
        // then continue past requested site 2 and also cut bond 3.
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

        // A newly enabled threshold can cut bond 1 after projecting site 0,
        // even though the next requested site is already site 1.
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
