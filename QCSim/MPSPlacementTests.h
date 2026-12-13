#pragma once

#include "MPSSimulator.h"
#include "TensorNetworkRegressionTests.h"

#include <limits>
#include <type_traits>

namespace QC
{
namespace MPSPlacementTests
{
template <class Simulator> void CheckReads(Simulator &sim, Eigen::Index last)
{
    using namespace TensorNetworkRegression;
    // The logical qubit at the last physical site is set, qubit 2 is clear, and the others are random.
    sim.ApplyGate(Gates::PauliXGate<>(), last);
    for (Eigen::Index q = 0; q < static_cast<Eigen::Index>(sim.getNrQubits()); ++q)
        if (q != last && q != 2)
            sim.ApplyGate(Gates::HadamardGate<>(), q);
    sim.SetSeed(1893);
    const auto full = sim.MeasureNoCollapse();
    const auto next = sim.MeasureNoCollapse();
    sim.SetSeed(1893);
    Require(sim.MeasureNoCollapse({}).empty(), "Empty MPS subset returned extra bits");
    const auto sample = sim.MeasureNoCollapse({2, 4, last});
    Require(sample.size() == 3 && !sample.at(2) && sample.at(last) && sample.at(4) == full.at(4),
            "MPS subset returned wrong keys or outcomes");
    Require(sim.MeasureNoCollapse() == next, "MPS subset changed the draw order");

    // Force the next valid expectation to need environments. An invalid one must fail before building them.
    auto state = std::static_pointer_cast<TensorNetworks::MPSSimulatorBaseState>(sim.getState());
    state->canonicalFormExact = false;
    sim.setState(state);
    Matrix nonFinite = Pauli('Z');
    nonFinite(1, 0) = Complex(0., std::numeric_limits<double>::quiet_NaN());
    for (const Gate &invalid : {Gate(Matrix::Zero(2, 1), 0), Gate(Matrix::Identity(3, 3), 0),
                                Gate(Matrix::Identity(4, 4), 0, 1), Gate(nonFinite, 0), Gate::Diagonal({1., -1.}, {0})})
        Throws<std::invalid_argument>([&] { sim.ExpectationValue({Gate(Pauli('Z'), 2), invalid}); },
                                      "Invalid MPS observable accepted");
    if constexpr (std::is_same_v<Simulator, TensorNetworks::MPSSimulatorImpl>)
        Require(!sim.InGaugeMode(), "Rejected MPS expectation initialized environments");
    Close(sim.ExpectationValue({Gate(Pauli('Z'), last)}), -1., "MPS expectation after rejected operands");
}

inline bool Run()
{
    using namespace TensorNetworkRegression;
    using TensorNetworks::MPSSimulator;
    using TensorNetworks::MPSSimulatorState;
    try
    {
        MPSSimulator pair(2);
        pair.setToBasisState(1);
        pair.ApplyGate(Gates::SwapGate<>(), 0, 1);
        const auto swapped = pair.getQubitsMap();
        pair.setToBasisState(4); // The scalar overload ignores inputs that do not fit.
        for (const int q : {-1, 2})
            Throws<std::invalid_argument>([&] { pair.setToQubitState(q); }, "Invalid MPS qubit initialization");
        Require(pair.getQubitsMap() == swapped, "Rejected initialization reset MPS placement");
        Close(pair.getBasisStateAmplitude(2), 1., "Rejected initialization changed the MPS state");
        pair.ApplyGate(Gates::CNOTGate<>(), 0, 1);
        Close(pair.getBasisStateAmplitude(3), 1., "MPS gate after a rejected initialization");
        pair.setToBasisState(1);
        Close(pair.getBasisStateAmplitude(1), 1., "Accepted initialization kept the previous MPS placement");

        MPSSimulator chain(3);
        chain.SetInitialQubitsMap({2, 0, 1});
        chain.ApplyGate(Gates::PauliXGate<>(), 0);
        for (const auto &invalid :
             std::vector<std::vector<long long>>{{0, 1}, {0, 1, 2, 3}, {0, 1, 1}, {0, 1, -1}, {0, 1, 3}})
        {
            Throws<std::invalid_argument>([&] { chain.SetInitialQubitsMap(invalid); }, "Invalid MPS map accepted");
            const auto state = std::static_pointer_cast<MPSSimulatorState>(chain.getState());
            Require(state->qubitsMap == std::vector<Eigen::Index>{2, 0, 1} &&
                        state->qubitsMapInv == std::vector<Eigen::Index>{1, 2, 0},
                    "Incorrect MPS map or inverse after a rejected map");
            Close(chain.getBasisStateAmplitude(1), 1., "Rejected mapping changed the MPS state");
        }
        chain.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        Close(chain.getBasisStateAmplitude(3), 1., "MPS routing after a rejected map");

        Throws<std::runtime_error>([] { MPSSimulator(32).getRegisterStorage(); },
                                   "Unsupported MPS state-vector width silently returned an empty vector");
        TensorNetworks::MPSSimulatorImpl direct(7);
        MPSSimulator mapped(7);
        mapped.ApplyGate(Gates::SwapGate<>(), 0, 6);
        CheckReads(direct, 6);
        CheckReads(mapped, 0);
        return true;
    }
    catch (const std::exception &error)
    {
        std::cerr << "MPS placement and initialization regression: " << error.what() << '\n';
        return false;
    }
}
} // namespace MPSPlacementTests
} // namespace QC
