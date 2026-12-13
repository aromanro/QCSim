#pragma once

#include "MPSSimulator.h"
#include "TensorNetworkRegressionTests.h"

#include <iostream>
#include <limits>

namespace QC
{
namespace MPSKrausBoundary
{
inline bool Run()
{
    using namespace TensorNetworkRegression;
    using Impl = TensorNetworks::MPSSimulatorImpl;
    try
    {
        const Matrix id = Matrix::Identity(2, 2), pairId = Matrix::Identity(4, 4);
        Impl pair(2);
        Throws<std::domain_error>([&] { pair.ApplyKrausOperator({Matrix::Zero(4, 4)}, .5, 0, 1); },
                                  "MPS accepted an empty Kraus branch");
        Require(!pair.InGaugeMode(), "Refused adjacent Kraus operator started an MPS trajectory");

        TensorNetworks::MPSSimulator routed(6);
        const auto map = routed.getQubitsMap();
        int meetings = 0;
        routed.SetMeetingPositionCallback([&](const auto &) {
            ++meetings;
            return 2;
        });
        for (const double draw :
             {-0.1, 1., 1.1, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
        {
            Throws<std::invalid_argument>([&] { pair.ApplyKrausOperator({id}, draw, 0); },
                                          "Invalid one-site Kraus draw accepted");
            Throws<std::invalid_argument>([&] { pair.ApplyKrausOperator({pairId}, draw, 1, 0); },
                                          "Invalid two-site Kraus draw accepted");
            Throws<std::invalid_argument>([&] { routed.ApplyKrausOperator({pairId}, draw, 0, 5); },
                                          "Invalid routed Kraus draw accepted");
        }
        Require(meetings == 0 && routed.getQubitsMap() == map && !pair.InGaugeMode(),
                "MPS started routing or applying a channel before validating its draw");
        Require(pair.ApplyKrausOperator({id, id}, 0., 0) == 0 &&
                    pair.ApplyKrausOperator({pairId, pairId}, std::nextafter(1., 0.), 0, 1) == 1,
                "Valid Kraus draws near the endpoints chose the wrong operators");

        // Qubit zero is in |+>. A projection onto |-> forces the cancellation recheck,
        // which can change the entire virtual basis before finding zero support.
        const Matrix minus = .5 * (id - Pauli('X'));
        Matrix pairMinus = Matrix::Zero(4, 4);
        pairMinus.topLeftCorner<2, 2>() = pairMinus.bottomRightCorner<2, 2>() = minus;
        for (const bool read : {false, true})
            for (const bool persistent : {false, true})
            {
                Impl chain(6);
                chain.ApplyGate(Gates::HadamardGate<>(), 0);
                for (int q = 1; q < 5; ++q)
                    chain.ApplyGate(Gate(Unitary(4, 70 + q), q, q + 1));
                chain.setLimitBondDimension(1);
                chain.ApplyGate(Gate(Unitary(4, 83), 2, 3));
                if (read)
                    (void)chain.GetProbability(4);
                if (persistent)
                    chain.ApplyKrausOperator({id}, .3, 5);
                Impl twin = chain;
                Throws<std::domain_error>([&] { chain.ApplyKrausOperator({Matrix::Zero(2, 2)}, .4, 2); },
                                          "MPS accepted a zero operator after truncation");
                Throws<std::domain_error>([&] { chain.ApplyKrausOperator({minus}, .4, 0); },
                                          "MPS accepted a cancelling one-site projection");
                Throws<std::domain_error>([&] { chain.ApplyKrausOperator({pairMinus}, .4, 0, 1); },
                                          "MPS accepted a cancelling two-site projection");
                Require(chain.InGaugeMode() == twin.InGaugeMode() &&
                            chain.getBondDimensions() == twin.getBondDimensions() &&
                            (chain.getRegisterStorage() - twin.getRegisterStorage()).norm() == 0.,
                        "A refused Kraus draw changed the MPS tensors or environments");
                const Gate gate(Unitary(4, 89), 3, 4);
                chain.ApplyGate(gate);
                twin.ApplyGate(gate);
                Require(chain.InGaugeMode() == twin.InGaugeMode() &&
                            (chain.getRegisterStorage() - twin.getRegisterStorage()).norm() < 1E-12,
                        "A refused Kraus draw changed the next truncated gate");
            }
    }
    catch (const std::exception &error)
    {
        std::cout << "MPS Kraus regression: " << error.what() << std::endl;
        return false;
    }
    return true;
}
} // namespace MPSKrausBoundary
} // namespace QC
