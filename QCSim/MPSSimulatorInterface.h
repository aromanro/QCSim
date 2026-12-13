#pragma once

#include "QuantumGate.h"

#include <unsupported/Eigen/CXX11/Tensor>

#include <complex>
#include <memory>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace QC
{

namespace TensorNetworks
{

class MPSSimulatorStateInterface
{
  public:
    virtual ~MPSSimulatorStateInterface() = default;
};

class MPSSimulatorInterface
{
  public:
    using LambdaType = Eigen::VectorXd;
    using GammaType = Eigen::Tensor<std::complex<double>, 3>;
    using MatrixTensorType = Eigen::Tensor<std::complex<double>, 2>;
    using MatrixClass = Eigen::MatrixXcd;
    using VectorClass = Eigen::VectorXcd;
    using GateClass = Gates::QuantumGateWithOp<MatrixClass>;
    using IndexType = Eigen::Index;
    using IntIndexPair = Eigen::IndexPair<int>;
    using Indexes = Eigen::array<IntIndexPair, 1>;
    using OneQubitGateTensor = Eigen::TensorFixedSize<std::complex<double>, Eigen::Sizes<2, 2>>;
    using TwoQubitsGateTensor = Eigen::TensorFixedSize<std::complex<double>, Eigen::Sizes<2, 2, 2, 2>>;

    // setLimitEntanglement applies to the numerical rank of each bond.
    //  - RelativeToMax (original behavior) discards singular values strictly
    //    smaller than threshold * sigma_max.
    //  - DiscardedWeight (default) discards the smallest singular values while
    //    their cumulative squared weight divided by the total squared weight
    //    stays strictly below the threshold.
    // Both keep the value at equality and always retain at least one direction.
    // A separate bond dimension cap can further reduce the retained rank.
    enum class TruncationMode
    {
        RelativeToMax,
        DiscardedWeight
    };

    MPSSimulatorInterface() = default;
    virtual ~MPSSimulatorInterface() = default;

    virtual size_t getNrQubits() const = 0;
    virtual void Clear() = 0;
    virtual void InitOnesState() = 0;
    // Invalid qubit indices throw std::invalid_argument without changing the state or its placement.
    virtual void setToQubitState(IndexType q) = 0;
    // For compatibility the scalar overload ignores values that do not fit, preserving the placement too.
    virtual void setToBasisState(size_t State) = 0;
    // Bit i selects qubit i. This overload also represents basis states wider
    // than size_t; shorter vectors are zero-extended and oversized vectors are rejected.
    virtual void setToBasisState(const std::vector<bool> &State) = 0;
    virtual void setLimitBondDimension(IndexType chival) = 0;
    virtual void setLimitEntanglement(double svdThreshold) = 0;
    virtual void dontLimitBondDimension() = 0;
    virtual void dontLimitEntanglement() = 0;
    // Returns true once the mode is applied. Both TruncationMode values are always
    // supported here (unlike e.g. the Aer backend, which only supports DiscardedWeight);
    // an out-of-range enum value throws std::invalid_argument instead of returning false.
    // The bool return is kept for API symmetry with backends where "well-formed but
    // unsupported" is a real, reachable outcome.
    virtual bool setTruncationMode(TruncationMode mode) = 0;
    virtual TruncationMode getTruncationMode() const = 0;
    // Enables (the default) or disables the multithreading of the simulator, which is inside the SVDs and matrix
    // products (Eigen parallelizes them with OpenMP). Disable it when several simulators run in parallel in
    // different threads, to avoid having too many threads. It affects only this simulator (see RunSingleThreaded).
    virtual void SetMultithreading(bool enable = true) = 0;
    virtual bool GetMultithreading() const = 0;
    virtual void Trim() = 0;
    // Restores right-canonical B tensors and current Schmidt values without trusting the old lambdas.
    // Applies enabled bond-dimension and entanglement limits; whichever keeps fewer Schmidt values wins.
    // With both limits disabled, preserves the normalized state up to numerical-rank roundoff.
    // DiscardedWeight is applied once per bond; gauge refresh does not repeatedly spend that budget.
    virtual void ReCanonicalize() = 0;
    virtual VectorClass getRegisterStorage() const = 0;
    virtual void print() const = 0;
    virtual void ApplyGate(const Gates::AppliedGate<MatrixClass> &gate) = 0;
    virtual void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1 = 0) = 0;

    virtual void ApplyGate(const GateClass &gate, IndexType qubit, IndexType controllingQubit1,
                           IndexType controllingQubit2)
    {
        if (gate.getQubitsNumber() > 2)
            throw std::invalid_argument("Three-qubit gates are not implemented by this MPS backend");
        ApplyGate(gate, qubit, controllingQubit1);
    }

    virtual void ApplyGates(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) = 0;
    virtual bool MeasureQubit(IndexType qubit) = 0;
    virtual std::unordered_map<IndexType, bool> MeasureQubits(const std::set<IndexType> &qubits) = 0;
    virtual std::unordered_map<IndexType, bool> MeasureNoCollapse() = 0;
    virtual double GetProbability(IndexType qubit, bool zeroVal = true) const = 0;
    virtual std::complex<double> getBasisStateAmplitude(size_t State) const = 0;
    virtual std::complex<double> getBasisStateAmplitude(std::vector<bool> &State) const = 0;
    virtual double getBasisStateProbability(size_t State) const = 0;
    virtual double getBasisStateProbability(std::vector<bool> &State) const = 0;
    virtual std::shared_ptr<MPSSimulatorStateInterface> getState() const = 0;
    virtual void setState(const std::shared_ptr<MPSSimulatorStateInterface> &state) = 0;
    virtual void setStateDestructive(std::shared_ptr<MPSSimulatorStateInterface> &state) = 0;
    virtual void MoveAtBeginningOfChain(const std::set<IndexType> &qubits) = 0;
    // Each operand must be a finite dense 2x2 matrix on one site. Repeated sites retain application order.
    virtual std::complex<double> ExpectationValue(const std::vector<Gates::AppliedGate<MatrixClass>> &gates) = 0;
    virtual std::complex<double> ProjectOnZero() const = 0;
    // Return only the requested keys. Sampling still draws through the last requested physical site.
    virtual std::unordered_map<IndexType, bool> MeasureNoCollapse(const std::set<IndexType> &qubits) = 0;
};

} // namespace TensorNetworks

} // namespace QC
