#include <iostream>
#include <iterator>
#include <map>

#include "QubitRegister.h"
#include "Tests.h"

bool approxEqual(double val1, double val2, double err)
{
    return abs(val1 - val2) < err;
}

bool approxEqual(std::complex<double> val1, std::complex<double> val2, double err)
{
    return approxEqual(val1.real(), val2.real(), err) && approxEqual(val1.imag(), val2.imag(), err);
}

bool checkUnitary(const Eigen::MatrixXcd &m)
{
    const Eigen::MatrixXcd r = m.adjoint() * m;
    for (size_t i = 0; i < static_cast<size_t>(r.rows()); ++i)
        for (size_t j = 0; j < static_cast<size_t>(r.cols()); ++j)
            if (!approxEqual(r(i, j), std::complex(i == j ? 1. : 0., 0.)))
                return false;

    return true;
}

bool checkHermitian(const Eigen::MatrixXcd &m)
{
    return m.isApprox(m.adjoint());
}

void setRegister(QC::QubitRegister<> &reg)
{
    reg.setToBasisState(0); // overriden below

    reg.setRawAmplitude(0, 0.5);
    reg.setRawAmplitude(1, std::complex<double>(0, -0.5));
    reg.setRawAmplitude(3, 1. / sqrt(2));

    reg.Normalize(); // already normalized, but better to ensure it
}

bool checkQubit0()
{
    std::map<size_t, size_t> measurements;
    std::map<size_t, size_t> fmeasurements;

    const int nrMeasurements = 10000;

    // testing subregister measurement

    // state is 1/2 |00> - i / 2 |01> + 1/sqrt(2) |11>
    // qubits are in little endian order, that is, the first one is to the right

    QC::QubitRegister reg(2); // only a two qubit register

    std::complex<double> c0(0, 0);
    std::complex<double> c1(1, 0);

    for (int i = 0; i < nrMeasurements; ++i)
    {
        setRegister(reg);

        // measure first qubit only

        const size_t state = reg.MeasureQubit(0);
        ++measurements[state];

        Eigen::VectorXcd amplitudes = reg.getRegisterStorage();
        if (1 == state)
        {
            if (!approxEqual(amplitudes(0), c0) ||
                !approxEqual(amplitudes(1), std::complex<double>(0, -1. / sqrt(3.))) ||
                !approxEqual(amplitudes(2), c0) ||
                !approxEqual(amplitudes(3), std::complex<double>(sqrt(2.) / sqrt(3.), 0)))
            {
                std::cout << "Wrong state after measuring the first qubit to 1" << std::endl;
                return false;
            }
        }
        else if (0 == state)
        {
            if (!approxEqual(amplitudes(0), c1) || !approxEqual(amplitudes(1), c0) || !approxEqual(amplitudes(2), c0) ||
                !approxEqual(amplitudes(3), c0))
            {
                std::cout << "Wrong state after measuring the first qubit to 0" << std::endl;
                return false;
            }
        }
        else
        {
            std::cout << "Wrong state returned after measuring the first qubit" << std::endl;
            return false;
        }
    }

    // should get 3/4 1 and 1/4 0
    std::cout << "Subregister measurement, first qubit" << std::endl;
    for (auto m : measurements)
        std::cout << "State: " << m.first << " measured " << m.second << " times, that is "
                  << 100. * m.second / nrMeasurements << "%" << std::endl;

    return true;
}

bool checkQubit1()
{
    std::map<int, int> measurements;
    std::map<int, int> fmeasurements;

    const int nrMeasurements = 10000;

    // testing subregister measurement

    // state is 1/2 |00> - i / 2 |01> + 1/sqrt(2) |11>
    // qubits are in little endian order, that is, the first one is to the right

    QC::QubitRegister reg(2); // only a two qubit register

    std::complex<double> c0(0, 0);
    std::complex<double> c1(1, 0);

    for (int i = 0; i < nrMeasurements; ++i)
    {
        setRegister(reg);

        // measure second qubit only

        const size_t state = reg.MeasureQubit(1);
        ++measurements[state];

        Eigen::VectorXcd amplitudes = reg.getRegisterStorage();
        if (1 == state)
        {
            if (!approxEqual(amplitudes(0), c0) || !approxEqual(amplitudes(1), c0) || !approxEqual(amplitudes(2), c0) ||
                !approxEqual(amplitudes(3), c1))
            {
                std::cout << "Wrong state after measuring the second qubit to 1" << std::endl;
                return false;
            }
        }
        else if (0 == state)
        {
            if (!approxEqual(amplitudes(0), std::complex<double>(0.5 * sqrt(2), 0)) ||
                !approxEqual(amplitudes(1), std::complex<double>(0, -0.5 * sqrt(2))) ||
                !approxEqual(amplitudes(2), c0) || !approxEqual(amplitudes(3), c0))
            {
                std::cout << "Wrong state after measuring the second qubit to 0" << std::endl;
                return false;
            }
        }
        else
        {
            std::cout << "Wrong state returned after measuring the second qubit" << std::endl;
            return false;
        }
    }

    // should have 1/2 probability for 0 and 1
    std::cout << "Subregister measurement, second qubit" << std::endl;
    for (auto m : measurements)
        std::cout << "State: " << m.first << " measured " << m.second << " times, that is "
                  << 100. * m.second / nrMeasurements << "%" << std::endl;

    return true;
}

bool checkAmplitudesAfterSingleQubitMeasurement()
{
    return checkQubit0() && checkQubit1();
}

bool checkSingleQubitMeasurements()
{
    std::map<size_t, size_t> measurements;
    std::map<size_t, size_t> fmeasurements;

    const int nrMeasurements = 10000;

    // testing subregister measurement

    // state is 1/2 |00> - i / 2 |01> + 1/sqrt(2) |11>
    // qubits are in little endian order, that is, the first one is to the right

    QC::QubitRegister reg(2); // only a two qubit register

    for (int i = 0; i < nrMeasurements; ++i)
    {
        setRegister(reg);

        size_t state = reg.MeasureQubit(0);
        ++measurements[state];

        state = reg.MeasureQubit(1);
        ++fmeasurements[state];
    }

    std::cout << "Subregister measurement, first qubit again" << std::endl;
    for (auto m : measurements)
        std::cout << "State: " << m.first << " measured " << m.second << " times, that is "
                  << 100. * m.second / nrMeasurements << "%" << std::endl;
    std::cout << "Subregister measurement, second qubit again" << std::endl;
    for (auto m : fmeasurements)
        std::cout << "State: " << m.first << " measured " << m.second << " times, that is "
                  << 100. * m.second / nrMeasurements << "%" << std::endl;

    measurements.clear();
    fmeasurements.clear();

    for (int i = 0; i < nrMeasurements; ++i)
    {
        setRegister(reg);

        size_t state = reg.MeasureQubit(1);
        ++measurements[state];

        state = reg.MeasureQubit(0);
        ++fmeasurements[state];
    }

    std::cout << "Subregister measurement, second qubit now" << std::endl;
    for (auto m : measurements)
        std::cout << "State: " << m.first << " measured " << m.second << " times, that is "
                  << 100. * m.second / nrMeasurements << "%" << std::endl;
    std::cout << "Subregister measurement, first qubit now" << std::endl;
    for (auto m : fmeasurements)
        std::cout << "State: " << m.first << " measured " << m.second << " times, that is "
                  << 100. * m.second / nrMeasurements << "%" << std::endl;

    return true;
}

static bool checkSubregisterSampling()
{
    QC::QubitRegister<> reg(4);
    for (size_t state = 0; state < reg.getNrBasisStates(); ++state)
    {
        reg.setToBasisState(state);
        for (size_t first = 0; first < reg.getNrQubits(); ++first)
            for (size_t last = first; last < reg.getNrQubits(); ++last)
            {
                const size_t expected = (state >> first) & ((size_t{1} << (last - first + 1)) - 1);
                for (size_t shots : {0, 1, 2})
                {
                    const auto ordered = reg.RepeatedMeasure(first, last, shots);
                    const auto unordered = reg.RepeatedMeasureUnordered(first, last, shots);
                    const auto correct = [expected, shots](const auto &counts) {
                        if (shots == 0)
                            return counts.empty();
                        const auto it = counts.find(expected);
                        return counts.size() == 1 && it != counts.end() && it->second == shots;
                    };
                    if (!correct(ordered) || !correct(unordered))
                    {
                        std::cout << "Wrong " << (correct(ordered) ? "unordered" : "ordered")
                                  << " subregister histogram for state " << state << ", qubits " << first << ".."
                                  << last << ", shots " << shots << std::endl;
                        return false;
                    }
                }
            }
    }

    // A basis state alone cannot reveal an accidental collapse.
    reg.setToCatState();
    const Eigen::VectorXcd before = reg.getRegisterStorage();
    reg.RepeatedMeasure(1, 3, 1);
    reg.RepeatedMeasureUnordered(1, 3, 1);
    if (reg.getRegisterStorage() != before)
    {
        std::cout << "One-shot subregister sampling changed the state" << std::endl;
        return false;
    }
    return true;
}

bool registerMeasurementsTests()
{
    std::cout << "\nTesting measurements..." << std::endl;

    return checkSubregisterSampling() && checkAmplitudesAfterSingleQubitMeasurement() && checkSingleQubitMeasurements();
}
