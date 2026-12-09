#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <string>
#include <vector>

#include "nonlinfunc.hpp"
#include "timestepper.hpp"

using namespace ASC_ode;

// Autonomous formulation of the RC circuit:
//
// y[0] = capacitor voltage Uc
// y[1] = source phase z = 100*pi*t
//
// y[0]' = (cos(y[1]) - y[0]) / (R*C)
// y[1]' = 100*pi
//
class RCElectricNetwork : public NonlinearFunction
{
private:
    double RC;

public:
    explicit RCElectricNetwork(double resistance, double capacitance)
        : RC(resistance * capacitance)
    {
    }

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        f(0) = (std::cos(y(1)) - y(0)) / RC;
        f(1) = 100.0 * std::numbers::pi;
    }

    void evaluateDeriv(VectorView<double> y,
                       MatrixView<double> df) const override
    {
        df = 0.0;

        df(0, 0) = -1.0 / RC;
        df(0, 1) = -std::sin(y(1)) / RC;
    }
};

// Run one method for one circuit and one number of time steps.
template <typename Stepper>
void runRCCase(
    const std::string& circuitName,
    const std::string& methodName,
    double resistance,
    double capacitance,
    int N,
    double T,
    std::ofstream& results,
    std::ofstream& summary)
{
    const double tau = T / N;

    auto rhs = std::make_shared<RCElectricNetwork>(
        resistance, capacitance);

    Stepper stepper(rhs);

    // Initial capacitor voltage and source phase.
    Vector<> y = {0.0, 0.0};

    for (int n = 0; n <= N; n++)
    {
        const double time = n * tau;
        const double voltage = y(0);
        const double phase = y(1);

        results << circuitName << ","
                << methodName << ","
                << N << ","
                << tau << ","
                << time << ","
                << voltage << ","
                << phase << "\n";

        if (n < N)
        {
            stepper.doStep(tau, y);
        }
    }

    const double finalVoltage = y(0);

    summary << circuitName << ","
            << methodName << ","
            << N << ","
            << tau << ","
            << finalVoltage << "\n";

    std::cout << std::left
              << std::setw(20) << circuitName
              << std::setw(20) << methodName
              << " N = " << std::setw(5) << N
              << " tau = " << std::scientific << tau
              << " final Uc = " << finalVoltage
              << "\n";
}

void runTaskElectricNetwork()
{
    const std::string outputDirectory =
        "results/17.4.1_electric_network";

    std::filesystem::create_directories(outputDirectory);

    std::ofstream results(
        outputDirectory + "/electric_network_results.csv");

    std::ofstream summary(
        outputDirectory + "/electric_network_summary.csv");

    if (!results || !summary)
    {
        std::cerr << "Could not open RC circuit output files.\n";
        return;
    }

    results << "circuit,method,N,tau,time,voltage,phase\n";
    summary << "circuit,method,N,tau,final_voltage\n";

    results << std::setprecision(17);
    summary << std::setprecision(17);

    const double T = 0.1;

    // Six time-step sizes, corresponding to these step counts.
    const std::vector<int> step_counts = {
        50, 100, 200, 500, 1000, 2000
    };

    struct CircuitParameters
    {
        std::string name;
        double resistance;
        double capacitance;
    };

    const std::vector<CircuitParameters> circuits = {
        {"R1_C1", 1.0, 1.0},
        {"R100_C1e-6", 100.0, 1e-6}
    };

    for (const auto& circuit : circuits)
    {
        std::cout << "\n========================================\n";
        std::cout << "Circuit: " << circuit.name << "\n";
        std::cout << "R = " << circuit.resistance
                  << ", C = " << circuit.capacitance
                  << ", RC = "
                  << circuit.resistance * circuit.capacitance
                  << "\n";
        std::cout << "========================================\n";

        for (const int N : step_counts)
        {
            runRCCase<ExplicitEuler>(
                circuit.name, "Explicit Euler",
                circuit.resistance, circuit.capacitance,
                N, T, results, summary);

            runRCCase<ImplicitEuler>(
                circuit.name, "Implicit Euler",
                circuit.resistance, circuit.capacitance,
                N, T, results, summary);

            runRCCase<CrankNicolson>(
                circuit.name, "Crank-Nicolson",
                circuit.resistance, circuit.capacitance,
                N, T, results, summary);
        }
    }

    std::cout << "\nRC circuit experiments completed.\n";
    std::cout << "Results saved in " << outputDirectory << "\n";
}