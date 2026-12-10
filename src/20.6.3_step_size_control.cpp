
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "explicitRK.hpp"
#include "20.6.1_embedded_timestepper.hpp"

using namespace ASC_ode;

class MassSpring : public NonlinearFunction
{
public:
    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        f(0) = y(1);
        f(1) = -y(0);
    }

    void evaluateDeriv(VectorView<double>,
                       MatrixView<double> df) const override
    {
        df = 0.0;
        df(0, 1) = 1.0;
        df(1, 0) = -1.0;
    }
};


// Bogacki-Shampine embedded Runge-Kutta pair of orders 3(2).
inline Matrix<> BS32a {
    { 0,       0,       0,       0 },
    { 1.0/2,   0,       0,       0 },
    { 0,       3.0/4,   0,       0 },
    { 2.0/9,   1.0/3,   4.0/9,   0 }
};

inline Vector<> BS32b {
    2.0/9, 1.0/3, 4.0/9, 0
};

inline Vector<> BS32b_hat {
    7.0/24, 1.0/4, 1.0/3, 1.0/8
};

inline Vector<> BS32c {
    0, 1.0/2, 3.0/4, 1
};


double calculateFinalError(VectorView<double> y, double T)
{
    const double exactPosition = std::cos(T);
    const double exactVelocity = -std::sin(T);

    return std::sqrt(
        (y(0) - exactPosition) * (y(0) - exactPosition) +
        (y(1) - exactVelocity) * (y(1) - exactVelocity));
}


int main()
{
    auto rhs = std::make_shared<MassSpring>();

    // Bogacki-Shampine 3(2).
    // The lower-order method has order 2.
    ExplicitRungeKutta stepper(
        rhs, BS32a, BS32b, BS32b_hat, BS32c, 2);

    const double T = 2.0 * std::numbers::pi;
    const double initialTau = 0.1;

    const std::vector<double> tolerances {
        1e-2,
        1e-3,
        1e-4,
        1e-5,
        1e-6
    };

    const std::filesystem::path outputDir =
        "results/20.6.3_step_size_control";

    std::filesystem::create_directories(outputDir);

    std::ofstream outputFile(
        outputDir / "tolerance_results.csv");

    if (!outputFile)
        throw std::runtime_error(
            "Could not open tolerance_results.csv");

    outputFile << std::setprecision(17);

    outputFile
        << "tolerance,final_time,final_position,final_velocity,"
           "final_error,error_over_tolerance,"
           "accepted_steps,rejected_steps\n";

    std::cout << "Adaptive step-size control test\n";
    std::cout << "Method: Bogacki-Shampine 3(2)\n";
    std::cout << "Final time: " << T << "\n\n";

    std::cout << std::setw(12) << "Tolerance"
              << std::setw(15) << "Final error"
              << std::setw(15) << "Error/tol"
              << std::setw(15) << "Accepted"
              << std::setw(15) << "Rejected"
              << '\n';

    for (double tol : tolerances)
    {
        // Reset the initial condition for every tolerance.
        Vector<> y(2);
        y(0) = 1.0;
        y(1) = 0.0;

        double finalTime = 0.0;

        auto stats = SolveODE_Adaptive(
            stepper,
            T,
            initialTau,
            tol,
            y,
            [&finalTime](double t, VectorView<double>)
            {
                finalTime = t;
            });

        const double error = calculateFinalError(y, T);
        const double errorRatio = error / tol;

        if (std::abs(finalTime - T) > 1e-10)
            throw std::runtime_error(
                "Adaptive solver did not reach the final time");

        if (!std::isfinite(error))
            throw std::runtime_error(
                "Final error is not finite");

        std::cout << std::scientific
                  << std::setprecision(4)
                  << std::setw(12) << tol
                  << std::setw(15) << error
                  << std::setw(15) << errorRatio
                  << std::setw(15) << stats.acceptedSteps
                  << std::setw(15) << stats.rejectedSteps
                  << '\n';

        outputFile << tol << ","
                   << finalTime << ","
                   << y(0) << ","
                   << y(1) << ","
                   << error << ","
                   << errorRatio << ","
                   << stats.acceptedSteps << ","
                   << stats.rejectedSteps << '\n';
    }

    outputFile.close();

    std::cout << "\nResults saved in "
              << outputDir
              << "/tolerance_results.csv\n";

    return 0;
}
