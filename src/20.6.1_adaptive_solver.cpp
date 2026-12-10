
#include <cmath>
#include <iostream>
#include <memory>
#include <numbers>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>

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

// Test equation: y' = -y^2
class ScalarDecay : public NonlinearFunction
{
public:
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 1; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        f(0) = -y(0) * y(0);
    }

    void evaluateDeriv(VectorView<double> y,
                       MatrixView<double> df) const override
    {
        df(0, 0) = -2.0 * y(0);
    }
};

void testNewtonFailureRecovery()
{
    std::cout << "\n=== Newton failure recovery test ===\n";

    auto rhs = std::make_shared<ScalarDecay>();

    auto low = std::make_shared<ImplicitEuler>(rhs);
    auto high = std::make_shared<CrankNicolson>(rhs);

    CombinedTimeStepper stepper(rhs, low, high, 1);

    // Deliberately trigger Newton failure with a large step.
    Vector<> trial(1);
    trial(0) = 1.0;

    bool newtonFailed = false;

    try
    {
        high->doStep(10.0, trial);
    }
    catch (const std::exception& e)
    {
        newtonFailed = true;
        std::cout << "Newton failure triggered: "
                  << e.what() << '\n';
    }

    if (!newtonFailed)
        throw std::runtime_error("Expected Newton failure did not occur");

    // Test whether the adaptive solver can recover.
    Vector<> y(1);
    y(0) = 1.0;

    const double T = 10.0;
    const double tau0 = 10.0;
    const double tol = 0.05;

    double finalTime = 0.0;

    auto stats = SolveODE_Adaptive(
        stepper, T, tau0, tol, y,
        [&finalTime](double t, VectorView<double>)
        {
            finalTime = t;
        });

    const double exactSolution = 1.0 / (1.0 + T);
    const double error = std::abs(y(0) - exactSolution);

    std::cout << "Final time: " << finalTime << '\n';
    std::cout << "Numerical solution: " << y(0) << '\n';
    std::cout << "Exact solution: " << exactSolution << '\n';
    std::cout << "Final error: " << error << '\n';
    std::cout << "Accepted steps: " << stats.acceptedSteps << '\n';
    std::cout << "Rejected steps: " << stats.rejectedSteps << '\n';

    if (std::abs(finalTime - T) > 1e-10 ||
        stats.acceptedSteps == 0 ||
        stats.rejectedSteps == 0 ||
        !std::isfinite(y(0)))
    {
        throw std::runtime_error("Newton failure recovery test failed");
    }

    // Append Newton recovery results to the shared summary CSV.
    const std::filesystem::path outputDir =
        "results/20.6.1_adaptive_solver";

    std::ofstream summaryFile(
        outputDir / "summary.csv",
        std::ios::app
    );

    if (!summaryFile)
        throw std::runtime_error("Could not open summary.csv");

    summaryFile << std::setprecision(17);

    summaryFile << "NewtonFailureRecovery,"
                << tol << ","
                << T << ","
                << y(0) << ","
                << "" << ","
                << error << ","
                << stats.acceptedSteps << ","
                << stats.rejectedSteps << '\n';

    summaryFile.close();

    std::cout << "Newton recovery results saved to summary.csv\n";
    std::cout << "SUCCESS: Adaptive solver recovered from Newton failure.\n";
}

int main()
{
    auto rhs = std::make_shared<MassSpring>();

    auto low = std::make_shared<ExplicitEuler>(rhs);
    auto high = std::make_shared<ImprovedEuler>(rhs);

    CombinedTimeStepper stepper(rhs, low, high, 1);

    Vector<> y(2);
    y(0) = 1.0;
    y(1) = 0.0;

    const double T = 2.0 * std::numbers::pi;
    const double tau0 = 0.1;
    const double tol = 1e-5;

    const std::filesystem::path outputDir =
        "results/20.6.1_adaptive_solver";

    std::filesystem::create_directories(outputDir);

    std::ofstream solutionFile(outputDir / "solution.csv");
    if (!solutionFile)
        throw std::runtime_error("Could not open solution.csv");

    solutionFile << std::setprecision(17);
    solutionFile << "t,y_position,y_velocity\n";

    // Save the initial condition.
    solutionFile << 0.0 << ","
                 << y(0) << ","
                 << y(1) << '\n';

    auto stats = SolveODE_Adaptive(
        stepper, T, tau0, tol, y,
        [&solutionFile](double t, VectorView<double> y)
        {
            solutionFile << t << ","
                         << y(0) << ","
                         << y(1) << '\n';
        });

    solutionFile.close();

    double error = std::sqrt(
        (y(0) - 1.0) * (y(0) - 1.0) +
        y(1) * y(1));

    std::ofstream summaryFile(outputDir / "summary.csv");
    if (!summaryFile)
        throw std::runtime_error("Could not open summary.csv");

    summaryFile << std::setprecision(17);
    summaryFile << "test,tolerance,final_time,final_position,final_velocity,"
                   "final_error,accepted_steps,rejected_steps\n";

    summaryFile << "MassSpring,"
                << tol << ","
                << T << ","
                << y(0) << ","
                << y(1) << ","
                << error << ","
                << stats.acceptedSteps << ","
                << stats.rejectedSteps << '\n';

    summaryFile.close();

    std::cout << "Results saved in "
              << outputDir << '\n';
    std::cout << "Final position: " << y(0) << '\n';
    std::cout << "Final velocity: " << y(1) << '\n';
    std::cout << "Final error: " << error << '\n';
    std::cout << "Accepted steps: " << stats.acceptedSteps << '\n';
    std::cout << "Rejected steps: " << stats.rejectedSteps << '\n';

    // Test Newton failure handling in the adaptive solver.
    testNewtonFailureRecovery();

    return 0;
}
