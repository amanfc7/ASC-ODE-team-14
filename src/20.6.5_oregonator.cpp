
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

#include "explicitRK.hpp"
#include "implicitRK.hpp"

using namespace ASC_ode;

// Oregonator parameters
constexpr double k1 = 1.34;
constexpr double k2 = 1.6e9;
constexpr double k3 = 8.0e3;
constexpr double k4 = 4.0e7;
constexpr double k5 = 1.0;

constexpr double finalTime = 300.0;

// Initial concentrations
constexpr double initialC1 = 0.05;
constexpr double initialC2 = 1e-4;
constexpr double initialC3 = 1e-10;
constexpr double initialC4 = 0.1;
constexpr double initialC5 = 1e-4;

// Error control parameters
constexpr double absoluteTolerance = 1e-12;
constexpr double relativeTolerance = 1e-5;


// Oregonator system

class Oregonator : public NonlinearFunction
{
public:
    size_t dimX() const override { return 5; }
    size_t dimF() const override { return 5; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        const double c1 = y(0);
        const double c2 = y(1);
        const double c3 = y(2);
        const double c4 = y(3);
        const double c5 = y(4);

        f(0) =
            -k1 * c1 * c2
            -k3 * c1 * c3
            +k4 * c3 * c3;

        f(1) =
            -k1 * c1 * c2
            -k2 * c2 * c3
            +k5 * c5;

        f(2) =
            k1 * c1 * c2
            -k2 * c2 * c3
            +k3 * c1 * c3
            -2.0 * k4 * c3 * c3;

        f(3) =
            k1 * c1 * c2
            +2.0 * k2 * c2 * c3
            +k4 * c3 * c3;

        f(4) =
            k3 * c1 * c3
            -k5 * c5;
    }

    void evaluateDeriv(VectorView<double> y,
                       MatrixView<double> df) const override
    {
        const double c1 = y(0);
        const double c2 = y(1);
        const double c3 = y(2);

        df = 0.0;

        // f1
        df(0, 0) = -k1 * c2 - k3 * c3;
        df(0, 1) = -k1 * c1;
        df(0, 2) = -k3 * c1 + 2.0 * k4 * c3;

        // f2
        df(1, 0) = -k1 * c2;
        df(1, 1) = -k1 * c1 - k2 * c3;
        df(1, 2) = -k2 * c2;
        df(1, 4) = k5;

        // f3
        df(2, 0) = k1 * c2 + k3 * c3;
        df(2, 1) = k1 * c1 - k2 * c3;
        df(2, 2) =
            -k2 * c2 + k3 * c1 - 4.0 * k4 * c3;

        // f4
        df(3, 0) = k1 * c2;
        df(3, 1) = k1 * c1 + 2.0 * k2 * c3;
        df(3, 2) = 2.0 * k2 * c2 + 2.0 * k4 * c3;

        // f5
        df(4, 0) = k3 * c3;
        df(4, 2) = k3 * c1;
        df(4, 4) = -k5;
    }
};


// Bogacki-Shampine 3(2) tableau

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


// Statistics

struct SolverStats
{
    std::size_t acceptedSteps = 0;
    std::size_t rejectedSteps = 0;
};


// Scaled error norm

double scaledErrorNorm(
    VectorView<double> high,
    VectorView<double> low,
    VectorView<double> old,
    double atol,
    double rtol)
{
    double sum = 0.0;

    for (std::size_t i = 0; i < old.size(); ++i)
    {
        const double scale =
            atol + rtol * std::abs(old(i));

        const double difference =
            (high(i) - low(i)) / scale;

        sum += difference * difference;
    }

    return std::sqrt(sum / static_cast<double>(old.size()));
}


// Generic adaptive solver for two independent steppers
//
// The lower-order stepper estimates the error.
// The higher-order stepper supplies the accepted solution.

template <typename StepFunction>
SolverStats solveAdaptive(
    StepFunction stepPair,
    int lowerOrder,
    double initialTau,
    double atol,
    double rtol,
    VectorView<double> y,
    const std::string& method,
    const std::filesystem::path& outputFile)
{
    if (initialTau <= 0.0 || atol <= 0.0 ||
        rtol <= 0.0 || lowerOrder < 1)
    {
        throw std::invalid_argument(
            "Invalid adaptive solver parameters");
    }

    SolverStats stats;

    const double minTau = 1e-16;
    const double maxTau = finalTime;

    double t = 0.0;
    double tau = initialTau;

    std::ofstream file(outputFile);

    if (!file)
        throw std::runtime_error(
            "Could not open " + outputFile.string());

    file << std::setprecision(17);
    file << "t,c1,c2,c3,c4,c5,tau\n";

    file << t << ","
         << y(0) << ","
         << y(1) << ","
         << y(2) << ","
         << y(3) << ","
         << y(4) << ","
         << 0.0 << '\n';

    while (t < finalTime)
    {
        tau = std::min(tau, finalTime - t);

        if (tau < minTau)
        {
            std::cerr << "\n" << method
                      << " adaptive solver diagnostic:"
                      << "\nCurrent time: " << t
                      << "\nCurrent step size: " << tau
                      << "\nAccepted steps: "
                      << stats.acceptedSteps
                      << "\nRejected steps: "
                      << stats.rejectedSteps << '\n';

            throw std::runtime_error(
                method + ": time-step too small");
        }

        Vector<> yHigh = y;
        Vector<> yLow = y;

        double error = 0.0;
        bool converged = true;

        try
        {
            error = stepPair(tau, y, yHigh, yLow);

            // The error is already scaled, so the acceptance
            // threshold is 1 rather than tau * tolerance.
            if (!std::isfinite(error))
                converged = false;
        }
        catch (const std::exception&)
        {
            converged = false;
        }

        if (converged && error <= 1.0)
        {
            // Accept the higher-order solution.
            y = yHigh;
            t += tau;

            ++stats.acceptedSteps;

            file << t << ","
                 << y(0) << ","
                 << y(1) << ","
                 << y(2) << ","
                 << y(3) << ","
                 << y(4) << ","
                 << tau << '\n';

            double factor = 2.0;

            if (error > 1e-14)
            {
                factor =
                    0.9 * std::pow(
                        1.0 / error,
                        1.0 / (lowerOrder + 1));
            }

            factor = std::clamp(factor, 0.5, 2.0);

            tau = std::min(factor * tau, maxTau);
        }
        else
        {
            // Reject the step. The original y is unchanged.
            ++stats.rejectedSteps;

            double factor = 0.5;

            if (converged && error > 0.0)
            {
                factor =
                    0.9 * std::pow(
                        1.0 / error,
                        1.0 / (lowerOrder + 1));

                factor = std::clamp(factor, 0.1, 0.5);
            }

            tau *= factor;
        }

        const std::size_t totalSteps =
            stats.acceptedSteps + stats.rejectedSteps;

        if (totalSteps % 100000 == 0)
        {
            std::cout << method
                      << ": t = " << t
                      << ", accepted = "
                      << stats.acceptedSteps
                      << ", rejected = "
                      << stats.rejectedSteps << '\n';
        }
    }

    file.close();

    return stats;
}


// Main


int main()
{
    const std::filesystem::path outputDir =
        "results/20.6.5_oregonator";

    std::filesystem::create_directories(outputDir);

    auto rhs = std::make_shared<Oregonator>();

    // Initial state
    Vector<> initial(5);

    initial(0) = initialC1;
    initial(1) = initialC2;
    initial(2) = initialC3;
    initial(3) = initialC4;
    initial(4) = initialC5;

    std::cout << "Oregonator adaptive integration\n";
    std::cout << "Interval: [0, " << finalTime << "]\n";
    std::cout << "Absolute tolerance: "
              << absoluteTolerance << '\n';
    std::cout << "Relative tolerance: "
              << relativeTolerance << "\n\n";


    // 1. Explicit Bogacki-Shampine 3(2)

    std::cout << "Running explicit Bogacki-Shampine 3(2)...\n";

    ExplicitRungeKutta explicitStepper(
        rhs, BS32a, BS32b, BS32b_hat, BS32c, 2);

    Vector<> yExplicit = initial;

    auto explicitPair =
        [&explicitStepper,
        &atol = absoluteTolerance,
        &rtol = relativeTolerance](
            double tau,
            VectorView<double> old,
            VectorView<double> high,
            VectorView<double> low)
       {
            explicitStepper.doStepWithBothSolutions(
                tau, old, high, low);

            return scaledErrorNorm(
                high, low, old, atol, rtol);
        };

    // The embedded lower-order method has order 2.
    SolverStats explicitStats = solveAdaptive(
        explicitPair,
        2,
        1e-8,
        absoluteTolerance,
        relativeTolerance,
        yExplicit,
        "Explicit Bogacki-Shampine",
        outputDir / "explicit_solution.csv"
    );

    // 2. Implicit Euler + two-stage Radau IIA

    std::cout << "\nRunning implicit Euler + Radau IIA...\n";

    auto implicitEuler =
        std::make_shared<ImplicitEuler>(rhs);

    // Construct the two-stage Radau IIA tableau.
    Vector<> radauC(2);
    Vector<> radauWeights(2);

    GaussRadau(radauC, radauWeights);

    auto [radauA, radauB] =
        computeABfromC(radauC);

    ImplicitRungeKutta radauIIA(
        rhs, radauA, radauB, radauC);

    Vector<> yImplicit = initial;

    auto implicitPair =
        [&implicitEuler, &radauIIA, &atol = absoluteTolerance,
         &rtol = relativeTolerance](
            double tau,
            VectorView<double> old,
            VectorView<double> high,
            VectorView<double> low)
        {
            // Lower-order estimate: implicit Euler.
            low = old;
            implicitEuler->doStep(tau, low);

            // Higher-order accepted solution: Radau IIA.
            high = old;
            radauIIA.doStep(tau, high);

            return scaledErrorNorm(
                high, low, old, atol, rtol);
        };

    // Implicit Euler is order 1.
    SolverStats implicitStats = solveAdaptive(
        implicitPair,
        1,
        1e-8,
        absoluteTolerance,
        relativeTolerance,
        yImplicit,
        "Implicit Euler + Radau IIA",
        outputDir / "implicit_solution.csv"
    );


    // 3. Compare step counts

    std::ofstream summaryFile(
        outputDir / "step_comparison.csv");

    if (!summaryFile)
        throw std::runtime_error(
            "Could not open step_comparison.csv");

    summaryFile << std::setprecision(17);
    summaryFile
        << "method,accepted_steps,rejected_steps,total_attempts,"
           "final_c1,final_c2,final_c3,final_c4,final_c5\n";

    summaryFile << "BogackiShampine32,"
                << explicitStats.acceptedSteps << ","
                << explicitStats.rejectedSteps << ","
                << explicitStats.acceptedSteps
                   + explicitStats.rejectedSteps << ","
                << yExplicit(0) << ","
                << yExplicit(1) << ","
                << yExplicit(2) << ","
                << yExplicit(3) << ","
                << yExplicit(4) << '\n';

    summaryFile << "ImplicitEuler_RadauIIA,"
                << implicitStats.acceptedSteps << ","
                << implicitStats.rejectedSteps << ","
                << implicitStats.acceptedSteps
                   + implicitStats.rejectedSteps << ","
                << yImplicit(0) << ","
                << yImplicit(1) << ","
                << yImplicit(2) << ","
                << yImplicit(3) << ","
                << yImplicit(4) << '\n';

    summaryFile.close();

    // 4. Print results

    std::cout << "\n========== Step comparison ==========\n";

    std::cout << "\nExplicit Bogacki-Shampine 3(2)\n";
    std::cout << "Accepted steps: "
              << explicitStats.acceptedSteps << '\n';
    std::cout << "Rejected steps: "
              << explicitStats.rejectedSteps << '\n';

    std::cout << "\nImplicit Euler + Radau IIA\n";
    std::cout << "Accepted steps: "
              << implicitStats.acceptedSteps << '\n';
    std::cout << "Rejected steps: "
              << implicitStats.rejectedSteps << '\n';

    std::cout << "\nResults saved in "
              << outputDir << '\n';

    return 0;
}
