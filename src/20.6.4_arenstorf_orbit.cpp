
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <functional>

#include "explicitRK.hpp"
#include "20.6.1_embedded_timestepper.hpp"

using namespace ASC_ode;

constexpr double earthMoonDistanceKm = 384400.0;
constexpr double mu = 0.012277471;
constexpr double muHat = 1.0 - mu;
constexpr double finalTime = 17.0652166;


// Local diagnostic version of SolveODE_Adaptive.
// This leaves the shared 20.6.1 implementation unchanged.
AdaptiveSolverStats SolveODE_Adaptive_Debug(
    EmbeddedTimeStepper &stepper,
    double tend,
    double tau,
    double tol,
    VectorView<double> y,
    std::function<void(double, VectorView<double>)> callback = nullptr)
{
    if (tend < 0.0 || tau <= 0.0 || tol <= 0.0)
        throw std::invalid_argument("Invalid adaptive solver parameters");

    AdaptiveSolverStats stats;

    double t = 0.0;

    const double minTau = 1e-14;
    const double maxTau = tend > 0.0 ? tend : tau;

    while (t < tend)
    {
        tau = std::min(tau, tend - t);

        if (tau < minTau)
        {
            std::cerr << std::setprecision(17)
                      << "\nAdaptive solver diagnostic:"
                      << "\n  Current time: " << t
                      << "\n  Current time step: " << tau
                      << "\n  Final time: " << tend
                      << "\n  Tolerance: " << tol
                      << "\n  Accepted steps: " << stats.acceptedSteps
                      << "\n  Rejected steps: " << stats.rejectedSteps
                      << '\n';

            throw std::runtime_error(
                "Adaptive solver: time-step too small");
        }

        Vector<> ytrial = y;

        double error = 0.0;
        bool converged = true;

        try
        {
            error = stepper.doStepWithError(tau, ytrial);
        }
        catch (const std::exception &)
        {
            converged = false;
        }

        if (converged && std::isfinite(error) &&
            error <= tau * tol)
        {
            y = ytrial;
            t += tau;

            ++stats.acceptedSteps;

            if (callback)
                callback(t, y);

            double factor = 1.5;

            if (error > 0.0)
            {
                factor = std::pow(
                    0.5 * tau * tol / error,
                    1.0 / stepper.order());

                factor = std::clamp(factor, 0.5, 2.0);
            }

            tau = std::min(factor * tau, maxTau);
        }
        else
        {
            ++stats.rejectedSteps;

            double factor = 0.5;

            if (converged && std::isfinite(error) && error > 0.0)
            {
                factor = std::pow(
                    0.5 * tau * tol / error,
                    1.0 / stepper.order());

                factor = std::clamp(factor, 0.1, 0.5);
            }

            tau *= factor;
        }
    }

    return stats;
}


// State ordering:
// y = (x1, x1', x2, x2')
class ArenstorfOrbit : public NonlinearFunction
{
public:
    size_t dimX() const override { return 4; }
    size_t dimF() const override { return 4; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        const double x1 = y(0);
        const double v1 = y(1);
        const double x2 = y(2);
        const double v2 = y(3);

        const double r1Squared =
            (x1 + mu) * (x1 + mu) + x2 * x2;

        const double r2Squared =
            (x1 - muHat) * (x1 - muHat) + x2 * x2;

        const double r1 = std::pow(r1Squared, 1.5);
        const double r2 = std::pow(r2Squared, 1.5);

        f(0) = v1;

        f(1) =
            x1 + 2.0 * v2
            - muHat * (x1 + mu) / r1
            - mu * (x1 - muHat) / r2;

        f(2) = v2;

        f(3) =
            x2 - 2.0 * v1
            - muHat * x2 / r1
            - mu * x2 / r2;
    }

    void evaluateDeriv(VectorView<double>,
                       MatrixView<double> df) const override
    {
        // The adaptive Bogacki-Shampine and explicit RK4
        // methods used here do not require the Jacobian.
        df = 0.0;
    }
};


// Bogacki-Shampine embedded RK 3(2) tableau.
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


double finalPositionErrorKm(VectorView<double> numerical,
                            VectorView<double> reference)
{
    const double dx1 = numerical(0) - reference(0);
    const double dx2 = numerical(2) - reference(2);

    return std::sqrt(dx1 * dx1 + dx2 * dx2)
           * earthMoonDistanceKm;
}


Vector<> calculateReferenceSolution(
    const std::shared_ptr<ArenstorfOrbit>& rhs)
{
    // A tighter adaptive calculation is used as the reference.
    ExplicitRungeKutta referenceStepper(
        rhs, BS32a, BS32b, BS32b_hat, BS32c, 2);

    Vector<> reference(4);
    reference(0) = 0.994;
    reference(1) = 0.0;
    reference(2) = 0.0;
    reference(3) = -2.0015851063790825;

    const double referenceTolerance = 1e-7;
    const double initialTau = 1e-4;

    auto stats = SolveODE_Adaptive_Debug(
        referenceStepper,
        finalTime,
        initialTau,
        referenceTolerance,
        reference
    );

    std::cout << "Reference solution calculated.\n";
    std::cout << "Reference accepted steps: "
              << stats.acceptedSteps << '\n';
    std::cout << "Reference rejected steps: "
              << stats.rejectedSteps << "\n\n";

    return reference;
}


void calculateAdaptiveOrbit(
    const std::shared_ptr<ArenstorfOrbit>& rhs,
    VectorView<double> reference,
    const std::filesystem::path& outputDir)
{
    ExplicitRungeKutta adaptiveStepper(
        rhs, BS32a, BS32b, BS32b_hat, BS32c, 2);

    Vector<> y(4);
    y(0) = 0.994;
    y(1) = 0.0;
    y(2) = 0.0;
    y(3) = -2.0015851063790825;

    const double tolerance = 1e-6;
    const double initialTau = 1e-3;

    std::ofstream orbitFile(outputDir / "adaptive_orbit.csv");

    if (!orbitFile)
        throw std::runtime_error("Could not open adaptive_orbit.csv");

    orbitFile << std::setprecision(17);
    orbitFile << "t,x1,x2,tau\n";

    // Save the initial point.
    orbitFile << 0.0 << ","
              << y(0) << ","
              << y(2) << ","
              << 0.0 << '\n';

    double previousTime = 0.0;

    auto stats = SolveODE_Adaptive_Debug(
        adaptiveStepper,
        finalTime,
        initialTau,
        tolerance,
        y,
        [&orbitFile, &previousTime](
            double t, VectorView<double> state)
        {
            const double acceptedTau = t - previousTime;

            orbitFile << t << ","
                      << state(0) << ","
                      << state(2) << ","
                      << acceptedTau << '\n';

            previousTime = t;
        }
    );

    orbitFile.close();

    const double errorKm = finalPositionErrorKm(y, reference);

    std::cout << "Adaptive Bogacki-Shampine 3(2)\n";
    std::cout << "Final time: " << finalTime << '\n';
    std::cout << "Final position: ("
              << y(0) << ", " << y(2) << ")\n";
    std::cout << "Final position error: "
              << errorKm << " km\n";
    std::cout << "Accepted steps: "
              << stats.acceptedSteps << '\n';
    std::cout << "Rejected steps: "
              << stats.rejectedSteps << "\n\n";

    if (errorKm > 1.0)
    {
        std::cout
            << "WARNING: Adaptive result does not yet meet "
               "the 1 km target. Try a smaller tolerance.\n";
    }

    std::ofstream summaryFile(outputDir / "adaptive_summary.csv");

    if (!summaryFile)
        throw std::runtime_error("Could not open adaptive_summary.csv");

    summaryFile << std::setprecision(17);
    summaryFile
        << "method,tolerance,final_time,final_x1,final_x2,"
           "position_error_km,accepted_steps,rejected_steps\n";

    summaryFile << "BogackiShampine32,"
                << tolerance << ","
                << finalTime << ","
                << y(0) << ","
                << y(2) << ","
                << errorKm << ","
                << stats.acceptedSteps << ","
                << stats.rejectedSteps << '\n';
}


void calculateRK4(
    const std::shared_ptr<ArenstorfOrbit>& rhs,
    VectorView<double> reference,
    const std::filesystem::path& outputDir)
{
    ExplicitRungeKutta rk4(rhs, RK4a, RK4b, RK4c);

    const double targetErrorKm = 1.0;

    std::size_t numberOfSteps = 1024;
    const std::size_t maximumSteps = 1u << 24;

    double errorKm = 0.0;
    Vector<> y(4);

    while (numberOfSteps <= maximumSteps)
    {
        y(0) = 0.994;
        y(1) = 0.0;
        y(2) = 0.0;
        y(3) = -2.0015851063790825;

        const double tau =
            finalTime / static_cast<double>(numberOfSteps);

        for (std::size_t n = 0; n < numberOfSteps; ++n)
            rk4.doStep(tau, y);

        errorKm = finalPositionErrorKm(y, reference);

        std::cout << "RK4 steps: " << numberOfSteps
                  << ", final position error: "
                  << errorKm << " km\n";

        if (errorKm <= targetErrorKm)
            break;

        numberOfSteps *= 2;
    }

    if (errorKm > targetErrorKm)
        throw std::runtime_error(
            "RK4 did not reach the 1 km target within the step limit");

    const double tau =
        finalTime / static_cast<double>(numberOfSteps);

    std::cout << "\nClassical RK4 result\n";
    std::cout << "Constant time step: " << tau << '\n';
    std::cout << "Number of steps: " << numberOfSteps << '\n';
    std::cout << "Final position error: " << errorKm << " km\n\n";

    std::ofstream summaryFile(outputDir / "rk4_summary.csv");

    if (!summaryFile)
        throw std::runtime_error("Could not open rk4_summary.csv");

    summaryFile << std::setprecision(17);
    summaryFile
        << "method,constant_time_step,number_of_steps,"
           "final_time,final_x1,final_x2,position_error_km\n";

    summaryFile << "ClassicalRK4,"
                << tau << ","
                << numberOfSteps << ","
                << finalTime << ","
                << y(0) << ","
                << y(2) << ","
                << errorKm << '\n';
}


int main()
{
    const std::filesystem::path outputDir =
        "results/20.6.4_arenstorf_orbit";

    std::filesystem::create_directories(outputDir);

    auto rhs = std::make_shared<ArenstorfOrbit>();

    std::cout << "Arenstorf orbit: adaptive step-size control\n";
    std::cout << "Final time: " << finalTime << '\n';
    std::cout << "Target final position error: 1 km\n\n";

    Vector<> reference = calculateReferenceSolution(rhs);

    calculateAdaptiveOrbit(rhs, reference, outputDir);
    calculateRK4(rhs, reference, outputDir);

    std::cout << "Results saved in "
              << outputDir << '\n';

    return 0;
}
