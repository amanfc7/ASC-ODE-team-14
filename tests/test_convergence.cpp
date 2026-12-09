
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <memory>
#include <numbers>
#include <string>

#include "nonlinfunc.hpp"
#include "timestepper.hpp"
#include "Newton.hpp"

using namespace ASC_ode;

// Mass-spring system with m = k = 1
class MassSpringTest : public NonlinearFunction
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

    void evaluateDeriv(VectorView<double> y,
                       MatrixView<double> df) const override
    {
        df = 0.0;
        df(0, 1) = 1.0;
        df(1, 0) = -1.0;
    }
};

// Calculate the final error for a given method and number of steps
template <typename Stepper>
double calculateFinalError(int N)
{
    const double T = 2.0 * std::numbers::pi;
    const double tau = T / N;

    auto rhs = std::make_shared<MassSpringTest>();
    Stepper stepper(rhs);

    Vector<> y = {1.0, 0.0};

    for (int i = 0; i < N; i++)
    {
        stepper.doStep(tau, y);
    }

    // Exact final solution at T = 2*pi is (1, 0)
    const double error_x = y(0) - 1.0;
    const double error_v = y(1);

    return std::sqrt(error_x * error_x + error_v * error_v);
}

// Measure and test the convergence order
template <typename Stepper>
void checkConvergenceOrder(double expectedOrder,
                           const std::string& methodName)
{
    // Use two consecutive step sizes:
    // tau = T/2048 and tau/2 = T/4096
    const double error_tau = calculateFinalError<Stepper>(2048);
    const double error_tau_half = calculateFinalError<Stepper>(4096);

    REQUIRE(error_tau > 0.0);
    REQUIRE(error_tau_half > 0.0);

    const double measuredOrder =
        std::log2(error_tau / error_tau_half);

    INFO("Method: " << methodName);
    INFO("Measured order: " << measuredOrder);
    INFO("Expected order: " << expectedOrder);

    REQUIRE(std::abs(measuredOrder - expectedOrder) <= 0.1);
}

// Automated convergence tests for all implemented methods
TEST_CASE("Time-stepping methods have the expected convergence order",
          "[convergence]")
{
    SECTION("Explicit Euler is first order")
    {
        checkConvergenceOrder<ExplicitEuler>(1.0, "Explicit Euler");
    }

    SECTION("Improved Euler is second order")
    {
        checkConvergenceOrder<ImprovedEuler>(2.0, "Improved Euler");
    }

    SECTION("Implicit Euler is first order")
    {
        checkConvergenceOrder<ImplicitEuler>(1.0, "Implicit Euler");
    }

    SECTION("Crank-Nicolson is second order")
    {
        checkConvergenceOrder<CrankNicolson>(2.0, "Crank-Nicolson");
    }
}
