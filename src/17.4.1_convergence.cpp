
#include <iostream>
#include <fstream>
#include <memory>
#include <filesystem>
#include <numbers>
#include <string>
#include <vector>
#include <stdexcept>
#include <iomanip>
#include <cmath>

#include "nonlinfunc.hpp"
#include "timestepper.hpp"

using namespace ASC_ode;
namespace fs = std::filesystem;


// Mass-spring system for the convergence experiment
class MassSpringConvergence : public NonlinearFunction
{
public:
  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> y, VectorView<double> f) const override
  {
    f(0) = y(1);
    f(1) = -y(0);
  }

  void evaluateDeriv(VectorView<double> y, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 1) = 1.0;
    df(1, 0) = -1.0;
  }
};


// Run one method up to T and calculate the final solution error
double calculateFinalError(
    TimeStepper& stepper,
    double T,
    int N)
{
  const double tau = T / N;

  Vector<> y = {1.0, 0.0};

  for (int i = 0; i < N; i++)
    stepper.doStep(tau, y);

  // Exact solution at T = 2*pi is (1, 0)
  const double exact_x = 1.0;
  const double exact_v = 0.0;

  return std::sqrt(
    (y(0) - exact_x) * (y(0) - exact_x) +
    (y(1) - exact_v) * (y(1) - exact_v)
  );
}


// Run the convergence experiment for all four methods
void runConvergenceExperiment()
{
  const double T = 2.0 * std::numbers::pi;

  const std::vector<int> step_counts =
  {
    16, 32, 64, 128, 256, 512, 1024, 2048, 4096
  };

  const fs::path results_dir = "results/17.4.1_convergence";

  fs::create_directories(results_dir);

  std::ofstream csv(results_dir / "convergence_errors.csv");

  if (!csv)
    throw std::runtime_error("Could not create convergence CSV file.");

  csv << std::setprecision(17);
  csv << "Method,N,tau,Error\n";

  auto rhs = std::make_shared<MassSpringConvergence>();

  std::cout << "\n========================================\n";
  std::cout << "CONVERGENCE EXPERIMENT\n";
  std::cout << "========================================\n";

  std::cout << "Final time T = " << T << "\n";
  std::cout << "Initial condition y(0) = (1, 0)\n";
  std::cout << "Exact final solution y(T) = (1, 0)\n\n";

  std::cout << std::left
            << std::setw(22) << "Method"
            << std::setw(10) << "N"
            << std::setw(18) << "Step size"
            << std::setw(20) << "Final error"
            << "\n";

  std::cout << std::string(70, '-') << "\n";

  for (int N : step_counts)
  {
    const double tau = T / N;

    // Explicit Euler
    {
      ExplicitEuler stepper(rhs);
      double error = calculateFinalError(stepper, T, N);

      csv << "Explicit Euler,"
          << N << "," << tau << "," << error << "\n";

      std::cout << std::left
                << std::setw(22) << "Explicit Euler"
                << std::setw(10) << N
                << std::setw(18) << tau
                << std::setw(20) << error << "\n";
    }

    // Improved Euler (Explicit Midpoint)
    {
      ImprovedEuler stepper(rhs);
      double error = calculateFinalError(stepper, T, N);

      csv << "Improved Euler,"
          << N << "," << tau << "," << error << "\n";

      std::cout << std::left
                << std::setw(22) << "Improved Euler"
                << std::setw(10) << N
                << std::setw(18) << tau
                << std::setw(20) << error << "\n";
    }

    // Implicit Euler
    {
      ImplicitEuler stepper(rhs);
      double error = calculateFinalError(stepper, T, N);

      csv << "Implicit Euler,"
          << N << "," << tau << "," << error << "\n";

      std::cout << std::left
                << std::setw(22) << "Implicit Euler"
                << std::setw(10) << N
                << std::setw(18) << tau
                << std::setw(20) << error << "\n";
    }

    // Crank-Nicolson
    {
      CrankNicolson stepper(rhs);
      double error = calculateFinalError(stepper, T, N);

      csv << "Crank-Nicolson,"
          << N << "," << tau << "," << error << "\n";

      std::cout << std::left
                << std::setw(22) << "Crank-Nicolson"
                << std::setw(10) << N
                << std::setw(18) << tau
                << std::setw(20) << error << "\n";
    }
  }

  csv.close();

  std::cout << std::string(70, '-') << "\n";
  std::cout << "\nConvergence data saved to: "
            << (results_dir / "convergence_errors.csv") << "\n";

  std::cout << "\nConvergence experiment completed.\n";
}


// Called from the main Task 17 executable
void runTaskConvergence()
{
  runConvergenceExperiment();
}
