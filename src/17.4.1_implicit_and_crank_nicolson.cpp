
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
#include <utility>

#include "nonlinfunc.hpp"
#include "timestepper.hpp"

using namespace ASC_ode;
namespace fs = std::filesystem;


// Mass-spring system
class MassSpring1741 : public NonlinearFunction
{
private:
  double mass;
  double stiffness;

public:
  MassSpring1741(double m, double k)
    : mass(m), stiffness(k)
  {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -stiffness / mass * x(0);
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 1) = 1.0;
    df(1, 0) = -stiffness / mass;
  }
};


// Run one simulation and save time, position and velocity
void runMassSpringSimulation1741(
    TimeStepper& stepper,
    double tend,
    int steps,
    const fs::path& filename)
{
  double tau = tend / steps;

  Vector<> y = {1.0, 0.0};

  std::ofstream outfile(filename);

  if (!outfile)
    throw std::runtime_error(
      "Could not open file: " + filename.string()
    );

  outfile << std::setprecision(17);

  outfile << 0.0 << " " << y(0) << " " << y(1) << "\n";

  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);

    double time = (i + 1) * tau;

    outfile << time << " "
            << y(0) << " "
            << y(1) << "\n";
  }

  std::cout << "Saved: " << filename << "\n";
}


// Print and save summary results for all four methods
void printMassSpringSummary1741(
    const fs::path& results_dir,
    const std::vector<double>& end_times,
    const std::vector<int>& step_counts)
{
  std::ofstream csv(results_dir / "mass_spring_summary.csv");

  if (!csv)
    throw std::runtime_error("Could not create mass spring summary CSV.");

  csv << std::setprecision(17);

  csv << "Method,T,Steps,Step size,Final position,"
         "Final velocity,Energy error,Final solution error\n";

  std::cout << "\n\nEXERCISE 17.4.1: MASS-SPRING RESULTS\n";
  std::cout << std::string(125, '-') << "\n";

  std::cout << std::left
            << std::setw(20) << "Method"
            << std::setw(12) << "T"
            << std::setw(10) << "Steps"
            << std::setw(14) << "Step size"
            << std::setw(14) << "Final x"
            << std::setw(14) << "Final v"
            << std::setw(16) << "Energy error"
            << std::setw(18) << "Solution error"
            << "\n";

  std::cout << std::string(125, '-') << "\n";

  const std::vector<std::pair<std::string, std::string>> methods =
  {
    {"Explicit Euler", "explicit_euler"},
    {"Improved Euler", "improved_euler"},
    {"Implicit Euler", "implicit_euler"},
    {"Crank-Nicolson", "crank_nicolson"}
  };

  for (int j = 0; j < 2; ++j)
  {
    std::string duration = (j == 0) ? "short" : "long";
    double T = end_times[j];

    for (int N : step_counts)
    {
      double tau = T / N;

      for (const auto& [method_name, filename_prefix] : methods)
      {
        std::string filename =
          filename_prefix + "_" + duration + "_N" +
          std::to_string(N) + ".txt";

        std::ifstream file(results_dir / filename);

        if (!file)
          throw std::runtime_error("Could not read: " + filename);

        double time = 0.0;
        double x = 0.0;
        double v = 0.0;

        while (file >> time >> x >> v) {}

        double energy = 0.5 * (x * x + v * v);
        double energy_error = std::abs(energy - 0.5);

        double exact_x = std::cos(T);
        double exact_v = -std::sin(T);

        double solution_error = std::sqrt(
          (x - exact_x) * (x - exact_x) +
          (v - exact_v) * (v - exact_v)
        );

        std::cout << std::left
                  << std::setw(20) << method_name
                  << std::setw(12) << T
                  << std::setw(10) << N
                  << std::setw(14) << tau
                  << std::setw(14) << x
                  << std::setw(14) << v
                  << std::setw(16) << energy_error
                  << std::setw(18) << solution_error
                  << "\n";

        csv << method_name << ","
            << T << ","
            << N << ","
            << tau << ","
            << x << ","
            << v << ","
            << energy_error << ","
            << solution_error << "\n";
      }
    }
  }

  std::cout << std::string(125, '-') << "\n";

  csv.close();

  std::cout << "\nSummary saved to: "
            << (results_dir / "mass_spring_summary.csv") << "\n";
}


// Run mass-spring experiments with all four methods
void runMassSpringExperiments1741(const fs::path& results_dir)
{
  auto rhs = std::make_shared<MassSpring1741>(1.0, 1.0);

  const std::vector<int> step_counts =
  {
    100, 200, 500, 1000, 2000
  };

  const std::vector<double> end_times =
  {
    4.0 * std::numbers::pi,
    20.0 * std::numbers::pi
  };

  for (int time_index = 0; time_index < 2; time_index++)
  {
    double tend = end_times[time_index];

    std::string duration =
      (time_index == 0) ? "short" : "long";

    for (int steps : step_counts)
    {
      std::string name =
        duration + "_N" + std::to_string(steps);

      std::cout << "\nExercise 17.4.1 mass-spring: "
                << name
                << " (T = " << tend
                << ", steps = " << steps << ")\n";

      ExplicitEuler explicit_euler(rhs);

      runMassSpringSimulation1741(
        explicit_euler,
        tend,
        steps,
        results_dir / ("explicit_euler_" + name + ".txt")
      );

      ImprovedEuler improved_euler(rhs);

      runMassSpringSimulation1741(
        improved_euler,
        tend,
        steps,
        results_dir / ("improved_euler_" + name + ".txt")
      );

      ImplicitEuler implicit_euler(rhs);

      runMassSpringSimulation1741(
        implicit_euler,
        tend,
        steps,
        results_dir / ("implicit_euler_" + name + ".txt")
      );

      CrankNicolson crank_nicolson(rhs);

      runMassSpringSimulation1741(
        crank_nicolson,
        tend,
        steps,
        results_dir / ("crank_nicolson_" + name + ".txt")
      );
    }
  }

  printMassSpringSummary1741(
    results_dir,
    end_times,
    step_counts
  );
}


// Called by the main() function in the 17.2.2 source file
void runTask1741()
{
  fs::path results_dir = "results/17.4.1_time_stepping_methods";

  // Create the results directory only once
  fs::create_directories(results_dir);

  std::cout << "\n========================================\n";
  std::cout << "Exercise 17.4.1\n";
  std::cout << "========================================\n";

  runMassSpringExperiments1741(results_dir);

  std::cout << "\nExercise 17.4.1 mass-spring experiments completed.\n";
}
