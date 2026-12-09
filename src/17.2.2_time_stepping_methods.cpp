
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


// Mass-spring system from demos/test_ode.cpp
class MassSpring : public NonlinearFunction
{
private:
  double mass;
  double stiffness;

public:
  MassSpring(double m, double k)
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


// One experiment configuration
struct Experiment
{
  std::string name;
  double tend;
  int steps;
};


// Run one simulation and save its results
void runSimulation(
    TimeStepper& stepper,
    double tend,
    int steps,
    const fs::path& filename)
{
  double tau = tend / steps;

  // Initial position = 1, initial velocity = 0
  Vector<> y = {1.0, 0.0};

  std::ofstream outfile(filename);

  if (!outfile)
    throw std::runtime_error(
      "Could not open file: " + filename.string()
    );

  // Save initial condition
  outfile << 0.0 << " " << y(0) << " " << y(1) << "\n";

  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);

    double time = (i + 1) * tau;

    outfile << time << " "
            << y(0) << " "
            << y(1) << "\n";
  }

  outfile.close();

  std::cout << "Saved: " << filename << "\n";
}


void printResultsTable(
    const fs::path& results_dir,
    const std::vector<double>& end_times,
    const std::vector<int>& step_counts)
{
  std::ofstream csv(results_dir / "results_summary.csv");

  if (!csv)
    throw std::runtime_error("Could not create CSV file.");

  csv << std::setprecision(17);

  csv << "Method,T,Steps,Step size,Final position,"
         "Final velocity,Energy error,Final solution error\n";

  std::cout << "\n\nNUMERICAL RESULTS SUMMARY\n";
  std::cout << std::string(125, '-') << "\n";

  std::cout << std::left
            << std::setw(16) << "Method"
            << std::setw(10) << "T"
            << std::setw(8) << "Steps"
            << std::setw(12) << "Step size"
            << std::setw(14) << "Final x"
            << std::setw(14) << "Final v"
            << std::setw(14) << "Energy error"
            << std::setw(18) << "Solution error"
            << "\n";

  std::cout << std::string(125, '-') << "\n";

  for (int j = 0; j < 2; ++j)
  {
    std::string duration = (j == 0) ? "short" : "long";
    double T = end_times[j];

    for (int N : step_counts)
    {
      double tau = T / N;

      for (const std::string method :
           {"explicit_euler", "improved_euler"})
      {
        std::string filename =
            method + "_" + duration + "_N" +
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

        std::string method_name =
            (method == "explicit_euler")
            ? "Explicit Euler"
            : "Improved Euler";

        std::cout << std::left
                  << std::setw(16) << method_name
                  << std::setw(10) << T
                  << std::setw(8) << N
                  << std::setw(12) << tau
                  << std::setw(14) << x
                  << std::setw(14) << v
                  << std::setw(14) << energy_error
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

  std::cout << "\nCSV summary saved to: "
            << (results_dir / "results_summary.csv") << "\n";
}

void runTask1741();
void runTaskConvergence();
void runTaskElectricNetwork();

int main()
{
  // Create results directory automatically
  fs::path results_dir = "results/17.2.2_time_stepping_methods";
  fs::create_directories(results_dir);

  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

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

      std::cout << "\nRunning " << name
                << " (T = " << tend
                << ", steps = " << steps << ")\n";

      // Explicit Euler
      ExplicitEuler explicit_euler(rhs);

      runSimulation(
        explicit_euler,
        tend,
        steps,
        results_dir / ("explicit_euler_" + name + ".txt")
      );

      // Improved Euler
      ImprovedEuler improved_euler(rhs);

      runSimulation(
        improved_euler,
        tend,
        steps,
        results_dir / ("improved_euler_" + name + ".txt")
      );
    }
  }

  printResultsTable(results_dir, end_times, step_counts);
  
  std::cout << "\nAll Task 17 experiments completed.\n";

  std::cout << "\nStarting Exercise 17.4.1...\n";

  runTask1741();

  std::cout << "\nStarting convergence experiment...\n";
  runTaskConvergence();

  std::cout << "\nStarting electric network experiment...\n";
  runTaskElectricNetwork();

  return 0;
}
