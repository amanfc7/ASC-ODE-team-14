// Exercise 19.5.1: try out and compare Runge-Kutta methods on the examples
// of the previous chapters.
//
// Methods: Gauss-Legendre s = 1, 2, 3 and Radau IIA s = 1, 2, 3
//          (ImplicitRungeKutta from the course, c from GaussLegendre / GaussRadau,
//           a and b from computeABfromC), and our explicit RK4 as reference.
//
// Example 1: RC circuit of Exercise 17.4.1 (same model, T = 0.1, N = 50 ... 2000)
//   Uc' = (cos(z) - Uc) / (RC),  z' = 100 pi,  Uc(0) = 0, z(0) = 0
//   exact solution with k = 1/(RC), w = 100 pi:
//   Uc(t) = ( k^2 cos(wt) + k w sin(wt) - k^2 exp(-kt) ) / (k^2 + w^2)
//
// Example 2: pendulum of Exercise 18.6 (l = 1, g = 9.81, alpha(0) = pi/4, alpha'(0) = 0)
//   energy  E = 1/2 alpha'^2 - g/l cos(alpha)  is constant for the exact solution

#include <iostream>
#include <fstream>
#include <filesystem>
#include <cmath>
#include <numbers>
#include <memory>
#include <string>
#include <vector>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>

using namespace ASC_ode;
namespace fs = std::filesystem;


// RC circuit, same model as in src/17.4.1_electric_network.cpp
class RCCircuit19 : public NonlinearFunction
{
  double m_RC;

public:
  RCCircuit19(double R, double C) : m_RC(R * C) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> y, VectorView<double> f) const override
  {
    f(0) = (std::cos(y(1)) - y(0)) / m_RC;
    f(1) = 100.0 * std::numbers::pi;
  }

  void evaluateDeriv(VectorView<double> y, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 0) = -1.0 / m_RC;
    df(0, 1) = -std::sin(y(1)) / m_RC;
  }
};


// pendulum alpha'' = -g/l sin(alpha) as first-order system, same as Exercise 18.6
class Pendulum19 : public NonlinearFunction
{
  double m_length;
  double m_gravity;

public:
  Pendulum19(double l, double g) : m_length(l), m_gravity(g) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -m_gravity / m_length * std::sin(x(0));
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 1) = 1;
    df(1, 0) = -m_gravity / m_length * std::cos(x(0));
  }
};


// a method = name + Butcher tableau
struct CompareMethod
{
  std::string name;
  bool isExplicit;
  Matrix<> a;
  Vector<> b;
  Vector<> c;
};

CompareMethod gaussLegendreMethod(int s)
{
  Vector<> c(s), w(s);
  GaussLegendre(c, w);
  auto [a, b] = computeABfromC(c);
  return { "Gauss-Legendre s=" + std::to_string(s), false, a, b, c };
}

CompareMethod radauMethod(int s)
{
  Vector<> c(s), w(s);
  GaussRadau(c, w);
  auto [a, b] = computeABfromC(c);
  return { "Radau IIA s=" + std::to_string(s), false, a, b, c };
}

std::unique_ptr<TimeStepper> makeStepper(const CompareMethod & m,
                                         std::shared_ptr<NonlinearFunction> rhs)
{
  if (m.isExplicit)
    return std::make_unique<ExplicitRungeKutta>(rhs, m.a, m.b, m.c);
  return std::make_unique<ImplicitRungeKutta>(rhs, m.a, m.b, m.c);
}


// exact capacitor voltage of the RC circuit
double exactRC(double R, double C, double t)
{
  double k = 1.0 / (R * C);
  double w = 100.0 * std::numbers::pi;
  return (k*k * std::cos(w*t) + k*w * std::sin(w*t) - k*k * std::exp(-k*t)) / (k*k + w*w);
}


void runMethodComparison()
{
  fs::path results_dir = "results/19.5.1_compare_methods";
  fs::create_directories(results_dir);

  std::vector<CompareMethod> methods;
  methods.push_back({ "Explicit RK4", true, RK4a, RK4b, RK4c });
  for (int s = 1; s <= 3; s++)
    methods.push_back(gaussLegendreMethod(s));
  for (int s = 1; s <= 3; s++)
    methods.push_back(radauMethod(s));


  // ---------------- Example 1: RC circuit ----------------
  struct Circuit { std::string name; double R, C; };
  std::vector<Circuit> circuits = { { "R1_C1", 1.0, 1.0 }, { "R100_C1e-6", 100.0, 1e-6 } };
  std::vector<int> stepCounts = { 50, 100, 200, 500, 1000, 2000 };
  double T = 0.1;

  std::ofstream rcSummary(results_dir / "rc_circuit_summary.csv");
  rcSummary.precision(10);
  rcSummary << "circuit,method,N,tau,final_voltage,exact_voltage,error,max_error\n";

  // full time history for the stiff circuit with N = 50 (large steps), for the plot
  std::ofstream rcHistory(results_dir / "rc_circuit_stiff_N50.csv");
  rcHistory.precision(10);
  rcHistory << "method,time,voltage,exact_voltage\n";

  std::cout << "\nExercise 19.5.1: RC circuit, final error |Uc_N - Uc(T)| at T = 0.1\n";

  for (const Circuit & circuit : circuits)
  {
    std::cout << "\n" << circuit.name << "\n";
    std::printf("  %-20s", "method");
    for (int N : stepCounts)
      std::printf("  N=%-8d", N);
    std::printf("\n");

    for (const CompareMethod & method : methods)
    {
      std::printf("  %-20s", method.name.c_str());
      for (int N : stepCounts)
      {
        double tau = T / N;
        auto rhs = std::make_shared<RCCircuit19>(circuit.R, circuit.C);
        auto stepper = makeStepper(method, rhs);
        Vector<> y = { 0.0, 0.0 };

        bool writeHistory = (circuit.name == "R100_C1e-6" && N == 50);
        if (writeHistory)
          rcHistory << method.name << "," << 0.0 << "," << y(0) << "," << 0.0 << "\n";

        double maxError = 0;     // largest error over all time steps
        for (int i = 0; i < N; i++)
        {
          stepper->doStep(tau, y);
          maxError = std::max(maxError, std::fabs(y(0) - exactRC(circuit.R, circuit.C, (i+1)*tau)));
          if (writeHistory)
            rcHistory << method.name << "," << (i+1)*tau << "," << y(0) << ","
                      << exactRC(circuit.R, circuit.C, (i+1)*tau) << "\n";
        }

        double exact = exactRC(circuit.R, circuit.C, T);
        double error = std::fabs(y(0) - exact);
        std::printf("  %10.2e", error);
        rcSummary << circuit.name << "," << method.name << "," << N << "," << tau << ","
                  << y(0) << "," << exact << "," << error << "," << maxError << "\n";
      }
      std::printf("\n");
    }
  }


  // ---------------- Example 2: pendulum, energy ----------------
  double l = 1.0, g = 9.81;
  double Tp = 100.0;                 // about 48 oscillations
  int Np = 1000;                     // tau = 0.1
  double tau = Tp / Np;

  auto energy = [&](VectorView<double> x)
  { return 0.5 * x(1) * x(1) - g / l * std::cos(x(0)); };

  std::ofstream penHistory(results_dir / "pendulum_energy.csv");
  penHistory.precision(10);
  penHistory << "method,time,energy_error\n";

  std::ofstream penSummary(results_dir / "pendulum_summary.csv");
  penSummary.precision(10);
  penSummary << "method,N,tau,T,max_energy_error,final_energy_error\n";

  std::cout << "\nExercise 19.5.1: pendulum, T = 100, N = 1000 (tau = 0.1)\n";
  std::printf("  %-20s  %16s  %16s\n", "method", "max |E - E0|", "final E - E0");

  for (const CompareMethod & method : methods)
  {
    auto rhs = std::make_shared<Pendulum19>(l, g);
    auto stepper = makeStepper(method, rhs);
    Vector<> x = { std::numbers::pi / 4.0, 0.0 };
    double E0 = energy(x);
    double maxError = 0;

    penHistory << method.name << "," << 0.0 << "," << 0.0 << "\n";
    for (int i = 0; i < Np; i++)
    {
      stepper->doStep(tau, x);
      double dE = energy(x) - E0;
      maxError = std::max(maxError, std::fabs(dE));
      penHistory << method.name << "," << (i+1)*tau << "," << dE << "\n";
    }
    double finalError = energy(x) - E0;

    std::printf("  %-20s  %16.3e  %16.3e\n", method.name.c_str(), maxError, finalError);
    penSummary << method.name << "," << Np << "," << tau << "," << Tp << ","
               << maxError << "," << finalError << "\n";
  }

  std::cout << "\nComparison results written to " << results_dir.string() << "\n";
}
