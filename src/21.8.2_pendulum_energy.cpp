// Exercise 21.8.2 e): energy of the pendulum over 1000 periods
//
// alpha'' = -g/l sin(alpha),  l = 1, g = 9.81, alpha(0) = pi/4, alpha'(0) = 0  (as in 18.6)
// Methods: explicit Euler, implicit Euler, Crank-Nicolson (our time steppers for the
// first-order system, right-hand side PendulumAD from 18.6) and Stoermer-Verlet
// (SolveODE_Verlet for the second-order equation).
// Energy (per m l^2):  E = 1/2 alpha'^2 - g/l cos(alpha)

#include <iostream>
#include <fstream>
#include <filesystem>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <memory>
#include <string>

#include <timestepper.hpp>
#include <Newmark.hpp>
#include "pendulum_ad.hpp"

using namespace ASC_ode;
namespace fs = std::filesystem;


// right-hand side for Stoermer-Verlet: the acceleration alpha'' = -g/l sin(alpha)
class PendulumAcceleration : public NonlinearFunction
{
  double m_length, m_gravity;
public:
  PendulumAcceleration (double length, double gravity) : m_length(length), m_gravity(gravity) {}
  size_t dimX() const override { return 1; }
  size_t dimF() const override { return 1; }
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = -m_gravity/m_length * std::sin(x(0));
  }
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df(0,0) = -m_gravity/m_length * std::cos(x(0));    // not used by Verlet
  }
};


// period of the pendulum:  T = 4 sqrt(l/g) K(k),  k = sin(alpha0/2),
// complete elliptic integral K(k) = pi / (2 AGM(1, sqrt(1-k^2)))  (arithmetic-geometric mean)
double pendulumPeriod (double l, double g, double alpha0)
{
  double a = 1, b = std::sqrt(1 - std::pow(std::sin(alpha0/2), 2));
  for (int i = 0; i < 20; i++)
    {
      double an = (a+b)/2;
      b = std::sqrt(a*b);
      a = an;
    }
  return 4*std::sqrt(l/g) * std::numbers::pi / (2*a);
}


void runPendulumEnergy()
{
  std::cout << "\n===== 21.8.2 e) pendulum energy over 1000 periods =====\n";

  fs::path results_dir = "results/21.8.2_pendulum_energy";
  fs::create_directories(results_dir);

  double l = 1, g = 9.81, alpha0 = std::numbers::pi/4;
  double period = pendulumPeriod(l, g, alpha0);
  int periods = 1000;
  int stepsPerPeriod = 100;
  double tend = periods*period;
  int steps = periods*stepsPerPeriod;
  double tau = tend/steps;
  int outputEvery = 10;           // write every 10th step ...
  int fullOutput = 5*stepsPerPeriod;  // ... but every step in the first 5 periods

  std::printf("period T = %.10f s, end time %.4f s, tau = T/%d = %.6e s, %d steps\n",
              period, tend, stepsPerPeriod, tau, steps);

  auto energy = [&] (double alpha, double omega) { return 0.5*omega*omega - g/l*std::cos(alpha); };
  double E0 = energy(alpha0, 0);

  std::ofstream csv(results_dir / "energy.csv");
  csv.precision(12);
  csv << "method,t,alpha,omega,energy\n";
  std::ofstream summary(results_dir / "summary.csv");
  summary.precision(12);
  summary << "method,tau,steps,energy_start,energy_end,min_energy,max_energy\n";

  auto report = [&] (const std::string & name, double Eend, double Emin, double Emax)
  {
    std::printf("%-18s E(0) = %.8f  E(end) = %.8f  min E = %.8f  max E = %.8f\n",
                name.c_str(), E0, Eend, Emin, Emax);
    summary << name << "," << tau << "," << steps << "," << E0 << "," << Eend << ","
            << Emin << "," << Emax << "\n";
  };

  // min and max of the energy in every period (every step is checked, not only the output)
  std::ofstream pcsv(results_dir / "energy_per_period.csv");
  pcsv.precision(12);
  pcsv << "method,period,min_energy,max_energy\n";
  double pmin = E0, pmax = E0;
  auto perPeriod = [&] (const std::string & name, int i, double E)
  {
    pmin = std::min(pmin, E);
    pmax = std::max(pmax, E);
    if (i % stepsPerPeriod == 0)
      {
        pcsv << name << "," << i/stepsPerPeriod << "," << pmin << "," << pmax << "\n";
        pmin = E;
        pmax = E;
      }
  };

  // the three time steppers on the first-order system x = (alpha, alpha')
  auto rhs = std::make_shared<PendulumAD>(l, g);
  std::string names[] = { "Explicit Euler", "Implicit Euler", "Crank-Nicolson" };
  for (int method = 0; method < 3; method++)
    {
      std::unique_ptr<TimeStepper> stepper;
      if (method == 0) stepper = std::make_unique<ExplicitEuler>(rhs);
      if (method == 1) stepper = std::make_unique<ImplicitEuler>(rhs);
      if (method == 2) stepper = std::make_unique<CrankNicolson>(rhs);

      Vector<> y = { alpha0, 0.0 };
      double Emin = E0, Emax = E0;
      pmin = pmax = E0;
      csv << names[method] << "," << 0.0 << "," << y(0) << "," << y(1) << "," << E0 << "\n";
      for (int i = 1; i <= steps; i++)
        {
          stepper->doStep(tau, y);
          double E = energy(y(0), y(1));
          Emin = std::min(Emin, E);
          Emax = std::max(Emax, E);
          perPeriod (names[method], i, E);
          if (i % outputEvery == 0 || i <= fullOutput)
            csv << names[method] << "," << i*tau << "," << y(0) << "," << y(1) << "," << E << "\n";
        }
      report (names[method], energy(y(0), y(1)), Emin, Emax);
    }

  // Stoermer-Verlet on the second-order equation
  {
    Vector<> x = { alpha0 }, dx = { 0.0 };
    double Emin = E0, Emax = E0;
    int i = 0;
    pmin = pmax = E0;
    csv << "Stoermer-Verlet," << 0.0 << "," << x(0) << "," << dx(0) << "," << E0 << "\n";
    SolveODE_Verlet (tend, steps, x, dx, std::make_shared<PendulumAcceleration>(l, g),
                     [&] (double t, VectorView<double> x)
                     {
                       // the callback is called after the step, dx is already v_{n+1}
                       i++;
                       double E = energy(x(0), dx(0));
                       Emin = std::min(Emin, E);
                       Emax = std::max(Emax, E);
                       perPeriod ("Stoermer-Verlet", i, E);
                       if (i % outputEvery == 0 || i <= fullOutput)
                         csv << "Stoermer-Verlet," << t << "," << x(0) << "," << dx(0) << "," << E << "\n";
                     });
    report ("Stoermer-Verlet", energy(x(0), dx(0)), Emin, Emax);
  }

  std::cout << "Results saved to " << results_dir.string() << "\n";
}
