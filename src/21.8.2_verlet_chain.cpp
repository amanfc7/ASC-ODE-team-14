// Exercise 21.8.2 f): Stoermer-Verlet for a mass-spring chain, largest stable time step
//
// A chain of 10 masses (m = 1) and springs (length 1, stiffness 1000) hangs from a fix.
//   1. equilibrium x_eq: Newton's method for MSS_Function(x) = 0 (exact derivative)
//   2. linearization  x'' = J (x - x_eq),  J = exact derivative at x_eq.
//      omega_max^2 = largest eigenvalue of -J (power iteration),
//      Stoermer-Verlet is stable for tau * omega_max < 2  =>  tau_max = 2 / omega_max
//   3. experiment: start at x_eq plus a small perturbation, run Stoermer-Verlet and call
//      the run unstable if a mass moves further than 1 from x_eq. Bisection on tau.
// J is written to jacobian.csv, src/21.8.2_verlet_chain_plot.py checks the eigenvalue
// with numpy.linalg.eigvals.

#include <iostream>
#include <fstream>
#include <filesystem>
#include <random>
#include <cmath>
#include <cstdio>

#include <mass_spring.hpp>
#include <Newmark.hpp>

namespace fs = std::filesystem;


// largest eigenvalue of A by power iteration:  v <- A v / |A v|,  lambda = v . A v
static double powerIteration (MatrixView<double> A, int & iterations)
{
  size_t n = A.rows();
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  Vector<> v(n);
  for (size_t i = 0; i < n; i++)
    v(i) = dist(gen);
  v = 1/norm(v) * v;

  double lambda = 0;
  for (iterations = 1; iterations <= 1000000; iterations++)
    {
      Vector<> w = A*v;
      double lambdaNew = dot(v, w);      // Rayleigh quotient, |v| = 1
      v = 1/norm(w) * w;
      if (std::fabs(lambdaNew-lambda) < 1e-14*std::fabs(lambdaNew))
        return lambdaNew;
      lambda = lambdaNew;
    }
  return lambda;
}


// largest distance of a coordinate from the equilibrium
static double maxDeviation (VectorView<double> x, VectorView<double> xeq)
{
  double m = 0;
  for (size_t i = 0; i < x.size(); i++)
    m = std::max(m, std::fabs(x(i)-xeq(i)));
  return m;
}


void runVerletChain()
{
  std::cout << "\n===== 21.8.2 f) Stoermer-Verlet: largest stable time step of a chain =====\n";

  fs::path results_dir = "results/21.8.2_verlet_chain";
  fs::create_directories(results_dir);

  // the hanging chain
  int numMasses = 10;
  double k = 1000, m = 1;
  MassSpringSystem<2> mss;
  mss.setGravity ( {0,-9.81} );
  Connector prev = mss.addFix ( { {0.0, 0.0} } );
  // start slightly stretched (y = -1.1 i): for unstretched springs the lateral stiffness
  // k (1 - l/r) is zero and the Jacobian in Newton's method would be singular
  for (int i = 1; i <= numMasses; i++)
    {
      auto mi = mss.addMass ( { m, {0.0, -1.1*i} } );
      mss.addSpring ( { 1, k, {prev, mi} } );
      prev = mi;
    }

  auto func = std::make_shared<MSS_Function<2>> (mss);
  size_t n = func->dimX();

  // 1. equilibrium: accelerations = 0
  Vector<> xeq(n), dx(n), ddx(n);
  mss.getState (xeq, dx, ddx);           // initial guess for Newton
  NewtonSolver (func, xeq, 1e-10, 50);
  Vector<> res(n);
  func->evaluate (xeq, res);
  std::printf("equilibrium: |f(x_eq)| = %.3e, lowest mass at y = %.10f\n",
              norm(res), xeq(n-1));

  // 2. linearization
  Matrix<double> J(n, n), A(n, n);
  func->evaluateDeriv (xeq, J);
  A = -1.0*J;
  int iterations;
  double omega2 = powerIteration (A, iterations);
  double omegaMax = std::sqrt(omega2);
  double tauTheory = 2/omegaMax;
  std::printf("power iteration: omega_max^2 = %.12f (%d iterations), omega_max = %.10f, "
              "tau_max = 2/omega_max = %.10f\n", omega2, iterations, omegaMax, tauTheory);

  std::ofstream jcsv(results_dir / "jacobian.csv");
  jcsv.precision(17);
  for (size_t i = 0; i < n; i++)
    {
      for (size_t j = 0; j < n; j++)
        jcsv << (j ? "," : "") << J(i,j);
      jcsv << "\n";
    }

  // 3. experiment: fixed small random perturbation, fixed number of steps
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> dist(-1e-3, 1e-3);
  Vector<> perturbation(n);
  for (size_t i = 0; i < n; i++)
    perturbation(i) = dist(gen);
  int steps = 20000;

  auto isStable = [&] (double tau)
  {
    Vector<> x = xeq + perturbation;
    Vector<> v(n);
    v = 0.0;
    double maxdev = 0;
    SolveODE_Verlet (steps*tau, steps, x, v, func,
                     [&] (double, VectorView<double> x)
                     { maxdev = std::max(maxdev, maxDeviation(x, xeq)); });
    return maxdev < 1;             // also false for nan
  };

  std::ofstream bcsv(results_dir / "bisection.csv");
  bcsv.precision(17);
  bcsv << "iteration,tau,stable,tau_low,tau_high\n";
  double lo = 0.001, hi = 1;       // stable and unstable start values
  std::printf("tau = %.3f stable: %d,  tau = %.3f stable: %d\n", lo, isStable(lo), hi, isStable(hi));
  for (int it = 1; it <= 40; it++)
    {
      double mid = (lo+hi)/2;
      bool stable = isStable(mid);
      if (stable) lo = mid; else hi = mid;
      bcsv << it << "," << mid << "," << stable << "," << lo << "," << hi << "\n";
    }
  double tauMeasured = lo;
  std::printf("bisection (%d steps per run): tau_max measured = %.10f, theory = %.10f, "
              "relative difference = %.3e\n", steps, tauMeasured, tauTheory,
              (tauMeasured-tauTheory)/tauTheory);

  std::ofstream summary(results_dir / "summary.csv");
  summary.precision(17);
  summary << "masses,stiffness,mass,omega_max_sq,power_iterations,omega_max,tau_theory,"
             "tau_measured,relative_difference,steps_per_run\n";
  summary << numMasses << "," << k << "," << m << "," << omega2 << "," << iterations << ","
          << omegaMax << "," << tauTheory << "," << tauMeasured << ","
          << (tauMeasured-tauTheory)/tauTheory << "," << steps << "\n";

  // deviation from equilibrium over time, slightly below and above tau_max
  std::ofstream dcsv(results_dir / "deviation.csv");
  dcsv.precision(12);
  dcsv << "factor,step,t,max_deviation\n";
  for (double factor : { 0.98, 1.02 })
    {
      double tau = factor*tauTheory;
      Vector<> x = xeq + perturbation;
      Vector<> v(n);
      v = 0.0;
      int step = 0;
      dcsv << factor << ",0,0," << maxDeviation(x, xeq) << "\n";
      SolveODE_Verlet (200*tau, 200, x, v, func,
                       [&] (double t, VectorView<double> x)
                       {
                         step++;
                         double dev = maxDeviation(x, xeq);
                         if (dev < 1e3)          // stop writing after the blow-up
                           dcsv << factor << "," << step << "," << t << "," << dev << "\n";
                       });
    }

  std::cout << "Results saved to " << results_dir.string() << "\n";
}
