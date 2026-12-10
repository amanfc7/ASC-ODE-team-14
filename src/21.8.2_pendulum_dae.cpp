// Exercise 21.8.2 g): the pendulum as a differential-algebraic equation (DAE)
//
// One fix at the origin, one mass m = 1, one distance constraint of length l = 1, gravity.
// Unknowns: the position p in R^2 and the Lagrange parameter lambda:
//   m p'' = m g + 2 lambda p          (constraint force lambda * grad c)
//   0     = c(p) = |p|^2 - l^2
// Solved with the generalized-alpha method for rho_inf = 1 and rho_inf = 0.8, starting at
// alpha0 = pi/4 at rest (as in 18.6).
//
// Physical check: the rod force (tension) is  T = m g cos(alpha) + m |v|^2 / l, and the
// constraint force 2 lambda p has length 2 |lambda| l, pointing to the fix, so
//   lambda_phys = -T / (2 l).
//
// Two starts:
//   consistent:   lambda(0) from c''(0) = 0  (ComputeConsistentStart)
//   inconsistent: lambda(0) = 0, a(0) = g    (the constraint force is missing at t = 0)
// With rho_inf = 1 the generalized-alpha method has no numerical damping: the oscillation
// of lambda can grow until Newton's method fails. Then the run stops at that time
// (we catch the exception and write the time into summary.csv).

#include <iostream>
#include <fstream>
#include <filesystem>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <string>
#include <stdexcept>

#include <mass_spring.hpp>
#include <Newmark.hpp>

namespace fs = std::filesystem;


void runPendulumDAE()
{
  std::cout << "\n===== 21.8.2 g) pendulum as DAE, generalized alpha with rho_inf = 1 and 0.8 =====\n";

  fs::path results_dir = "results/21.8.2_pendulum_dae";
  fs::create_directories(results_dir);

  double l = 1, g = 9.81, m = 1, alpha0 = std::numbers::pi/4;
  double tend = 10;
  int steps = 1000;

  std::ofstream csv(results_dir / "pendulum_dae.csv");
  csv.precision(12);
  csv << "start,rhoinf,t,x,y,lambda,c,lambda_phys,energy\n";
  std::ofstream summary(results_dir / "summary.csv");
  summary.precision(12);
  summary << "start,rhoinf,tau,lambda_start,max_abs_c,max_abs_lambda_minus_phys,"
             "max_abs_lambda_minus_phys_after_1s,energy_start,energy_end,last_time,newton_failed\n";

  for (std::string start : { "consistent", "inconsistent" })
    for (double rhoinf : { 1.0, 0.8 })
      {
        MassSpringSystem<2> mss;
        mss.setGravity ( {0,-g} );
        auto fix = mss.addFix ( { {0.0, 0.0} } );
        auto mA = mss.addMass ( { m, { l*std::sin(alpha0), -l*std::cos(alpha0) } } );
        mss.addConstraint ( { l, {mA, fix} } );

        auto func = std::make_shared<MSS_Function<2>> (mss);
        auto mass = std::make_shared<Projector> (3, 0, 2);
        Vector<> x(3), dx(3), ddx(3);       // (p_x, p_y, lambda)
        ComputeConsistentStart (mss, x, dx, ddx);
        if (start == "inconsistent")
          {
            x(2) = 0;                       // no rod force at the start
            ddx(0) = 0;                     // free fall
            ddx(1) = -g;
          }

        double maxc = 0, maxdl = 0, maxdlLate = 0, E0 = 0, E = 0, lastTime = 0;
        auto write = [&] (double t)
        {
          Vector<> f(3);
          func->evaluate (x, f);
          double c = f(2);
          double alpha = std::atan2(x(0), -x(1));
          double v2 = dx(0)*dx(0) + dx(1)*dx(1);
          double lambdaPhys = -(m*g*std::cos(alpha) + m*v2/l) / (2*l);
          E = 0.5*m*v2 + m*g*x(1);
          if (t == 0) E0 = E;
          lastTime = t;
          maxc = std::max(maxc, std::fabs(c));
          maxdl = std::max(maxdl, std::fabs(x(2)-lambdaPhys));
          if (t > 1) maxdlLate = std::max(maxdlLate, std::fabs(x(2)-lambdaPhys));
          csv << start << "," << rhoinf << "," << t << "," << x(0) << "," << x(1) << ","
              << x(2) << "," << c << "," << lambdaPhys << "," << E << "\n";
        };

        double lambda0 = x(2);
        write (0);
        bool failed = false;
        try
          {
            SolveODE_Alpha (tend, steps, rhoinf, x, dx, ddx, func, mass,
                            [&] (double t, VectorView<double>) { write (t); });
          }
        catch (std::domain_error & e)       // "Newton did not converge"
          {
            failed = true;
          }

        std::printf("%-12s rho_inf = %.1f  lambda(0) = %9.6f  max|c| = %.3e  "
                    "max|lambda-lambda_phys| = %.3e (t > 1: %.3e)  E(0) = %.6f  E(%.2f) = %.6f%s\n",
                    start.c_str(), rhoinf, lambda0, maxc, maxdl, maxdlLate, E0, lastTime, E,
                    failed ? "  NEWTON FAILED" : "");
        summary << start << "," << rhoinf << "," << tend/steps << "," << lambda0 << ","
                << maxc << "," << maxdl << "," << maxdlLate << "," << E0 << "," << E << ","
                << lastTime << "," << failed << "\n";
      }

  std::cout << "Results saved to " << results_dir.string() << "\n";
}
