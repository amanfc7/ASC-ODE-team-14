// Exercise 19.5.4: compute the Gauss points ourselves


#include <iostream>
#include <fstream>
#include <filesystem>
#include <vector>
#include <cmath>
#include <numbers>

#include <autodiff.hpp>
#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


// Legendre recurrence, same as in Exercise 18.5 (src/18.5_legendre_poly.cpp)
template <typename T>
void LegendrePolynomials19(int n, T x, std::vector<T>& P)
{
  P.resize(n + 1);
  P[0] = T(1);
  if (n == 0) return;
  P[1] = x;
  for (int k = 2; k <= n; ++k)
    P[k] = ((T(2 * k - 1) * x * P[k - 1]) - T(k - 1) * P[k - 2]) / T(k);
}


// one root of P_s by Newton's method, starting at x
double newtonLegendreRoot(int s, double x, int & iterations)
{
  std::vector<AutoDiff<1>> P;
  iterations = 0;

  for (int it = 0; it < 50; it++)
  {
    AutoDiff<1> x_ad = Variable<0>(x);      // x is the independent variable
    LegendrePolynomials19(s, x_ad, P);

    double value = P[s].value();            // P_s(x)
    double deriv = P[s].deriv()[0];         // P_s'(x), computed by AutoDiff

    double dx = value / deriv;
    x = x - dx;
    iterations++;

    if (std::fabs(dx) < 1e-15)
      break;
  }
  return x;
}


void runGaussPointsCheck()
{
  std::filesystem::path results_dir = "results/19.5.4_gauss_points";
  std::filesystem::create_directories(results_dir);
  std::ofstream csv(results_dir / "gauss_points.csv");
  csv << "s,j,c_newton,c_GaussLegendre,difference,newton_iterations\n";

  std::cout << "\nGauss points on [0,1]: Newton + AutoDiff vs. GaussLegendre\n";

  for (int s = 1; s <= 5; s++)
  {
    Vector<> cRef(s), wRef(s);
    GaussLegendre(cRef, wRef);

    std::cout << "\ns = " << s << "\n";
    std::cout << "   j      c (Newton)    c (GaussLegendre)   difference   iterations\n";

    for (int j = 0; j < s; j++)
    {
      double x0 = std::cos(std::numbers::pi * (j + 0.75) / (s + 0.5));   // initial guess
      int iterations;
      double x = newtonLegendreRoot(s, x0, iterations);
      double c = (1.0 - x) / 2.0;            // transform [-1,1] -> [0,1]

      double diff = std::fabs(c - cRef(j));
      std::printf("  %2d   %.15f   %.15f   %.2e   %d\n", j, c, cRef(j), diff, iterations);
      csv << s << "," << j << "," << c << "," << cRef(j) << "," << diff << "," << iterations << "\n";
    }
  }
}
