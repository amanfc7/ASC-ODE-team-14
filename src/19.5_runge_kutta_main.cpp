// Exercise 19.5: Runge-Kutta methods
//
// One executable (task19) for all parts of Exercise 19.5:
//   19.5.2  check computeABfromC against the known Butcher tableaus
//   19.5.4  Gauss points with Legendre polynomials, AutoDiff and Newton's method
//   19.5.3  convergence orders of Gauss-Legendre, Radau IIA, RK2 and RK4
//           (this also covers 19.5.5, the order test of our ExplicitRungeKutta class)
//   19.5.1  comparison of the methods on the RC circuit and the pendulum

void runButcherCheck();       // src/19.5.2_butcher_check.cpp
void runConvergenceTest();    // src/19.5.3_convergence.cpp
void runGaussPointsCheck();   // src/19.5.4_gauss_points.cpp
void runMethodComparison();   // src/19.5.1_compare_methods.cpp

int main()
{
  runButcherCheck();
  runGaussPointsCheck();
  runConvergenceTest();
  runMethodComparison();
}
