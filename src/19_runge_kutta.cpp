// Exercise 19: Runge-Kutta methods
//
// Convergence test on the mass-spring system with m = k = 1, y(0) = (1, 0).
// We solve up to T = 2*pi, where the exact solution is y(T) = (1, 0).
// For every method we use N = 2^4, ..., 2^12 time-steps, compute the error
//   e(tau) = || y_N - y(T) ||
// and the measured order
//   p = log2( e(tau) / e(tau/2) ).

#include <iostream>
#include <fstream>
#include <filesystem>
#include <cmath>
#include <numbers>
#include <memory>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>

using namespace ASC_ode;
namespace fs = std::filesystem;


// right-hand side of the mass-spring system: x' = v, v' = -k/m x
class MassSpring19 : public NonlinearFunction
{
  double m_mass;
  double m_stiffness;

public:
  MassSpring19(double m, double k) : m_mass(m), m_stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }

  void evaluate(VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -m_stiffness / m_mass * x(0);
  }

  void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0, 1) = 1;
    df(1, 0) = -m_stiffness / m_mass;
  }
};


// one Butcher tableau, together with a name and the order from theory
struct RKMethod
{
  std::string name;
  bool isExplicit;
  Matrix<> a;
  Vector<> b;
  Vector<> c;
  int expectedOrder;
};


// Gauss-Legendre method with s stages: c = Gauss points, a and b from computeABfromC
RKMethod makeGaussLegendre(int s)
{
  Vector<> c(s), w(s);
  GaussLegendre(c, w);
  auto [a, b] = computeABfromC(c);
  return { "Gauss-Legendre s=" + std::to_string(s), false, a, b, c, 2*s };
}

// Radau IIA method with s stages: c = Radau points (last point is 1)
RKMethod makeRadauIIA(int s)
{
  Vector<> c(s), w(s);
  GaussRadau(c, w);
  auto [a, b] = computeABfromC(c);
  return { "Radau IIA s=" + std::to_string(s), false, a, b, c, 2*s-1 };
}


// solve up to T with N steps and return the error || y_N - y(T) ||
double solveAndGetError(const RKMethod & method,
                        std::shared_ptr<NonlinearFunction> rhs,
                        double T, int N)
{
  double tau = T / N;
  Vector<> y = { 1, 0 };

  std::unique_ptr<TimeStepper> stepper;
  if (method.isExplicit)
    stepper = std::make_unique<ExplicitRungeKutta>(rhs, method.a, method.b, method.c);
  else
    stepper = std::make_unique<ImplicitRungeKutta>(rhs, method.a, method.b, method.c);

  for (int i = 0; i < N; i++)
    stepper->doStep(tau, y);

  // exact solution at T = 2 pi is (1, 0)
  double ex = y(0) - 1.0;
  double ev = y(1) - 0.0;
  return std::sqrt(ex*ex + ev*ev);
}


// defined in 19_butcher_check.cpp (exercise: check computeABfromC)
void runButcherCheck();


int main()
{
  // part 1: check computeABfromC against the known Butcher tableaus
  runButcherCheck();

  // part 2: convergence test
  fs::path results_dir = "results/19_runge_kutta";
  fs::create_directories(results_dir);

  auto rhs = std::make_shared<MassSpring19>(1.0, 1.0);
  double T = 2 * std::numbers::pi;

  // list of all methods we test
  std::vector<RKMethod> methods;

  // explicit methods (exercise: ExplicitRungeKutta class)
  Matrix<> RK2a { { 0, 0 }, { 0.5, 0 } };   // explicit mid-point rule
  Vector<> RK2b { 0, 1 };
  Vector<> RK2c { 0, 0.5 };
  methods.push_back({ "Explicit RK2 (mid-point)", true, RK2a, RK2b, RK2c, 2 });
  methods.push_back({ "Explicit RK4 (classical)", true, RK4a, RK4b, RK4c, 4 });

  // implicit methods (exercise: measure the order of Gauss-Legendre and Radau IIA)
  for (int s = 1; s <= 3; s++)
    methods.push_back(makeGaussLegendre(s));
  for (int s = 1; s <= 3; s++)
    methods.push_back(makeRadauIIA(s));

  std::ofstream csv(results_dir / "convergence.csv");
  csv << "method,expected_order,N,tau,error,measured_order\n";

  for (const RKMethod & method : methods)
  {
    std::cout << "\n" << method.name
              << "   (expected order " << method.expectedOrder << ")\n";
    std::cout << "      N          tau          error     order\n";

    double errorOld = 0;
    for (int N = 16; N <= 4096; N *= 2)
    {
      double tau = T / N;
      double error = solveAndGetError(method, rhs, T, N);

      double order = 0;              // no order for the first N
      if (errorOld > 0)
        order = std::log2(errorOld / error);

      std::printf("%7d  %11.4e  %13.4e  %8.3f\n", N, tau, error, order);
      csv << method.name << "," << method.expectedOrder << "," << N << ","
          << tau << "," << error << "," << order << "\n";

      errorOld = error;
    }
  }

  std::cout << "\nResults written to " << (results_dir / "convergence.csv").string() << "\n";
}
