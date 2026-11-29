#include <iostream>
#include <fstream>
#include <numbers>
#include <memory>
#include <string>
#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;


class MassSpring : public NonlinearFunction
{
private:
  double mass;
  double stiffness;

public:
  MassSpring(double m, double k) : mass(m), stiffness(k) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    f(0) = x(1);
    f(1) = -stiffness/mass*x(0);
  }
  
  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    df = 0.0;
    df(0,1) = 1;
    df(1,0) = -stiffness/mass;
  }
};



int main(int argc, char* argv[])
{
  // Usage: ./build/test_ode METHOD STEPS OUTPUT_FILE [END_TIME]
  // Example: ./build/test_ode improved 100 results/improved_100.txt

  std::string method = (argc > 1) ? argv[1] : "explicit";
  int steps = (argc > 2) ? std::stoi(argv[2]) : 100;
  std::string filename = (argc > 3) ? argv[3] : "output_test_ode.txt";

  if (steps <= 0)
  {
    std::cerr << "Number of steps must be positive.\n";
    return 1;
  }

  double tend = (argc > 4)
    ? std::stod(argv[4])
    : 4 * std::numbers::pi;

  if (tend <= 0)
  {
    std::cerr << "End time must be positive.\n";
    return 1;
  }
  double tau = tend / steps;

  Vector<> y = { 1, 0 };
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

  std::unique_ptr<TimeStepper> stepper;

  if (method == "explicit")
    stepper = std::make_unique<ExplicitEuler>(rhs);
  else if (method == "improved")
    stepper = std::make_unique<ImprovedEuler>(rhs);
  else if (method == "implicit")
    stepper = std::make_unique<ImplicitEuler>(rhs);
  else if (method == "crank")
    stepper = std::make_unique<CrankNicolson>(rhs);
  else
  {
    std::cerr << "Unknown method: " << method << "\n";
    return 1;
  }

  std::ofstream outfile(filename);
  if (!outfile)
  {
    std::cerr << "Could not open output file: " << filename << "\n";
    return 1;
  }

  outfile << 0.0 << " " << y(0) << " " << y(1) << "\n";

  for (int i = 0; i < steps; i++)
  {
    stepper->doStep(tau, y);

    double t = (i + 1) * tau;
    outfile << t << " " << y(0) << " " << y(1) << "\n";
  }

  std::cout << "Method: " << method
            << ", steps: " << steps
            << ", tau: " << tau
            << "\nResults saved to " << filename << "\n";
}
