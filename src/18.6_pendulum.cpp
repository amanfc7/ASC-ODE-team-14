#include <iostream>
#include <fstream>
#include <filesystem>
#include <memory>
#include <numbers>
#include <string>
#include <nonlinfunc.hpp>
#include <autodiff.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

class PendulumAD : public NonlinearFunction
{
private:
  double m_length;
  double m_gravity;

public:
  PendulumAD(double length, double gravity=9.81) : m_length(length), m_gravity(gravity) {}

  size_t dimX() const override { return 2; }
  size_t dimF() const override { return 2; }
  
  void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    T_evaluate<double>(x, f);
  }

  void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    Vector<AutoDiff<2>> x_ad(2);
    Vector<AutoDiff<2>> f_ad(2);

    x_ad(0) = Variable<0>(x(0));
    x_ad(1) = Variable<1>(x(1));
    T_evaluate<AutoDiff<2>>(x_ad, f_ad);

    for (size_t i = 0; i < 2; i++)
      for (size_t j = 0; j < 2; j++)
         df(i,j) = f_ad(i).deriv()[j];
  }

  template <typename T>
  void T_evaluate (VectorView<T> x, VectorView<T> f) const

  {
    f(0) = x(1);
    f(1) = T(-m_gravity/m_length) * sin(x(0));
  }
};

int main(int argc, char* argv[]) {
  std::string method = (argc > 1) ? argv[1] : "improved";
  int steps = (argc > 2) ? std::stoi(argv[2]) : 1000;
  std::string filename = (argc > 3)
    ? argv[3]
    : "results/18.6_pendulum/pendulum_trajectory.txt";
  double end_time = (argc > 4) ? std::stod(argv[4]) : 10.0;

  if (steps <= 0 || end_time <= 0.0) {
    std::cerr << "Steps and end time must be positive.\n";
    return 1;
  }

  double step_size = end_time / steps;
  Vector<> state = { std::numbers::pi / 4.0, 0.0 };
  std::shared_ptr<NonlinearFunction> rhs = std::make_shared<PendulumAD>(1.0, 9.81);
  std::unique_ptr<TimeStepper> stepper;

  if (method == "explicit")
    stepper = std::make_unique<ExplicitEuler>(rhs);
  else if (method == "improved")
    stepper = std::make_unique<ImprovedEuler>(rhs);
  else if (method == "implicit")
    stepper = std::make_unique<ImplicitEuler>(rhs);
  else if (method == "crank")
    stepper = std::make_unique<CrankNicolson>(rhs);
  else {
    std::cerr << "Unknown method: " << method << "\n";
    return 1;
  }

  const std::filesystem::path output_path(filename);
  if (!output_path.parent_path().empty())
    std::filesystem::create_directories(output_path.parent_path());
  std::ofstream outfile(output_path);
  if (!outfile) {
    std::cerr << "Could not open output file: " << filename << "\n";
    return 1;
  }

  outfile.precision(16);
  outfile << "time angle angular_velocity j00 j01 j10 j11\n";
  Matrix<double> jacobian(2, 2);
  auto write_state = [&](double time) {
    rhs->evaluateDeriv(state, jacobian);
    outfile << time << " " << state(0) << " " << state(1) << " "
            << jacobian(0, 0) << " " << jacobian(0, 1) << " "
            << jacobian(1, 0) << " " << jacobian(1, 1) << "\n";
  };
  write_state(0.0);

  for (int step = 0; step < steps; ++step) {
    stepper->doStep(step_size, state);
    double time = (step + 1) * step_size;
    write_state(time);
  }

  std::cout << "Method: " << method
        << ", steps: " << steps
        << ", step size: " << step_size
        << "\nResults saved to " << filename << "\n";
}