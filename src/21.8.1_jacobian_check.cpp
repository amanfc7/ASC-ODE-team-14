// Exercise 21.8.1 c): exact derivative of MSS_Function
//
// The exact derivative (evaluateDeriv) is compared with the numerical derivative
// (evaluateDerivNumerical, central differences with eps = 1e-8) for several random
// states. The test system contains everything that contributes to the Jacobian:
// springs between masses, springs to a fix, distance constraints between masses and
// a distance constraint to a fix.

#include <iostream>
#include <fstream>
#include <filesystem>
#include <random>
#include <cmath>
#include <cstdio>

#include <mass_spring.hpp>

namespace fs = std::filesystem;


// maximal absolute entry of a matrix
static double maxAbs (MatrixView<double> a)
{
  double m = 0;
  for (size_t i = 0; i < a.rows(); i++)
    for (size_t j = 0; j < a.cols(); j++)
      m = std::max(m, std::fabs(a(i,j)));
  return m;
}


template <int D>
static void checkSystem (MassSpringSystem<D> & mss, const std::string & name,
                         int numStates, std::mt19937 & gen, std::ofstream & csv)
{
  MSS_Function<D> func(mss);
  size_t n = func.dimX();
  std::uniform_real_distribution<double> dist(-1.0, 1.0);

  Vector<> x(n);
  Matrix<double> exact(n, n), numeric(n, n), diff(n, n);

  std::printf("\n%s: %d masses, %d springs, %d constraints, dimension %d\n",
              name.c_str(), int(mss.masses().size()), int(mss.springs().size()),
              int(mss.constraints().size()), int(n));
  std::printf("%6s %16s %16s %16s\n", "state", "max|J_exact|", "max|J_ex-J_num|", "relative");

  for (int s = 0; s < numStates; s++)
    {
      // random positions in [-1,1]^D around the masses, random lambda in [-1,1]
      for (size_t i = 0; i < n; i++)
        x(i) = dist(gen);
      for (size_t i = 0; i < func.numPos(); i++)
        x(i) += mss.masses()[i/D].pos(i%D);

      func.evaluateDeriv (x, exact);
      func.evaluateDerivNumerical (x, numeric);
      diff = exact + (-1.0)*numeric;

      double size = maxAbs(exact);
      double error = maxAbs(diff);
      std::printf("%6d %16.6e %16.6e %16.6e\n", s, size, error, error/size);
      csv << name << "," << s << "," << n << "," << size << "," << error << "," << error/size << "\n";
    }
}


void runJacobianCheck()
{
  std::cout << "\n===== 21.8.1 c) exact derivative vs numerical derivative =====\n";

  fs::path results_dir = "results/21.8.1_jacobian_check";
  fs::create_directories(results_dir);
  std::ofstream csv(results_dir / "jacobian_check.csv");
  csv.precision(10);
  csv << "system,state,dimension,max_abs_exact,max_abs_difference,relative_difference\n";

  std::mt19937 gen(2026);    // fixed seed: the same random states in every run
  int numStates = 5;

  // 2D: the double pendulum of mass_spring.cpp plus a third mass with a constraint
  {
    MassSpringSystem<2> mss;
    mss.setGravity ( {0,-9.81} );
    auto f1 = mss.addFix ( { {0.0, 0.0} } );
    auto m1 = mss.addMass ( { 1, {1.0, 0.0} } );
    auto m2 = mss.addMass ( { 2, {2.0, 0.0} } );
    auto m3 = mss.addMass ( { 0.5, {2.0, -1.0} } );
    mss.addSpring ( { 1, 10, {f1, m1} } );
    mss.addSpring ( { 1, 20, {m1, m2} } );
    mss.addConstraint ( { 1, {m2, m3} } );
    mss.addConstraint ( { 1.5, {m3, f1} } );
    checkSystem (mss, "2D springs+constraints", numStates, gen, csv);
  }

  // 3D: chain of 4 masses, springs and constraints mixed
  {
    MassSpringSystem<3> mss;
    mss.setGravity ( {0,0,-9.81} );
    auto f1 = mss.addFix ( { {0.0, 0.0, 0.0} } );
    auto f2 = mss.addFix ( { {4.0, 0.0, 0.0} } );
    Connector prev = f1;
    std::vector<Connector> m;
    for (int i = 1; i <= 4; i++)
      {
        m.push_back (mss.addMass ( { 1.0+0.5*i, {1.0*i, 0.2*i, 0.0} } ));
        mss.addSpring ( { 1, 50.0*i, {prev, m.back()} } );
        prev = m.back();
      }
    mss.addSpring ( { 1, 30, {m[3], f2} } );
    mss.addConstraint ( { 2, {m[0], m[2]} } );
    mss.addConstraint ( { 1, {m[1], m[3]} } );
    mss.addConstraint ( { 3, {f2, m[1]} } );
    checkSystem (mss, "3D springs+constraints", numStates, gen, csv);
  }

  std::cout << "Results saved to " << (results_dir / "jacobian_check.csv").string() << "\n";
}
