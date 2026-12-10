// Exercise 21.8.1 b) and d): distance constraints and different mechanical structures
//
// Every structure is simulated with the generalized-alpha method (SolveODE_Alpha).
// The state vector is (positions, lambdas), the mass function is a Projector onto the
// positions, and the initial values are consistent (ComputeConsistentStart).
// For every structure we write the motion of all masses, the total energy and the
// largest constraint violation max_k |c_k(x)| to a CSV file.
//
//   1. double pendulum with springs (the example of mechsystem/mass_spring.cpp)
//   2. the same double pendulum, springs replaced by distance constraints
//   3. chain of 6 masses connected by distance constraints
//   4. spinning top: tip fixed, 3 masses, 6 distance constraints, rotating start
//   5. crane built from beams (stiff springs), load hanging on a rope (constraint)

#include <iostream>
#include <fstream>
#include <filesystem>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include <mass_spring.hpp>
#include <Newmark.hpp>

namespace fs = std::filesystem;


// position of a fix or a mass, as stored in the mass-spring system
template <int D>
static Vec<D> connectorPos (MassSpringSystem<D> & mss, Connector c)
{
  if (c.type == Connector::FIX)
    return mss.fixes()[c.nr].pos;
  return mss.masses()[c.nr].pos;
}

// a beam is a spring whose length is the current distance (no initial stress)
template <int D>
static void addBeam (MassSpringSystem<D> & mss, Connector c1, Connector c2, double stiffness)
{
  double length = norm(connectorPos(mss, c1) - connectorPos(mss, c2));
  mss.addSpring ( { length, stiffness, {c1, c2} } );
}

// a rigid rod is a distance constraint with the current distance as length
template <int D>
static void addRod (MassSpringSystem<D> & mss, Connector c1, Connector c2)
{
  double length = norm(connectorPos(mss, c1) - connectorPos(mss, c2));
  mss.addConstraint ( { length, {c1, c2} } );
}


// total energy: kinetic + gravity + springs  (constraints do no work)
template <int D>
static double energy (MassSpringSystem<D> & mss, MSS_Function<D> & func,
                      VectorView<double> x, VectorView<double> dx)
{
  double E = 0;
  for (size_t i = 0; i < mss.masses().size(); i++)
    {
      Connector c { Connector::MASS, i };
      Vec<D> p = func.position(c, x);
      Vec<D> v = func.position(c, dx);     // the same index computation for the velocity
      double m = mss.masses()[i].mass;
      E += 0.5*m*dot(v,v) - m*dot(mss.getGravity(), p);
    }
  for (auto spring : mss.springs())
    {
      auto [c1,c2] = spring.connectors;
      double stretch = norm(func.position(c1,x) - func.position(c2,x)) - spring.length;
      E += 0.5*spring.stiffness*stretch*stretch;
    }
  return E;
}

// max_k |c_k(x)|, the constraint rows of the function value
template <int D>
static double maxConstraint (MSS_Function<D> & func, VectorView<double> x)
{
  Vector<> f(func.dimF());
  func.evaluate (x, f);
  double m = 0;
  for (size_t k = func.numPos(); k < func.dimF(); k++)
    m = std::max(m, std::fabs(f(k)));
  return m;
}


// simulates with the generalized-alpha method, writes every outputEvery-th step
template <int D>
static void simulate (MassSpringSystem<D> & mss, const std::string & name,
                      double tend, int steps, double rhoinf, int outputEvery,
                      const fs::path & results_dir, std::ofstream & summary)
{
  auto func = std::make_shared<MSS_Function<D>> (mss);
  size_t nm = mss.masses().size();
  size_t np = func->numPos();
  size_t n = func->dimX();

  Vector<> x(n), dx(n), ddx(n);
  ComputeConsistentStart (mss, x, dx, ddx);
  auto mass = std::make_shared<Projector> (n, 0, np);

  std::ofstream csv(results_dir / (name + ".csv"));
  csv.precision(12);
  const char * axis[] = { "x", "y", "z" };
  csv << "t";
  for (size_t i = 0; i < nm; i++)
    for (int d = 0; d < D; d++)
      csv << ",m" << i << "_" << axis[d];
  csv << ",energy,max_abs_c\n";

  double E0 = energy(mss, *func, x, dx);
  double maxc = 0, maxdE = 0;
  auto write = [&] (double t)
  {
    double E = energy(mss, *func, x, dx);
    double c = maxConstraint(*func, x);
    maxc = std::max(maxc, c);
    maxdE = std::max(maxdE, std::fabs(E-E0));
    csv << t;
    for (size_t i = 0; i < np; i++)
      csv << "," << x(i);
    csv << "," << E << "," << c << "\n";
  };

  // for the plots: springs and rods (node = mass number, or -1-nr for fix nr), and the fixes
  std::ofstream links(results_dir / (name + "_links.csv"));
  links << "kind,node1,node2\n";
  auto node = [] (Connector c) { return c.type == Connector::MASS ? int(c.nr) : -1-int(c.nr); };
  for (auto s : mss.springs())
    links << "spring," << node(s.connectors[0]) << "," << node(s.connectors[1]) << "\n";
  for (auto r : mss.constraints())
    links << "rod," << node(r.connectors[0]) << "," << node(r.connectors[1]) << "\n";
  std::ofstream fixes(results_dir / (name + "_fixes.csv"));
  fixes << "fix";
  for (int d = 0; d < D; d++) fixes << "," << axis[d];
  fixes << "\n";
  for (size_t i = 0; i < mss.fixes().size(); i++)
    {
      fixes << i;
      for (int d = 0; d < D; d++) fixes << "," << mss.fixes()[i].pos(d);
      fixes << "\n";
    }

  write (0);
  int step = 0;
  SolveODE_Alpha (tend, steps, rhoinf, x, dx, ddx, func, mass,
                  [&] (double t, VectorView<double>)
                  {
                    step++;
                    if (step % outputEvery == 0) write (t);
                  });

  double Eend = energy(mss, *func, x, dx);
  std::printf("%-28s masses %2d springs %2d constraints %2d  tau %.0e  max|c| %.3e  "
              "E(0) %.6f  E(T) %.6f  max|E-E(0)| %.3e\n",
              name.c_str(), int(nm), int(mss.springs().size()), int(mss.constraints().size()),
              tend/steps, maxc, E0, Eend, maxdE);
  summary << name << "," << nm << "," << mss.springs().size() << "," << mss.constraints().size()
          << "," << rhoinf << "," << tend/steps << "," << steps << "," << maxc << ","
          << E0 << "," << Eend << "," << maxdE << "\n";
}


void runStructures()
{
  std::cout << "\n===== 21.8.1 b), d) constrained mechanical structures (generalized alpha) =====\n";

  fs::path results_dir = "results/21.8.1_structures";
  fs::create_directories(results_dir);
  std::ofstream summary(results_dir / "summary.csv");
  summary.precision(10);
  summary << "structure,masses,springs,constraints,rhoinf,tau,steps,max_abs_c,"
             "energy_start,energy_end,max_energy_deviation\n";

  double rhoinf = 0.8;

  // 1. double pendulum with springs, as in mechsystem/mass_spring.cpp
  {
    MassSpringSystem<2> mss;
    mss.setGravity ( {0,-9.81} );
    auto fA = mss.addFix ( { {0.0, 0.0} } );
    auto mA = mss.addMass ( { 1, {1.0, 0.0} } );
    auto mB = mss.addMass ( { 1, {2.0, 0.0} } );
    mss.addSpring ( { 1, 10, {fA, mA} } );
    mss.addSpring ( { 1, 20, {mA, mB} } );
    simulate (mss, "double_pendulum_springs", 10, 10000, rhoinf, 10, results_dir, summary);
  }

  // 2. the same double pendulum, the springs replaced by distance constraints
  {
    MassSpringSystem<2> mss;
    mss.setGravity ( {0,-9.81} );
    auto fA = mss.addFix ( { {0.0, 0.0} } );
    auto mA = mss.addMass ( { 1, {1.0, 0.0} } );
    auto mB = mss.addMass ( { 1, {2.0, 0.0} } );
    mss.addConstraint ( { 1, {fA, mA} } );
    mss.addConstraint ( { 1, {mA, mB} } );
    simulate (mss, "double_pendulum_constraints", 10, 10000, rhoinf, 10, results_dir, summary);
  }

  // 3. chain: the double pendulum extended to 6 masses, starting horizontally
  {
    MassSpringSystem<2> mss;
    mss.setGravity ( {0,-9.81} );
    Connector prev = mss.addFix ( { {0.0, 0.0} } );
    for (int i = 1; i <= 6; i++)
      {
        auto m = mss.addMass ( { 1, {1.0*i, 0.0} } );
        mss.addConstraint ( { 1, {prev, m} } );
        prev = m;
      }
    simulate (mss, "chain", 10, 10000, rhoinf, 10, results_dir, summary);
  }

  // 4. spinning top: the tip is fixed at the origin, three masses on a ring of radius R
  //    at height h. Six rods (3 on the ring, 3 to the tip) make a rigid tetrahedron.
  //    The axis is tilted by theta, the start velocity is a rigid rotation v = omega x p,
  //    so grad c . v = 0 holds automatically.
  {
    MassSpringSystem<3> mss;
    mss.setGravity ( {0,0,-9.81} );
    double R = 0.5, h = 1.0, theta = 0.3, spin = 30;
    Vec<3> axis = { 0, -std::sin(theta), std::cos(theta) };
    Vec<3> omega = spin*axis;

    auto tip = mss.addFix ( { {0.0, 0.0, 0.0} } );
    std::vector<Connector> ring;
    for (int i = 0; i < 3; i++)
      {
        double phi = 2*M_PI*i/3;
        Vec<3> q = { R*std::cos(phi), R*std::sin(phi), h };                 // upright top
        Vec<3> p = { q(0), std::cos(theta)*q(1) - std::sin(theta)*q(2),     // tilted about
                           std::sin(theta)*q(1) + std::cos(theta)*q(2) };   // the x-axis
        Vec<3> v = { omega(1)*p(2) - omega(2)*p(1),                         // omega x p
                     omega(2)*p(0) - omega(0)*p(2),
                     omega(0)*p(1) - omega(1)*p(0) };
        Mass<3> m { 1, p };
        m.vel = v;
        ring.push_back (mss.addMass (m));
      }
    for (int i = 0; i < 3; i++)
      {
        addRod (mss, ring[i], ring[(i+1)%3]);
        addRod (mss, tip, ring[i]);
      }
    simulate (mss, "spinning_top", 5, 10000, rhoinf, 5, results_dir, summary);
  }

  // 5. crane: tower (x = 0..2, y = 0..3) and jib (x = 2..4, y = 2..3) built from beams
  //    (springs, every cell with one diagonal), a load of mass 2 hangs on a rope
  //    (constraint) from the tip of the jib, starting with the rope at an angle of 0.3 rad.
  //    The structure starts unstressed, gravity sets it into vibration.
  //    k = 1e4: a stiffer k/m makes the rounding error of the residual larger than the
  //    Newton tolerance 1e-10 of SolveODE_Alpha; a longer, slender crane sags too much.
  {
    MassSpringSystem<2> mss;
    mss.setGravity ( {0,-9.81} );
    double k = 1e4, m = 1;

    std::vector<Connector> left, right;       // the two columns of the tower
    for (int i = 0; i <= 3; i++)
      {
        if (i == 0)
          {
            left.push_back (mss.addFix ( { {0.0, 0.0} } ));
            right.push_back (mss.addFix ( { {2.0, 0.0} } ));
          }
        else
          {
            left.push_back (mss.addMass ( { m, {0.0, 1.0*i} } ));
            right.push_back (mss.addMass ( { m, {2.0, 1.0*i} } ));
          }
      }
    for (int i = 0; i < 3; i++)
      {
        addBeam (mss, left[i], left[i+1], k);       // vertical
        addBeam (mss, right[i], right[i+1], k);     // vertical
        addBeam (mss, left[i+1], right[i+1], k);    // horizontal
        addBeam (mss, left[i], right[i+1], k);      // diagonal
      }

    std::vector<Connector> bottom = { right[2] }, top = { right[3] };   // the jib
    for (int j = 3; j <= 4; j++)
      {
        bottom.push_back (mss.addMass ( { m, {1.0*j, 2.0} } ));
        top.push_back (mss.addMass ( { m, {1.0*j, 3.0} } ));
      }
    for (size_t j = 0; j+1 < bottom.size(); j++)
      {
        addBeam (mss, bottom[j], bottom[j+1], k);   // horizontal
        addBeam (mss, top[j], top[j+1], k);         // horizontal
        addBeam (mss, bottom[j+1], top[j+1], k);    // vertical
        addBeam (mss, bottom[j], top[j+1], k);      // diagonal
      }

    Vec<2> tipPos = connectorPos(mss, bottom.back());
    Vec<2> loadPos = { tipPos(0) + std::sin(0.3), tipPos(1) - std::cos(0.3) };
    auto load = mss.addMass ( { 2, loadPos } );
    addRod (mss, bottom.back(), load);

    simulate (mss, "crane", 5, 5000, rhoinf, 2, results_dir, summary);
  }

  std::cout << "Results saved to " << results_dir.string() << "\n";
}
