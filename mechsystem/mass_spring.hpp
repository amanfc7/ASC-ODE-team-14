#ifndef MASS_SPRING_HPP
#define MASS_SPRING_HPP

#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

#include <vector.hpp>
#include <matrix.hpp>
#include <inverse.hpp>
using namespace nanoblas;


template <int D>
class Mass
{
public:
  double mass;
  Vec<D> pos;
  Vec<D> vel = 0.0;
  Vec<D> acc = 0.0;
};


template <int D>
class Fix
{
public:
  Vec<D> pos;
};


// refers to a fix or a mass, by its type and index
class Connector
{
public:
  enum CONTYPE { FIX=1, MASS=2 };
  CONTYPE type;
  size_t nr;
};

inline std::ostream & operator<< (std::ostream & ost, const Connector & con)
{
  ost << "type = " << int(con.type) << ", nr = " << con.nr;
  return ost;
}

class Spring
{
public:
  double length;  
  double stiffness;
  std::array<Connector,2> connectors;
};

// Exercise 21.8.1: a rigid rod of fixed length between two connectors.
// It is enforced by a Lagrange multiplier lambda with the constraint function
//   c(x) = |p1 - p2|^2 - length^2 = 0      (see MSS_Function)
class DistanceConstraint
{
public:
  double length;
  std::array<Connector,2> connectors;
};

template <int D>
class MassSpringSystem
{
  std::vector<Fix<D>> m_fixes;
  std::vector<Mass<D>> m_masses;
  std::vector<Spring> m_springs;
  std::vector<DistanceConstraint> m_constraints;
  Vec<D> m_gravity=0.0;
public:
  void setGravity (Vec<D> gravity) { m_gravity = gravity; }
  Vec<D> getGravity() const { return m_gravity; }

  Connector addFix (Fix<D> p)
  {
    m_fixes.push_back(p);
    return { Connector::FIX, m_fixes.size()-1 };
  }

  Connector addMass (Mass<D> m)
  {
    m_masses.push_back (m);
    return { Connector::MASS, m_masses.size()-1 };
  }
  
  size_t addSpring (Spring s) 
  {
    m_springs.push_back (s);
    return m_springs.size()-1;
  }

  size_t addConstraint (DistanceConstraint c)
  {
    m_constraints.push_back (c);
    return m_constraints.size()-1;
  }

  auto & fixes() { return m_fixes; }
  auto & masses() { return m_masses; }
  auto & springs() { return m_springs; }
  auto & constraints() { return m_constraints; }

  void getState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        valmat.row(i) = m_masses[i].pos;
        dvalmat.row(i) = m_masses[i].vel;
        ddvalmat.row(i) = m_masses[i].acc;
      }
  }

  void setState (VectorView<> values, VectorView<> dvalues, VectorView<> ddvalues)
  {
    auto valmat = values.asMatrix(m_masses.size(), D);
    auto dvalmat = dvalues.asMatrix(m_masses.size(), D);
    auto ddvalmat = ddvalues.asMatrix(m_masses.size(), D);

    for (size_t i = 0; i < m_masses.size(); i++)
      {
        m_masses[i].pos = valmat.row(i);
        m_masses[i].vel = dvalmat.row(i);
        m_masses[i].acc = ddvalmat.row(i);
      }
  }
};

template <int D>
std::ostream & operator<< (std::ostream & ost, MassSpringSystem<D> & mss)
{
  ost << "fixes:" << std::endl;
  for (auto f : mss.fixes())
    ost << f.pos << std::endl;

  ost << "masses: " << std::endl;
  for (auto m : mss.masses())
    ost << "m = " << m.mass << ", pos = " << m.pos << std::endl;

  ost << "springs: " << std::endl;
  for (auto sp : mss.springs())
    ost << "length = " << sp.length << ", stiffness = " << sp.stiffness
        << ", C1 = " << sp.connectors[0] << ", C2 = " << sp.connectors[1] << std::endl;
  return ost;
}


// Right-hand side for the Newmark / generalized-alpha solvers.
//
// Exercise 21.8.1: the state vector is
//   x = ( positions of all masses (D*nm entries),  lambda_1 ... lambda_nc )
// and the function returns
//   f = ( accelerations M^{-1} F(x, lambda),  c_1(x) ... c_nc(x) )
// Together with the mass function Projector(dim, 0, D*nm) the solver solves
//   p''  = M^{-1} ( F(p) + sum_k lambda_k grad c_k(p) )
//   0    = c_k(p)
// Without constraints this is exactly the professor's original function.
template <int D>
class MSS_Function : public NonlinearFunction
{
  MassSpringSystem<D> & mss;
public:
  MSS_Function (MassSpringSystem<D> & _mss)
    : mss(_mss) { }

  // number of position unknowns
  size_t numPos() const { return D*mss.masses().size(); }

  virtual size_t dimX() const override { return numPos() + mss.constraints().size(); }
  virtual size_t dimF() const override { return numPos() + mss.constraints().size(); }

  // position of a connector: a fix, or a mass taken from the state vector x
  Vec<D> position (Connector c, VectorView<double> x) const
  {
    if (c.type == Connector::FIX)
      return mss.fixes()[c.nr].pos;
    Vec<D> p;
    for (int d = 0; d < D; d++)
      p(d) = x(D*c.nr+d);
    return p;
  }

  virtual void evaluate (VectorView<double> x, VectorView<double> f) const override
  {
    size_t nm = mss.masses().size();
    f = 0.0;

    auto fmat = f.range(0, D*nm).asMatrix(nm, D);   // row i = force (later acceleration) of mass i

    // gravity
    for (size_t i = 0; i < nm; i++)
      fmat.row(i) = mss.masses()[i].mass*mss.getGravity();

    // springs
    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> p1 = position(c1, x);
        Vec<D> p2 = position(c2, x);

        double force = spring.stiffness * (norm(p1-p2)-spring.length);
        Vec<D> dir12 = 1.0/norm(p1-p2) * (p2-p1);
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += force*dir12;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= force*dir12;
      }

    // distance constraints, c(x) = |p1-p2|^2 - length^2
    // (squared distance: a polynomial, smooth everywhere, also at p1 = p2, no square root)
    // grad_p1 c = 2 (p1-p2),  grad_p2 c = -2 (p1-p2)
    for (size_t k = 0; k < mss.constraints().size(); k++)
      {
        auto & con = mss.constraints()[k];
        auto [c1,c2] = con.connectors;
        Vec<D> d = position(c1, x) - position(c2, x);
        double lambda = x(D*nm+k);

        // constraint force lambda * grad c
        if (c1.type == Connector::MASS)
          fmat.row(c1.nr) += 2*lambda*d;
        if (c2.type == Connector::MASS)
          fmat.row(c2.nr) -= 2*lambda*d;

        // constraint row
        f(D*nm+k) = dot(d,d) - con.length*con.length;
      }

    // force -> acceleration
    for (size_t i = 0; i < nm; i++)
      fmat.row(i) *= 1.0/mss.masses()[i].mass;
  }


  // adds  factor * B  to the D x D block (rows of connector ci, columns of connector cj);
  // a fix has no unknowns, so nothing is added
  void addBlock (MatrixView<double> df, Connector ci, Connector cj,
                 double factor, const Matrix<double> & B) const
  {
    if (ci.type == Connector::FIX || cj.type == Connector::FIX) return;
    for (int a = 0; a < D; a++)
      for (int b = 0; b < D; b++)
        df(D*ci.nr+a, D*cj.nr+b) += factor * B(a,b);
  }

  // Exercise 21.8.1: exact derivative
  virtual void evaluateDeriv (VectorView<double> x, MatrixView<double> df) const override
  {
    size_t nm = mss.masses().size();
    df = 0.0;
    // gravity is constant: no contribution

    Matrix<double> K(D,D), Id(D,D);
    Id = 0.0;
    for (int a = 0; a < D; a++) Id(a,a) = 1;

    // spring with d = p1-p2, r = |d|:  F1 = -k (1 - l/r) d,  F2 = -F1
    //   dF1/dd = -K  with  K = k [ (1-l/r) I + l/r^3 d d^T ]
    //   dF1/dp1 = -K, dF1/dp2 = +K, dF2/dp1 = +K, dF2/dp2 = -K   (four D x D blocks)
    for (auto spring : mss.springs())
      {
        auto [c1,c2] = spring.connectors;
        Vec<D> d = position(c1, x) - position(c2, x);
        double r = norm(d);
        double k = spring.stiffness;
        double l = spring.length;
        for (int a = 0; a < D; a++)
          for (int b = 0; b < D; b++)
            K(a,b) = k * ( (1-l/r)*Id(a,b) + l/(r*r*r) * d(a)*d(b) );

        addBlock (df, c1, c1, -1, K);
        addBlock (df, c1, c2,  1, K);
        addBlock (df, c2, c1,  1, K);
        addBlock (df, c2, c2, -1, K);
      }

    // constraint k:  F1 = 2 lambda d,  F2 = -2 lambda d,  c = d.d - l^2
    for (size_t k = 0; k < mss.constraints().size(); k++)
      {
        auto & con = mss.constraints()[k];
        auto [c1,c2] = con.connectors;
        Vec<D> d = position(c1, x) - position(c2, x);
        double lambda = x(D*nm+k);
        size_t lam = D*nm+k;     // row and column of this constraint

        // derivative of the constraint force w.r.t. the positions
        addBlock (df, c1, c1,  2*lambda, Id);
        addBlock (df, c1, c2, -2*lambda, Id);
        addBlock (df, c2, c1, -2*lambda, Id);
        addBlock (df, c2, c2,  2*lambda, Id);

        for (int a = 0; a < D; a++)
          {
            if (c1.type == Connector::MASS)
              {
                df(D*c1.nr+a, lam) += 2*d(a);   // dF1/dlambda
                df(lam, D*c1.nr+a) += 2*d(a);   // dc/dp1
              }
            if (c2.type == Connector::MASS)
              {
                df(D*c2.nr+a, lam) -= 2*d(a);   // dF2/dlambda
                df(lam, D*c2.nr+a) -= 2*d(a);   // dc/dp2
              }
          }
      }

    // force -> acceleration: divide the rows of mass i by its mass
    for (size_t i = 0; i < nm; i++)
      for (int a = 0; a < D; a++)
        df.row(D*i+a) *= 1.0/mss.masses()[i].mass;
  }

  // the professor's numerical differentiation, kept to test the exact derivative
  void evaluateDerivNumerical (VectorView<double> x, MatrixView<double> df) const
  {
    double eps = 1e-8;
    Vector<> xl(dimX()), xr(dimX()), fl(dimF()), fr(dimF());
    for (size_t i = 0; i < dimX(); i++)
      {
        xl = x;
        xl(i) -= eps;
        xr = x;
        xr(i) += eps;
        evaluate (xl, fl);
        evaluate (xr, fr);
        df.col(i) = 1/(2*eps) * (fr-fl);
      }
  }
};


// Exercise 21.8.1: consistent initial values for the generalized-alpha method.

template <int D>
void ComputeConsistentStart (MassSpringSystem<D> & mss,
                             VectorView<double> x, VectorView<double> dx, VectorView<double> ddx)
{
  MSS_Function<D> func(mss);
  size_t np = func.numPos();
  size_t nc = mss.constraints().size();
  size_t n = np + nc;

  x = 0.0; dx = 0.0; ddx = 0.0;
  mss.getState (x.range(0,np), dx.range(0,np), ddx.range(0,np));   // lambda = 0

  Vector<> f0(n);
  func.evaluate (x, f0);
  if (nc == 0)
    {
      ddx = f0;
      return;
    }

  Matrix<double> J(n, n);
  func.evaluateDeriv (x, J);    // J(0:np, np:n) = G,  J(np:n, 0:np) = C

  Matrix<double> A(nc, nc);
  Vector<> rhs(nc);
  for (size_t k = 0; k < nc; k++)
    {
      auto [c1,c2] = mss.constraints()[k].connectors;
      Vec<D> v1 = 0.0, v2 = 0.0;
      if (c1.type == Connector::MASS) v1 = mss.masses()[c1.nr].vel;
      if (c2.type == Connector::MASS) v2 = mss.masses()[c2.nr].vel;
      rhs(k) = -2*dot(v1-v2, v1-v2);
      for (size_t i = 0; i < np; i++)
        rhs(k) -= J(np+k, i) * f0(i);
      for (size_t m = 0; m < nc; m++)
        {
          A(k,m) = 0;
          for (size_t i = 0; i < np; i++)
            A(k,m) += J(np+k, i) * J(i, np+m);
        }
    }

  calcInverse (A);
  Vector<> lambda = A*rhs;

  for (size_t k = 0; k < nc; k++)
    x(np+k) = lambda(k);       // dx and ddx of lambda stay 0

  // accelerations a = f0 + G lambda
  for (size_t i = 0; i < np; i++)
    {
      ddx(i) = f0(i);
      for (size_t k = 0; k < nc; k++)
        ddx(i) += J(i, np+k) * lambda(k);
    }
}

#endif
