#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode
{
  // Exercise 19 (Implementation): explicit Runge-Kutta method for an arbitrary
  // Butcher tableau (a, b, c). The matrix a must be strictly lower triangular.
  //
  //   k^j     = f( y_n + tau * sum_{l<j} a(j,l) k^l ),   j = 0, ..., s-1
  //   y_{n+1} = y_n + tau * sum_j b(j) k^j
  //
  // Because a is strictly lower triangular, every stage only needs the stages
  // before it, so we can compute them one after the other (no Newton solver).
  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_c;
    int m_stages;     // number of stages s
    int m_n;          // size of the ODE system
    Vector<> m_k;     // all stage slopes k^0, ..., k^{s-1}, stored one after the other
    Vector<> m_ytmp;  // the argument y_n + tau * sum a(j,l) k^l of the current stage

  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a, const Vector<> &b, const Vector<> &c)
      : TimeStepper(rhs), m_a(a), m_b(b), m_c(c),
        m_stages(c.size()), m_n(rhs->dimX()),
        m_k(m_stages*m_n), m_ytmp(m_n)
    {
      // an explicit method needs a strictly lower triangular matrix a:
      // all entries on and above the diagonal must be zero
      for (int j = 0; j < m_stages; j++)
        for (int l = j; l < m_stages; l++)
          if (m_a(j, l) != 0.0)
            throw std::invalid_argument("ExplicitRungeKutta: matrix a is not strictly lower triangular");
    }

    void doStep(double tau, VectorView<double> y) override
    {
      // compute the stage slopes one after the other
      for (int j = 0; j < m_stages; j++)
      {
        m_ytmp = y;
        for (int l = 0; l < j; l++)
          m_ytmp += tau * m_a(j, l) * m_k.range(l*m_n, (l+1)*m_n);

        m_rhs->evaluate(m_ytmp, m_k.range(j*m_n, (j+1)*m_n));
      }

      // combine the slopes with the weights b
      for (int j = 0; j < m_stages; j++)
        y += tau * m_b(j) * m_k.range(j*m_n, (j+1)*m_n);
    }
  };


  // Butcher tableau of the classical RK4 method
  inline Matrix<double> RK4a { { 0,   0,   0, 0 },
                               { 0.5, 0,   0, 0 },
                               { 0,   0.5, 0, 0 },
                               { 0,   0,   1, 0 } };
  inline Vector<> RK4b { 1.0/6, 1.0/3, 1.0/3, 1.0/6 };
  inline Vector<> RK4c { 0, 0.5, 0.5, 1 };
}

#endif