
#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <stdexcept>

#include "timestepper.hpp"
#include "20.6.1_embedded_timestepper.hpp"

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
  //
  // Exercise 20: the class also supports embedded Runge-Kutta methods
  // with two weight vectors:
  //   b    -> higher-order solution
  //   b_hat -> lower-order solution used for error estimation.
  class ExplicitRungeKutta : public EmbeddedTimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_c;
    Vector<> m_b_hat;  // additional weights for the lower-order solution

    int m_stages;     // number of stages s
    int m_n;          // size of the ODE system
    int m_order;      // order of the lower-order method

    Vector<> m_k;     // all stage slopes k^0, ..., k^{s-1}, stored one after the other
    Vector<> m_ytmp;  // the argument y_n + tau * sum a(j,l) k^l of the current stage

  public:
    // Original constructor retained for Chapter 19.
    // Using b for both solutions means that the embedded error is zero.
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a, const Vector<> &b, const Vector<> &c)
      : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_c(c), m_b_hat(b),
        m_stages(c.size()), m_n(rhs->dimX()), m_order(1),
        m_k(m_stages*m_n), m_ytmp(m_n)
    {
      // an explicit method needs a strictly lower triangular matrix a:
      // all entries on and above the diagonal must be zero
      for (int j = 0; j < m_stages; j++)
        for (int l = j; l < m_stages; l++)
          if (m_a(j, l) != 0.0)
            throw std::invalid_argument("ExplicitRungeKutta: matrix a is not strictly lower triangular");
    }

    // New constructor for embedded Runge-Kutta methods.
    // b is the higher-order weight vector.
    // b_hat is the lower-order weight vector.
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
                       const Matrix<> &a,
                       const Vector<> &b,
                       const Vector<> &b_hat,
                       const Vector<> &c,
                       int lowerOrder)
      : EmbeddedTimeStepper(rhs), m_a(a), m_b(b), m_c(c), m_b_hat(b_hat),
        m_stages(c.size()), m_n(rhs->dimX()), m_order(lowerOrder),
        m_k(m_stages*m_n), m_ytmp(m_n)
    {
      if (m_order < 1)
        throw std::invalid_argument("ExplicitRungeKutta: lower order must be positive");

      if (m_b.size() != m_stages || m_b_hat.size() != m_stages)
        throw std::invalid_argument("ExplicitRungeKutta: weight vector sizes must match the number of stages");

      // an explicit method needs a strictly lower triangular matrix a:
      // all entries on and above the diagonal must be zero
      for (int j = 0; j < m_stages; j++)
        for (int l = j; l < m_stages; l++)
          if (m_a(j, l) != 0.0)
            throw std::invalid_argument("ExplicitRungeKutta: matrix a is not strictly lower triangular");
    }

    // Order of the lower-order method, used by the adaptive solver.
    int order() const override
    {
      return m_order;
    }

    // Original doStep implementation retained for Chapter 19.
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

    // Compute both embedded solutions from the same starting value.
    // yHigh receives the solution calculated with b.
    // yLow receives the solution calculated with b_hat.
    //
    // This method is also useful for checking the convergence order
    // of each solution independently with constant time steps.
    void doStepWithBothSolutions(
        double tau,
        VectorView<double> y,
        VectorView<double> yHigh,
        VectorView<double> yLow)
    {
      // compute the stage slopes one after the other
      for (int j = 0; j < m_stages; j++)
      {
        m_ytmp = y;

        for (int l = 0; l < j; l++)
          m_ytmp += tau * m_a(j, l)
                    * m_k.range(l*m_n, (l+1)*m_n);

        m_rhs->evaluate(m_ytmp, m_k.range(j*m_n, (j+1)*m_n));
      }

      // Start both solutions from the same initial value.
      yHigh = y;
      yLow = y;

      // Combine the same stage slopes with the two sets of weights.
      for (int j = 0; j < m_stages; j++)
      {
        yHigh += tau * m_b(j)
                 * m_k.range(j*m_n, (j+1)*m_n);

        yLow += tau * m_b_hat(j)
                * m_k.range(j*m_n, (j+1)*m_n);
      }
    }

    // Required by EmbeddedTimeStepper.
    // Returns the difference between the two embedded solutions.
    // The higher-order solution is written into y.
    double doStepWithError(double tau, VectorView<double> y) override
    {
      Vector<> yHigh(m_n);
      Vector<> yLow(m_n);

      doStepWithBothSolutions(tau, y, yHigh, yLow);

      Vector<> difference = yHigh - yLow;

      // Accept the higher-order solution as the step result.
      y = yHigh;

      return norm(difference);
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
