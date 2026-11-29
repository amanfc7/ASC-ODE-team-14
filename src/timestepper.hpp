#ifndef TIMERSTEPPER_HPP
#define TIMERSTEPPER_HPP

#include <functional>
#include <exception>

#include "Newton.hpp"


namespace ASC_ode
{

  // base class of all time-stepping methods for y' = rhs(y)
  class TimeStepper
  {
  protected:
    std::shared_ptr<NonlinearFunction> m_rhs;
  public:
    TimeStepper(std::shared_ptr<NonlinearFunction> rhs) : m_rhs(rhs) {}
    virtual ~TimeStepper() = default;
    // advances y by one time-step tau
    virtual void doStep(double tau, VectorView<double> y) = 0;
  };

  // y_{n+1} = y_n + tau f(y_n)
  class ExplicitEuler : public TimeStepper
  {
    Vector<> m_vecf;   // allocated once, not in every step
  public:
    ExplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_vecf(rhs->dimF()) {}
    void doStep(double tau, VectorView<double> y) override
    {
      this->m_rhs->evaluate(y, m_vecf);
      y += tau * m_vecf;
    }
  };

  
  // Explicit midpoint method (Improved Euler)
  class ImprovedEuler : public TimeStepper
  {
    Vector<> m_vecf;
    Vector<> m_ymid;
    Vector<> m_vecfmid;

  public:
    ImprovedEuler(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs),
        m_vecf(rhs->dimF()),
        m_ymid(rhs->dimX()),
        m_vecfmid(rhs->dimF())
    {}

    void doStep(double tau, VectorView<double> y) override
    {
      // Evaluate f(y_n)
      this->m_rhs->evaluate(y, m_vecf);

      // Calculate midpoint: y_n + tau/2 * f(y_n)
      m_ymid = y + (tau / 2.0) * m_vecf;

      // Evaluate f at midpoint
      this->m_rhs->evaluate(m_ymid, m_vecfmid);

      // Advance using midpoint derivative
      y += tau * m_vecfmid;
    }
  };


  // solves y - y_n - tau f(y) = 0 with Newton's method. The equation is built once
  // by the function algebra, y_n and tau are updated in every step.
  class ImplicitEuler : public TimeStepper
  {
    std::shared_ptr<NonlinearFunction> m_equ;
    std::shared_ptr<Parameter> m_tau;
    std::shared_ptr<ConstantFunction> m_yold;
  public:
    ImplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
    : TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)) 
    {
      m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
      auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
      m_equ = ynew - m_yold - m_tau * m_rhs;
    }

    void doStep(double tau, VectorView<double> y) override
    {
      m_yold->set(y);
      m_tau->set(tau);
      NewtonSolver(m_equ, y);
    }
  };

  
  // Crank-Nicolson method:
  // y_{n+1} - y_n - tau/2 * (f(y_{n+1}) + f(y_n)) = 0
  class CrankNicolson : public TimeStepper
  {
    std::shared_ptr<NonlinearFunction> m_equ;
    std::shared_ptr<Parameter> m_half_tau;
    std::shared_ptr<ConstantFunction> m_yold;

  public:
    CrankNicolson(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs),
        m_half_tau(std::make_shared<Parameter>(0.0))
    {
      m_yold = std::make_shared<ConstantFunction>(rhs->dimX());

      auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());

      // Evaluate f at the old solution y_n
      auto rhs_old = Compose(m_rhs, m_yold);

      // Build the Crank-Nicolson equation
      m_equ = ynew - m_yold
              - m_half_tau * (m_rhs + rhs_old);
    }

    void doStep(double tau, VectorView<double> y) override
    {
      // Store the old solution
      m_yold->set(y);

      // Set tau/2
      m_half_tau->set(tau / 2.0);

      // Solve the nonlinear equation using Newton's method
      NewtonSolver(m_equ, y);
    }
  };

  
}


#endif
