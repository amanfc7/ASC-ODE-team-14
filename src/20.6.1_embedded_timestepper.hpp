
#ifndef EMBEDDED_TIMESTEPPER_HPP
#define EMBEDDED_TIMESTEPPER_HPP

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>

#include "timestepper.hpp"

namespace ASC_ode
{

class EmbeddedTimeStepper : public TimeStepper
{
public:
    using TimeStepper::TimeStepper;

    virtual double doStepWithError(double tau,
                                   VectorView<double> y) = 0;

    virtual int order() const = 0;
};


// Combines a lower-order and a higher-order time-stepper.
// The difference between their solutions estimates the error.
class CombinedTimeStepper : public EmbeddedTimeStepper
{
private:
    std::shared_ptr<TimeStepper> m_low;
    std::shared_ptr<TimeStepper> m_high;

    Vector<> m_ylow;
    Vector<> m_yhigh;

    int m_order;

public:
    CombinedTimeStepper(std::shared_ptr<NonlinearFunction> rhs,
                        std::shared_ptr<TimeStepper> low,
                        std::shared_ptr<TimeStepper> high,
                        int lowerOrder)
        : EmbeddedTimeStepper(rhs),
          m_low(std::move(low)),
          m_high(std::move(high)),
          m_ylow(rhs->dimX()),
          m_yhigh(rhs->dimX()),
          m_order(lowerOrder)
    {
        if (!m_low || !m_high)
            throw std::invalid_argument("Time-stepper must not be null");

        if (m_order < 1)
            throw std::invalid_argument("Order must be positive");
    }

    int order() const override
    {
        return m_order;
    }

    double doStepWithError(double tau,
                           VectorView<double> y) override
    {
        m_ylow = y;
        m_yhigh = y;

        m_low->doStep(tau, m_ylow);
        m_high->doStep(tau, m_yhigh);

        Vector<> difference = m_yhigh - m_ylow;
        double error = norm(difference);

        // Accept the higher-order solution as the result.
        y = m_yhigh;

        return error;
    }

    void doStep(double tau, VectorView<double> y) override
    {
        doStepWithError(tau, y);
    }
};


// Generic adaptive ODE solver.
// The error estimate is compared with tau * tol.
struct AdaptiveSolverStats
{
    int acceptedSteps = 0;
    int rejectedSteps = 0;
};

inline AdaptiveSolverStats SolveODE_Adaptive(
    EmbeddedTimeStepper &stepper,
    double tend,
    double tau,
    double tol,
    VectorView<double> y,
    std::function<void(double, VectorView<double>)> callback = nullptr)
{
    if (tend < 0.0 || tau <= 0.0 || tol <= 0.0)
        throw std::invalid_argument("Invalid adaptive solver parameters");

    AdaptiveSolverStats stats;

    double t = 0.0;

    const double minTau = 1e-14;
    const double maxTau = tend > 0.0 ? tend : tau;

    while (t < tend)
    {
        tau = std::min(tau, tend - t);

        if (tau < minTau)
            throw std::runtime_error("Adaptive solver: time-step too small");

        Vector<> ytrial = y;

        double error = 0.0;
        bool converged = true;

        try
        {
            error = stepper.doStepWithError(tau, ytrial);
        }
        catch (const std::exception &)
        {
            converged = false;
        }

        if (converged && std::isfinite(error) && error <= tau * tol)
        {
            // Accept the step.
            y = ytrial;
            t += tau;

            ++stats.acceptedSteps;

            if (callback)
                callback(t, y);

            // Increase the next step conservatively.
            double factor = 1.5;

            if (error > 0.0)
            {
                factor = std::pow(
                    0.5 * tau * tol / error,
                    1.0 / stepper.order());

                factor = std::clamp(factor, 0.5, 2.0);
            }

            tau = std::min(factor * tau, maxTau);
        }
        else
        {
            // Reject the step. The original y remains unchanged.
            ++stats.rejectedSteps;

            double factor = 0.5;

            if (converged && std::isfinite(error) && error > 0.0)
            {
                factor = std::pow(
                    0.5 * tau * tol / error,
                    1.0 / stepper.order());

                factor = std::clamp(factor, 0.1, 0.5);
            }

            tau *= factor;
        }
    }

    return stats;
}

} // namespace ASC_ode

#endif
