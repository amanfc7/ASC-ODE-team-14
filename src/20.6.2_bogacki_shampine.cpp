
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "explicitRK.hpp"

using namespace ASC_ode;

class MassSpring : public NonlinearFunction
{
public:
    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        f(0) = y(1);
        f(1) = -y(0);
    }

    void evaluateDeriv(VectorView<double>,
                       MatrixView<double> df) const override
    {
        df = 0.0;
        df(0, 1) = 1.0;
        df(1, 0) = -1.0;
    }
};


// Bogacki-Shampine embedded Runge-Kutta pair of orders 3(2).
//
// The b weights give the third-order solution.
// The b_hat weights give the second-order solution.
inline Matrix<> BS32a {
    { 0,       0,       0,       0 },
    { 1.0/2,   0,       0,       0 },
    { 0,       3.0/4,   0,       0 },
    { 2.0/9,   1.0/3,   4.0/9,   0 }
};

inline Vector<> BS32b {
    2.0/9, 1.0/3, 4.0/9, 0
};

inline Vector<> BS32b_hat {
    7.0/24, 1.0/4, 1.0/3, 1.0/8
};

inline Vector<> BS32c {
    0, 1.0/2, 3.0/4, 1
};


double solutionError(VectorView<double> y, double T)
{
    const double exactPosition = std::cos(T);
    const double exactVelocity = -std::sin(T);

    return std::sqrt(
        (y(0) - exactPosition) * (y(0) - exactPosition) +
        (y(1) - exactVelocity) * (y(1) - exactVelocity));
}


int main()
{
    auto rhs = std::make_shared<MassSpring>();

    // The lower-order method has order 2.
    ExplicitRungeKutta stepper(
        rhs, BS32a, BS32b, BS32b_hat, BS32c, 2);

    const double T = 2.0 * std::numbers::pi;

    const std::vector<int> stepCounts {
        10, 20, 40, 80, 160, 320, 640
    };

    const std::filesystem::path outputDir =
        "results/20.6.2_bogacki_shampine";

    std::filesystem::create_directories(outputDir);

    std::ofstream outputFile(outputDir / "convergence.csv");

    if (!outputFile)
        throw std::runtime_error("Could not open convergence.csv");

    outputFile << std::setprecision(17);
    outputFile << "steps,tau,error_b,error_b_hat,"
                  "order_b,order_b_hat\n";

    double previousErrorB = 0.0;
    double previousErrorb_hat = 0.0;

    std::cout << "Bogacki-Shampine 3(2) convergence test\n";
    std::cout << "Final time: " << T << "\n\n";

    std::cout << std::setw(10) << "Steps"
              << std::setw(15) << "Error b"
              << std::setw(15) << "Error b_hat"
              << std::setw(15) << "Order b"
              << std::setw(15) << "Order b_hat"
              << '\n';

    for (int N : stepCounts)
    {
        const double tau = T / N;

        Vector<> yHigh(2);
        Vector<> yLow(2);
        Vector<> nextHigh(2);
        Vector<> nextLow(2);

        yHigh(0) = 1.0;
        yHigh(1) = 0.0;

        yLow = yHigh;

        // Constant time steps over [0,T].
        // Advance the high-order solution using b.
        // Advance the low-order solution using b_hat.
        for (int n = 0; n < N; n++)
        {
            stepper.doStepWithBothSolutions(
                tau, yHigh, nextHigh, nextLow);
            yHigh = nextHigh;

            stepper.doStepWithBothSolutions(
                tau, yLow, nextHigh, nextLow);
            yLow = nextLow;
        }

        const double errorB = solutionError(yHigh, T);
        const double errorb_hat = solutionError(yLow, T);

        double orderB = 0.0;
        double orderb_hat = 0.0;

        if (previousErrorB > 0.0)
        {
            orderB = std::log(previousErrorB / errorB)
                     / std::log(2.0);

            orderb_hat = std::log(previousErrorb_hat / errorb_hat)
                        / std::log(2.0);
        }

        std::cout << std::setw(10) << N
                  << std::setw(15) << errorB
                  << std::setw(15) << errorb_hat
                  << std::setw(15) << orderB
                  << std::setw(15) << orderb_hat
                  << '\n';

        outputFile << N << ","
                   << tau << ","
                   << errorB << ","
                   << errorb_hat << ",";

        if (previousErrorB > 0.0)
            outputFile << orderB << "," << orderb_hat;
        else
            outputFile << ",";

        outputFile << '\n';

        previousErrorB = errorB;
        previousErrorb_hat = errorb_hat;
    }

    outputFile.close();

    std::cout << "\nResults saved in "
              << outputDir << "/convergence.csv\n";

    return 0;
}
