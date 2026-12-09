#include <iostream>
#include <fstream>
#include <filesystem>
#include <vector>
#include <autodiff.hpp>


using namespace ASC_ode;

template <typename T>
void LegendrePolynomials(int n, T x, std::vector<T>& P) {
    if (n < 0) {
        P.clear();
        return;
    }
    P.resize(n + 1);
    P[0] = T(1);
    if (n == 0) return;
    P[1] = x;
    for (int k = 2; k <= n; ++k) {
        P[k] = ((T(2 * k - 1) * x * P[k - 1]) - T(k - 1) * P[k - 2]) / T(k);
    }
}

int main() {
    int n = 5; // Degree of Legendre polynomial
    double x_min = -1.0; // Minimum value of x
    double x_max = 1.0; // Maximum value of x
    
// Evaluate and plot Legendre-polynomials up to order 5, in the interval [-1, 1].
// . Evaluate and plot also their derivatives (using AutoDiff).

// Legendre polynomials are recursively defined:
    // P_0(x) = 1
    // P_1(x) = x
    // P_k(x) = ((2k - 1) * x * P_{k-1}(x) - (k - 1) * P_{k-2}(x)) / k for k >= 2

    int num_points = 100;
    std::vector<double> x_values(num_points);
    std::vector<std::vector<double>> P_values(n + 1, std::vector<double>(num_points));
    std::vector<std::vector<double>> P_deriv_values(n + 1, std::vector<double>(num_points));

    const std::filesystem::path output_path = "results/18.5_legendre_polynomials/legendre_polynomials.txt";
    std::filesystem::create_directories(output_path.parent_path());
    std::ofstream outfile(output_path);
    if (!outfile.is_open()) {
        std::cerr << "Error: Could not open file for writing." << std::endl;
        return 1;
    }
    outfile.precision(16);   // write all digits of a double
    // write header
    outfile << "x ";
    for (int k = 0; k <= n; ++k) {
        outfile << "P_" << k << " ";
    }
    for (int k = 0; k <= n; ++k) {
        outfile << "P_" << k << "_deriv ";
    }
    outfile << std::endl;

    for (int i = 0; i < num_points; ++i) {
        double x = x_min + (x_max - x_min) * i / (num_points - 1);
        x_values[i] = x;

        // Evaluate Legendre polynomials and their derivatives using AutoDiff
        AutoDiff<1> x_ad = Variable<0>(x); // Seed the derivative with respect to x
        std::vector<AutoDiff<1>> P_ad(n + 1);
        LegendrePolynomials(n, x_ad, P_ad);

        for (int k = 0; k <= n; ++k) {
            P_values[k][i] = P_ad[k].value();
            P_deriv_values[k][i] = P_ad[k].deriv()[0]; // Derivative with respect to x
        }
    }

    // Write the results to the file
    for (int i = 0; i < num_points; ++i) {
        outfile << x_values[i] << " ";
        for (int k = 0; k <= n; ++k) {
            outfile << P_values[k][i] << " ";
        }
        for (int k = 0; k <= n; ++k) {
            outfile << P_deriv_values[k][i] << " ";
        }
        outfile << std::endl;
    }

    outfile.close();

    return 0;

}