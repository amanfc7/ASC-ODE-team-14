// Exercise 19: check computeABfromC
//
// computeABfromC gets only the points c and computes a and b such that
//   sum_l b_l   c_l^k = int_0^1   x^k dx     (0 <= k < s)
//   sum_l a_jl  c_l^k = int_0^c_j x^k dx     (0 <= j, k < s)
// We give it the c-values of Gauss-Legendre (s = 2, 3) and Radau IIA (s = 2, 3)
// and compare the computed a and b with the known Butcher tableaus
// (lecture notes and https://en.wikipedia.org/wiki/List_of_Runge-Kutta_methods).
// We also check that the functions GaussLegendre and GaussRadau give the same c.

#include <iostream>
#include <cmath>
#include <string>

#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;


void printTableau(const Matrix<> & a, const Vector<> & b, const Vector<> & c)
{
  int s = c.size();
  for (int j = 0; j < s; j++)
  {
    std::printf("  %10.6f |", c(j));
    for (int l = 0; l < s; l++)
      std::printf(" %10.6f", a(j, l));
    std::printf("\n");
  }
  std::printf("  -----------+");
  for (int l = 0; l < s; l++)
    std::printf("-----------");
  std::printf("\n             |");
  for (int l = 0; l < s; l++)
    std::printf(" %10.6f", b(l));
  std::printf("\n");
}


// compute a, b from c, print them, and compare with the known tableau
void checkMethod(const std::string & name,
                 const Matrix<> & aKnown, const Vector<> & bKnown, const Vector<> & cKnown,
                 const Vector<> & cFromFunction)
{
  int s = cKnown.size();
  auto [a, b] = computeABfromC(cKnown);

  std::cout << "\n" << name << ": a and b computed by computeABfromC\n";
  printTableau(a, b, cKnown);

  // largest difference between computed and known coefficients
  double diffA = 0, diffB = 0, diffC = 0;
  for (int j = 0; j < s; j++)
  {
    for (int l = 0; l < s; l++)
      diffA = std::max(diffA, std::fabs(a(j, l) - aKnown(j, l)));
    diffB = std::max(diffB, std::fabs(b(j) - bKnown(j)));
    diffC = std::max(diffC, std::fabs(cFromFunction(j) - cKnown(j)));
  }

  std::printf("  max |a - a_known|                 = %.2e\n", diffA);
  std::printf("  max |b - b_known|                 = %.2e\n", diffB);
  std::printf("  max |c (Gauss function) - c_known| = %.2e\n", diffC);
}


void runButcherCheck()
{
  double r3  = std::sqrt(3.0);
  double r6  = std::sqrt(6.0);
  double r15 = std::sqrt(15.0);

  // ---------- Gauss-Legendre, s = 2 ----------
  Matrix<> aGL2 { { 1.0/4,        1.0/4 - r3/6 },
                  { 1.0/4 + r3/6, 1.0/4        } };
  Vector<> bGL2 { 1.0/2, 1.0/2 };
  Vector<> cGL2 { 1.0/2 - r3/6, 1.0/2 + r3/6 };

  // ---------- Radau IIA, s = 2 ----------
  Matrix<> aR2 { { 5.0/12, -1.0/12 },
                 { 3.0/4,   1.0/4  } };
  Vector<> bR2 { 3.0/4, 1.0/4 };
  Vector<> cR2 { 1.0/3, 1.0 };

  // ---------- Gauss-Legendre, s = 3 ----------
  Matrix<> aGL3 { { 5.0/36,          2.0/9 - r15/15, 5.0/36 - r15/30 },
                  { 5.0/36 + r15/24, 2.0/9,          5.0/36 - r15/24 },
                  { 5.0/36 + r15/30, 2.0/9 + r15/15, 5.0/36          } };
  Vector<> bGL3 { 5.0/18, 4.0/9, 5.0/18 };
  Vector<> cGL3 { 1.0/2 - r15/10, 1.0/2, 1.0/2 + r15/10 };

  // ---------- Radau IIA, s = 3 ----------
  Matrix<> aR3 { { (88 - 7*r6)/360,     (296 - 169*r6)/1800, (-2 + 3*r6)/225 },
                 { (296 + 169*r6)/1800, (88 + 7*r6)/360,     (-2 - 3*r6)/225 },
                 { (16 - r6)/36,        (16 + r6)/36,        1.0/9           } };
  Vector<> bR3 { (16 - r6)/36, (16 + r6)/36, 1.0/9 };
  Vector<> cR3 { (4 - r6)/10, (4 + r6)/10, 1.0 };

  // c-values from the functions GaussLegendre and GaussRadau
  Vector<> cG2(2), wG2(2), cG3(3), wG3(3), cRa2(2), wRa2(2), cRa3(3), wRa3(3);
  GaussLegendre(cG2, wG2);
  GaussLegendre(cG3, wG3);
  GaussRadau(cRa2, wRa2);
  GaussRadau(cRa3, wRa3);

  checkMethod("Gauss-Legendre s=2", aGL2, bGL2, cGL2, cG2);
  checkMethod("Radau IIA s=2",      aR2,  bR2,  cR2,  cRa2);
  checkMethod("Gauss-Legendre s=3", aGL3, bGL3, cGL3, cG3);
  checkMethod("Radau IIA s=3",      aR3,  bR3,  cR3,  cRa3);
}
