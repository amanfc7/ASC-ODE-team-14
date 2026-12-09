# Legendre Polynomials and Automatic Differentiation

This example evaluates the Legendre polynomials $P_n(x)$ for orders $0$ through $5$ on $[-1,1]$, and uses the project's `AutoDiff` type to calculate their derivatives. The implementation is in [`src/legendre_poly.cpp`](../../src/legendre_poly.cpp).

## Recurrence

Legendre polynomials are defined by

$$
P_0(x)=1, \qquad P_1(x)=x,
$$

and for $k\ge2$,

$$
P_k(x)=\frac{(2k-1)xP_{k-1}(x)-(k-1)P_{k-2}(x)}{k}.
$$

The recurrence computes each order from the two previous orders, so a single pass calculates all polynomials up to the requested degree.

## One Recurrence, Two Scalar Types

The recurrence is templated on its scalar type. With `double`, it evaluates polynomial values. With `AutoDiff<1>`, the input is seeded as the independent variable, so each computed polynomial also carries its derivative with respect to $x$.

```cpp
template <typename T>
void LegendrePolynomials(int n, T x, std::vector<T>& P) {
    P.resize(n + 1);
    P[0] = T(1);
    if (n == 0) return;
    P[1] = x;
    for (int k = 2; k <= n; ++k) {
        P[k] = (T(2 * k - 1) * x * P[k - 1]
              - T(k - 1) * P[k - 2]) / T(k);
    }
}

AutoDiff<1> x_ad = Variable<0>(x);
std::vector<AutoDiff<1>> P_ad(n + 1);
LegendrePolynomials(n, x_ad, P_ad);

double value = P_ad[k].value();
double derivative = P_ad[k].deriv()[0];
```

The derivative is propagated through the recurrence by the `AutoDiff` arithmetic operators; the polynomial code does not need a separate derivative recurrence.

## Results

The following figures were generated from [`results/legendre_polynomials.txt`](../../results/legendre_polynomials.txt). The data file contains 100 sample points and columns for each polynomial and its derivative.

### Polynomial Values

![Legendre polynomials from order 0 to 5](../../results/legendre_polynomials.png)

### Derivatives

![Derivatives of Legendre polynomials from order 0 to 5](../../results/legendre_derivatives.png)

At the endpoints, $P_n(1)=1$ and $P_n(-1)=(-1)^n$. These values are visible in the curves and provide a simple check of the recurrence.