# 18 Automatic Differentiation

## 18.5 Legendre Polynomials and Automatic Differentiation

### Additional Operators and Functions

The `AutoDiff` class in [`src/autodiff.hpp`](../../src/autodiff.hpp) stores a value and its gradient. Every operation computes the new value and the new gradient with the rules of calculus:

| Operation | Value | Derivative |
|---|---|---|
| $a \pm b$ | $a \pm b$ | $a' \pm b'$ |
| $a\,b$ | $a\,b$ | $a'b + ab'$ |
| $a / b$ | $a / b$ | $\dfrac{a'b - ab'}{b^2}$ |
| $-a$ | $-a$ | $-a'$ |
| $\sin a$ | $\sin a$ | $\cos(a)\,a'$ |
| $\cos a$ | $\cos a$ | $-\sin(a)\,a'$ |
| $\exp a$ | $\exp a$ | $\exp(a)\,a'$ |
| $\log a$ | $\log a$ | $a'/a$ |

The operators `+`, `-`, `*`, `/` work between two `AutoDiff` numbers and also between an `AutoDiff` number and a plain `double` (in both orders); a plain number has derivative zero. The unary minus `-a` is also available. As a check, for $f(x)=-3x+\frac1x-\frac x4+2x^2-5+e^x+\log x$ at $x=2$, the `AutoDiff` value and derivative agree with the exact values $f(2)=5.082203279490596$ and $f'(2)=12.389056098930650$ to all printed digits.

This exercise evaluates the Legendre polynomials $P_n(x)$ for orders $0$ through $5$ on $[-1,1]$, and uses the project's `AutoDiff` type to calculate their derivatives.

### Recurrence

Legendre polynomials are defined by

$$
P_0(x)=1, \qquad P_1(x)=x,
$$

and for $k\ge2$,

$$
P_k(x)=\frac{(2k-1)xP_{k-1}(x)-(k-1)P_{k-2}(x)}{k}.
$$

The recurrence computes each order from the two previous orders, so a single pass calculates all polynomials up to the requested degree.

### One Recurrence, Two Scalar Types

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

### Results

Build and run the Legendre calculation, then generate plots from its output:

```bash
cmake --build build --target legendre_poly
./build/legendre_poly
python3 src/18.5_plot_legendre.py
```

The data is written to `results/18.5_legendre_polynomials/legendre_polynomials.txt`; the plots show the computed values and derivatives for orders $0$ through $5$.

![Legendre polynomials from order 0 to 5](../../results/18.5_legendre_polynomials/plots/legendre_polynomials.png)

![Derivatives of Legendre polynomials from order 0 to 5](../../results/18.5_legendre_polynomials/plots/legendre_derivatives.png)

At the endpoints, $P_n(1)=1$ and $P_n(-1)=(-1)^n$. These values are visible in the curves and provide a simple check of the recurrence. The derivatives at the endpoints are $P_n'(1)=\frac{n(n+1)}{2}$ and $P_n'(-1)=(-1)^{n+1}\frac{n(n+1)}{2}$, i.e. $0,1,3,6,10,15$ at $x=1$.

**Verification.** All 100 computed values $P_n(x)$ and derivatives $P_n'(x)$, $n=0,\dots,5$, were compared with the exact Legendre polynomials and their exact derivatives (NumPy `numpy.polynomial.legendre`). The largest differences are $6.7\times10^{-16}$ for the values and $5.3\times10^{-15}$ for the derivatives, i.e. rounding errors only. The output file is written with 16 digits.

## 18.6 Test the AutoDiff Class for the Pendulum

The pendulum is modeled by the nonlinear second-order ODE

$$
\alpha''(t)=-\frac{g}{l}\sin(\alpha(t)),
\qquad
\alpha(t_0)=\alpha_0,
\qquad
\alpha'(t_0)=\alpha'_0,
$$

where $\alpha$ is the angular displacement, $l$ is the pendulum length, and $g$ is gravitational acceleration.

### First-Order Formulation

Introduce the state variables

$$
x_0=\alpha,
\qquad
x_1=\alpha'.
$$

Then the second-order equation becomes the first-order system $x'=f(x)$ in $\mathbb{R}^2$:

$$
\begin{aligned}
x_0' &= x_1,\\
x_1' &= -\frac{g}{l}\sin(x_0).
\end{aligned}
$$

The class below implements the right-hand side once as a template. `evaluate()` instantiates it with `double`; `evaluateDeriv()` seeds both state variables and instantiates it with `AutoDiff<2>`, then copies the two derivatives of each output into the Jacobian.

```cpp
#include <nonlinfunc.hpp>
#include <autodiff.hpp>

using namespace ASC_ode;

class PendulumAD : public NonlinearFunction
{
private:
    double m_length;
    double m_gravity;

public:
    PendulumAD(double length, double gravity = 9.81)
        : m_length(length), m_gravity(gravity) {}

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> x, VectorView<double> f) const override
    {
        T_evaluate<double>(x, f);
    }

    void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
    {
        Vector<AutoDiff<2>> x_ad(2);
        Vector<AutoDiff<2>> f_ad(2);

        x_ad(0) = Variable<0>(x(0));
        x_ad(1) = Variable<1>(x(1));
        T_evaluate<AutoDiff<2>>(x_ad, f_ad);

        for (size_t i = 0; i < 2; ++i)
            for (size_t j = 0; j < 2; ++j)
                df(i, j) = f_ad(i).deriv()[j];
    }

    template <typename T>
    void T_evaluate(VectorView<T> x, VectorView<T> f) const
    {
        f(0) = x(1);
        f(1) = T(-m_gravity / m_length) * sin(x(0));
    }
};
```

Seeding the two state components as independent variables yields

$$
J_f(x)=
\begin{pmatrix}
0 & 1\\
-\frac{g}{l}\cos(x_0) & 0
\end{pmatrix}.
$$

This Jacobian is used by Newton's method in the implicit Euler and Crank–Nicolson time-steppers.

### Jacobian Check

For $x=(\alpha,\omega)$, compare the automatically computed Jacobian at a chosen state against

$$
J_f(x)=\begin{pmatrix}0&1\\-\frac{g}{l}\cos(\alpha)&0\end{pmatrix}.
$$

**Verification.** For all 1001 recorded states of the trajectory, the `AutoDiff` Jacobian was compared with the exact Jacobian above ($l=1$, $g=9.81$): the entries $0$ and $1$ are exact, and the largest difference in the entry $-\frac{g}{l}\cos(\alpha)$ is $1.8\times10^{-15}$.

This exercise tests the first-order right-hand side and its `AutoDiff<2>` Jacobian. The example can also integrate the pendulum to produce a trajectory:

```bash
cmake --build build --target pendulum
./build/pendulum improved 1000 results/18.6_pendulum/pendulum_trajectory.txt 10
python3 src/18.6_plot_pendulum.py
```

The trajectory, including the AutoDiff Jacobian at each recorded state, and the plots are saved under `results/18.6_pendulum/`. The plots show both state variables over time, the phase portrait with its vector field, and the AutoDiff Jacobian entries against their analytical values.

![Pendulum state over time](../../results/18.6_pendulum/plots/pendulum_time.png)

![Pendulum phase portrait and vector field](../../results/18.6_pendulum/plots/pendulum_vector_field.png)

![AutoDiff and analytical Jacobian comparison](../../results/18.6_pendulum/plots/pendulum_jacobian.png)