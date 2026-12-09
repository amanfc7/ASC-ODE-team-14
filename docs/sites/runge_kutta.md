# 19 Runge-Kutta Methods

A Runge-Kutta (RK) method with $s$ stages computes several slopes $k^0,\dots,k^{s-1}$ inside one time step and combines them with weights:

$$
k^j = f\Big(y_n + \tau \sum_{l=0}^{s-1} a_{jl}\, k^l\Big), \qquad j = 0,\dots,s-1,
$$

$$
y_{n+1} = y_n + \tau \sum_{j=0}^{s-1} b_j\, k^j .
$$

A method is completely defined by its Butcher tableau $(a, b, c)$. If $a$ is strictly lower triangular, the method is **explicit**: every stage needs only the stages before it. Otherwise it is **implicit**, and all stages are solved together with Newton's method.

The implicit RK time-stepper `ImplicitRungeKutta`, the functions `GaussLegendre`, `GaussRadau` and `computeABfromC` are taken from the branch `RungeKutta` of the course repository ([`src/implicitRK.hpp`](../../src/implicitRK.hpp)). We merged this branch into our repository:

```bash
git remote add upstream https://github.com/TUWien-ASC/ASC-ODE.git
git fetch upstream
git merge upstream/RungeKutta
```

All Task 19 results are produced by one executable:

```bash
cmake -S . -B build
cmake --build build --target task19
./build/task19
python3 src/19.5.3_convergence_plot.py
python3 src/19.5.1_compare_methods_plot.py
```

The results of each exercise are written to their own folder: `results/19.5.1_compare_methods/` (with plots in `plots/`), `results/19.5.2_butcher_check/`, `results/19.5.3_convergence/` (with the plot in `plots/`) and `results/19.5.4_gauss_points/`.

## 19.5 Exercises

### 19.5.1 Trying out and comparing Runge-Kutta methods

The implicit Runge-Kutta methods that are already implemented (`ImplicitRungeKutta` with Gauss-Legendre and Radau IIA tableaus, $s=1,2,3$ stages) were compared on the examples of the previous chapters, together with our explicit $RK_4$ (19.5.5) as reference ([`src/19.5.1_compare_methods.cpp`](../../src/19.5.1_compare_methods.cpp), results in `results/19.5.1_compare_methods/`):

1. **Mass-spring system** (Chapter 17): see the convergence experiment in 19.5.3. All methods are stable; they differ only in accuracy. At $N=64$ steps the error is $2.6\times10^{-1}$ for Radau IIA $s=1$, $4.9\times10^{-6}$ for $RK_4$, $8.1\times10^{-7}$ for Gauss-Legendre $s=2$ and $5.6\times10^{-11}$ for Gauss-Legendre $s=3$.
2. **RC circuit** (Exercise 17.4.1, same autonomous model, $T=0.1$, $N=50,\dots,2000$), non-stiff ($R=C=1$) and stiff ($R=100$, $C=10^{-6}$). With $k=1/(RC)$ and $\omega=100\pi$ the exact solution is
   $$
   U_C(t)=\frac{k^2\cos(\omega t)+k\,\omega\sin(\omega t)-k^2 e^{-kt}}{k^2+\omega^2}.
   $$
3. **Pendulum** (Exercise 18.6, $l=1$, $g=9.81$, $\alpha_0=\pi/4$, $\alpha_0'=0$), integrated up to $T=100$ (about 48 oscillations) with $\tau=0.1$. The energy $E=\tfrac12\alpha'^2-\tfrac{g}{l}\cos\alpha$ is constant for the exact solution.

#### RC circuit

![Final error of the RC circuit for both parameter sets](../../results/19.5.1_compare_methods/plots/rc_circuit_error.png)

Errors for $N=50$ ($\tau=0.002$; in the stiff case $\tau k=20$):

| Method | non-stiff: final error | stiff: final error | stiff: max. error over all steps |
|---|---:|---:|---:|
| Explicit $RK_4$ | $1.6\times10^{-10}$ | $1.2\times10^{187}$ (unstable) | – |
| Gauss-Legendre $s=1$ | $1.6\times10^{-8}$ | $5.1\times10^{-2}$ | $9.0\times10^{-1}$ |
| Gauss-Legendre $s=2$ | $1.1\times10^{-10}$ | $6.0\times10^{-3}$ | $5.5\times10^{-1}$ |
| Gauss-Legendre $s=3$ | $1.5\times10^{-13}$ | $1.4\times10^{-4}$ | $3.0\times10^{-1}$ |
| Radau IIA $s=1$ | $9.5\times10^{-5}$ | $9.3\times10^{-3}$ | $5.6\times10^{-2}$ |
| Radau IIA $s=2$ | $3.5\times10^{-7}$ | $2.6\times10^{-4}$ | $7.0\times10^{-2}$ |
| Radau IIA $s=3$ | $4.2\times10^{-10}$ | $6.2\times10^{-5}$ | $6.3\times10^{-2}$ |

- **Non-stiff circuit:** all methods are stable, and the accuracy follows the order: Gauss-Legendre $s=3$ (order 6) is the most accurate, Radau IIA $s=1$ (order 1) the least.
- **Stiff circuit, explicit $RK_4$:** unstable for $N=50,100,200$ (errors up to $10^{246}$), stable from $N=500$. The stability domain of $RK_4$ on the negative real axis ends at about $-2.79$, and $\tau\lambda=-\tau k=-20,-10,-5$ lies outside, while $-2$ ($N=500$) lies inside. No explicit method is $A$-stable.
- **Stiff circuit, Gauss-Legendre vs. Radau IIA:** all implicit methods stay stable ($A$-stable), but with large steps they treat the fast transient $e^{-kt}$ very differently. For the test equation $y'=\lambda y$ one step multiplies the solution by the stability function $R(z)$, $z=\tau\lambda$. For $z=-20$:

  | Method | $R(z)$ | $R(-20)$ |
  |---|---|---:|
  | Gauss-Legendre $s=1$ | $\dfrac{1+z/2}{1-z/2}$ | $-0.818$ |
  | Gauss-Legendre $s=2$ | $\dfrac{1+z/2+z^2/12}{1-z/2+z^2/12}$ | $0.549$ |
  | Radau IIA $s=1$ | $\dfrac{1}{1-z}$ | $0.048$ |
  | Radau IIA $s=2$ | $\dfrac{1+z/3}{1-2z/3+z^2/6}$ | $-0.070$ |

  For Gauss-Legendre $|R(z)|\to1$ for $z\to-\infty$, so the fast transient is damped only slowly and Gauss-Legendre $s=1$ even oscillates (sign change). Radau IIA is $L$-stable, $R(z)\to0$, so the transient is damped within one or two steps. This is why the maximum error over all steps is 5 to 16 times larger for Gauss-Legendre than for Radau IIA, although Gauss-Legendre has the higher order:

![Stiff RC circuit with large steps](../../results/19.5.1_compare_methods/plots/rc_circuit_stiff_N50.png)

#### Pendulum

![Energy error of the pendulum over time](../../results/19.5.1_compare_methods/plots/pendulum_energy.png)

| Method | max. $\lvert E(t)-E(0)\rvert$ over $[0,100]$ | $E(100)-E(0)$ |
|---|---:|---:|
| Explicit $RK_4$ | $3.0\times10^{-2}$ | $-3.0\times10^{-2}$ |
| Gauss-Legendre $s=1$ | $3.3\times10^{-3}$ | $5.8\times10^{-4}$ |
| Gauss-Legendre $s=2$ | $1.6\times10^{-5}$ | $7.0\times10^{-6}$ |
| Gauss-Legendre $s=3$ | $3.2\times10^{-8}$ | $-1.5\times10^{-8}$ |
| Radau IIA $s=1$ | $2.87$ | $-2.87$ |
| Radau IIA $s=2$ | $5.8\times10^{-1}$ | $-5.8\times10^{-1}$ |
| Radau IIA $s=3$ | $6.2\times10^{-4}$ | $-6.2\times10^{-4}$ |

For the Gauss-Legendre methods the energy error stays bounded and only oscillates; it does not grow over time. Gauss-Legendre methods are symplectic, they preserve the structure of mechanical systems. Radau IIA and $RK_4$ lose energy steadily (numerical damping). With Radau IIA $s=1$ (implicit Euler) the pendulum comes to rest: the energy drops from $E_0=-9.81\cos(\pi/4)=-6.94$ to the minimum $-9.81$.

**Summary of the comparison:** for non-stiff problems the order decides the accuracy; for stiff problems explicit methods need very small steps, and Radau IIA ($L$-stable) damps fast transients best; for mechanical problems over long times Gauss-Legendre methods keep the energy best.


### 19.5.2 Checking `computeABfromC`

`computeABfromC` receives only the points $c$ and computes $a$ and $b$ such that

$$
\sum_{l=0}^{s-1} b_l\, c_l^{\,k} = \int_0^1 x^k \, dx, \qquad
\sum_{l=0}^{s-1} a_{jl}\, c_l^{\,k} = \int_0^{c_j} x^k \, dx, \qquad 0 \le j, k < s .
$$

We called it with the $c$-values of Gauss-Legendre and Radau IIA with $s=2$ and $s=3$, and compared the result with the known tableaus (lecture notes, and [List of Runge-Kutta methods](https://en.wikipedia.org/wiki/List_of_Runge–Kutta_methods)). We also compared the known $c$-values with the output of `GaussLegendre` and `GaussRadau` ([`src/19.5.2_butcher_check.cpp`](../../src/19.5.2_butcher_check.cpp)).

| Method | $\max\lvert a-a_{\text{known}}\rvert$ | $\max\lvert b-b_{\text{known}}\rvert$ | $\max\lvert c-c_{\text{known}}\rvert$ |
|---|---:|---:|---:|
| Gauss-Legendre $s=2$ | $1.1\times10^{-16}$ | $1.1\times10^{-16}$ | $0$ |
| Radau IIA $s=2$ | $1.1\times10^{-16}$ | $1.1\times10^{-16}$ | $5.6\times10^{-17}$ |
| Gauss-Legendre $s=3$ | $1.1\times10^{-16}$ | $2.2\times10^{-16}$ | $0$ |
| Radau IIA $s=3$ | $1.1\times10^{-16}$ | $1.1\times10^{-16}$ | $1.1\times10^{-16}$ |

All differences are at the level of double-precision rounding, so `computeABfromC` recovers the known Butcher tableaus. For example, for the two-point Radau IIA method it returns

$$
\begin{array}{c|cc}
\frac{1}{3} & \frac{5}{12} & -\frac{1}{12} \\[2pt]
1 & \frac{3}{4} & \frac{1}{4} \\[2pt]
\hline
  & \frac{3}{4} & \frac{1}{4}
\end{array}
$$

For Radau IIA the last row of $a$ is equal to $b$, because $c_{s-1}=1$.

### 19.5.3 Convergence order of Gauss-Legendre and Radau IIA methods

As in the convergence test of Exercise 17.4.1, we solve the mass-spring system with $m=k=1$ and $y(0)=(1,0)$ up to $T=2\pi$, where $y(T)=(1,0)$, with $N=2^4,\dots,2^{12}$ time steps, and compute

$$
e(\tau)=\|y_N-y(T)\|_2, \qquad p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
$$

We tested Gauss-Legendre and Radau IIA methods with $s=1,2,3$ stages ($c$ from `GaussLegendre` / `GaussRadau`, $a,b$ from `computeABfromC`), and the explicit $RK_2$ (mid-point) and $RK_4$ methods with our `ExplicitRungeKutta` class (19.5.5) ([`src/19.5.3_convergence.cpp`](../../src/19.5.3_convergence.cpp)).

![Double-log plot of the final error versus step size for Runge-Kutta methods](../../results/19.5.3_convergence/plots/convergence_orders.png)

| Method | Expected order | Measured order ($N=128 \to 256$) | Measured order (fit, error $>10^{-12}$) |
|---|---:|---:|---:|
| Explicit $RK_2$ (mid-point) | 2 | 2.000 | 2.002 |
| Explicit $RK_4$ (classical) | 4 | 4.000 | 4.000 |
| Gauss-Legendre $s=1$ | $2s=2$ | 2.000 | 1.997 |
| Gauss-Legendre $s=2$ | $2s=4$ | 4.000 | 3.998 |
| Gauss-Legendre $s=3$ | $2s=6$ | 5.998 ($N=64\to128$) | 5.996 |
| Radau IIA $s=1$ | $2s-1=1$ | 0.945 | 0.917 |
| Radau IIA $s=2$ | $2s-1=3$ | 3.000 | 2.998 |
| Radau IIA $s=3$ | $2s-1=5$ | 5.000 | 4.998 |

We observe orders $2s$ for Gauss-Legendre and $2s-1$ for Radau IIA, and order 4 for $RK_4$. Radau IIA with $s=1$ approaches order 1 only slowly (0.62, 0.79, ..., 0.997 at $N=4096$), because for large $\tau$ its strong numerical damping dominates the error.

Two consistency checks with Task 17: Radau IIA with $s=1$ ($c=a=b=1$) is the implicit Euler method, and Gauss-Legendre with $s=1$ is the implicit mid-point rule, which for this linear problem gives the same result as Crank-Nicolson. In both cases our errors are identical to the Task 17 results (e.g. $0.70246$ and $0.078907$ for $N=16$).

**Very small time steps.** For Gauss-Legendre $s=3$ from $N\approx512$ and for Radau IIA $s=3$ from $N\approx2048$, the error stops decreasing and stays at about $10^{-15}$; the measured "orders" then jump randomly (e.g. $2.5$, $0.7$, $-1.9$). The error of the method has become smaller than the rounding errors of double-precision arithmetic (about 16 digits) and of the Newton solver. Smaller steps cannot improve the result any more; they only add more rounding errors. These points are excluded from the fit.

**Verification.** The errors were checked independently: for the linear problem $y'=Jy$ one RK step is $y_{n+1}=R(\tau J)\,y_n$ with $R(Z)=I+(b^T\otimes Z)(I-A\otimes Z)^{-1}(\mathbf 1\otimes I)$, which we evaluated with NumPy from the exact tableaus. Above $10^{-12}$ the errors agree to all printed digits.

### 19.5.4 Computing the Gauss points

The Gauss points on $[-1,1]$ are the roots of the Legendre polynomial $P_s$. We evaluate $P_s$ and $P_s'$ with the Legendre recurrence and `AutoDiff<1>` from Exercise 18.5, and find each root with Newton's method

$$
x^{(i+1)} = x^{(i)} - \frac{P_s\big(x^{(i)}\big)}{P_s'\big(x^{(i)}\big)},
\qquad
x_j^{(0)} = \cos\left(\pi\,\frac{j+3/4}{s+1/2}\right), \quad 0\le j<s .
$$

The roots are transformed to $[0,1]$ by $c=(1-x)/2$ ([`src/19.5.4_gauss_points.cpp`](../../src/19.5.4_gauss_points.cpp)):

```cpp
AutoDiff<1> x_ad = Variable<0>(x);      // x is the independent variable
LegendrePolynomials19(s, x_ad, P);

double value = P[s].value();            // P_s(x)
double deriv = P[s].deriv()[0];         // P_s'(x), computed by AutoDiff

double dx = value / deriv;
x = x - dx;
```

| $s$ | $c_j$ (Newton + AutoDiff) | Max. difference to `GaussLegendre` | Newton iterations |
|---:|---|---:|---:|
| 1 | 0.5 | 0 | 1 |
| 2 | 0.211324865405187, 0.788675134594813 | 0 | 4 |
| 3 | 0.112701665379258, 0.5, 0.887298334620742 | 0 | 1–4 |
| 4 | 0.069431844202974, 0.330009478207572, 0.669990521792428, 0.930568155797026 | 0 | 4–5 |
| 5 | 0.046910077030668, 0.230765344947158, 0.5, 0.769234655052841, 0.953089922969332 | 0 | 1–5 |

The computed points agree with `GaussLegendre` to all digits. With the given initial guesses, Newton's method needs at most 5 iterations. For odd $s$, the middle point $x=0$ is found in one step, because the initial guess is already $\cos(\pi/2)=0$ up to rounding.

### 19.5.5 Explicit Runge-Kutta method for arbitrary Butcher tableaus

The class `ExplicitRungeKutta` in [`src/explicitRK.hpp`](../../src/explicitRK.hpp) has the same constructor as `ImplicitRungeKutta`, so both can be exchanged:

```cpp
ExplicitRungeKutta (std::shared_ptr<NonlinearFunction> rhs,
                    const Matrix<> & a, const Vector<> & b, const Vector<> & c);
```

Since $a$ is strictly lower triangular, the stages are computed one after the other, without Newton's method:

```cpp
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
```

All stage slopes are stored in one vector `m_k` of length $s \cdot d$; `m_k.range(j*m_n, (j+1)*m_n)` is the slope $k^j$. The inner loop runs only over $l<j$, which is exactly the strictly lower triangular structure. The Butcher tableau of the classical $RK_4$ method is provided as `RK4a`, `RK4b`, `RK4c`.

The constructor checks that $a$ is strictly lower triangular and throws `std::invalid_argument` otherwise (e.g. for the Gauss-Legendre tableau). That both classes are exchangeable is used in 19.5.1 and 19.5.3: both are created behind the same pointer type `std::unique_ptr<TimeStepper>`, depending only on the tableau. The order of $RK_4$ is verified with the convergence test in 19.5.3: measured order $4.000$ (fit $3.9998$).
