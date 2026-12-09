# Exercise - 3: ASC-ODE (Numerical Methods for Ordinary Differential Equations)

## Team - 14

- Bhardwaj Aman - 12333472
- Sodhi Muskan - 12436439
- Thakre Yash - 12537785
- Undre Sanket - 12347493

## Numerical ODE Methods – Mass-Spring Experiments

This project extends the ASC-ODE package with numerical time-stepping methods and compares their performance on a mass-spring system.

### Implemented methods

Four numerical methods are implemented:

1. **Explicit Euler** – explicit first-order method.
2. **Improved Euler (Explicit Midpoint)** – explicit second-order method.
3. **Implicit Euler** – implicit first-order method, solved using Newton's method.
4. **Crank–Nicolson** – implicit second-order method using the average of the right-hand side at the old and new solution.

### Mass-spring model

The experiments use the system

$$
\frac{dx}{dt}=v(t), \qquad
\frac{dv}{dt}=-\frac{k}{m}x(t).
$$

The parameters and initial conditions are:

- Mass: $m=1$
- Spring stiffness: $k=1$
- Initial position: $x(0)=1$
- Initial velocity: $v(0)=0$

The exact solution is

$$
x(t)=\cos(t), \qquad v(t)=-\sin(t).
$$

The total mechanical energy is

$$
E(t)=\frac{1}{2}mv(t)^2+\frac{1}{2}kx(t)^2.
$$

For these parameters, the exact energy is constant:

$$
E(t)=\frac{1}{2}\left(x(t)^2+v(t)^2\right)=0.5.
$$

### Numerical experiments

We use five different numbers of time steps:

$$
N=100,\;200,\;500,\;1000,\;2000.
$$

Two simulation intervals are considered:

$$
T=4\pi \qquad \text{and} \qquad T=20\pi.
$$

**Exercise 17.2.2:** Explicit Euler and Improved Euler are compared for both simulation intervals and all five step counts.

**Exercise 17.4.1:** Explicit Euler, Improved Euler, Implicit Euler and Crank–Nicolson are compared for both intervals and all five step counts.

### Results and plots

All numerical solution data, summary tables and plots are stored in the `results/` directory, separated by exercise.

#### Exercise 17.2.2 – Explicit and Improved Euler

The following plots compare the two explicit methods:

**Time evolution**

![Time evolution comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_time_evolution_comparison.png)

**Phase plot**

![Phase plot comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_phase_plot_comparison.png)

**Convergence comparison**

![Convergence comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_convergence_comparison.png)

The results show that Explicit Euler introduces increasing energy error, while Improved Euler is considerably more accurate. Reducing the step size improves the accuracy of both methods.

#### Exercise 17.4.1 – Implicit Euler and Crank–Nicolson

The following plots compare Explicit Euler, Improved Euler, Implicit Euler and Crank–Nicolson:

**Time evolution**

![Time evolution comparison](results/17.4.1_time_stepping_methods/plots/17.4.1_time_evolution_comparison.png)

**Phase plot**

![Phase plot comparison](results/17.4.1_time_stepping_methods/plots/17.4.1_phase_plot_comparison.png)

**Convergence comparison**

![Convergence comparison](results/17.4.1_time_stepping_methods/plots/17.4.1_convergence_comparison.png)

The numerical results demonstrate different behaviours:

- **Explicit Euler:** energy increases over time, leading to growing oscillations and significant errors, especially for long simulations.
- **Improved Euler:** provides better accuracy and energy behaviour than Explicit Euler.
- **Implicit Euler:** energy decreases because of numerical damping, causing the oscillations to shrink.
- **Crank–Nicolson:** energy is preserved to numerical solver tolerance for this linear oscillator. Some phase error remains, but the solution accuracy improves as the step size decreases.

### Convergence-order measurement – Exercise 17.4.1

The convergence order of all four time-stepping methods is measured using the mass-spring system with $m=k=1$ and initial condition $y(0)=(1,0)$.

The simulation is performed up to $T=2\pi$, where the exact final solution is $y(T)=(1,0)$.

The number of time steps is varied as follows:

$$
N=2^4,2^5,\ldots,2^{12}.
$$

For each method, the final solution error is calculated:

$$
e(\tau)=\|y_N-y(T)\|.
$$

The experimental convergence order is determined using two consecutive step sizes:

$$
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
$$

The measured errors are stored in `results/17.4.1_convergence/convergence_errors.csv`.

**Convergence-order plot**

![Convergence orders](results/17.4.1_convergence/plots/convergence_orders.png)

The measured convergence orders, obtained from a linear fit in the double-logarithmic plot, are:

| Method | Expected order | Measured order |
|---|---:|---:|
| Explicit Euler | 1 | 1.0861 |
| Improved Euler | 2 | 2.0019 |
| Implicit Euler | 1 | 0.9167 |
| Crank–Nicolson | 2 | 1.9973 |

The measured orders are close to the theoretical values. Explicit Euler and Implicit Euler show first-order convergence, while Improved Euler and Crank–Nicolson show second-order convergence.

### Automated convergence tests with Catch2

The convergence-order measurement is also implemented as an automated test using Catch2.

The test is located in `tests/test_convergence.cpp`. It uses the same mass-spring problem and calculates the errors for two consecutive step sizes, corresponding to $N=2048$ and $N=4096$.

For each method, the measured order is calculated as

$$
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
$$

Catch2 `REQUIRE` assertions verify that the measured order differs from the expected theoretical order by no more than $0.1$:

$$
|p-p_{\mathrm{expected}}|\leq 0.1.
$$

The automated tests cover all four implemented methods:

- Explicit Euler: expected order 1.
- Improved Euler: expected order 2.
- Implicit Euler: expected order 1.
- Crank–Nicolson: expected order 2.

The test uses a reusable template function, `checkConvergenceOrder`, so that additional time-stepping methods can be tested by adding another test section with the corresponding expected order.

Catch2 is integrated into the project through CMake using `FetchContent`.

To configure and build the automated test, run:

```bash
cmake -S . -B build
cmake --build build --target test_convergence
```

To execute the test suite, run:

```bash
ctest --test-dir build --output-on-failure
```

All four convergence-order tests passed successfully.

### Electric Network – RC Circuit

An electric RC circuit is modelled using a time-dependent voltage source

$$
U_0(t)=\cos(100\pi t).
$$

According to Ohm's law, the voltage across the resistor is

$$
U_R(t)=RI(t).
$$

For the capacitor, the current is given by

$$
I(t)=C\frac{dU_c(t)}{dt}.
$$

Kirchhoff's current law implies a constant current along the series circuit, and Kirchhoff's voltage law gives

$$
U_R(t)+U_c(t)=U_0(t).
$$

Substituting the resistor and capacitor equations yields

$$
RC\frac{dU_c(t)}{dt}+U_c(t)=U_0(t).
$$

For the given voltage source, the resulting ODE is

$$
\boxed{
\frac{dU_c}{dt}
=\frac{\cos(100\pi t)-U_c}{RC}
}.
$$

To transform this equation into autonomous form, we introduce an additional variable

$$
z(t)=100\pi t,\qquad z'(t)=100\pi.
$$

The resulting autonomous system is

$$
\begin{aligned}
U_c'&=\frac{1}{RC}(\cos(z)-U_c),\\
z'&=100\pi,
\end{aligned}
\qquad U_c(0)=0,\quad z(0)=0.
$$

The system is solved using Explicit Euler, Implicit Euler and Crank–Nicolson for two parameter sets:

- Circuit 1: $R=1,\ C=1$.
- Circuit 2: $R=100,\ C=10^{-6}$.

The simulation interval is $0\leq t\leq0.1$ seconds, corresponding to five periods of the voltage source. Six different time-step sizes are considered:

$$
\tau=0.002,\;0.001,\;0.0005,\;0.0002,\;0.0001,\;0.00005.
$$

#### Results and plots

The numerical results and final voltage summaries are stored in `results/17.4.1_electric_network/`, in the following files:

- `electric_network_results.csv`
- `electric_network_summary.csv`

**Circuit 1: $R=1,\ C=1$**

![RC circuit R=1 C=1](results/17.4.1_electric_network/plots/R1_C1.png)

**Circuit 2: $R=100,\ C=10^{-6}$**

![RC circuit R=100 C=1e-6](results/17.4.1_electric_network/plots/R100_C1e-6.png)

For the first parameter set, all three methods remain stable for the tested time steps. Crank–Nicolson provides the best accuracy, followed by Implicit Euler and Explicit Euler. The numerical solutions approach the exact solution as the time step decreases.

For the second parameter set, Explicit Euler becomes unstable for the larger time steps and produces extremely large numerical values. Implicit Euler and Crank–Nicolson remain stable for all tested step sizes. At the smallest step sizes, all three methods give results close to the exact solution.

#### Stability and stiffness analysis

The eigenvalue associated with the capacitor's decay is

$$
\lambda=-\frac{1}{RC}.
$$

For the linear test equation, the stability functions of the three methods are

$$
g_{\mathrm{EE}}(z)=1+z,
$$

$$
g_{\mathrm{IE}}(z)=\frac{1}{1-z},
$$

$$
g_{\mathrm{CN}}(z)=\frac{1+z/2}{1-z/2},
$$

where $z=\tau\lambda$.

For Explicit Euler, the stability condition is

$$
|1+\tau\lambda|\leq1,
$$

which gives

$$
\tau\leq2RC.
$$

For $R=1,\ C=1$, the stability limit is $2$ seconds. All tested time steps are therefore stable.

For $R=100,\ C=10^{-6}$, the stability limit is only

$$
\tau\leq2\cdot10^{-4}\text{ s}.
$$

Explicit Euler becomes unstable when the step size exceeds this limit. At the stability boundary, the numerical solution remains bounded but may still be inaccurate.

The second parameter set is therefore stiff. Its time constant is

$$
RC=10^{-4}\text{ s},
$$

which is much smaller than the source period

$$
T_0=\frac{2\pi}{100\pi}=0.02\text{ s}.
$$

This large difference in time scales explains why Explicit Euler requires very small time steps for the stiff circuit.

Implicit Euler and Crank–Nicolson are both A-stable, so they remain stable for the tested larger step sizes. However, Implicit Euler is also L-stable and strongly damps rapidly decaying components. Crank–Nicolson is not L-stable, so it does not damp these components as strongly for large time steps.

The experiments demonstrate that implicit methods are advantageous for stiff problems, while Crank–Nicolson provides particularly good accuracy for the non-stiff circuit.

### Summary and conclusion

The experiments demonstrate the influence of the numerical method and time-step size on the accuracy and energy behaviour of the mass-spring system.

Improved Euler provides a substantial accuracy improvement over Explicit Euler. Implicit Euler introduces numerical damping, whereas Crank–Nicolson preserves the system's energy particularly well.

The convergence measurements confirm the expected theoretical orders: first order for Explicit and Implicit Euler, and second order for Improved Euler and Crank–Nicolson. These results are also verified automatically using Catch2.

The RC circuit experiments demonstrate the importance of stability when solving stiff differential equations. The parameter set $R=100,\ C=10^{-6}$ is stiff because its time constant is much smaller than the source period. Explicit Euler becomes unstable for sufficiently large time steps, whereas Implicit Euler and Crank–Nicolson remain stable.

Overall, Crank–Nicolson gives very good accuracy and energy preservation for the mass-spring oscillator. For the stiff RC circuit, implicit methods are more suitable than Explicit Euler. Using smaller time steps generally improves the numerical solution.

### Building and running

Configure and build the Task 17 executable:

```bash
cmake -S . -B build
cmake --build build --target task17
```

Run both exercises:

```bash
./build/task17
```

The executable generates the numerical result files and summary tables in the corresponding exercise result directories.

### Generating plots

Generate the plots for Exercise 17.2.2:

```bash
python3 src/17.2.2_plot_results.py
```

Generate the plots for Exercise 17.4.1:

```bash
python3 src/17.4.1_plot_results.py
```

The generated figures are saved in the respective `plots/` directories.

Generate the convergence-order plot:

```bash
python3 src/17.4.1_convergence_plot.py
```

The figure is saved in `results/17.4.1_convergence/plots/`.

Generate the electric network plots:

```bash
python3 src/17.4.1_electric_network_plot.py
```

The two RC circuit figures are saved in `results/17.4.1_electric_network/plots/`.

## Runge–Kutta Methods – Exercise 19.5

A Runge–Kutta method with $s$ stages computes several slopes inside one time step:

$$
k^j = f\Big(y_n + \tau \sum_{l=0}^{s-1} a_{jl}\, k^l\Big), \qquad
y_{n+1} = y_n + \tau \sum_{j=0}^{s-1} b_j\, k^j .
$$

The method is defined by its Butcher tableau $(a,b,c)$. The implicit Runge–Kutta time-stepper `ImplicitRungeKutta` and the functions `GaussLegendre`, `GaussRadau` and `computeABfromC` (`src/implicitRK.hpp`) were merged from the branch `RungeKutta` of the course repository.

### Implemented and tested

- **19.5.1 Comparison of Runge–Kutta methods** (`src/19.5.1_compare_methods.cpp`) – Gauss–Legendre and Radau IIA ($s=1,2,3$) and explicit $RK_4$ on the mass-spring system, the RC circuit of Exercise 17.4.1 (non-stiff and stiff) and the pendulum of Exercise 18.6.
- **19.5.2 Check of `computeABfromC`** (`src/19.5.2_butcher_check.cpp`) for Gauss–Legendre and Radau IIA with $s=2,3$.
- **19.5.3 Convergence orders** (`src/19.5.3_convergence.cpp`) of Gauss–Legendre and Radau IIA with $s=1,2,3$, and of explicit $RK_2$ and $RK_4$.
- **19.5.4 Gauss points** (`src/19.5.4_gauss_points.cpp`) computed with the Legendre recurrence, `AutoDiff` (Exercise 18.5) and Newton's method.
- **19.5.5 `ExplicitRungeKutta`** (`src/explicitRK.hpp`) – explicit Runge–Kutta method for an arbitrary Butcher tableau with strictly lower triangular $a$ (checked in the constructor, otherwise `std::invalid_argument` is thrown). The stages are computed one after the other, without Newton's method. It has the same constructor as `ImplicitRungeKutta`. The classical $RK_4$ tableau is provided as `RK4a`, `RK4b`, `RK4c`; its order 4 is verified in 19.5.3.

All parts are run by one executable, `task19` (`src/19.5_runge_kutta_main.cpp`).

### Comparison of the methods – Exercise 19.5.1

**RC circuit** (model of Exercise 17.4.1, $T=0.1$, $N=50,\dots,2000$). The exact solution is
$U_C(t)=\big(k^2\cos(\omega t)+k\omega\sin(\omega t)-k^2e^{-kt}\big)/(k^2+\omega^2)$ with $k=1/(RC)$, $\omega=100\pi$.

![RC circuit errors](results/19.5.1_compare_methods/plots/rc_circuit_error.png)

![Stiff RC circuit, N = 50](results/19.5.1_compare_methods/plots/rc_circuit_stiff_N50.png)

| Method ($N=50$) | non-stiff: final error | stiff: final error | stiff: max. error |
|---|---:|---:|---:|
| Explicit $RK_4$ | $1.6\times10^{-10}$ | unstable ($10^{187}$) | – |
| Gauss–Legendre $s=1$ | $1.6\times10^{-8}$ | $5.1\times10^{-2}$ | $9.0\times10^{-1}$ |
| Gauss–Legendre $s=2$ | $1.1\times10^{-10}$ | $6.0\times10^{-3}$ | $5.5\times10^{-1}$ |
| Gauss–Legendre $s=3$ | $1.5\times10^{-13}$ | $1.4\times10^{-4}$ | $3.0\times10^{-1}$ |
| Radau IIA $s=1$ | $9.5\times10^{-5}$ | $9.3\times10^{-3}$ | $5.6\times10^{-2}$ |
| Radau IIA $s=2$ | $3.5\times10^{-7}$ | $2.6\times10^{-4}$ | $7.0\times10^{-2}$ |
| Radau IIA $s=3$ | $4.2\times10^{-10}$ | $6.2\times10^{-5}$ | $6.3\times10^{-2}$ |

For the non-stiff circuit the accuracy follows the order of the methods. For the stiff circuit ($\tau k=20$ at $N=50$), explicit $RK_4$ is unstable up to $N=200$ ($\tau\lambda$ outside its stability domain, which ends at about $-2.79$ on the negative real axis). All implicit methods are $A$-stable, but Gauss–Legendre is not $L$-stable: its stability function satisfies $|R(z)|\to1$ for $z\to-\infty$ (e.g. $R(-20)=-0.818$ for $s=1$), so the fast transient is damped slowly and oscillates. Radau IIA is $L$-stable ($R(-20)=0.048$ for $s=1$), so the transient is damped within one or two steps, and its maximum error is 5 to 16 times smaller.

**Pendulum** (model of Exercise 18.6, $l=1$, $g=9.81$, $\alpha_0=\pi/4$, $T=100$, $\tau=0.1$), energy $E=\tfrac12\alpha'^2-\tfrac{g}{l}\cos\alpha$:

![Pendulum energy error](results/19.5.1_compare_methods/plots/pendulum_energy.png)

| Method | max. $\lvert E(t)-E(0)\rvert$ |
|---|---:|
| Explicit $RK_4$ | $3.0\times10^{-2}$ |
| Gauss–Legendre $s=1,2,3$ | $3.3\times10^{-3}$, $1.6\times10^{-5}$, $3.2\times10^{-8}$ |
| Radau IIA $s=1,2,3$ | $2.87$, $5.8\times10^{-1}$, $6.2\times10^{-4}$ |

The energy error of the Gauss–Legendre methods stays bounded (they are symplectic), whereas Radau IIA and $RK_4$ lose energy steadily (numerical damping); with Radau IIA $s=1$ the pendulum comes to rest.

The RC-circuit errors were also checked with the exact solution and an independent NumPy calculation of the Runge–Kutta steps; they agree to all printed digits. All data is stored in `results/19.5.1_compare_methods/`.

### Check of `computeABfromC` – Exercise 19.5.2

Given only the $c$-values, `computeABfromC` reproduces the known Butcher tableaus of Gauss–Legendre and Radau IIA ($s=2,3$). The largest differences are $\max|a-a_{\text{known}}| \le 1.1\times10^{-16}$ and $\max|b-b_{\text{known}}| \le 2.2\times10^{-16}$, i.e. double-precision rounding. The $c$-values from `GaussLegendre` and `GaussRadau` agree with the known values to $1.1\times10^{-16}$. The differences are stored in `results/19.5.2_butcher_check/butcher_check.csv`.

### Convergence-order measurement – Exercises 19.5.3 and 19.5.5

Same setup as in Exercise 17.4.1: mass-spring system with $m=k=1$, $y(0)=(1,0)$, $T=2\pi$, $N=2^4,\ldots,2^{12}$, error $e(\tau)=\|y_N-y(T)\|$ and order $p=\log_2\big(e(\tau)/e(\tau/2)\big)$. The data is stored in `results/19.5.3_convergence/convergence.csv`.

**Convergence-order plot**

![Runge-Kutta convergence orders](results/19.5.3_convergence/plots/convergence_orders.png)

| Method | Expected order | Measured order (linear fit, error $>10^{-12}$) |
|---|---:|---:|
| Explicit $RK_2$ (mid-point) | 2 | 2.0019 |
| Explicit $RK_4$ (classical) | 4 | 3.9998 |
| Gauss–Legendre $s=1$ | 2 | 1.9973 |
| Gauss–Legendre $s=2$ | 4 | 3.9983 |
| Gauss–Legendre $s=3$ | 6 | 5.9959 |
| Radau IIA $s=1$ | 1 | 0.9167 |
| Radau IIA $s=2$ | 3 | 2.9983 |
| Radau IIA $s=3$ | 5 | 4.9977 |

The measurements confirm order $2s$ for Gauss–Legendre and $2s-1$ for Radau IIA. Radau IIA with $s=1$ is the implicit Euler method and Gauss–Legendre with $s=1$ is the implicit mid-point rule (for this linear problem identical to Crank–Nicolson); their errors and fitted orders are identical to the Implicit Euler and Crank–Nicolson results of Exercise 17.4.1.

For very small time steps (Gauss–Legendre $s=3$ from $N\approx512$, Radau IIA $s=3$ from $N\approx2048$) the error stays at about $10^{-15}$ and the measured orders become meaningless: the error has reached the limit of double-precision arithmetic, and rounding errors (also from the Newton solver) dominate. These points are excluded from the fit.

The errors were verified independently with NumPy, using $y_{n+1}=R(\tau J)y_n$ with the stability matrix $R(Z)=I+(b^T\otimes Z)(I-A\otimes Z)^{-1}(\mathbf 1\otimes I)$; above $10^{-12}$ they agree to all printed digits.

### Gauss points with AutoDiff and Newton's method – Exercise 19.5.4

The Gauss points are the roots of the Legendre polynomial $P_s$ on $[-1,1]$, transformed to $[0,1]$ by $c=(1-x)/2$. $P_s$ and $P_s'$ are evaluated with the Legendre recurrence using `AutoDiff<1>`, and each root is found with Newton's method $x \leftarrow x - P_s(x)/P_s'(x)$ from the initial guess $x_j=\cos\big(\pi\frac{j+3/4}{s+1/2}\big)$. For $s=1,\ldots,5$ the computed points agree with `GaussLegendre` to all digits, after at most 5 Newton iterations (`results/19.5.4_gauss_points/gauss_points.csv`).

### Building and running

```bash
cmake -S . -B build
cmake --build build --target task19
./build/task19
python3 src/19.5.3_convergence_plot.py
python3 src/19.5.1_compare_methods_plot.py
```

The executable prints the Butcher tableau check, the Gauss points and the convergence tables, and the comparison of 19.5.1, and writes the result files to `results/19.5.1_compare_methods/`, `results/19.5.2_butcher_check/`, `results/19.5.3_convergence/` and `results/19.5.4_gauss_points/`. The plot is saved in `results/19.5.3_convergence/plots/`.
