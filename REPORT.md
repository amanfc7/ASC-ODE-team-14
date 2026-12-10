

# Exercise 3: ASC-ODE (Numerical Methods for Ordinary Differential Equations)

## Team - 14

- Bhardwaj Aman - 12333472
- Sodhi Muskan - 12436439
- Thakre Yash - 12537785
- Undre Sanket - 12347493

# Numerical ODE Methods – Mass-Spring Experiments

This project extends the ASC-ODE package with numerical time-stepping methods and compares their performance on a mass-spring system.

## Implemented methods

Four numerical methods are implemented:

1. **Explicit Euler** – explicit first-order method.
2. **Improved Euler (Explicit Midpoint)** – explicit second-order method.
3. **Implicit Euler** – implicit first-order method, solved using Newton's method.
4. **Crank–Nicolson** – implicit second-order method using the average of the right-hand side at the old and new solution.

## Mass-spring model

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

## Numerical experiments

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

## Results and plots

All numerical solution data, summary tables and plots are stored in the `results/` directory, separated by exercise.

### Exercise 17.2.2 – Explicit and Improved Euler

**Time evolution**

![Time evolution comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_time_evolution_comparison.png)

**Phase plot**

![Phase plot comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_phase_plot_comparison.png)

**Convergence comparison**

![Convergence comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_convergence_comparison.png)

The results show that Explicit Euler introduces increasing energy error, while Improved Euler is considerably more accurate. Reducing the step size improves the accuracy of both methods.

### Exercise 17.4.1 – Implicit Euler and Crank–Nicolson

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

## Convergence-order measurement – Exercise 17.4.1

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

## Automated convergence tests with Catch2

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

## Electric Network – RC Circuit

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

### Results and plots

The numerical results and final voltage summaries are stored in `results/17.4.1_electric_network/`:

- `electric_network_results.csv`
- `electric_network_summary.csv`

**Circuit 1: $R=1,\ C=1$**

![RC circuit R=1 C=1](results/17.4.1_electric_network/plots/R1_C1.png)

**Circuit 2: $R=100,\ C=10^{-6}$**

![RC circuit R=100 C=1e-6](results/17.4.1_electric_network/plots/R100_C1e-6.png)

For the first parameter set, all three methods remain stable for the tested time steps. Crank–Nicolson provides the best accuracy, followed by Implicit Euler and Explicit Euler. The numerical solutions approach the exact solution as the time step decreases.

For the second parameter set, Explicit Euler becomes unstable for the larger time steps and produces extremely large numerical values. Implicit Euler and Crank–Nicolson remain stable for all tested step sizes. At the smallest step sizes, all three methods give results close to the exact solution.

### Stability and stiffness analysis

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

For $R=1,\ C=1$, the stability limit is 2 seconds. All tested time steps are therefore stable.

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

## Summary and conclusion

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

### Generating plots

```bash
python3 src/17.2.2_plot_results.py
python3 src/17.4.1_plot_results.py
python3 src/17.4.1_convergence_plot.py
python3 src/17.4.1_electric_network_plot.py
```

The generated figures are saved in the respective `results/` subdirectories.

# Runge–Kutta Methods – Exercise 19.5

A Runge–Kutta method with $s$ stages computes several slopes inside one time step:

$$
k^j=f\left(y_n+\tau\sum_{l=0}^{j-1}a_{jl}k^l\right),
\qquad
y_{n+1}=y_n+\tau\sum_{j=0}^{s-1}b_jk^j.
$$

The method is defined by its Butcher tableau $(a,b,c)$. The implicit Runge–Kutta time-stepper `ImplicitRungeKutta` and the functions `GaussLegendre`, `GaussRadau` and `computeABfromC` (`src/implicitRK.hpp`) were merged from the branch `RungeKutta` of the course repository.

## Implemented and tested

- **19.5.1 Comparison of Runge–Kutta methods** (`src/19.5.1_compare_methods.cpp`) – Gauss–Legendre and Radau IIA ($s=1,2,3$) and explicit $RK_4$ on the mass-spring system, the RC circuit of Exercise 17.4.1 (non-stiff and stiff) and the pendulum of Exercise 18.6.
- **19.5.2 Check of `computeABfromC`** (`src/19.5.2_butcher_check.cpp`) for Gauss–Legendre and Radau IIA with $s=2,3$.
- **19.5.3 Convergence orders** (`src/19.5.3_convergence.cpp`) of Gauss–Legendre and Radau IIA with $s=1,2,3$, and of explicit $RK_2$ and $RK_4$.
- **19.5.4 Gauss points** (`src/19.5.4_gauss_points.cpp`) computed with the Legendre recurrence, `AutoDiff` (Exercise 18.5) and Newton's method.
- **19.5.5 `ExplicitRungeKutta`** (`src/explicitRK.hpp`) – explicit Runge–Kutta method for an arbitrary Butcher tableau with strictly lower triangular $a$ (checked in the constructor, otherwise `std::invalid_argument` is thrown). The stages are computed one after the other, without Newton's method. It has the same constructor as `ImplicitRungeKutta`. The classical $RK_4$ tableau is provided as `RK4a`, `RK4b`, `RK4c`; its order 4 is verified in 19.5.3.

All parts are run by one executable, `task19` (`src/19.5_runge_kutta_main.cpp`).

## Comparison of the methods – Exercise 19.5.1

### RC circuit

The RC circuit uses the model of Exercise 17.4.1, with $T=0.1$ and $N=50,\ldots,2000$. The exact solution is

$$
U_C(t)=
\frac{k^2\cos(\omega t)+k\omega\sin(\omega t)-k^2e^{-kt}}
{k^2+\omega^2}
$$

with $k=1/(RC)$ and $\omega=100\pi$.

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

For the non-stiff circuit the accuracy follows the order of the methods. For the stiff circuit ($\tau k=20$ at $N=50$), explicit $RK_4$ is unstable up to $N=200$ ($\tau\lambda$ outside its stability domain, which ends at about $-2.79$ on the negative real axis). All implicit methods are A-stable, but Gauss–Legendre is not L-stable: its stability function satisfies $|R(z)|\to1$ for $z\to-\infty$ (e.g. $R(-20)=-0.818$ for $s=1$), so the fast transient is damped slowly and oscillates. Radau IIA is L-stable ($R(-20)=0.048$ for $s=1$), so the transient is damped within one or two steps, and its maximum error is 5 to 16 times smaller.

### Pendulum – results from Exercise 18.6

The pendulum model from Exercise 18.6 is used with

$$
l=1,\qquad g=9.81,\qquad
\alpha_0=\frac{\pi}{4},\qquad
T=100,\qquad \tau=0.1.
$$

The energy is

$$
E=\frac12\alpha'^2-\frac{g}{l}\cos\alpha.
$$

![Pendulum energy error](results/19.5.1_compare_methods/plots/pendulum_energy.png)

| Method | max. $\lvert E(t)-E(0)\rvert$ |
|---|---:|
| Explicit $RK_4$ | $3.0\times10^{-2}$ |
| Gauss–Legendre $s=1,2,3$ | $3.3\times10^{-3}$, $1.6\times10^{-5}$, $3.2\times10^{-8}$ |
| Radau IIA $s=1,2,3$ | $2.87$, $5.8\times10^{-1}$, $6.2\times10^{-4}$ |

The energy error of the Gauss–Legendre methods stays bounded because they are symplectic. Radau IIA and $RK_4$ lose energy steadily due to numerical damping. With Radau IIA $s=1$, the pendulum comes to rest.

The RC-circuit errors were also checked with the exact solution and an independent NumPy calculation of the Runge–Kutta steps; they agree to all printed digits. All data is stored in `results/19.5.1_compare_methods/`.

## Check of `computeABfromC` – Exercise 19.5.2

Given only the $c$-values, `computeABfromC` reproduces the known Butcher tableaus of Gauss–Legendre and Radau IIA ($s=2,3$). The largest differences are

$$
\max|a-a_{\mathrm{known}}|\leq1.1\times10^{-16},
$$

and

$$
\max|b-b_{\mathrm{known}}|\leq2.2\times10^{-16}.
$$

These differences are at double-precision rounding level. The $c$-values from `GaussLegendre` and `GaussRadau` agree with the known values to $1.1\times10^{-16}$. The differences are stored in `results/19.5.2_butcher_check/butcher_check.csv`.

## Convergence-order measurement – Exercises 19.5.3 and 19.5.5

The mass-spring system is used with $m=k=1$, $y(0)=(1,0)$ and $T=2\pi$. The number of steps is varied as $N=2^4,\ldots,2^{12}$.

The error is

$$
e(\tau)=\|y_N-y(T)\|,
$$

and the measured convergence order is

$$
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
$$

The data is stored in `results/19.5.3_convergence/convergence.csv`.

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

The measurements confirm order $2s$ for Gauss–Legendre and $2s-1$ for Radau IIA. Radau IIA with $s=1$ is the implicit Euler method and Gauss–Legendre with $s=1$ is the implicit mid-point rule. For this linear problem, the latter is identical to Crank–Nicolson.

For very small time steps, the error reaches approximately $10^{-15}$. At this point, rounding errors and Newton solver errors dominate, so the measured convergence orders become meaningless. These points are excluded from the fit.

The errors were independently verified with NumPy using the stability matrix

$$
R(Z)=I+(b^T\otimes Z)(I-A\otimes Z)^{-1}(\mathbf 1\otimes I).
$$

Above $10^{-12}$, the independent results agree to all printed digits.

## Gauss points with AutoDiff and Newton's method – Exercise 19.5.4

The Gauss points are the roots of the Legendre polynomial $P_s$ on $[-1,1]$, transformed to $[0,1]$ by

$$
c=\frac{1-x}{2}.
$$

The Legendre polynomial and its derivative are evaluated with the Legendre recurrence using `AutoDiff<1>`. Each root is found with Newton's method:

$$
x\leftarrow x-\frac{P_s(x)}{P_s'(x)}.
$$

The initial guesses are

$$
x_j=\cos\left(\pi\frac{j+3/4}{s+1/2}\right).
$$

For $s=1,\ldots,5$, the computed points agree with `GaussLegendre` to all printed digits, after at most five Newton iterations. Results are stored in `results/19.5.4_gauss_points/gauss_points.csv`.

## Building and running

```bash
cmake -S . -B build
cmake --build build --target task19
./build/task19
python3 src/19.5.3_convergence_plot.py
python3 src/19.5.1_compare_methods_plot.py
```

The executable prints the Butcher tableau check, the Gauss points and the convergence tables, and writes the result files to the corresponding `results/19.5.x_.../` directories.

# Automatic Step-Size Control – Exercise 20.6

This part implements an adaptive ODE solver and tests its behaviour using the mass-spring system, the Bogacki–Shampine embedded Runge–Kutta pair, the Arenstorf orbit and the Oregonator chemical reaction system.

## Adaptive solver implementation – Exercise 20.6.1

The interface `EmbeddedTimeStepper` extends `TimeStepper` with two functions:

- `doStepWithError`, which advances one step and returns an estimate of the local error.
- `order`, which returns the order used by the adaptive step-size controller.

The class `CombinedTimeStepper` combines two existing time-stepping methods. It computes both solutions from the same initial value, uses their difference as an error estimate, and returns the higher-order solution.

The generic function `SolveODE_Adaptive` controls the step size using the estimated error and the requested tolerance. It:

- accepts a step when the estimated error satisfies the tolerance criterion;
- rejects an inaccurate step without modifying the current solution;
- adjusts the next step size with a bounded step-size factor;
- limits the final step so that the solver does not step beyond the requested final time;
- catches exceptions from failed implicit steps, such as non-converging Newton iterations, and retries with a smaller step;
- records the numbers of accepted and rejected steps.

The implementation is in `src/20.6.1_embedded_timestepper.hpp`. The mass-spring and Newton-failure tests are in `src/20.6.1_adaptive_solver.cpp`.

### Mass-spring test

The mass-spring system is integrated up to $T=2\pi$, using Explicit Euler as the lower-order method and Improved Euler as the higher-order method. The tolerance is $10^{-5}$.

| Quantity | Result |
|---|---:|
| Final time | $2\pi$ |
| Final position | $1.0$ |
| Final velocity | $-1.04757\times10^{-10}$ |
| Final solution error | $1.04757\times10^{-10}$ |
| Accepted steps | 628319 |
| Rejected steps | 4 |

The numerical solution reaches the requested final time and agrees closely with the exact solution $y(2\pi)=(1,0)$.

### Newton-failure recovery test

The adaptive solver is also tested with the nonlinear scalar equation

$$
y'=-y^2,\qquad y(0)=1,
$$

whose exact solution is

$$
y(t)=\frac{1}{1+t}.
$$

Implicit Euler and Crank–Nicolson are combined, and a deliberately large initial step triggers a Newton non-convergence. The adaptive solver rejects failed steps, reduces the step size and continues.

| Quantity | Result |
|---|---:|
| Tolerance | $0.05$ |
| Final time | $10$ |
| Numerical solution | $0.0860247$ |
| Exact solution | $0.0909091$ |
| Final error | $0.00488443$ |
| Accepted steps | 23 |
| Rejected steps | 5 |

This test confirms that a failed Newton iteration does not terminate the adaptive integration and that the solver can recover by reducing the step size.

The results are stored in `results/20.6.1_adaptive_solver/solution.csv` and `results/20.6.1_adaptive_solver/summary.csv`.

## Bogacki–Shampine embedded Runge–Kutta method – Exercise 20.6.2

The explicit Runge–Kutta implementation in `src/explicitRK.hpp` is extended to support two sets of weights, $b$ and $\hat b$, while retaining the original constructor and `doStep` functionality used by the earlier Runge–Kutta exercises.

The Bogacki–Shampine 3(2) pair uses four stages:

$$
A=
\begin{pmatrix}
0&0&0&0\\
\frac12&0&0&0\\
0&\frac34&0&0\\
\frac29&\frac13&\frac49&0
\end{pmatrix},
\qquad
c=
\begin{pmatrix}
0\\
\frac12\\
\frac34\\
1
\end{pmatrix}.
$$

The third-order weights are

$$
b=
\begin{pmatrix}
\frac29\\
\frac13\\
\frac49\\
0
\end{pmatrix},
$$

and the second-order weights are

$$
\hat b=
\begin{pmatrix}
\frac{7}{24}\\
\frac14\\
\frac13\\
\frac18
\end{pmatrix}.
$$

The two solutions are compared using constant time steps on the mass-spring problem up to $T=2\pi$. The final errors are measured against the exact solution.

| Steps | Error with $b$ | Error with $\hat b$ | Measured order $b$ | Measured order $\hat b$ |
|---:|---:|---:|---:|---:|
| 10 | $6.29767\times10^{-2}$ | $6.57929\times10^{-2}$ | – | – |
| 20 | $8.07659\times10^{-3}$ | $1.39673\times10^{-2}$ | 2.963 | 2.236 |
| 40 | $1.01385\times10^{-3}$ | $3.29915\times10^{-3}$ | 2.994 | 2.082 |
| 80 | $1.26816\times10^{-4}$ | $8.11875\times10^{-4}$ | 2.999 | 2.023 |
| 160 | $1.58539\times10^{-5}$ | $2.02142\times10^{-4}$ | 3.000 | 2.006 |
| 320 | $1.98178\times10^{-6}$ | $5.04834\times10^{-5}$ | 3.000 | 2.001 |
| 640 | $2.47724\times10^{-7}$ | $1.26176\times10^{-5}$ | 3.000 | 2.000 |

The measured orders approach 3 for the solution using $b$ and 2 for the solution using $\hat b$, confirming the theoretical orders of the Bogacki–Shampine pair.

The implementation and convergence results are in `src/20.6.2_bogacki_shampine.cpp` and `results/20.6.2_bogacki_shampine/convergence.csv`.

## Testing adaptive step-size control – Exercise 20.6.3

The adaptive solver is tested with the Bogacki–Shampine 3(2) pair on the mass-spring system. The integration interval is $0\leq t\leq2\pi$, and the initial step size is $0.1$.

The experiment is repeated for several requested tolerances. For each run, the final-time error is calculated using the exact solution $y(T)=(1,0)$.

| Tolerance | Final-time error | Error / tolerance | Accepted steps | Rejected steps |
|---:|---:|---:|---:|---:|
| $10^{-2}$ | $2.4318\times10^{-2}$ | 2.4318 | 15 | 0 |
| $10^{-3}$ | $9.4232\times10^{-4}$ | 0.9423 | 42 | 0 |
| $10^{-4}$ | $3.0647\times10^{-5}$ | 0.3065 | 129 | 1 |
| $10^{-5}$ | $9.7206\times10^{-7}$ | 0.0972 | 406 | 1 |
| $10^{-6}$ | $3.0770\times10^{-8}$ | 0.0308 | 1283 | 2 |

The final-time error decreases as the requested tolerance is reduced. Each tenfold reduction in tolerance leads to a substantially smaller final error, while the number of accepted steps increases. This demonstrates that the adaptive step-size controller responds to the requested accuracy.

**Final-time error versus requested tolerance**

![Adaptive step-size control: Error vs tolerance](results/20.6.3_step_size_control/error_vs_tolerance.png)

The plot uses logarithmic axes and includes a reference line proportional to the requested tolerance.

The data is stored in `results/20.6.3_step_size_control/tolerance_results.csv`. The plot is generated using `src/20.6.3_plot_results.py`.

## Arenstorf orbit – Exercise 20.6.4

The Arenstorf orbit is used to test adaptive step-size control on a non-stiff problem with rapidly changing dynamics.

The system describes the motion of a spacecraft in the rotating Earth–Moon coordinate system:

$$
\begin{aligned}
x_1'&=v_1,\\
x_2'&=v_2,\\
v_1'&=x_1+2v_2
-\frac{\hat\mu(x_1+\mu)}{N_1}
-\frac{\mu(x_1-\hat\mu)}{N_2},\\
v_2'&=x_2-2v_1
-\frac{\hat\mu x_2}{N_1}
-\frac{\mu x_2}{N_2},
\end{aligned}
$$

where

$$
N_1=\left((x_1+\mu)^2+x_2^2\right)^{3/2},
$$

$$
N_2=\left((x_1-\hat\mu)^2+x_2^2\right)^{3/2}.
$$

The parameters are

$$
\mu=0.012277471,\qquad \hat\mu=1-\mu.
$$

The initial conditions are

$$
x_1(0)=0.994,\qquad v_1(0)=0,
$$

$$
x_2(0)=0,\qquad
v_2(0)=-2.0015851063790825.
$$

The integration interval is

$$
0\leq t\leq T,\qquad T=17.0652166.
$$

One coordinate unit corresponds approximately to the mean Earth–Moon distance of 384,400 km. Therefore, the requested final position accuracy of 1 km corresponds to a normalized error of

$$
\frac{1}{384400}.
$$


### Adaptive Bogacki–Shampine results

The Bogacki–Shampine 3(2) pair is used with adaptive step-size control. A numerical reference solution is calculated with a tighter tolerance of $10^{-7}$, and the adaptive run uses a tolerance of $10^{-6}$.

| Quantity | Result |
|---|---:|
| Final time | 17.0652166 |
| Reference accepted steps | 102630 |
| Reference rejected steps | 3 |
| Adaptive accepted steps | 32455 |
| Adaptive rejected steps | 4 |
| Final position | $(0.994,\;6.88499\times10^{-8})$ |
| Final position error | 0.0598716 km |

The adaptive result is within the required 1 km accuracy relative to the numerical reference solution.

### Classical RK4 comparison

Classical RK4 is also tested with constant time steps. The number of steps is increased until the final position error falls below 1 km.

| RK4 steps | Final position error |
|---:|---:|
| 1024 | 881953 km |
| 2048 | 128665 km |
| 4096 | 364831 km |
| 8192 | 30031.8 km |
| 16384 | 2385.97 km |
| 32768 | 128.334 km |
| 65536 | 7.37266 km |
| 131072 | 0.442371 km |

The first tested RK4 step count that satisfies the 1 km target is 131072.

The corresponding constant time step is

$$
\tau=\frac{17.0652166}{131072}
\approx0.000130197.
$$

Thus, classical RK4 requires 131072 constant steps, while adaptive Bogacki–Shampine uses 32455 accepted steps.

The error values are measured relative to the numerical reference solution, rather than an analytical exact solution. The reference solution itself uses the same Bogacki–Shampine method with a tighter tolerance.

### Arenstorf orbit plots

**Orbit trajectory**

![Arenstorf orbit trajectory](results/20.6.4_arenstorf_orbit/plots/arenstorf_orbit.png)

**Adaptive time-step size over time**

![Adaptive time-step size over time](results/20.6.4_arenstorf_orbit/plots/timestep_over_time.png)

1. **Orbit trajectory:** plots $x_1(t)$ against $x_2(t)$, showing the spacecraft's trajectory in the rotating coordinate system. The start and end points are marked.
2. **Adaptive time-step history:** plots the accepted time step $\tau$ against time $t$, showing how the solver changes the step size in response to the dynamics.

Both figures are saved in:

`results/20.6.4_arenstorf_orbit/`

The orbit plot shows the characteristic loop-shaped Arenstorf trajectory. The time-step plot shows that the solver varies the step size during the integration rather than using a single constant step.

## Oregonator – Exercise 20.6.5

The Oregonator is a stiff chemical reaction system. It is solved on the interval

$$
0\leq t\leq300.
$$

The concentration variables are $c_1,\ldots,c_5$, and the equations are

$$
\begin{aligned}
c_1'&=-k_1c_1c_2-k_3c_1c_3+k_4c_3^2,\\
c_2'&=-k_1c_1c_2-k_2c_2c_3+k_5c_5,\\
c_3'&=k_1c_1c_2-k_2c_2c_3+k_3c_1c_3-2k_4c_3^2,\\
c_4'&=k_1c_1c_2+2k_2c_2c_3+k_4c_3^2,\\
c_5'&=k_3c_1c_3-k_5c_5.
\end{aligned}
$$

The reaction-rate constants are

$$
\begin{aligned}
k_1&=1.34,\\
k_2&=1.6\times10^9,\\
k_3&=8\times10^3,\\
k_4&=4\times10^7,\\
k_5&=1.
\end{aligned}
$$

The initial concentrations are

$$
\begin{aligned}
c_1(0)&=0.05,\\
c_2(0)&=10^{-4},\\
c_3(0)&=10^{-10},\\
c_4(0)&=0.1,\\
c_5(0)&=10^{-4}.
\end{aligned}
$$

### Scaled error norm

The adaptive solver uses a scaled root-mean-square error norm. For five concentration variables, it is

The scaled error norm is calculated as:

**err = sqrt((1/5) × Σᵢ₌₁⁵ [(yᵢ_high − yᵢ_low) / (atol + rtol × |yᵢ|)]²)**

where:

- **atol = 0.000000000001 (10⁻¹²)**
- **rtol = 0.00001 (10⁻⁵)**

Here, yᵢ_high and yᵢ_low denote the high- and low-order numerical solutions, respectively, and yᵢ is the current solution value.

A step is accepted when the scaled error is at most **1**. Otherwise, the step is rejected and the time step is reduced.
A step is accepted when the scaled error is at most 1.

### Methods compared

Two adaptive methods are compared:

1. **Explicit Bogacki–Shampine 3(2):** uses the embedded third- and second-order solutions to estimate the local error.
2. **Implicit Euler + Radau IIA:** uses Implicit Euler as the lower-order estimator and two-stage Radau IIA as the higher-order method.

Both methods integrate the full interval $[0,300]$.

### Step-count comparison

| Method | Accepted steps | Rejected steps | Total attempts |
|---|---:|---:|---:|
| Bogacki–Shampine 3(2) | 11403842 | 7038756 | 18442598 |
| Implicit Euler + Radau IIA | 27027 | 0 | 27027 |

The explicit method requires approximately 422 times as many accepted steps as the implicit method. Including rejected steps, the explicit method makes 18,442,598 attempts, compared with 27,027 for the implicit method.

This large difference demonstrates the stiffness of the Oregonator system. The explicit method must take extremely small steps to satisfy its stability and accuracy requirements, whereas the implicit method handles the stiff dynamics much more efficiently.

### Final concentrations

Both methods produce closely matching final concentrations:

| Concentration | Explicit Bogacki–Shampine | Implicit Euler + Radau IIA |
|---|---:|---:|
| $c_1(300)$ | 0.046806478 | 0.046806478 |
| $c_2(300)$ | $7.33\times10^{-5}$ | $7.33\times10^{-5}$ |
| $c_3(300)$ | $3.94\times10^{-11}$ | $3.93\times10^{-11}$ |
| $c_4(300)$ | 0.10645041 | 0.106450408 |
| $c_5(300)$ | $1.48\times10^{-8}$ | $1.48\times10^{-8}$ |

The close agreement of the final concentrations indicates that both methods produce consistent results despite their very different computational costs.

### Concentration plots

The concentrations are plotted on a logarithmic vertical scale to show variables with very different magnitudes.

![Oregonator concentrations: explicit and implicit methods](results/20.6.5_oregonator/plots/concentrations.png)

The plot shows the evolution of all five concentrations for both numerical methods. The observed concentration behaviour is:

- $c_1$ decreases slightly.
- $c_2$ decreases in steps and later increases.
- $c_3$ decreases very rapidly and subsequently increases.
- $c_4$ increases in a step-like manner.
- $c_5$ has a U-shaped evolution.

The explicit and implicit solutions closely follow one another, consistent with their matching final concentrations.

The numerical results are stored in `results/20.6.5_oregonator/`. The step-count comparison is in `step_comparison.csv`, and the concentration plot is generated using `src/20.6.5_plot_results.py`.

The explicit solution CSV is very large (approximately 1.7 GB), so it is retained locally rather than included in the Git repository. The smaller comparison file and source code provide the key numerical results.

## Building and running – Exercise 20

Configure the project:

```bash
cmake -S . -B build
```

Build and run each exercise:

```bash
cmake --build build --target task20_6_1
./build/task20_6_1

cmake --build build --target task20_6_2
./build/task20_6_2

cmake --build build --target task20_6_3
./build/task20_6_3

cmake --build build --target task20_6_4
./build/task20_6_4

cmake --build build --target task20_6_5
./build/task20_6_5
```

Generate the plots:

```bash
python3 src/20.6.3_plot_results.py
python3 src/20.6.4_plot_results.py
python3 src/20.6.5_plot_results.py
```

The numerical data and figures are stored in the corresponding `results/20.6.x_.../` directories.

# Mechanical Systems – Exercise 21.8

A mechanical system satisfies

$$
Mx''=F(x).
$$

Without friction, the energy

$$
E=\frac12 x'^TMx'+U(x)
$$

is constant. Rigid parts are modelled by constraints $c(x)=0$ with Lagrange multipliers:

$$
Mx''=F(x)+\nabla c(x)^T\lambda,\qquad c(x)=0.
$$

The mass-spring classes and the solvers `SolveODE_Newmark` and `SolveODE_Alpha` (`mechsystem/`) were merged from the branch `Newmark` of the course repository.

## Implemented and tested

- **21.8.1 a) Examples** – the C++ example `mechsystem/mass_spring.cpp` (target `test_mass_spring`) runs; output in `results/21.8.1_examples/test_mass_spring_output.txt`. The Python example was not run: we did not build the pybind11 module `mass_spring` with our Windows toolchain (MinGW with Python 3.14 is not a supported combination for it), and our Linux environment has no pybind11 and no network access to install it.
- **21.8.1 b) Distance constraints** (`mechsystem/mass_spring.hpp`) – `DistanceConstraint` (length, two connectors), `addConstraint`, state vector $(p,\lambda)$ of dimension $D\cdot n_{\text{masses}}+n_{\text{constraints}}$, constraint function $c=|p_1-p_2|^2-l^2$ (a polynomial: smooth, no square root), constraint force $\lambda\nabla c$, mass function `Projector(dim, 0, D*nm)`, and consistent initial values `ComputeConsistentStart` ($c''(0)=0$ gives a small linear system for $\lambda(0)$).
- **21.8.1 c) Exact derivative** of `MSS_Function` (four $D\times D$ blocks per spring and per constraint, plus the constraint rows and columns); the professor's numerical derivative is kept as `evaluateDerivNumerical` for the test.
- **21.8.1 d) Structures** (`src/21.8.1_structures.cpp`) – double pendulum with springs and with constraints, chain, spinning top, crane.
- **21.8.2 e) `SolveODE_Verlet`** (`mechsystem/Newmark.hpp`) – Störmer–Verlet, explicit, one evaluation of the acceleration per step; energy of the pendulum over 1000 periods (`src/21.8.2_pendulum_energy.cpp`). The pendulum class of 18.6 was moved to `src/pendulum_ad.hpp` (the output of `pendulum` is unchanged).
- **21.8.2 f) Stability limit of Störmer–Verlet** for a chain (`src/21.8.2_verlet_chain.cpp`), power iteration, NumPy check.
- **21.8.2 g) Pendulum as DAE** with the generalized-$\alpha$ method (`src/21.8.2_pendulum_dae.cpp`).

All parts are run by one executable, `task21` (`src/21.8_mechanical_main.cpp`). The details are on the documentation page `docs/sites/mechanical.md`.

## Exact derivative – Exercise 21.8.1 c)

For a spring with $d=p_1-p_2$, $r=|d|$:

$$
\frac{\partial F_1}{\partial d}=-K,
\qquad
K=k\left[\left(1-\frac{l}{r}\right)I+\frac{l}{r^3}dd^T\right],
$$

giving $-K,+K,+K,-K$ at the four block positions. A constraint gives $\pm2\lambda I$ at the same positions, the columns $\pm2d$ and the rows $\pm2d^T$.

| System (5 random states) | $\max\lvert J_{\text{exact}}-J_{\text{num}}\rvert$ | relative |
|---|---:|---:|
| 2D: 3 masses, 2 springs, 2 constraints | $4.4\times10^{-7}$ | $\leq2.2\times10^{-8}$ |
| 3D: 4 masses, 5 springs, 3 constraints | $1.4\times10^{-6}$ | $\leq1.2\times10^{-8}$ |

A relative difference of $10^{-8}$ is the accuracy of central differences with $\varepsilon=10^{-8}$ (`results/21.8.1_jacobian_check/jacobian_check.csv`).

## Constrained structures – Exercises 21.8.1 b), d)

Generalized-$\alpha$ with $\rho_\infty=0.8$ and consistent initial values (`results/21.8.1_structures/summary.csv`):

| Structure | masses | springs | constraints | $\max\lvert c\rvert$ | $\max\lvert E-E(0)\rvert$ |
|---|---:|---:|---:|---:|---:|
| double pendulum, springs | 2 | 2 | 0 | – | $1.1\times10^{-4}$ |
| double pendulum, constraints | 2 | 0 | 2 | $3.2\times10^{-12}$ | $3.4\times10^{-3}$ |
| chain | 6 | 0 | 6 | $3.2\times10^{-12}$ | $4.2\times10^{-2}$ |
| spinning top | 3 | 0 | 6 | $8.3\times10^{-13}$ | $1.5\times10^{-3}$ |
| crane | 11 | 20 | 1 | $5.3\times10^{-15}$ | $2.6\times10^{-5}$ |

![Double pendulum](results/21.8.1_structures/plots/double_pendulum.png)

![Chain](results/21.8.1_structures/plots/chain.png)

![Spinning top](results/21.8.1_structures/plots/spinning_top.png)

![Crane](results/21.8.1_structures/plots/crane.png)

The constraints hold to $10^{-12}$ or better; the energy loss is the numerical damping of $\rho_\infty=0.8$. The spinning top (tip fixed, 3 masses on a ring, 6 rods, rotating start $v=\omega\times p$, $|\omega|=30$, tilt $0.3$) precesses with a measured mean rate of $1.701$ rad/s; rigid-body theory for steady precession,

$$
Mgh=\Omega(I_3\omega_3-I_1\Omega\cos\theta),
$$

gives $1.744$ rad/s (our top also nutates, so the rates need not agree exactly). The crane (beams = springs with $k=10^4$) vibrates around its deflected position (tip displacement between 0 and $-0.33$) while the load swings on its rope.

## Pendulum energy over 1000 periods – Exercise 21.8.2 e)

For the pendulum, $l=1$, $g=9.81$, and $\alpha_0=\pi/4$. Its period is

$$
T=4\sqrt{\frac{l}{g}}\,K\left(\sin\frac{\alpha_0}{2}\right)
=2.0862558726\text{ s},
$$

where the elliptic integral is evaluated using the arithmetic-geometric mean.

The step size is $\tau=T/100$, with 100000 steps. The energy is

$$
E=\frac12\alpha'^2-\frac{g}{l}\cos\alpha,
$$

and the initial energy is $E(0)=-6.93671752$.

| Method | $E$ after 1000 periods | $\min E-E(0)$ | $\max E-E(0)$ |
|---|---:|---:|---:|
| Explicit Euler | 1931.34 | 0 | $+1947.4$ |
| Implicit Euler | $-9.81$ | $-2.873$ | 0 |
| Crank–Nicolson | $-6.93689$ | $-3.0\times10^{-4}$ | $+2.5\times10^{-10}$ |
| Störmer–Verlet | $-6.93867$ | $-2.9\times10^{-3}$ | 0 |

![Pendulum energy](results/21.8.2_pendulum_energy/plots/pendulum_energy.png)

Explicit Euler gains energy, causing the pendulum to start rotating. Implicit Euler loses energy, causing it to come to rest at $E=-g/l$. Crank–Nicolson and Störmer–Verlet show no long-term energy drift: their energy errors oscillate with the motion. Störmer–Verlet is explicit and inexpensive, but its energy error is larger and its step size is limited by stability.

## Stability limit of Störmer–Verlet – Exercise 21.8.2 f)

A hanging chain of 10 masses ($m=1$) and springs ($l=1$, $k=1000$) is used. The equilibrium is found with Newton's method and the exact derivative. The eigenvalues of $-J$ at equilibrium are $\omega_i^2$, and Störmer–Verlet is stable for

$$
\tau\omega_{\max}<2.
$$

The experiment starts with a perturbation of size $10^{-3}$, runs 20000 steps and uses bisection on $\tau$ (unstable if a coordinate moves further than 1).

| Quantity | Value |
|---|---:|
| $\omega_{\max}^2$ (power iteration, 196 iterations) | 3911.145611572 |
| $\omega_{\max}^2$ (`numpy.linalg.eigvals`) | relative difference $6.5\times10^{-14}$ |
| $\tau_{\max}=2/\omega_{\max}$ | 0.0319799664 |
| $\tau_{\max}$ measured (bisection) | 0.0319799731 (relative difference $2.1\times10^{-7}$) |

![Störmer-Verlet stability](results/21.8.2_verlet_chain/plots/verlet_stability.png)

## Pendulum as DAE – Exercise 21.8.2 g)

One mass is fixed to a support by a rod of length $l=1$. The initial angle is $\alpha_0=\pi/4$, the time step is $\tau=0.01$, and the simulation interval is $t\in[0,10]$. The unknowns are $(p_x,p_y,\lambda)$:

$$
mp''=mg+2\lambda p,\qquad |p|^2=l^2.
$$

Physically, $\lambda=-T/(2l)$, where the rod tension is

$$
T=mg\cos\alpha+\frac{m|v|^2}{l}.
$$

The consistent initial value is

$$
\lambda(0)=-\frac{g\cos\alpha_0}{2}=-3.468359.
$$

| Start | $\rho_\infty$ | reached $t$ | $\max\lvert c\rvert$ | $\max\lvert\lambda-\lambda_{\text{phys}}\rvert$, $t>1$ |
|---|---:|---:|---:|---:|
| consistent | 1.0 | 7.40 (Newton failed) | $6.3\times10^{-13}$ | $1.2\times10^{2}$ |
| consistent | 0.8 | 10 | $1.3\times10^{-10}$ | $1.6\times10^{-3}$ |
| inconsistent, $\lambda(0)=0$ | 1.0 | 2.60 (Newton failed) | $1.7\times10^{-13}$ | $1.1\times10^{2}$ |
| inconsistent, $\lambda(0)=0$ | 0.8 | 10 | $1.3\times10^{-10}$ | $1.6\times10^{-3}$ |

![Pendulum as DAE](results/21.8.2_pendulum_dae/plots/pendulum_dae.png)

With $\rho_\infty=0.8$, $\lambda$ follows the physical rod force (between $-7.779$ and $-3.467$; theory at the lowest point is $-mg(3-2\cos\alpha_0)/(2l)=-7.778$). Even an incorrect initial multiplier is damped out within about 1 s.

With $\rho_\infty=1$, there is no numerical damping. The constraint row

$$
\frac12c(x_{n+1})+\frac12c(x_n)=0
$$

only fixes the mean of two steps, so $\lambda$ develops an oscillation with period $2\tau$ that grows until Newton's method fails. For constrained systems, $\rho_\infty<1$ is therefore preferable.

## Building and running – Exercise 21

```bash
cmake -S . -B build
cmake --build build --target task21
./build/task21
python3 src/21.8.1_structures_plot.py
python3 src/21.8.2_pendulum_energy_plot.py
python3 src/21.8.2_verlet_chain_plot.py
python3 src/21.8.2_pendulum_dae_plot.py
```

The executable prints the Jacobian check, the structure summary, the energies, the stability limit and the DAE results. It writes the result files to `results/21.8.1_jacobian_check/`, `results/21.8.1_structures/`, `results/21.8.2_pendulum_energy/`, `results/21.8.2_verlet_chain/` and `results/21.8.2_pendulum_dae/`. The plots are saved in the corresponding `plots/` subdirectories.

