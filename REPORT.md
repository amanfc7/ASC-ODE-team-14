# Exercise 3: ASC-ODE (Numerical Methods for Ordinary Differential Equations)

## Team 14

- Bhardwaj Aman – 12333472
- Sodhi Muskan – 12436439
- Thakre Yash – 12537785
- Undre Sanket – 12347493

# Numerical ODE Methods – Mass-Spring Experiments

This project extends the ASC-ODE package with numerical time-stepping methods and compares their accuracy, stability and computational cost on several ordinary differential equation systems.

## Exercise 17 – Time-Stepping Methods

### Implemented methods

Four numerical methods are implemented:

1. **Explicit Euler** – explicit first-order method.
2. **Improved Euler (Explicit Midpoint)** – explicit second-order method.
3. **Implicit Euler** – implicit first-order method, solved using Newton's method.
4. **Crank–Nicolson** – implicit second-order method using the average of the right-hand side at the old and new solution.

### Mass-spring model

The experiments use

\[
\frac{dx}{dt}=v(t),\qquad
\frac{dv}{dt}=-\frac{k}{m}x(t).
\]

The parameters and initial conditions are

- Mass: \(m=1\)
- Spring stiffness: \(k=1\)
- Initial position: \(x(0)=1\)
- Initial velocity: \(v(0)=0\)

The exact solution is

\[
x(t)=\cos(t),\qquad v(t)=-\sin(t).
\]

The total mechanical energy is

\[
E(t)=\frac12mv(t)^2+\frac12kx(t)^2.
\]

For these parameters, the exact energy is constant:

\[
E(t)=\frac12\left(x(t)^2+v(t)^2\right)=0.5.
\]

The experiments use

\[
N=100,\;200,\;500,\;1000,\;2000
\]

time steps and the intervals

\[
T=4\pi,\qquad T=20\pi.
\]

Exercise 17.2.2 compares Explicit Euler and Improved Euler. Exercise 17.4.1 compares all four methods.

### Exercise 17.2.2 – Explicit and Improved Euler

**Time evolution**

![Time evolution comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_time_evolution_comparison.png)

**Phase plot**

![Phase plot comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_phase_plot_comparison.png)

**Convergence comparison**

![Convergence comparison](results/17.2.2_time_stepping_methods/plots/17.2.2_convergence_comparison.png)

Explicit Euler introduces increasing energy error, while Improved Euler is more accurate and has better energy behaviour. Reducing the time step improves both methods.

### Exercise 17.4.1 – Comparison of all four methods

**Time evolution**

![Time evolution comparison](results/17.4.1_time_stepping_methods/plots/17.4.1_time_evolution_comparison.png)

**Phase plot**

![Phase plot comparison](results/17.4.1_time_stepping_methods/plots/17.4.1_phase_plot_comparison.png)

**Convergence comparison**

![Convergence comparison](results/17.4.1_time_stepping_methods/plots/17.4.1_convergence_comparison.png)

The methods exhibit different energy behaviour:

- **Explicit Euler:** energy increases, causing growing oscillations.
- **Improved Euler:** gives better accuracy than Explicit Euler.
- **Implicit Euler:** introduces numerical damping, so the oscillations shrink.
- **Crank–Nicolson:** preserves energy to numerical solver tolerance for this linear oscillator, although phase error remains.

### Convergence-order measurement – Exercise 17.4.1

The convergence order is measured for the mass-spring system with \(m=k=1\), \(y(0)=(1,0)\), and \(T=2\pi\). At the final time, the exact solution is \(y(T)=(1,0)\).

The number of steps is

\[
N=2^4,2^5,\ldots,2^{12}.
\]

The final solution error is

\[
e(\tau)=\|y_N-y(T)\|.
\]

The experimental order is calculated from consecutive step sizes:

\[
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
\]

The errors are stored in `results/17.4.1_convergence/convergence_errors.csv`.

**Convergence-order plot**

![Convergence orders](results/17.4.1_convergence/plots/convergence_orders.png)

| Method | Expected order | Measured order |
|---|---:|---:|
| Explicit Euler | 1 | 1.0861 |
| Improved Euler | 2 | 2.0019 |
| Implicit Euler | 1 | 0.9167 |
| Crank–Nicolson | 2 | 1.9973 |

The measured orders are close to the theoretical values: first order for Explicit and Implicit Euler, and second order for Improved Euler and Crank–Nicolson.

### Automated convergence tests with Catch2

The convergence-order checks are also implemented as automated tests in `tests/test_convergence.cpp`.

The tests use the same mass-spring system and compare the errors for \(N=2048\) and \(N=4096\). Catch2 `REQUIRE` assertions verify

\[
|p-p_{\mathrm{expected}}|\leq0.1.
\]

All four methods are tested:

- Explicit Euler: expected order 1.
- Improved Euler: expected order 2.
- Implicit Euler: expected order 1.
- Crank–Nicolson: expected order 2.

The reusable function `checkConvergenceOrder` allows additional methods to be tested in the same way. Catch2 is integrated through CMake using `FetchContent`.

Configure and build:

```bash
cmake -S . -B build
cmake --build build --target test_convergence
```

Run the tests:

```bash
ctest --test-dir build --output-on-failure
```

All four convergence-order tests passed.

### Electric Network – RC Circuit

An RC circuit is modelled using the time-dependent voltage source

\[
U_0(t)=\cos(100\pi t).
\]

Ohm's law gives

\[
U_R(t)=RI(t),
\]

and the capacitor current is

\[
I(t)=C\frac{dU_c(t)}{dt}.
\]

Using Kirchhoff's voltage law,

\[
U_R(t)+U_c(t)=U_0(t),
\]

we obtain

\[
RC\frac{dU_c(t)}{dt}+U_c(t)=U_0(t).
\]

Thus, the governing ODE is

\[
\boxed{
\frac{dU_c}{dt}=\frac{\cos(100\pi t)-U_c}{RC}
}.
\]

To write it as an autonomous system, introduce \(z(t)=100\pi t\):

\[
\begin{aligned}
U_c'&=\frac{1}{RC}(\cos(z)-U_c),\\
z'&=100\pi,
\end{aligned}
\qquad U_c(0)=0,\quad z(0)=0.
\]

The system is solved using Explicit Euler, Implicit Euler and Crank–Nicolson for:

- Circuit 1: \(R=1,\ C=1\).
- Circuit 2: \(R=100,\ C=10^{-6}\).

The simulation interval is \(0\leq t\leq0.1\) seconds, corresponding to five source periods. The tested step sizes are

\[
\tau=0.002,\;0.001,\;0.0005,\;0.0002,\;0.0001,\;0.00005.
\]

The numerical data and summaries are stored in `results/17.4.1_electric_network/`.

**Circuit 1: \(R=1,\ C=1\)**

![RC circuit R=1 C=1](results/17.4.1_electric_network/plots/R1_C1.png)

**Circuit 2: \(R=100,\ C=10^{-6}\)**

![RC circuit R=100 C=1e-6](results/17.4.1_electric_network/plots/R100_C1e-6.png)

For the first circuit, all methods remain stable for the tested step sizes. Crank–Nicolson gives the best accuracy in the tested cases.

For the second circuit, Explicit Euler becomes unstable for sufficiently large steps, while Implicit Euler and Crank–Nicolson remain stable.

### Stability and stiffness analysis

The decay eigenvalue is

\[
\lambda=-\frac{1}{RC}.
\]

For the linear test equation, the stability functions are

\[
g_{\mathrm{EE}}(z)=1+z,\qquad
g_{\mathrm{IE}}(z)=\frac{1}{1-z},\qquad
g_{\mathrm{CN}}(z)=\frac{1+z/2}{1-z/2},
\]

where \(z=\tau\lambda\).

For Explicit Euler, stability requires

\[
|1+\tau\lambda|\leq1,
\]

which gives

\[
\tau\leq2RC.
\]

For \(R=1,\ C=1\), the stability limit is 2 seconds, so all tested steps are stable.

For \(R=100,\ C=10^{-6}\), the limit is

\[
\tau\leq2\cdot10^{-4}\text{ s}.
\]

Explicit Euler becomes unstable above this limit. The second circuit is stiff because its time constant,

\[
RC=10^{-4}\text{ s},
\]

is much smaller than the source period,

\[
T_0=\frac{2\pi}{100\pi}=0.02\text{ s}.
\]

Implicit Euler and Crank–Nicolson are A-stable. Implicit Euler is also L-stable and strongly damps rapidly decaying components, whereas Crank–Nicolson is not L-stable.

These experiments demonstrate why implicit methods are advantageous for stiff problems.

### Exercise 17 – Summary

The mass-spring experiments confirm the expected accuracy and energy behaviour of the four methods. The RC circuit experiments demonstrate the importance of stability for stiff systems: Explicit Euler can become unstable, whereas the implicit methods remain stable for the tested larger step sizes.

### Building and running Exercise 17

```bash
cmake -S . -B build
cmake --build build --target task17
./build/task17
```

Generate the plots:

```bash
python3 src/17.2.2_plot_results.py
python3 src/17.4.1_plot_results.py
python3 src/17.4.1_convergence_plot.py
python3 src/17.4.1_electric_network_plot.py
```

---

# Runge–Kutta Methods – Exercise 19.5

A Runge–Kutta method with \(s\) stages computes several slopes within one time step:

\[
k^j=f\left(y_n+\tau\sum_{l=0}^{s-1}a_{jl}k^l\right),
\qquad
y_{n+1}=y_n+\tau\sum_{j=0}^{s-1}b_jk^j.
\]

The method is defined by its Butcher tableau \((a,b,c)\). The implicit Runge–Kutta implementation `ImplicitRungeKutta` and the functions `GaussLegendre`, `GaussRadau` and `computeABfromC` in `src/implicitRK.hpp` were merged from the course repository's `RungeKutta` branch.

### Implemented and tested

- **19.5.1 – Comparison of Runge–Kutta methods:** Gauss–Legendre and Radau IIA with \(s=1,2,3\), and explicit \(RK_4\), tested on the mass-spring system, RC circuit and pendulum.
- **19.5.2 – Butcher tableau check:** `computeABfromC` checked for Gauss–Legendre and Radau IIA with \(s=2,3\).
- **19.5.3 – Convergence orders:** Gauss–Legendre and Radau IIA with \(s=1,2,3\), plus explicit \(RK_2\) and \(RK_4\).
- **19.5.4 – Gauss points:** computed using the Legendre recurrence, AutoDiff and Newton's method.
- **19.5.5 – ExplicitRungeKutta:** supports arbitrary strictly lower-triangular tableaus. The constructor checks this condition and throws `std::invalid_argument` if it is violated. The classical \(RK_4\) tableau is provided and its order is verified.

The exercises are run through the `task19` executable.

### Comparison of methods – Exercise 19.5.1

#### RC circuit

For the RC circuit with \(T=0.1\), the exact solution is

\[
U_C(t)=
\frac{k^2\cos(\omega t)+k\omega\sin(\omega t)-k^2e^{-kt}}
{k^2+\omega^2},
\]

where \(k=1/(RC)\) and \(\omega=100\pi\).

![RC circuit errors](results/19.5.1_compare_methods/plots/rc_circuit_error.png)

![Stiff RC circuit, N = 50](results/19.5.1_compare_methods/plots/rc_circuit_stiff_N50.png)

Final errors for \(N=50\):

| Method | Non-stiff error | Stiff error | Stiff maximum error |
|---|---:|---:|---:|
| Explicit \(RK_4\) | \(1.6\times10^{-10}\) | Unstable (\(10^{187}\)) | – |
| Gauss–Legendre \(s=1\) | \(1.6\times10^{-8}\) | \(5.1\times10^{-2}\) | \(9.0\times10^{-1}\) |
| Gauss–Legendre \(s=2\) | \(1.1\times10^{-10}\) | \(6.0\times10^{-3}\) | \(5.5\times10^{-1}\) |
| Gauss–Legendre \(s=3\) | \(1.5\times10^{-13}\) | \(1.4\times10^{-4}\) | \(3.0\times10^{-1}\) |
| Radau IIA \(s=1\) | \(9.5\times10^{-5}\) | \(9.3\times10^{-3}\) | \(5.6\times10^{-2}\) |
| Radau IIA \(s=2\) | \(3.5\times10^{-7}\) | \(2.6\times10^{-4}\) | \(7.0\times10^{-2}\) |
| Radau IIA \(s=3\) | \(4.2\times10^{-10}\) | \(6.2\times10^{-5}\) | \(6.3\times10^{-2}\) |

For the stiff circuit, explicit \(RK_4\) is unstable at the tested coarse steps. Gauss–Legendre is A-stable but not L-stable, so it damps the fast transient relatively slowly. Radau IIA is L-stable and damps the transient more effectively.

#### Pendulum

The pendulum uses \(l=1\), \(g=9.81\), \(\alpha_0=\pi/4\), \(T=100\), and \(\tau=0.1\). Its energy is

\[
E=\frac12\alpha'^2-\frac{g}{l}\cos\alpha.
\]

![Pendulum energy error](results/19.5.1_compare_methods/plots/pendulum_energy.png)

| Method | Maximum \(\lvert E(t)-E(0)\rvert\) |
|---|---:|
| Explicit \(RK_4\) | \(3.0\times10^{-2}\) |
| Gauss–Legendre \(s=1,2,3\) | \(3.3\times10^{-3},\ 1.6\times10^{-5},\ 3.2\times10^{-8}\) |
| Radau IIA \(s=1,2,3\) | \(2.87,\ 5.8\times10^{-1},\ 6.2\times10^{-4}\) |

Gauss–Legendre methods preserve the Hamiltonian structure and show bounded energy error. Radau IIA and explicit \(RK_4\) exhibit numerical energy loss; with Radau IIA \(s=1\), the pendulum comes to rest.

The RC errors were also checked independently using the exact solution and NumPy calculations.

### Check of `computeABfromC` – Exercise 19.5.2

The computed Butcher tableaus reproduce the known Gauss–Legendre and Radau IIA tableaus for \(s=2,3\).

The largest differences are

\[
\max|a-a_{\mathrm{known}}|\leq1.1\times10^{-16},
\qquad
\max|b-b_{\mathrm{known}}|\leq2.2\times10^{-16}.
\]

The computed \(c\)-values agree with the known values to approximately \(1.1\times10^{-16}\), consistent with double-precision rounding.

Results are stored in `results/19.5.2_butcher_check/butcher_check.csv`.

### Convergence-order measurement – Exercises 19.5.3 and 19.5.5

The mass-spring system uses \(m=k=1\), \(y(0)=(1,0)\), \(T=2\pi\), and \(N=2^4,\ldots,2^{12}\). The error and measured order are

\[
e(\tau)=\|y_N-y(T)\|,
\qquad
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right).
\]

The data is stored in `results/19.5.3_convergence/convergence.csv`.

**Convergence-order plot**

![Runge-Kutta convergence orders](results/19.5.3_convergence/plots/convergence_orders.png)

| Method | Expected order | Measured order |
|---|---:|---:|
| Explicit \(RK_2\) | 2 | 2.0019 |
| Explicit \(RK_4\) | 4 | 3.9998 |
| Gauss–Legendre \(s=1\) | 2 | 1.9973 |
| Gauss–Legendre \(s=2\) | 4 | 3.9983 |
| Gauss–Legendre \(s=3\) | 6 | 5.9959 |
| Radau IIA \(s=1\) | 1 | 0.9167 |
| Radau IIA \(s=2\) | 3 | 2.9983 |
| Radau IIA \(s=3\) | 5 | 4.9977 |

The results confirm order \(2s\) for Gauss–Legendre and \(2s-1\) for Radau IIA. For very small steps, errors reach approximately \(10^{-15}\), where floating-point rounding dominates; these points are excluded from the fits.

The convergence errors were also checked independently using NumPy and the Runge–Kutta stability matrix.

### Gauss points with AutoDiff and Newton's method – Exercise 19.5.4

The Gauss points are roots of the Legendre polynomial \(P_s\) on \([-1,1]\), transformed to \([0,1]\) using

\[
c=\frac{1-x}{2}.
\]

The Legendre recurrence and `AutoDiff<1>` provide the polynomial and its derivative. Newton's method is used to find the roots:

\[
x\leftarrow x-\frac{P_s(x)}{P_s'(x)}.
\]

For \(s=1,\ldots,5\), the computed points agree with `GaussLegendre` to the displayed precision, using at most five Newton iterations.

Results are stored in `results/19.5.4_gauss_points/gauss_points.csv`.

### Building and running Exercise 19

```bash
cmake -S . -B build
cmake --build build --target task19
./build/task19

python3 src/19.5.3_convergence_plot.py
python3 src/19.5.1_compare_methods_plot.py
```

The executable prints the tableau checks, Gauss points, convergence results and method comparisons. Results are stored in the corresponding `results/19.5.x_.../` directories.

---

# Automatic Step-Size Control – Exercise 20.6

This chapter implements adaptive ODE integration, embedded Runge–Kutta methods and an implicit method pair. The methods are tested on the mass-spring system, the Arenstorf orbit and the stiff Oregonator reaction system.

## Exercise 20.6.1 – Adaptive solver and embedded time-steppers

### Implemented components

The interface `EmbeddedTimeStepper` extends `TimeStepper` with:

- `doStepWithError`, which advances one step and returns an error estimate.
- `order`, which returns the order used by the adaptive controller.

`CombinedTimeStepper` combines two existing time-stepping methods. It computes both solutions from the same initial value, uses their difference as an error estimate and returns the higher-order solution.

The generic function `SolveODE_Adaptive`:

- accepts or rejects steps according to the estimated error;
- leaves the current solution unchanged after a rejected step;
- adjusts the step size using bounded factors;
- prevents stepping beyond the final time;
- catches exceptions from failed implicit steps, including Newton non-convergence, and retries with a smaller step;
- records accepted and rejected steps.

The implementation is in `src/20.6.1_embedded_timestepper.hpp`, with tests in `src/20.6.1_adaptive_solver.cpp`.

### Mass-spring test

The mass-spring system is integrated to \(T=2\pi\), using Explicit Euler as the lower-order method and Improved Euler as the higher-order method. The tolerance is \(10^{-5}\).

| Quantity | Result |
|---|---:|
| Final time | \(2\pi\) |
| Final position | \(1.0\) |
| Final velocity | \(-1.04757\times10^{-10}\) |
| Final solution error | \(1.04757\times10^{-10}\) |
| Accepted steps | 628,319 |
| Rejected steps | 4 |

The numerical solution agrees closely with the exact final state \(y(2\pi)=(1,0)\).

### Newton-failure recovery test

The nonlinear equation

\[
y'=-y^2,\qquad y(0)=1
\]

has the exact solution

\[
y(t)=\frac{1}{1+t}.
\]

Implicit Euler and Crank–Nicolson are combined. A deliberately large initial step triggers Newton non-convergence. The adaptive solver rejects the failed step, reduces the step size and continues.

| Quantity | Result |
|---|---:|
| Tolerance | \(0.05\) |
| Final time | \(10\) |
| Numerical solution | \(0.0860247\) |
| Exact solution | \(0.0909091\) |
| Final error | \(0.00488443\) |
| Accepted steps | 23 |
| Rejected steps | 5 |

This confirms that a failed Newton iteration does not terminate the integration and that the solver can recover using smaller steps.

Results are stored in `results/20.6.1_adaptive_solver/solution.csv` and `summary.csv`.

## Exercise 20.6.2 – Bogacki–Shampine embedded Runge–Kutta method

The `ExplicitRungeKutta` implementation in `src/explicitRK.hpp` is extended to support two sets of weights, \(b\) and \(\hat b\), while retaining the original constructor and `doStep` functionality required by the earlier Runge–Kutta exercises.

The Bogacki–Shampine 3(2) pair uses four stages:

\[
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
\]

The third-order weights are

\[
b=
\begin{pmatrix}
\frac29\\
\frac13\\
\frac49\\
0
\end{pmatrix},
\]

and the second-order weights are

\[
\hat b=
\begin{pmatrix}
\frac{7}{24}\\
\frac14\\
\frac13\\
\frac18
\end{pmatrix}.
\]

The two solutions are tested with constant time steps on the mass-spring system up to \(T=2\pi\).

| Steps | Error with \(b\) | Error with \(\hat b\) | Order \(b\) | Order \(\hat b\) |
|---:|---:|---:|---:|---:|
| 10 | \(6.29767\times10^{-2}\) | \(6.57929\times10^{-2}\) | – | – |
| 20 | \(8.07659\times10^{-3}\) | \(1.39673\times10^{-2}\) | 2.963 | 2.236 |
| 40 | \(1.01385\times10^{-3}\) | \(3.29915\times10^{-3}\) | 2.994 | 2.082 |
| 80 | \(1.26816\times10^{-4}\) | \(8.11875\times10^{-4}\) | 2.999 | 2.023 |
| 160 | \(1.58539\times10^{-5}\) | \(2.02142\times10^{-4}\) | 3.000 | 2.006 |
| 320 | \(1.98178\times10^{-6}\) | \(5.04834\times10^{-5}\) | 3.000 | 2.001 |
| 640 | \(2.47724\times10^{-7}\) | \(1.26176\times10^{-5}\) | 3.000 | 2.000 |

The measured orders approach 3 and 2, confirming the theoretical orders of the pair.

Implementation and results are in `src/20.6.2_bogacki_shampine.cpp` and `results/20.6.2_bogacki_shampine/convergence.csv`.

## Exercise 20.6.3 – Testing adaptive step-size control

The Bogacki–Shampine 3(2) pair is tested on the mass-spring system over \(0\leq t\leq2\pi\), with initial step size \(0.1\).

The experiment is repeated for several tolerances. The final-time error is measured against the exact solution \(y(2\pi)=(1,0)\).

| Tolerance | Final-time error | Error / tolerance | Accepted steps | Rejected steps |
|---:|---:|---:|---:|---:|
| \(10^{-2}\) | \(2.4318\times10^{-2}\) | 2.4318 | 15 | 0 |
| \(10^{-3}\) | \(9.4232\times10^{-4}\) | 0.9423 | 42 | 0 |
| \(10^{-4}\) | \(3.0647\times10^{-5}\) | 0.3065 | 129 | 1 |
| \(10^{-5}\) | \(9.7206\times10^{-7}\) | 0.0972 | 406 | 1 |
| \(10^{-6}\) | \(3.0770\times10^{-8}\) | 0.0308 | 1283 | 2 |

The final-time error decreases as the requested tolerance is reduced, while the number of accepted steps increases. This demonstrates that the adaptive controller responds to the requested accuracy.

**Final-time error versus requested tolerance**

![Adaptive step-size control: Error vs tolerance](results/20.6.3_step_size_control/error_vs_tolerance.png)

The logarithmic plot includes a reference line proportional to the requested tolerance.

Results are stored in `results/20.6.3_step_size_control/tolerance_results.csv`; the plot is generated by `src/20.6.3_plot_results.py`.

## Exercise 20.6.4 – Arenstorf orbit

The Arenstorf orbit models the motion of a spacecraft in the rotating Earth–Moon system. The equations are

\[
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
\]

where

\[
N_1=((x_1+\mu)^2+x_2^2)^{3/2},
\qquad
N_2=((x_1-\hat\mu)^2+x_2^2)^{3/2},
\]

and

\[
\mu=0.012277471,\qquad \hat\mu=1-\mu.
\]

The initial conditions and final time are

\[
(x_1,v_1,x_2,v_2)(0)
=(0.994,0,0,-2.0015851063790825),
\]

\[
T=17.0652166.
\]

One coordinate unit represents approximately the mean Earth–Moon distance, \(384400\) km. Therefore, a position error of 1 km corresponds to a normalized error of approximately \(1/384400\).

### Adaptive Bogacki–Shampine results

A tighter-tolerance numerical reference solution was calculated using Bogacki–Shampine 3(2), with reference tolerance \(10^{-7}\). The adaptive run used tolerance \(10^{-6}\).

| Quantity | Result |
|---|---:|
| Final time | 17.0652166 |
| Adaptive final position | \((0.994,\ 6.88499\times10^{-8})\) |
| Final position error relative to reference | 0.0598716 km |
| Accepted steps | 32,455 |
| Rejected steps | 4 |

The measured final position error is below the requested 1 km target.

### Constant-step classical RK4 comparison

Classical RK4 was tested with increasing numbers of constant time steps.

| RK4 steps | Final position error |
|---:|---:|
| 1,024 | 881,953 km |
| 2,048 | 128,665 km |
| 4,096 | 364,831 km |
| 8,192 | 30,031.8 km |
| 16,384 | 2,385.97 km |
| 32,768 | 128.334 km |
| 65,536 | 7.37266 km |
| 131,072 | 0.442371 km |

RK4 requires **131,072 constant steps** to reach an error below 1 km in this comparison. The adaptive method uses 32,455 accepted steps and 4 rejected steps.

The errors are measured against the tighter-tolerance numerical reference solution, rather than an independently known exact solution.

### Orbit and adaptive step-size plots

The orbit plot shows the trajectory in the rotating coordinate system. The step-size plot shows how the adaptive solver changes \(\tau\) during the integration, taking smaller steps where needed and larger steps where the solution permits.

The plots are generated by `src/20.6.4_plot_results.py` and saved in `results/20.6.4_arenstorf_orbit/`.

## Exercise 20.6.5 – Oregonator: explicit and implicit adaptive methods

The Oregonator is a stiff chemical reaction system. The five concentration variables satisfy

\[
\begin{aligned}
c_1'&=-k_1c_1c_2-k_3c_1c_3+k_4c_3^2,\\
c_2'&=-k_1c_1c_2-k_2c_2c_3+k_5c_5,\\
c_3'&=k_1c_1c_2-k_2c_2c_3+k_3c_1c_3-2k_4c_3^2,\\
c_4'&=k_1c_1c_2+2k_2c_2c_3+k_4c_3^2,\\
c_5'&=k_3c_1c_3-k_5c_5.
\end{aligned}
\]

The reaction rates are

\[
\begin{aligned}
k_1&=1.34,& k_2&=1.6\times10^9,\\
k_3&=8\times10^3,& k_4&=4\times10^7,\\
k_5&=1.
\end{aligned}
\]

The initial concentrations are

\[
(c_1,c_2,c_3,c_4,c_5)(0)
=(0.05,\ 10^{-4},\ 10^{-10},\ 0.1,\ 10^{-4}).
\]

Both methods solve the system over

\[
0\leq t\leq300.
\]

### Scaled error norm

The adaptive controller uses the scaled RMS error norm

\[
\mathrm{errest}
=
\left[
\frac{1}{d}
\sum_{i=1}^{d}
\left(
\frac{y_{\mathrm{high},i}-y_{\mathrm{low},i}}
{\mathrm{atol}+\mathrm{rtol}|y_i|}
\right)^2
\right]^{1/2}.
\]

A step is accepted when this scaled error estimate is at most 1.

The absolute and relative tolerances are

\[
\mathrm{atol}=10^{-12},
\qquad
\mathrm{rtol}=10^{-5}.
\]

### Methods compared

1. **Explicit method:** Bogacki–Shampine 3(2), using the third-order solution and second-order solution for error estimation.
2. **Implicit method:** Implicit Euler as the lower-order estimator and two-stage Radau IIA as the higher-order solution.

The implicit method uses the existing `ImplicitRungeKutta` implementation and Newton's method.

### Step-count comparison

| Method | Accepted steps | Rejected steps | Total attempts |
|---|---:|---:|---:|
| Bogacki–Shampine 3(2) | 11,403,842 | 7,038,756 | 18,442,598 |
| Implicit Euler + Radau IIA | 27,027 | 0 | 27,027 |

The explicit method requires approximately **422 times more accepted steps** than the implicit method. This demonstrates the high computational cost of explicit integration for this stiff system. The implicit method completes the interval with substantially fewer steps.

### Final concentrations

| Concentration | Bogacki–Shampine 3(2) | Implicit Euler + Radau IIA |
|---|---:|---:|
| \(c_1(300)\) | 0.046806478 | 0.046806478 |
| \(c_2(300)\) | \(7.33\times10^{-5}\) | \(7.33\times10^{-5}\) |
| \(c_3(300)\) | \(3.94\times10^{-11}\) | \(3.93\times10^{-11}\) |
| \(c_4(300)\) | 0.10645041 | 0.106450408 |
| \(c_5(300)\) | \(1.48\times10^{-8}\) | \(1.48\times10^{-8}\) |

The two methods produce very similar final concentrations despite their large difference in computational cost.

### Logarithmic concentration plots

![Oregonator concentrations: explicit vs implicit methods](results/20.6.5_oregonator/plots/concentrations.png)

The five concentrations are plotted on logarithmic vertical axes. Their different time evolutions reflect the consumption and production of the chemical species. The logarithmic scale makes it possible to observe concentrations that differ by many orders of magnitude.

The plot compares the explicit and implicit solutions over the full interval.

### Results and implementation files

The implementation is in:

- `src/20.6.5_oregonator.cpp`
- `src/20.6.5_plot_results.py`

The result directory is `results/20.6.5_oregonator/`, containing:

- `step_comparison.csv`
- `implicit_solution.csv`
- `explicit_solution.csv` (large local output file)
- `plots/concentrations.png`

The large explicit solution CSV is retained locally for plotting and inspection; it is not required in the GitHub repository. The source code, plotting script, compact step comparison and final plot provide the relevant implementation and results.

### Building and running Exercise 20

Configure the project:

```bash
cmake -S . -B build
```

Build and run the individual exercises:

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

The numerical results and figures are stored in the corresponding `results/20.6.x_.../` directories.

### Exercise 20 – Summary and conclusion

The experiments demonstrate the advantages and limitations of adaptive explicit and implicit methods.

The Bogacki–Shampine pair achieves its expected third- and second-order convergence, and the adaptive controller reduces the final-time error as the requested tolerance is tightened. For the Arenstorf orbit, adaptive step selection reaches the 1 km target with fewer accepted steps than the tested constant-step RK4 calculation.

The Oregonator experiment demonstrates the effect of stiffness particularly clearly. The explicit Bogacki–Shampine method requires more than 11 million accepted steps, whereas the implicit Euler–Radau IIA pair requires only 27,027. Both methods produce very similar final concentrations.

Overall, adaptive step-size control improves efficiency by adjusting the step size to the solution's behaviour. For stiff problems, implicit methods can be substantially more efficient than explicit methods.

---

# Mechanical Systems – Exercise 21.8

A mechanical system satisfies

\[
Mx''=F(x).
\]

Without friction, its energy

\[
E=\frac12x'^TMx'+U(x)
\]

is constant. Rigid parts are modelled by constraints \(c(x)=0\) with Lagrange multipliers:

\[
Mx''=F(x)+\nabla c(x)^T\lambda,
\qquad c(x)=0.
\]

The mass-spring classes and the solvers `SolveODE_Newmark` and `SolveODE_Alpha` in `mechsystem/` were merged from the course repository's `Newmark` branch.

### Implemented and tested

- **21.8.1 a) Examples:** C++ example `mechsystem/mass_spring.cpp`, target `test_mass_spring`. Output: `results/21.8.1_examples/test_mass_spring_output.txt`. The Python example was not run because the available Windows toolchain (MinGW with Python 3.14) does not support the required pybind11 combination, and the Linux environment has no pybind11 installation or network access to install it.
- **21.8.1 b) Distance constraints:** `DistanceConstraint`, `addConstraint`, constraint function \(c=|p_1-p_2|^2-l^2\), constraint forces and consistent initial values are implemented in `mechsystem/mass_spring.hpp`.
- **21.8.1 c) Exact derivative:** analytical derivative of `MSS_Function`, with the numerical derivative retained for comparison.
- **21.8.1 d) Structures:** double pendulum with springs and constraints, chain, spinning top and crane in `src/21.8.1_structures.cpp`.
- **21.8.2 e) `SolveODE_Verlet`:** Störmer–Verlet implementation and pendulum energy experiment over 1000 periods.
- **21.8.2 f) Stability limit:** Störmer–Verlet stability limit for a chain, checked using power iteration and NumPy.
- **21.8.2 g) Pendulum as DAE:** generalized-\(\alpha\) method applied to the pendulum DAE.

All parts are run by `task21` (`src/21.8_mechanical_main.cpp`). Further details are in `docs/sites/mechanical.md`.

### Exact derivative – Exercise 21.8.1 c)

For a spring with \(d=p_1-p_2\) and \(r=|d|\),

\[
\frac{\partial F_1}{\partial d}=-K,
\qquad
K=k\left[
\left(1-\frac{l}{r}\right)I
+\frac{l}{r^3}dd^T
\right].
\]

The four spring blocks are \(-K,+K,+K,-K\). Constraint derivatives contribute the corresponding \(\pm2\lambda I\), \(\pm2d\) and \(\pm2d^T\) blocks.

The analytical Jacobian was compared with central finite differences at five random states:

| System | Maximum absolute difference | Relative difference |
|---|---:|---:|
| 2D: 3 masses, 2 springs, 2 constraints | \(4.4\times10^{-7}\) | \(\leq2.2\times10^{-8}\) |
| 3D: 4 masses, 5 springs, 3 constraints | \(1.4\times10^{-6}\) | \(\leq1.2\times10^{-8}\) |

The differences are consistent with the accuracy of central finite differences using \(\varepsilon=10^{-8}\).

Results: `results/21.8.1_jacobian_check/jacobian_check.csv`.

### Constrained structures – Exercises 21.8.1 b), d)

The structures were simulated using generalized-\(\alpha\) with \(\rho_\infty=0.8\) and consistent initial values.

| Structure | Masses | Springs | Constraints | Maximum \(|c|\) | Maximum \(|E-E(0)|\) |
|---|---:|---:|---:|---:|---:|
| Double pendulum, springs | 2 | 2 | 0 | – | \(1.1\times10^{-4}\) |
| Double pendulum, constraints | 2 | 0 | 2 | \(3.2\times10^{-12}\) | \(3.4\times10^{-3}\) |
| Chain | 6 | 0 | 6 | \(3.2\times10^{-12}\) | \(4.2\times10^{-2}\) |
| Spinning top | 3 | 0 | 6 | \(8.3\times10^{-13}\) | \(1.5\times10^{-3}\) |
| Crane | 11 | 20 | 1 | \(5.3\times10^{-15}\) | \(2.6\times10^{-5}\) |

![Double pendulum](results/21.8.1_structures/plots/double_pendulum.png)

![Chain](results/21.8.1_structures/plots/chain.png)

![Spinning top](results/21.8.1_structures/plots/spinning_top.png)

![Crane](results/21.8.1_structures/plots/crane.png)

The constraints are maintained to approximately \(10^{-12}\) or better. The energy loss is due to the numerical damping of the generalized-\(\alpha\) method.

The spinning top precesses with a measured mean rate of 1.701 rad/s, compared with 1.744 rad/s from steady-precession theory. The difference is consistent with the additional nutation in the simulated motion. The crane vibrates around its deflected position while the load swings on its rope.

### Pendulum energy over 1000 periods – Exercise 21.8.2 e)

For \(l=1\), \(g=9.81\), and \(\alpha_0=\pi/4\), the period is

\[
T=4\sqrt{\frac{l}{g}}\,
K\left(\sin\frac{\alpha_0}{2}\right)
=2.0862558726\text{ s}.
\]

The simulation uses \(\tau=T/100\), giving 100,000 steps over 1000 periods. The initial energy is \(E(0)=-6.93671752\).

| Method | Energy after 1000 periods | Minimum \(E-E(0)\) | Maximum \(E-E(0)\) |
|---|---:|---:|---:|
| Explicit Euler | 1931.34 | 0 | \(+1947.4\) |
| Implicit Euler | \(-9.81\) | \(-2.873\) | 0 |
| Crank–Nicolson | \(-6.93689\) | \(-3.0\times10^{-4}\) | \(+2.5\times10^{-10}\) |
| Störmer–Verlet | \(-6.93867\) | \(-2.9\times10^{-3}\) | 0 |

![Pendulum energy](results/21.8.2_pendulum_energy/plots/pendulum_energy.png)

Explicit Euler gains energy, while Implicit Euler loses energy and eventually brings the pendulum to rest. Crank–Nicolson and Störmer–Verlet show bounded energy errors without long-term drift. Störmer–Verlet is explicit and computationally inexpensive, but its step size is stability-limited.

### Stability limit of Störmer–Verlet – Exercise 21.8.2 f)

A hanging chain of 10 masses with \(m=1\), spring length \(l=1\) and stiffness \(k=1000\) is used. The equilibrium is computed with Newton's method. The eigenvalues of \(-J\) give the squared frequencies \(\omega_i^2\), and the stability condition is

\[
\tau\omega_{\max}<2.
\]

The experiment uses a perturbation of size \(10^{-3}\), 20,000 steps and bisection to estimate the stability limit.

| Quantity | Value |
|---|---:|
| \(\omega_{\max}^2\), power iteration (196 iterations) | 3911.145611572 |
| Relative difference from NumPy eigenvalues | \(6.5\times10^{-14}\) |
| Theoretical \(\tau_{\max}=2/\omega_{\max}\) | 0.0319799664 |
| Measured \(\tau_{\max}\) | 0.0319799731 |
| Relative difference | \(2.1\times10^{-7}\) |

![Stoermer-Verlet stability](results/21.8.2_verlet_chain/plots/verlet_stability.png)

The measured stability limit agrees closely with the theoretical value.

### Pendulum as DAE – Exercise 21.8.2 g)

The pendulum is modelled using one mass, one rod of length \(l=1\), initial angle \(\alpha_0=\pi/4\), and time step \(\tau=0.01\) over \(0\leq t\leq10\).

The unknowns are \((p_x,p_y,\lambda)\), with

\[
mp''=mg+2\lambda p,\qquad |p|^2=l^2.
\]

The physical multiplier is related to the rod tension by

\[
\lambda=-\frac{T}{2l},
\]

and the consistent initial value is

\[
\lambda(0)=-\frac{g\cos\alpha_0}{2}=-3.468359.
\]

| Start | \(\rho_\infty\) | Reached time | Maximum \(|c|\) | Maximum \(|\lambda-\lambda_{\mathrm{phys}}|\), \(t>1\) |
|---|---:|---:|---:|---:|
| Consistent | 1.0 | 7.40 (Newton failed) | \(6.3\times10^{-13}\) | \(1.2\times10^2\) |
| Consistent | 0.8 | 10 | \(1.3\times10^{-10}\) | \(1.6\times10^{-3}\) |
| Inconsistent, \(\lambda(0)=0\) | 1.0 | 2.60 (Newton failed) | \(1.7\times10^{-13}\) | \(1.1\times10^2\) |
| Inconsistent, \(\lambda(0)=0\) | 0.8 | 10 | \(1.3\times10^{-10}\) | \(1.6\times10^{-3}\) |

![Pendulum as DAE](results/21.8.2_pendulum_dae/plots/pendulum_dae.png)

With \(\rho_\infty=0.8\), the multiplier follows the physical rod force, and even an inconsistent initial multiplier is damped out. With \(\rho_\infty=1\), the multiplier develops an oscillation with period \(2\tau\), eventually causing Newton's method to fail. This demonstrates the importance of numerical damping for this constrained system.

### Building and running Exercise 21

```bash
cmake -S . -B build
cmake --build build --target task21
./build/task21

python3 src/21.8.1_structures_plot.py
python3 src/21.8.2_pendulum_energy_plot.py
python3 src/21.8.2_verlet_chain_plot.py
python3 src/21.8.2_pendulum_dae_plot.py
```

The executable prints the Jacobian check, structure summary, energy results, stability limit and DAE results. Output is stored in the corresponding `results/21.8.x_.../` directories, with plots in their `plots/` subdirectories.