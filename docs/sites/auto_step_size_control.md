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

The mass-spring system is integrated up to \(T=2\pi\), using Explicit Euler as the lower-order method and Improved Euler as the higher-order method. The tolerance is \(10^{-5}\).

| Quantity | Result |
|---|---:|
| Final time | \(2\pi\) |
| Final position | \(1.0\) |
| Final velocity | \(-1.04757\times10^{-10}\) |
| Final solution error | \(1.04757\times10^{-10}\) |
| Accepted steps | 628319 |
| Rejected steps | 4 |

The numerical solution reaches the requested final time and agrees closely with the exact solution \(y(2\pi)=(1,0)\).

### Newton-failure recovery test

The adaptive solver is also tested with the nonlinear scalar equation

\[
y'=-y^2,\qquad y(0)=1,
\]

whose exact solution is

\[
y(t)=\frac{1}{1+t}.
\]

Implicit Euler and Crank–Nicolson are combined, and a deliberately large initial step triggers a Newton non-convergence. The adaptive solver rejects failed steps, reduces the step size and continues.

| Quantity | Result |
|---|---:|
| Tolerance | \(0.05\) |
| Final time | \(10\) |
| Numerical solution | \(0.0860247\) |
| Exact solution | \(0.0909091\) |
| Final error | \(0.00488443\) |
| Accepted steps | 23 |
| Rejected steps | 5 |

This test confirms that a failed Newton iteration does not terminate the adaptive integration and that the solver can recover by reducing the step size.

The results are stored in `results/20.6.1_adaptive_solver/solution.csv` and `results/20.6.1_adaptive_solver/summary.csv`.

## Bogacki–Shampine embedded Runge–Kutta method – Exercise 20.6.2

The explicit Runge–Kutta implementation in `src/explicitRK.hpp` is extended to support two sets of weights, \(b\) and \(\hat b\), while retaining the original constructor and `doStep` functionality used by the earlier Runge–Kutta exercises.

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

The two solutions are compared using constant time steps on the mass-spring problem up to \(T=2\pi\). The final errors are measured against the exact solution.

| Steps | Error with \(b\) | Error with \(\hat b\) | Measured order \(b\) | Measured order \(\hat b\) |
|---:|---:|---:|---:|---:|
| 10 | \(6.29767\times10^{-2}\) | \(6.57929\times10^{-2}\) | – | – |
| 20 | \(8.07659\times10^{-3}\) | \(1.39673\times10^{-2}\) | 2.963 | 2.236 |
| 40 | \(1.01385\times10^{-3}\) | \(3.29915\times10^{-3}\) | 2.994 | 2.082 |
| 80 | \(1.26816\times10^{-4}\) | \(8.11875\times10^{-4}\) | 2.999 | 2.023 |
| 160 | \(1.58539\times10^{-5}\) | \(2.02142\times10^{-4}\) | 3.000 | 2.006 |
| 320 | \(1.98178\times10^{-6}\) | \(5.04834\times10^{-5}\) | 3.000 | 2.001 |
| 640 | \(2.47724\times10^{-7}\) | \(1.26176\times10^{-5}\) | 3.000 | 2.000 |

The measured orders approach 3 for the solution using \(b\) and 2 for the solution using \(\hat b\), confirming the theoretical orders of the Bogacki–Shampine pair.

The implementation and convergence results are in `src/20.6.2_bogacki_shampine.cpp` and `results/20.6.2_bogacki_shampine/convergence.csv`.

## Testing adaptive step-size control – Exercise 20.6.3

The adaptive solver is tested with the Bogacki–Shampine 3(2) pair on the mass-spring system. The integration interval is \(0\leq t\leq2\pi\), and the initial step size is \(0.1\).

The experiment is repeated for several requested tolerances. For each run, the final-time error is calculated using the exact solution \(y(T)=(1,0)\).

| Tolerance | Final-time error | Error / tolerance | Accepted steps | Rejected steps |
|---:|---:|---:|---:|---:|
| \(10^{-2}\) | \(2.4318\times10^{-2}\) | 2.4318 | 15 | 0 |
| \(10^{-3}\) | \(9.4232\times10^{-4}\) | 0.9423 | 42 | 0 |
| \(10^{-4}\) | \(3.0647\times10^{-5}\) | 0.3065 | 129 | 1 |
| \(10^{-5}\) | \(9.7206\times10^{-7}\) | 0.0972 | 406 | 1 |
| \(10^{-6}\) | \(3.0770\times10^{-8}\) | 0.0308 | 1283 | 2 |

The final-time error decreases as the requested tolerance is reduced. Each tenfold reduction in tolerance leads to a substantially smaller final error, while the number of accepted steps increases. This demonstrates that the adaptive step-size controller responds to the requested accuracy.

**Final-time error versus requested tolerance**

![Adaptive step-size control: Error vs tolerance](../../results/20.6.3_step_size_control/error_vs_tolerance.png)

The plot uses logarithmic axes and includes a reference line proportional to the requested tolerance.

The data is stored in `results/20.6.3_step_size_control/tolerance_results.csv`. The plot is generated using `src/20.6.3_plot_results.py`.

## Arenstorf orbit – Exercise 20.6.4

The Arenstorf orbit is used to test adaptive step-size control on a non-stiff problem with rapidly changing dynamics.

The system describes the motion of a spacecraft in the rotating Earth–Moon coordinate system:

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
N_1=\left((x_1+\mu)^2+x_2^2\right)^{3/2},
\]

\[
N_2=\left((x_1-\hat\mu)^2+x_2^2\right)^{3/2}.
\]

The parameters are

\[
\mu=0.012277471,\qquad \hat\mu=1-\mu.
\]

The initial conditions are

\[
x_1(0)=0.994,\qquad v_1(0)=0,
\]

\[
x_2(0)=0,\qquad
v_2(0)=-2.0015851063790825.
\]

The integration interval is

\[
0\leq t\leq T,\qquad T=17.0652166.
\]

One coordinate unit corresponds approximately to the mean Earth–Moon distance of 384,400 km. Therefore, the requested final position accuracy of 1 km corresponds to a normalized error of

\[
\frac{1}{384400}.
\]

### Adaptive Bogacki–Shampine results

The Bogacki–Shampine 3(2) pair is used with adaptive step-size control. A numerical reference solution is calculated with a tighter tolerance of \(10^{-7}\), and the adaptive run uses a tolerance of \(10^{-6}\).

| Quantity | Result |
|---|---:|
| Final time | 17.0652166 |
| Reference accepted steps | 102630 |
| Reference rejected steps | 3 |
| Adaptive accepted steps | 32455 |
| Adaptive rejected steps | 4 |
| Final position | \((0.994,\;6.88499\times10^{-8})\) |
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

\[
\tau=\frac{17.0652166}{131072}
\approx0.000130197.
\]

Thus, classical RK4 requires 131072 constant steps, while adaptive Bogacki–Shampine uses 32455 accepted steps.

The error values are measured relative to the numerical reference solution, rather than an analytical exact solution. The reference solution itself uses the same Bogacki–Shampine method with a tighter tolerance.

### Arenstorf orbit plots

**Orbit trajectory**

![Arenstorf orbit trajectory](../../results/20.6.4_arenstorf_orbit/plots/arenstorf_orbit.png)

**Adaptive time-step size over time**

![Adaptive time-step size over time](../../results/20.6.4_arenstorf_orbit/plots/timestep_over_time.png)

1. **Orbit trajectory:** plots \(x_1(t)\) against \(x_2(t)\), showing the spacecraft's trajectory in the rotating coordinate system. The start and end points are marked.
2. **Adaptive time-step history:** plots the accepted time step \(\tau\) against time \(t\), showing how the solver changes the step size in response to the dynamics.

Both figures are saved in `results/20.6.4_arenstorf_orbit/`.

The orbit plot shows the characteristic loop-shaped Arenstorf trajectory. The time-step plot shows that the solver varies the step size during the integration rather than using a single constant step.

## Oregonator – Exercise 20.6.5

The Oregonator is a stiff chemical reaction system. It is solved on the interval

\[
0\leq t\leq300.
\]

The concentration variables are \(c_1,\ldots,c_5\), and the equations are

\[
\begin{aligned}
c_1'&=-k_1c_1c_2-k_3c_1c_3+k_4c_3^2,\\
c_2'&=-k_1c_1c_2-k_2c_2c_3+k_5c_5,\\
c_3'&=k_1c_1c_2-k_2c_2c_3+k_3c_1c_3-2k_4c_3^2,\\
c_4'&=k_1c_1c_2+2k_2c_2c_3+k_4c_3^2,\\
c_5'&=k_3c_1c_3-k_5c_5.
\end{aligned}
\]

The reaction-rate constants are

\[
\begin{aligned}
k_1&=1.34,\\
k_2&=1.6\times10^9,\\
k_3&=8\times10^3,\\
k_4&=4\times10^7,\\
k_5&=1.
\end{aligned}
\]

The initial concentrations are

\[
\begin{aligned}
c_1(0)&=0.05,\\
c_2(0)&=10^{-4},\\
c_3(0)&=10^{-10},\\
c_4(0)&=0.1,\\
c_5(0)&=10^{-4}.
\end{aligned}
\]

### Scaled error norm

The adaptive solver uses a scaled root-mean-square error norm. For five concentration variables, it is

The scaled error norm is calculated as:

**err = sqrt((1/5) × Σᵢ₌₁⁵ [(yᵢ_high − yᵢ_low) / (atol + rtol × |yᵢ|)]²)**

where:

- **atol = 0.000000000001 (10⁻¹²)**
- **rtol = 0.00001 (10⁻⁵)**

Here, yᵢ_high and yᵢ_low denote the high- and low-order numerical solutions, respectively, and yᵢ is the current solution value.

A step is accepted when the scaled error is at most **1**. Otherwise, the step is rejected and the time step is reduced.

### Methods compared

Two adaptive methods are compared:

1. **Explicit Bogacki–Shampine 3(2):** uses the embedded third- and second-order solutions to estimate the local error.
2. **Implicit Euler + Radau IIA:** uses Implicit Euler as the lower-order estimator and two-stage Radau IIA as the higher-order method.

Both methods integrate the full interval \([0,300]\).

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
| \(c_1(300)\) | 0.046806478 | 0.046806478 |
| \(c_2(300)\) | \(7.33\times10^{-5}\) | \(7.33\times10^{-5}\) |
| \(c_3(300)\) | \(3.94\times10^{-11}\) | \(3.93\times10^{-11}\) |
| \(c_4(300)\) | 0.10645041 | 0.106450408 |
| \(c_5(300)\) | \(1.48\times10^{-8}\) | \(1.48\times10^{-8}\) |

The close agreement of the final concentrations indicates that both methods produce consistent results despite their very different computational costs.

### Concentration plots

The concentrations are plotted on a logarithmic vertical scale to show variables with very different magnitudes.

![Oregonator concentrations: explicit and implicit methods](../../results/20.6.5_oregonator/plots/concentrations.png)

The plot shows the evolution of all five concentrations for both numerical methods. The observed concentration behaviour is:

- \(c_1\) decreases slightly.
- \(c_2\) decreases in steps and later increases.
- \(c_3\) decreases very rapidly and subsequently increases.
- \(c_4\) increases in a step-like manner.
- \(c_5\) has a U-shaped evolution.

The explicit and implicit solutions closely follow one another, consistent with their matching final concentrations.

The numerical results are stored in `results/20.6.5_oregonator/`. The step-count comparison is in `step_comparison.csv`, and the concentration plot is generated using `src/20.6.5_plot_results.py`.

The explicit solution CSV is very large (approximately 1.7 GB), so it is retained locally rather than included in the Git repository. The smaller comparison file and source code provide the key numerical results.

## Building and running – Exercise 20

How to configure the project:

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
