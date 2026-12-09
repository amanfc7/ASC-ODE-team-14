# 17 Time-Stepping Methods

ASC-ODE advances an initial-value problem

$$
y'(t)=f(y(t)), \qquad y(t_0)=y_0,
$$

using a fixed step size $\tau$. A time-stepper updates the current state $y_n$ to an approximation $y_{n+1}$ at $t_{n+1}=t_n+\tau$. The interface is defined in [`src/timestepper.hpp`](../../src/timestepper.hpp): each method implements `doStep(tau, y)` and updates the state in place.

## Explicit Euler

Explicit Euler evaluates the right-hand side at the start of the step:

$$
y_{n+1}=y_n+\tau f(y_n).
$$

It is a first-order method. Each step requires one evaluation of $f$ and no nonlinear solve. It is straightforward, but for oscillatory or stiff problems its error and stability can require small step sizes.

## Improved Euler (Explicit Midpoint)

The implementation named `ImprovedEuler` is the explicit midpoint method. It first estimates the state at the midpoint, evaluates the right-hand side there, and uses that slope for the full step:

$$
\begin{aligned}
k_1 &= f(y_n),\\
y_{n+1/2} &= y_n+\frac{\tau}{2}k_1,\\
k_2 &= f(y_{n+1/2}),\\
y_{n+1} &= y_n+\tau k_2.
\end{aligned}
$$

This is a second-order method and requires two right-hand-side evaluations per step.

## Implicit Euler

Implicit Euler evaluates the right-hand side at the unknown end-of-step state:

$$
y_{n+1}=y_n+\tau f(y_{n+1}).
$$

Equivalently, each step solves

$$
F(y_{n+1})=y_{n+1}-y_n-\tau f(y_{n+1})=0.
$$

The implementation builds this residual using the function algebra and solves it with Newton's method. Newton iterations use the residual Jacobian, which is formed from the Jacobian of $f$. Implicit Euler is first order and can be useful for stiff problems, though each step costs more than an explicit update.

## Crank–Nicolson

Crank–Nicolson averages the right-hand side at the start and end of the step:

$$
y_{n+1}=y_n+\frac{\tau}{2}\left(f(y_n)+f(y_{n+1})\right).
$$

This is a second-order implicit method. Like implicit Euler, it solves a nonlinear equation with Newton's method and uses derivatives of the right-hand side. For the linear mass-spring oscillator, it preserves the quadratic energy up to solver and floating-point error.

## Choosing and Running a Method

The `test_ode` demo selects a method by name. For example, from the repository root:

```bash
cmake --build build --target test_ode -j
./build/test_ode crank 500 results/crank_500.txt
```

The program accepts `explicit`, `improved`, `implicit`, or `crank`, followed by the number of steps and output filename. An optional final argument sets the end time; if omitted, the simulation ends at $4\pi$. The mass-spring experiments and comparisons are described in the [project README](../../README.md).

| Method | Evaluation point | Order | Nonlinear solve |
|---|---|---:|---|
| Explicit Euler | Start of step | 1 | No |
| Improved Euler (explicit midpoint) | Midpoint estimate | 2 | No |
| Implicit Euler | End of step | 1 | Yes |
| Crank–Nicolson | Average of start and end | 2 | Yes |

## Mass-Spring Results

The methods were compared on the mass-spring system with $m=k=1$, initial state $(x(0),v(0))=(1,0)$, and final time $T=4\pi$. Its exact solution is $x(t)=\cos(t)$ and $v(t)=-\sin(t)$, with constant energy $E=0.5$. The figures show the current short- and long-time experiments.

Exercise 17.2.2 compares Explicit Euler and Improved Euler. Exercise 17.4.1 compares all four methods. Each exercise runs both $T=4\pi$ and $T=20\pi$ with $N=100,200,500,1000,2000$ time steps. The comparison scripts save position/velocity histories, phase portraits, and final-time convergence plots under the corresponding `results/17.*` directory.

### Time Evolution

![Mass-spring time evolution for explicit and improved Euler](../../results/17.2.2_time_stepping_methods/plots/17.2.2_time_evolution_comparison.png)

![Mass-spring time evolution for explicit Euler, implicit Euler, and Crank-Nicolson](../../results/17.4.1_time_stepping_methods/plots/17.4.1_time_evolution_comparison.png)

### Phase Portraits

![Mass-spring phase plots for explicit and improved Euler](../../results/17.2.2_time_stepping_methods/plots/17.2.2_phase_plot_comparison.png)

![Mass-spring phase plots for all four methods](../../results/17.4.1_time_stepping_methods/plots/17.4.1_phase_plot_comparison.png)

### Convergence Comparisons

![Convergence comparison for explicit and improved Euler](../../results/17.2.2_time_stepping_methods/plots/17.2.2_convergence_comparison.png)

![Convergence comparison for all four time-stepping methods](../../results/17.4.1_time_stepping_methods/plots/17.4.1_convergence_comparison.png)

Energy behavior is summarized by the maximum energy deviations in the results table below; an energy-history plot is not included in the current result set.

For 500 steps over $T=4\pi$, the maximum solution error and maximum deviation from the exact energy are:

| Method | Maximum solution error | Maximum energy deviation |
|---|---:|---:|
| Explicit Euler | $1.710286\times10^{-1}$ | $1.856253\times10^{-1}$ |
| Improved Euler | $1.358185\times10^{-3}$ | $2.503118\times10^{-5}$ |
| Implicit Euler | $1.460549\times10^{-1}$ | $1.353710\times10^{-1}$ |
| Crank–Nicolson | $6.907906\times10^{-4}$ | $6.623830\times10^{-7}$ |

Explicit Euler increases the oscillator's energy, whereas implicit Euler damps it. Improved Euler is more accurate for this test, and Crank–Nicolson has the smallest reported solution error and energy deviation.

## Convergence Order

For each step count $N$, the final-state error is measured against the exact solution at $T=4\pi$:

$$
E_N=\left\|y_N-y(T)\right\|_2
=\sqrt{\left(x_N-\cos(T)\right)^2+\left(v_N+\sin(T)\right)^2}.
$$

The error is plotted against step size $\tau$ on logarithmic axes using the exercise data for $N=16,32,64,128,256,512,1024,2048,4096$. A least-squares fit of $\log(E_N)$ against $\log(\tau)$ over all these points gives the measured orders below.

![Double-log plot of mass-spring maximum state error versus step size](../../results/17.4.1_convergence/plots/convergence_orders.png)

| Method | Expected order | Measured order (fit over $N=16$ to $4096$) |
|---|---:|---:|
| Explicit Euler | 1 | 1.086 |
| Improved Euler | 2 | 2.002 |
| Implicit Euler | 1 | 0.917 |
| Crank–Nicolson | 2 | 1.997 |

The fitted slopes are close to the theoretical orders. Recreate the plot and printed slopes from the exercise CSV with `uv run src/17.4.1_convergence_plot.py`.

### Long-time Explicit Euler

Explicit Euler was also run to $T=20\pi$. The table shows its maximum solution error and energy deviation for increasing step counts.

| Steps | Maximum solution error | Maximum energy deviation |
|---:|---:|---:|
| 250 | $2.113719\times10^{3}$ | $2.234519\times10^{6}$ |
| 500 | $4.930350\times10^{1}$ | $1.261993\times10^{3}$ |
| 1000 | $6.174877$ | $2.521107\times10^{1}$ |
| 2000 | $1.682104$ | $3.095924$ |

Increasing the number of steps reduces the error, but Explicit Euler still shows substantial energy growth over this long interval.

![Long-time position and velocity for explicit Euler, implicit Euler, and Crank-Nicolson](../../results/17.4.1_time_stepping_methods/plots/17.4.1_time_evolution_comparison.png)

## Automated Convergence Tests

The measured convergence order is also checked automatically in [`tests/test_convergence.cpp`](../../tests/test_convergence.cpp). The Catch2 test integrates the mass-spring system to $T=2\pi$, where the exact final state is $(1,0)$, using $N=2048$ and $N=4096$ steps. It computes

$$
p=\log_2\left(\frac{e(\tau)}{e(\tau/2)}\right),
$$

and requires $|p-p_{\mathrm{expected}}|\leq0.1$ for each method: order 1 for Explicit Euler and Implicit Euler, and order 2 for Improved Euler and Crank–Nicolson. The test uses a shared `checkConvergenceOrder` template so additional methods can be covered with another test section.

Catch2 is fetched by CMake with `FetchContent`. Configure, build, and run the test with:

```bash
cmake -S . -B build
cmake --build build --target test_convergence
ctest --test-dir build --output-on-failure
```

## Electric Network: RC Circuit

The RC experiment models a series resistor and capacitor driven by $U_0(t)=\cos(100\pi t)$. With $U_R=RI$, $I=C\,dU_c/dt$, and $U_R+U_c=U_0$, the capacitor voltage satisfies

$$
\frac{dU_c}{dt}=\frac{\cos(100\pi t)-U_c}{RC}.
$$

To express the time-dependent source as an autonomous system, introduce its phase $z(t)=100\pi t$:

$$
\begin{aligned}
U_c'&=\frac{\cos(z)-U_c}{RC}, & U_c(0)&=0,\\
z'&=100\pi, & z(0)&=0.
\end{aligned}
$$

Explicit Euler, Implicit Euler, and Crank–Nicolson are tested for two circuits, over $0\leq t\leq0.1$ seconds (five source periods), with $\tau=0.002,0.001,0.0005,0.0002,0.0001,0.00005$ seconds. The voltage histories and summary CSV files are in `results/17.4.1_electric_network/`.

![RC circuit response for R=1 and C=1](../../results/17.4.1_electric_network/plots/R1_C1.png)

![RC circuit response for R=100 and C=1e-6](../../results/17.4.1_electric_network/plots/R100_C1e-6.png)

For $R=1$, $C=1$, all tested steps are stable; Crank–Nicolson is most accurate, followed by Implicit Euler and Explicit Euler. For $R=100$, $C=10^{-6}$, Explicit Euler is unstable at the larger steps, while both implicit methods remain stable over the tested range.

The decay eigenvalue is $\lambda=-1/(RC)$. For Explicit Euler, stability requires $|1+\tau\lambda|\leq1$, or $\tau\leq2RC$. This limit is 2 seconds for the first circuit and $2\cdot10^{-4}$ seconds for the second. The latter is stiff: its time constant $RC=10^{-4}$ seconds is much smaller than the source period $T_0=0.02$ seconds. Implicit Euler and Crank–Nicolson are A-stable; Implicit Euler is also L-stable and more strongly damps rapidly decaying components, while Crank–Nicolson is not L-stable.

## Summary

The experiments illustrate how method order, stability, and numerical damping affect ODE solutions. Improved Euler increases accuracy over Explicit Euler on the oscillator, Implicit Euler damps its energy, and Crank–Nicolson preserves the oscillator's energy particularly well. For the stiff RC case, the implicit methods remain stable at step sizes that make Explicit Euler unstable.