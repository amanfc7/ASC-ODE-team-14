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

### Time Evolution

![Mass-spring time evolution for explicit and improved Euler](../../results/17.2.2_time_stepping_methods/plots/17.2.2_time_evolution_comparison.png)

![Mass-spring time evolution for explicit Euler, implicit Euler, and Crank-Nicolson](../../results/17.4.1_time_stepping_methods/plots/17.4.1_time_evolution_comparison.png)

### Phase Portraits

![Mass-spring phase plots for explicit and improved Euler](../../results/17.2.2_time_stepping_methods/plots/17.2.2_phase_plot_comparison.png)

![Mass-spring phase plots for explicit Euler, implicit Euler, and Crank-Nicolson](../../results/17.4.1_time_stepping_methods/plots/17.4.1_phase_plot_comparison.png)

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

For each step count $N$, the maximum state error is measured at the output times:

$$
E_N=\max_i\sqrt{\left(x_i-\cos(t_i)\right)^2+\left(v_i+\sin(t_i)\right)^2}.
$$

The error is plotted against step size $\tau=4\pi/N$ on logarithmic axes. The plot uses $N=50,100,200,500,1000$; the fitted slopes use the finer points $N=200,500,1000$ to reduce the influence of coarse steps.

![Double-log plot of mass-spring maximum state error versus step size](../../results/convergence_order.png)

| Method | Expected order | Measured order (fit over 200, 500, 1000 steps) |
|---|---:|---:|
| Explicit Euler | 1 | 1.103 |
| Improved Euler | 2 | 1.936 |
| Implicit Euler | 1 | 0.904 |
| Crank–Nicolson | 2 | 1.867 |

The fitted slopes are close to the theoretical orders. The remaining deviation is consistent with finite step sizes and the limited decimal precision of the saved trajectories. Recreate the plot and printed slopes with `uv run demos/plot_convergence.py`; the script reads the result files in `results/`.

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

The current repository includes these mass-spring comparisons and order measurements. The exercise's Catch2-based automated order test and RC-circuit model are not implemented here.