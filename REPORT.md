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