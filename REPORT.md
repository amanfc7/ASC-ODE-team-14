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

### Summary and conclusion

The experiments demonstrate the influence of the numerical method and time-step size on the accuracy and energy behaviour of the mass-spring system.

Improved Euler provides a substantial accuracy improvement over Explicit Euler. Implicit Euler introduces numerical damping, whereas Crank–Nicolson preserves the system's energy particularly well.

The convergence measurements confirm the expected theoretical orders: first order for Explicit and Implicit Euler, and second order for Improved Euler and Crank–Nicolson. These results are also verified automatically using Catch2.

Overall, Crank–Nicolson gives very good accuracy and energy preservation for this oscillator. Using smaller time steps generally improves the numerical solution.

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
