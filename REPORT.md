# Exercise - 3: ASC-ODE (Numerical Methods for Ordinary Differential Equations)

## Team - 14

- Bhardwaj Aman - 12333472
- Sodhi Muskan - 12436439
- Thakre Yash - 12537785
- Undre Sanket - 12347493

## Numerical ODE Methods – Mass-Spring Experiments

This project extends the ASC-ODE package with numerical time-stepping methods and experiments using a mass-spring system.

### Implemented methods:

The following four methods are implemented:

1. **Explicit Euler** – an explicit first-order time-stepping method.
2. **Improved Euler (Explicit Midpoint)** – an explicit second-order method that evaluates the right-hand side at the midpoint of each time step.
3. **Implicit Euler** – an implicit first-order method. Each time step is solved using Newton's method.
4. **Crank–Nicolson** – an implicit second-order method using the average of the right-hand side at the old and new solution.

### Mass-spring model

The experiments use the following mass-spring system:

$$
\frac{dx}{dt}=v(t), \qquad
\frac{dv}{dt}=-\frac{k}{m}x(t).
$$

The parameters are:

- Mass: $m=1$
- Spring stiffness: $k=1$
- Initial position: $x(0)=1$
- Initial velocity: $v(0)=0$

For these parameters, the exact solution is:

$$
x(t)=\cos(t), \qquad
v(t)=-\sin(t).
$$

The corresponding total mechanical energy is:

$$
E(t)=\frac{1}{2}mv(t)^2+\frac{1}{2}kx(t)^2.
$$

Since $m=1$, $k=1$, and $x(t)^2+v(t)^2=1$, the exact energy is constant:

$$
E(t)=\frac{1}{2}\left(x(t)^2+v(t)^2\right)=0.5.
$$

### Numerical experiments

All four methods are tested with the following numbers of time steps:

- 50
- 100
- 200
- 500

The original experiments use the final simulation time:

$$
T=4\pi.
$$

Additional long-time experiments are performed using Explicit Euler with final time:

$$
T=20\pi
$$

and the following numbers of time steps:

- 250
- 500
- 1000
- 2000

### Results and plots

The `results/` directory contains the numerical solution data and generated plots.

The plots include:

- **Time evolution:** numerical position and velocity compared with the exact solution.
- **Phase plots:** velocity against position, showing the numerical trajectory.
- **Energy evolution:** numerical energy compared with the exact constant energy.
- **Combined comparisons:** all four methods compared on the same axes for each original step count.
- **Long-time Explicit Euler experiments:** time evolution, phase plots, and energy evolution for the longer simulation interval.

#### Numerical results

The maximum solution error is the largest Euclidean error in the position–velocity vector over all computed time points. The maximum energy deviation is the largest absolute difference between the numerical energy and the exact energy $E=0.5$.

The following table compares all four methods using 500 time steps over $T=4\pi$:

| Method | Maximum solution error | Maximum energy deviation |
|---|---:|---:|
| Explicit Euler | 1.710286e-01 | 1.856253e-01 |
| Improved Euler | 1.358185e-03 | 2.503118e-05 |
| Implicit Euler | 1.460549e-01 | 1.353710e-01 |
| Crank–Nicolson | **6.907906e-04** | **6.623830e-07** |

These results show that Crank–Nicolson provides the smallest solution error and preserves energy particularly well. Improved Euler is also substantially more accurate than Explicit Euler. Implicit Euler introduces numerical damping, while Explicit Euler introduces energy growth.

#### Comparison plots

The following plots compare the four methods for the original experiments.

**Position versus time (100 steps)**

![Comparison of position over time](results/comparison_time_100.png)

**Phase plot (100 steps)**

![Comparison of phase trajectories](results/comparison_phase_100.png)

**Energy evolution (100 steps)**

![Comparison of energy over time](results/comparison_energy_100.png)

The position and phase plots show how the numerical trajectories differ from the exact oscillation. The energy plot makes the behaviour of the methods especially clear: Explicit Euler increases energy, Implicit Euler decreases energy, and Crank–Nicolson keeps energy almost constant.

#### Long-time Explicit Euler results

We also investigated Explicit Euler over the longer interval $T=20\pi$.

| Number of steps | Maximum solution error | Maximum energy deviation |
|---:|---:|---:|
| 250 | 2.113719e+03 | 2.234519e+06 |
| 500 | 4.930350e+01 | 1.261993e+03 |
| 1000 | 6.174877e+00 | 2.521107e+01 |
| 2000 | 1.682104e+00 | 3.095924e+00 |

The results demonstrate that Explicit Euler becomes highly inaccurate over long simulation times because of its accumulating energy error. Increasing the number of steps improves the result, but significant error remains.

**Explicit Euler energy evolution (1000 steps, long simulation)**

![Long-time Explicit Euler energy](results/explicit_long_1000_energy.png)

#### Discussion and conclusion

The experiments illustrate the importance of choosing an appropriate numerical method and time-step size:

- **Explicit Euler** is simple but introduces energy growth, which becomes particularly problematic over long simulations.
- **Improved Euler** provides better accuracy than Explicit Euler and exhibits second-order convergence behaviour.
- **Implicit Euler** is stable for this problem but introduces numerical damping, causing the oscillations to lose energy.
- **Crank–Nicolson** provides very good accuracy and preserves the quadratic energy of this linear oscillator up to numerical solver tolerance.

Overall, Crank–Nicolson gives the best balance of accuracy and energy preservation in our experiments, while Improved Euler is a significant improvement over Explicit Euler.

### Building and running

Build the ODE demo target:

```bash
cmake --build build --target test_ode -j
```

Run a simulation using:

```bash
./build/test_ode METHOD STEPS OUTPUT_FILE [END_TIME]
```

Examples:

```bash
./build/test_ode explicit 100 results/explicit_100.txt
./build/test_ode improved 100 results/improved_100.txt
./build/test_ode implicit 100 results/implicit_100.txt
./build/test_ode crank 100 results/crank_100.txt
```

The optional `END_TIME` argument specifies the final simulation time. If omitted, the default final time is $4\pi$.

Example of a longer Explicit Euler simulation:

```bash
./build/test_ode explicit 1000 results/explicit_long_1000.txt 62.8318530718
```

### Generating plots

Generate individual plots for all available standard experiments:

```bash
python3 demos/plotmassspring.py
```

Generate plots for one specific result file:

```bash
python3 demos/plotmassspring.py results/explicit_100.txt
```

Generate combined comparisons of all four methods:

```bash
python3 demos/compare_methods.py
```

## Documentation

The documentation in `docs/` is a [Jupyter Book](https://jupyterbook.org) (version 2).

To preview it locally:

```bash
pip install "jupyter-book>=2"
cd docs
jupyter-book start
```

On every push to `main`, the GitHub workflow `.github/workflows/docs.yml` builds it and publishes it on GitHub Pages.

Once per repository, set **Settings → Pages → Source** to **GitHub Actions**. In a fork, also enable workflows in the Actions tab.
