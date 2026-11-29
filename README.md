# ASC-ODE

A package for solving ordinary differential equations.

Read the [ASC-ODE documentation](https://tuwien-asc.github.io/ASC-ODE/).

Find theoretical background here: [Introduction to Scientific Computing – ODEs](https://jschoeberl.github.io/IntroSC/ODEs/ODEs.html).

## Numerical ODE Methods – Mass-Spring Experiments

This project extends the ASC-ODE package with numerical time-stepping methods and experiments using a mass-spring system.

### Implemented methods

The following four methods are implemented:

1. **Explicit Euler** – an explicit first-order time-stepping method.
2. **Improved Euler (Explicit Midpoint)** – an explicit second-order method that evaluates the right-hand side at the midpoint of each time step.
3. **Implicit Euler** – an implicit first-order method. Each time step is solved using Newton's method.
4. **Crank–Nicolson** – an implicit second-order method using the average of the right-hand side at the old and new solution.

### Mass-spring model

The experiments use the mass-spring system

\[
x'(t)=v(t), \qquad
v'(t)=-\frac{k}{m}x(t),
\]

with mass \(m=1\), stiffness \(k=1\), and initial conditions

\[
x(0)=1,\qquad v(0)=0.
\]

For these parameters, the exact solution is

\[
x(t)=\cos(t),\qquad v(t)=-\sin(t).
\]

The corresponding energy is

\[
E(t)=\frac12\left(x(t)^2+v(t)^2\right)=0.5.
\]

### Numerical experiments

All four methods are tested with the following numbers of time steps:

- 50
- 100
- 200
- 500

The original experiments use the final time \(T=4\pi\).

Additional long-time experiments are performed using Explicit Euler with final time \(T=20\pi\) and 250, 500, 1000, and 2000 time steps.

### Results and plots

The `results/` directory contains the numerical solution data and generated plots.

The plots include:

- **Time evolution:** numerical position and velocity compared with the exact solution.
- **Phase plots:** velocity against position, showing the numerical trajectory.
- **Energy evolution:** numerical energy compared with the exact constant energy.
- **Combined comparisons:** all four methods compared on the same axes for each original step count.
- **Long-time Explicit Euler experiments:** time evolution, phase plots, and energy evolution for the longer simulation interval.

The experiments illustrate how the numerical methods differ in accuracy and energy behavior for an oscillatory system. Explicit Euler tends to introduce energy growth, while Implicit Euler introduces numerical damping. Crank–Nicolson preserves the quadratic energy of this linear oscillator, up to numerical solver tolerance. Improved Euler generally gives better accuracy than Explicit Euler for sufficiently small time steps, although it does not exactly preserve energy.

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

The optional `END_TIME` argument specifies the final simulation time. If omitted, the default final time is \(4\pi\).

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
