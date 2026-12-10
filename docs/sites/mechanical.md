# 21 Mechanical Systems

A mechanical system with positions $x \in \mathbb{R}^n$, a mass matrix $M$ and forces $F(x) = -\nabla U(x)$ satisfies Newton's law

$$
M x'' = F(x).
$$

Without friction the total energy $E = \tfrac12 x'^T M x' + U(x)$ is constant. Good time-stepping methods for such systems work directly with the second-order equation and keep the energy error bounded over long times: the Newmark method, the Störmer–Verlet method and the generalized-$\alpha$ method.

If parts of the system are rigid, we add constraints $c(x) = 0$ and Lagrange multipliers $\lambda$:

$$
M x'' = F(x) + \nabla c(x)^T \lambda, \qquad c(x) = 0 .
$$

This is a differential-algebraic equation (DAE): $\lambda$ has no time derivative, it is the force that keeps the constraint satisfied.

The mass-spring classes (`Mass`, `Fix`, `Connector`, `Spring`, `MassSpringSystem<D>`, `MSS_Function<D>`) and the solvers `SolveODE_Newmark` and `SolveODE_Alpha` are taken from the branch `Newmark` of the course repository ([`mechsystem/`](../../mechsystem/)). We merged this branch into our repository:

```bash
git fetch upstream
git merge upstream/Newmark
```

All Task 21 results are produced by one executable:

```bash
cmake -S . -B build
cmake --build build --target task21
./build/task21
python3 src/21.8.1_structures_plot.py
python3 src/21.8.2_pendulum_energy_plot.py
python3 src/21.8.2_verlet_chain_plot.py
python3 src/21.8.2_pendulum_dae_plot.py
```

The results of each exercise are written to their own folder in `results/` (`21.8.1_examples`, `21.8.1_jacobian_check`, `21.8.1_structures`, `21.8.2_pendulum_energy`, `21.8.2_verlet_chain`, `21.8.2_pendulum_dae`), with the plots in a `plots/` subfolder.

## 21.8 Exercises

### 21.8.1 Mass-spring systems with distance constraints

#### a) The examples of the `mechsystem` directory

The C++ example [`mechsystem/mass_spring.cpp`](../../mechsystem/mass_spring.cpp) (target `test_mass_spring`) builds a double pendulum of two springs in 2D (fix at $(0,0)$, masses $m=1$ at $(1,0)$ and $(2,0)$, spring stiffnesses 10 and 20, gravity $(0,-9.81)$) and solves it with `SolveODE_Newmark` for $t \in [0,10]$ with 1000 steps. It runs and prints the positions in every step; the output is stored in `results/21.8.1_examples/test_mass_spring_output.txt` (last line: `t = 10, x = 0.120052, -1.03742, -0.0239086, -0.26028`).

The Python example `mechsystem/test_mass_spring.py` needs the pybind11 module `mass_spring`. It was **not run**: we did not build the module with our Windows toolchain (MinGW together with Python 3.14 is not a supported combination for it), and the Linux environment we used for running the programs has no pybind11 and no network access to install it. The C++ targets do not depend on this module.

#### b) Distance constraints with Lagrange multipliers

Following the interface of the lecture notes, a constraint is a rigid rod between two connectors:

```cpp
class DistanceConstraint
{
public:
  double length;
  std::array<Connector,2> connectors;
};
```

`MassSpringSystem` stores the constraints in a vector and has `addConstraint`. We use the constraint function

$$
c(x) = |p_1 - p_2|^2 - l^2 , \qquad \nabla_{p_1} c = 2(p_1-p_2), \qquad \nabla_{p_2} c = -2(p_1-p_2).
$$

We use the **squared** distance because it is a polynomial: it is smooth everywhere (also for $p_1 = p_2$), it needs no square root, and its derivatives are very simple. The zero set is the same as for $|p_1-p_2| - l$.

The state vector gets one Lagrange parameter per constraint, so its dimension is $D \cdot n_{\text{masses}} + n_{\text{constraints}}$:

$$
x = (p_1, \dots, p_{n}, \lambda_1, \dots, \lambda_{m}), \qquad
f(x) = \Big( M^{-1}\big(F(p) + \textstyle\sum_k \lambda_k \nabla c_k(p)\big), \; c_1(p), \dots, c_m(p) \Big).
$$

In `MSS_Function::evaluate` the constraint force $\lambda\,\nabla c$ is added to the forces of the two masses before the division by the mass, and the constraint rows return $c_k(x)$:

```cpp
Vec<D> d = position(c1, x) - position(c2, x);
double lambda = x(D*nm+k);
if (c1.type == Connector::MASS) fmat.row(c1.nr) += 2*lambda*d;   // lambda * grad c
if (c2.type == Connector::MASS) fmat.row(c2.nr) -= 2*lambda*d;
f(D*nm+k) = dot(d,d) - con.length*con.length;                    // constraint row
```

The mass function only acts on the positions, so the constraint rows of the generalized-$\alpha$ equation contain only $c(x)$:

```cpp
auto mass = std::make_shared<Projector>(dim, 0, D*mss.masses().size());
SolveODE_Alpha (tend, steps, rhoinf, x, dx, ddx, mss_func, mass, callback);
```

**Consistent initial values.** The generalized-$\alpha$ method needs a start acceleration. The positions and velocities must satisfy $c(x)=0$ and $\nabla c\cdot v = 0$. The multipliers $\lambda(0)$ are chosen so that also $c''(0) = 0$. With $d = p_1 - p_2$:

$$
c'' = 2\, d \cdot (a_1 - a_2) + 2\, |v_1 - v_2|^2 , \qquad a = f_0 + G\lambda ,
$$

where $f_0$ are the accelerations for $\lambda = 0$ and $G = \partial a/\partial\lambda$. This gives the small linear system $(C G)\,\lambda = -h - C f_0$ with $C = \partial c/\partial p$ and $h_k = 2|v_1-v_2|^2$. All matrices are blocks of the exact Jacobian of c). This is the function `ComputeConsistentStart` in [`mechsystem/mass_spring.hpp`](../../mechsystem/mass_spring.hpp). Without constraints it simply returns $a(0) = f_0$.

#### c) Exact derivative

For a spring with $d = p_1 - p_2$, $r = |d|$, length $l$ and stiffness $k$, the force on mass 1 is $F_1 = -k(1 - l/r)\, d$ and $F_2 = -F_1$. Its derivative is

$$
\frac{\partial F_1}{\partial d} = -K, \qquad K = k\Big[\big(1 - \tfrac{l}{r}\big) I + \tfrac{l}{r^3}\, d\, d^T\Big],
$$

so every spring contributes four $D\times D$ blocks: $-K$ at (1,1), $+K$ at (1,2) and (2,1), $-K$ at (2,2). A constraint contributes $\pm 2\lambda I$ at the same four positions, the columns $\partial F_{1,2}/\partial\lambda = \pm 2d$ and the rows $\partial c/\partial p_{1,2} = \pm 2d^T$. Gravity is constant. At the end each mass row is divided by its mass. Blocks that belong to a fix are skipped (a fix has no unknowns).

The exact derivative (`evaluateDeriv`) was compared with the professor's central differences ($\varepsilon = 10^{-8}$, kept as `evaluateDerivNumerical`) at 5 random states each, for a 2D system (3 masses, 2 springs, 2 constraints, dimension 8) and a 3D system (4 masses, 5 springs, 3 constraints, dimension 15). Positions and $\lambda$ are random ([`src/21.8.1_jacobian_check.cpp`](../../src/21.8.1_jacobian_check.cpp), `results/21.8.1_jacobian_check/jacobian_check.csv`):

| System | $\max\lvert J\rvert$ | $\max\lvert J_{\text{exact}}-J_{\text{num}}\rvert$ over 5 states | relative |
|---|---:|---:|---:|
| 2D, dimension 8 | 18.6 – 26.9 | $4.4\times10^{-7}$ | $\le 2.2\times10^{-8}$ |
| 3D, dimension 15 | 98.6 – 122.2 | $1.4\times10^{-6}$ | $\le 1.2\times10^{-8}$ |

A relative difference of about $10^{-8}$ is the accuracy of central differences with $\varepsilon = 10^{-8}$ (truncation error $\sim\varepsilon^2$, rounding error $\sim 10^{-16}/\varepsilon$), so the exact derivative is correct. It is now used by Newton's method in all solvers.

#### d) Mechanical structures

All structures are solved with `SolveODE_Alpha`, $\rho_\infty = 0.8$, and consistent initial values ([`src/21.8.1_structures.cpp`](../../src/21.8.1_structures.cpp)). For every structure we record the motion, the total energy $E = \sum \tfrac12 m|v|^2 - m\,g\cdot p + \sum_{\text{springs}} \tfrac12 k (|d|-l)^2$ and the constraint violation $\max_k |c_k(x)|$ in every output step (`results/21.8.1_structures/summary.csv`):

| Structure | masses | springs | constraints | $\tau$ | $\max\lvert c\rvert$ | $\max\lvert E - E(0)\rvert$ |
|---|---:|---:|---:|---:|---:|---:|
| double pendulum, springs | 2 | 2 | 0 | $10^{-3}$ | – | $1.1\times10^{-4}$ |
| double pendulum, constraints | 2 | 0 | 2 | $10^{-3}$ | $3.2\times10^{-12}$ | $3.4\times10^{-3}$ |
| chain | 6 | 0 | 6 | $10^{-3}$ | $3.2\times10^{-12}$ | $4.2\times10^{-2}$ |
| spinning top | 3 | 0 | 6 | $5\times10^{-4}$ | $8.3\times10^{-13}$ | $1.5\times10^{-3}$ |
| crane | 11 | 20 | 1 | $10^{-3}$ | $5.3\times10^{-15}$ | $2.6\times10^{-5}$ |

The constraints are satisfied to $10^{-12}$ or better, which is the tolerance of Newton's method ($10^{-10}$) on the residual. The small energy loss is the numerical damping of $\rho_\infty = 0.8$: it is largest for the chain, whose end whips with high velocities.

**Double pendulum: springs replaced by constraints.** The same start position as in a); for the second version both springs are replaced by rods of length 1. With the soft springs (stiffness 10 and 20) the springs stretch a lot and the second mass falls to $y \approx -7.6$. With rods it moves on a much smaller region ($|p_2| \le 2$).

![Double pendulum with springs and with constraints](../../results/21.8.1_structures/plots/double_pendulum.png)

**Chain.** The double pendulum extended to 6 masses and 6 rods of length 1, released horizontally.

![Chain of 6 masses with distance constraints](../../results/21.8.1_structures/plots/chain.png)

**Spinning top.** The tip is a fix at the origin. Three masses ($m=1$) lie on a ring of radius $R=0.5$ at height $h=1$, and 6 rods (3 on the ring, 3 to the tip) make a rigid body. The axis is tilted by $\theta = 0.3$, and the start velocity is the rigid rotation $v = \omega \times p$ with $|\omega| = 30$ about the axis. A rigid rotation does not change distances, so $\nabla c \cdot v = 0$ holds automatically. The top precesses and nutates (the height of the centre of mass oscillates between 0.84 and 0.955). As a check with rigid-body theory ($M = 3$, $I_3 = 3mR^2 = 0.75$, $I_1 = 3m(h^2+R^2/2) = 3.375$): the steady precession rate from $Mgh = \Omega\,(I_3\omega_3 - I_1\Omega\cos\theta)$ is $\Omega = 1.744$ rad/s (slow root). The measured mean precession rate (linear fit of the angle of the centre of mass) is $1.701$ rad/s. The rough fast-top approximation $Mgh/(I_3\omega_3)$ gives $1.308$ rad/s. The measured rate is close to the steady value; it does not have to agree exactly, because our top starts without precession velocity and nutates (`results/21.8.1_structures/spinning_top_precession.csv`).

![Spinning top](../../results/21.8.1_structures/plots/spinning_top.png)

**Crane.** A tower ($x \in [0,2]$, $y \in [0,3]$) and a jib ($x \in [2,4]$, $y \in [2,3]$) built from beams. A beam is a spring with stiffness $k = 10^4$ whose length is the start distance; every square cell has one diagonal. Node masses are 1. A load of mass 2 hangs from the tip of the jib on a rope (distance constraint) that starts at an angle of 0.3 rad. The structure starts unstressed; gravity makes it vibrate around its deflected position (tip displacement between 0 and $-0.33$, mean $-0.16$), while the load swings. We could not choose stiffer beams: for $k/m \ge 10^5$ the rounding error of the residual reaches the Newton tolerance $10^{-10}$ of `SolveODE_Alpha` and Newton's method stops. A first version with a tower of width 1 and a longer jib was too slender for $k = 10^4$ and fell over.

![Crane](../../results/21.8.1_structures/plots/crane.png)

### 21.8.2 Energy and constraints

#### e) Energy of the pendulum over 1000 periods

Pendulum of Exercise 18.6: $\alpha'' = -\tfrac{g}{l}\sin\alpha$, $l = 1$, $g = 9.81$, $\alpha(0) = \pi/4$, $\alpha'(0) = 0$. Its period is

$$
T = 4\sqrt{l/g}\; K\big(\sin\tfrac{\alpha_0}{2}\big) = 2.0862558726 \text{ s},
$$

with the complete elliptic integral $K(k) = \pi / \big(2\,\mathrm{AGM}(1, \sqrt{1-k^2})\big)$ (arithmetic-geometric mean). We simulate 1000 periods with $\tau = T/100$ (100 000 steps). We use explicit Euler, implicit Euler and Crank–Nicolson on the first-order system (our time steppers with `PendulumAD` of 18.6, moved to [`src/pendulum_ad.hpp`](../../src/pendulum_ad.hpp)). Störmer–Verlet works on the second-order equation ([`src/21.8.2_pendulum_energy.cpp`](../../src/21.8.2_pendulum_energy.cpp)).

The Störmer–Verlet method (velocity form) is explicit: one evaluation of the acceleration per step, no Newton's method, no derivative ([`mechsystem/Newmark.hpp`](../../mechsystem/Newmark.hpp)):

$$
v_{n+1/2} = v_n + \tfrac{\tau}{2}\, a(x_n), \qquad
x_{n+1} = x_n + \tau\, v_{n+1/2}, \qquad
v_{n+1} = v_{n+1/2} + \tfrac{\tau}{2}\, a(x_{n+1}).
$$

```cpp
for (int i = 0; i < steps; i++)
  {
    dx += dt/2 * a;
    x += dt * dx;
    rhs->evaluate (x, a);
    dx += dt/2 * a;
    t += dt;
    if (callback) callback(t, x);
  }
```

Energy $E = \tfrac12\alpha'^2 - \tfrac{g}{l}\cos\alpha$, $E(0) = -6.93671752$ (`results/21.8.2_pendulum_energy/summary.csv`, `energy_per_period.csv`):

| Method | $E$ after 1000 periods | $\min E - E(0)$ | $\max E - E(0)$ |
|---|---:|---:|---:|
| Explicit Euler | 1931.34 | 0 | $+1947.4$ |
| Implicit Euler | $-9.81$ | $-2.873$ | 0 |
| Crank–Nicolson | $-6.93689$ | $-3.0\times10^{-4}$ | $+2.5\times10^{-10}$ |
| Störmer–Verlet | $-6.93867$ | $-2.9\times10^{-3}$ | 0 |

![Energy of the pendulum](../../results/21.8.2_pendulum_energy/plots/pendulum_energy.png)

- **Explicit Euler** adds energy in every step: after a few periods the pendulum goes over the top and rotates faster and faster.
- **Implicit Euler** removes energy: the pendulum comes to rest at the bottom ($E = -g/l = -9.81$).
- **Crank–Nicolson** and **Störmer–Verlet** have no energy drift. Their energy error oscillates with the motion (twice per period) and has the same size after 1000 periods as in the first period: in the last period the minimum is $-3.0\times10^{-4}$ (Crank–Nicolson) and $-2.9\times10^{-3}$ (Störmer–Verlet). Both methods are symplectic, or conjugate to a symplectic method in the case of Crank–Nicolson, and of second order. Störmer–Verlet is explicit, so it is much cheaper per step; the price is a larger energy error and a step-size limit (see f).

#### f) Störmer–Verlet for a mass-spring chain: largest stable time step

A chain of 10 masses ($m=1$) and springs ($l=1$, $k=1000$) hangs from a fix ([`src/21.8.2_verlet_chain.cpp`](../../src/21.8.2_verlet_chain.cpp)).

1. **Equilibrium**: Newton's method for $f(x) = 0$ with the exact derivative of c), starting from a slightly stretched vertical chain. For an unstretched chain the lateral stiffness $k(1-l/r)$ is zero and the Jacobian is singular. Result: $|f(x_{eq})| = 1.7\times10^{-12}$, the lowest mass at $y = -10.53955$.
2. **Linearization**: $x'' \approx J\,(x - x_{eq})$ with the exact Jacobian $J$ at $x_{eq}$. The eigenvalues of $-J$ are $\omega_i^2$. For $x'' = -\omega^2 x$, Störmer–Verlet is stable for $\tau\omega < 2$, so
$$
\tau_{\max} = \frac{2}{\omega_{\max}} .
$$
$\omega_{\max}^2$ is computed with the **power iteration** $v \leftarrow Av/|Av|$, $\lambda = v\cdot Av$ with $A = -J$, which converged in 196 iterations.
3. **Experiment**: start at $x_{eq}$ plus a fixed random perturbation of size $10^{-3}$, run 20 000 Störmer–Verlet steps, and call the run unstable if a coordinate moves further than 1 from $x_{eq}$. Bisection on $\tau$ between $0.001$ (stable) and $1$ (unstable), 40 steps.

| Quantity | Value |
|---|---:|
| $\omega_{\max}^2$, power iteration | 3911.145611572 |
| $\omega_{\max}^2$, `numpy.linalg.eigvals` | 3911.145611572 (relative difference $6.5\times10^{-14}$) |
| $\tau_{\max} = 2/\omega_{\max}$ (theory) | 0.0319799664 |
| $\tau_{\max}$ measured by bisection | 0.0319799731 |
| relative difference | $2.1\times10^{-7}$ |

The independent NumPy check ([`src/21.8.2_verlet_chain_plot.py`](../../src/21.8.2_verlet_chain_plot.py), `numpy_check.csv`) also shows that all eigenvalues of $-J$ are real and positive (the smallest is 1.277), so the equilibrium is stable. The measured stability limit agrees with the linear theory to $2\times10^{-7}$. The small difference comes from the finite number of steps and the finite perturbation: close to the limit the growth is very slow.

![Stoermer-Verlet stability](../../results/21.8.2_verlet_chain/plots/verlet_stability.png)

With $\tau = 0.98\,\tau_{\max}$ the deviation stays at the size of the start perturbation; with $\tau = 1.02\,\tau_{\max}$ it grows from $10^{-3}$ to $1.3$ within 25 steps (factor $> 1000$).

#### g) The pendulum as a DAE

One fix at the origin, one mass $m = 1$, one rod of length $l = 1$, gravity, start at $\alpha_0 = \pi/4$ at rest. The unknowns are $(p_x, p_y, \lambda)$:

$$
m\,p'' = m\,g + 2\lambda\, p, \qquad 0 = |p|^2 - l^2 .
$$

**Physical check of $\lambda$.** The rod force (tension) is $T = m g \cos\alpha + m|v|^2/l$. The constraint force $2\lambda p$ has length $2|\lambda| l$ and points to the fix, so $\lambda_{\text{phys}} = -T/(2l)$. At the start $\lambda_{\text{phys}} = -g\cos\alpha_0/2 = -3.468359$, which is exactly the consistent $\lambda(0)$ from `ComputeConsistentStart`. At the lowest point $\lambda_{\text{phys}} = -mg(3 - 2\cos\alpha_0)/(2l) = -7.778$.

We run `SolveODE_Alpha` with $\rho_\infty = 1$ and $\rho_\infty = 0.8$, $\tau = 0.01$, $t \in [0, 10]$, once with the consistent start and once with the inconsistent start $\lambda(0) = 0$, $a(0) = g$ ([`src/21.8.2_pendulum_dae.cpp`](../../src/21.8.2_pendulum_dae.cpp), `results/21.8.2_pendulum_dae/summary.csv`):

| Start | $\rho_\infty$ | reached $t$ | $\max\lvert c\rvert$ | $\max\lvert\lambda-\lambda_{\text{phys}}\rvert$ | for $t>1$ |
|---|---:|---:|---:|---:|---:|
| consistent | 1.0 | 7.40 (Newton failed) | $6.3\times10^{-13}$ | $1.2\times10^{2}$ | $1.2\times10^{2}$ |
| consistent | 0.8 | 10 | $1.3\times10^{-10}$ | $2.4\times10^{-3}$ | $1.6\times10^{-3}$ |
| inconsistent | 1.0 | 2.60 (Newton failed) | $1.7\times10^{-13}$ | $1.1\times10^{2}$ | $1.1\times10^{2}$ |
| inconsistent | 0.8 | 10 | $1.3\times10^{-10}$ | $3.5$ (at $t=0$) | $1.6\times10^{-3}$ |

![Pendulum as DAE](../../results/21.8.2_pendulum_dae/plots/pendulum_dae.png)

- With **$\rho_\infty = 0.8$** the Lagrange parameter follows the physical rod force: the difference is $1.6\times10^{-3}$, and the computed $\lambda$ lies between $-7.779$ and $-3.467$. Even the wrong start $\lambda(0) = 0$ is corrected: the oscillation of $\lambda$ from step to step is damped, and after $t = 1$ the result is the same as with the consistent start. The constraint is satisfied to the Newton tolerance.
- With **$\rho_\infty = 1$** ($\alpha_m = \alpha_f = 1/2$) the method has no numerical damping. The constraint row of the generalized-$\alpha$ equation is $\tfrac12 c(x_{n+1}) + \tfrac12 c(x_n) = 0$. It only fixes the mean of two steps, so an error can alternate from step to step and is not damped. In $\lambda$ this appears as an oscillation with period $2\tau$. With the inconsistent start it is visible from the first step (bottom right of the plot: $\lambda$ jumps between about 0 and $-7$). With the consistent start it starts from rounding errors. The oscillation grows slowly (bottom curve on the top right), until Newton's method does not converge any more (at $t = 7.40$ and $t = 2.60$). The positions and $c(x)$ stay accurate for a long time; only $\lambda$, which is an algebraic variable without its own dynamics, is unstable.

So for constrained systems (index-3 DAEs) the generalized-$\alpha$ method needs numerical damping, $\rho_\infty < 1$. The price is a small energy loss (in d): $3.4\times10^{-3}$ for the double pendulum over 10 s).

### Building and running

```bash
cmake -S . -B build
cmake --build build --target task21
./build/task21
python3 src/21.8.1_structures_plot.py
python3 src/21.8.2_pendulum_energy_plot.py
python3 src/21.8.2_verlet_chain_plot.py
python3 src/21.8.2_pendulum_dae_plot.py
```

`task21` ([`src/21.8_mechanical_main.cpp`](../../src/21.8_mechanical_main.cpp)) calls one function per part: `runJacobianCheck`, `runStructures`, `runPendulumEnergy`, `runVerletChain` and `runPendulumDAE`. The example of a) is the target `test_mass_spring`.
