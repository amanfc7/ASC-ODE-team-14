# 18.6 Exercise: Test the AutoDiff Class for the Pendulum

The pendulum is modeled by the nonlinear second-order ODE

$$
\alpha''(t)=-\frac{g}{l}\sin(\alpha(t)),
\qquad
\alpha(t_0)=\alpha_0,
\qquad
\alpha'(t_0)=\alpha'_0,
$$

where $\alpha$ is the angular displacement, $l$ is the pendulum length, and $g$ is gravitational acceleration.

## First-Order Formulation

Introduce the state variables

$$
x_0=\alpha,
\qquad
x_1=\alpha'.
$$

Then the second-order equation becomes the first-order system $x'=f(x)$ in $\mathbb{R}^2$:

$$
\begin{aligned}
x_0' &= x_1,\\
x_1' &= -\frac{g}{l}\sin(x_0).
\end{aligned}
$$

The right-hand side is implemented once as a template. It is evaluated with `double` for function values and with `AutoDiff<2>` to compute the Jacobian:

```cpp
template <typename T>
void T_evaluate(VectorView<T> x, VectorView<T> f) const
{
    f(0) = x(1);
    f(1) = T(-m_gravity / m_length) * sin(x(0));
}
```

Seeding the two state components as independent variables yields

$$
J_f(x)=
\begin{pmatrix}
0 & 1\\
-\frac{g}{l}\cos(x_0) & 0
\end{pmatrix}.
$$

This Jacobian is used by Newton's method in the implicit Euler and Crank–Nicolson time-steppers.

## Jacobian Check

For $x=(\alpha,\omega)$, compare the automatically computed Jacobian at a chosen state against

$$
J_f(x)=\begin{pmatrix}0&1\\-\frac{g}{l}\cos(\alpha)&0\end{pmatrix}.
$$

This exercise tests the first-order right-hand side and its `AutoDiff<2>` Jacobian; it does not require trajectory plots.
