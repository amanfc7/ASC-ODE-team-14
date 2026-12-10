import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Exercise 21.8.2 g): pendulum as DAE, generalized alpha with rho_inf = 1 and 0.8
# Input: results/21.8.2_pendulum_dae/pendulum_dae.csv (written by ./build/task21)

results_dir = Path("results/21.8.2_pendulum_dae")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

data = pd.read_csv(results_dir / "pendulum_dae.csv")
runs = [("consistent", 1.0, "#257de0", "-"), ("consistent", 0.8, "#f47230", "-"),
        ("inconsistent", 1.0, "#00b894", "--"), ("inconsistent", 0.8, "#6a4ce2", "--")]


def run(start, rho):
    return data[(data["start"] == start) & (data["rhoinf"] == rho)]


fig, axs = plt.subplots(2, 2, figsize=(15, 10))

# (a) lambda and the physical value, consistent start
ax = axs[0, 0]
d = run("consistent", 0.8)
ax.plot(d["t"], d["lambda_phys"], color="black", linewidth=3, alpha=0.3,
        label=r"$\lambda_{phys} = -(mg\cos\alpha + m|v|^2/l)/(2l)$")
for start, rho, color, style in runs[:2]:
    d = run(start, rho)
    ax.plot(d["t"], d["lambda"], color=color, linewidth=1, label=rf"$\lambda$, $\rho_\infty = {rho}$")
ax.set_ylim(-12, 2)
ax.set_xlabel("time t")
ax.set_ylabel(r"Lagrange parameter $\lambda$")
ax.set_title("Consistent start: Lagrange parameter (y-axis cut at -12)")

# (b) error of lambda
ax = axs[0, 1]
for start, rho, color, style in runs:
    d = run(start, rho)
    err = np.abs(d["lambda"] - d["lambda_phys"]).to_numpy()
    use = err > 0
    ax.semilogy(d["t"][use], err[use], style, color=color, linewidth=1,
                label=rf"{start}, $\rho_\infty = {rho}$")
ax.set_xlabel("time t")
ax.set_ylabel(r"$|\lambda - \lambda_{phys}|$")
ax.set_title(r"Error of $\lambda$ (runs with $\rho_\infty = 1$ stop when Newton fails)")

# (c) constraint
ax = axs[1, 0]
for start, rho, color, style in runs:
    d = run(start, rho)
    c = np.abs(d["c"]).to_numpy()
    use = c > 0
    ax.semilogy(d["t"][use], c[use], style, color=color, linewidth=1,
                label=rf"{start}, $\rho_\infty = {rho}$")
ax.set_xlabel("time t")
ax.set_ylabel(r"$|c(x)| = ||p|^2 - l^2|$")
ax.set_title("Constraint violation")

# (d) the first steps of the inconsistent start
ax = axs[1, 1]
d = run("inconsistent", 0.8)
d = d[d["t"] <= 0.3]
ax.plot(d["t"], d["lambda_phys"], color="black", linewidth=3, alpha=0.3, label=r"$\lambda_{phys}$")
for start, rho, color, style in runs[2:]:
    d = run(start, rho)
    d = d[d["t"] <= 0.3]
    ax.plot(d["t"], d["lambda"], "o-", color=color, linewidth=1, markersize=4,
            label=rf"$\lambda$, inconsistent, $\rho_\infty = {rho}$")
ax.set_xlabel("time t")
ax.set_ylabel(r"Lagrange parameter $\lambda$")
ax.set_title(r"Inconsistent start $\lambda(0) = 0$: first 30 steps")

for ax in axs.flat:
    ax.grid(True, which="both", linestyle="--", alpha=0.5)
    ax.legend(fontsize=8, loc="best")

fig.tight_layout()
output_file = plot_dir / "pendulum_dae.png"
fig.savefig(output_file, dpi=300)
print("Plot saved to:", output_file)
plt.show()
