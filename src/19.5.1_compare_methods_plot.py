import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Exercise 19.5.1: comparison of Runge-Kutta methods on the RC circuit and the pendulum
# Input: results/19.5.1_compare_methods/*.csv (written by ./build/task19)

results_dir = Path("results/19.5.1_compare_methods")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

methods = [
    "Explicit RK4",
    "Gauss-Legendre s=1",
    "Gauss-Legendre s=2",
    "Gauss-Legendre s=3",
    "Radau IIA s=1",
    "Radau IIA s=2",
    "Radau IIA s=3",
]


def style(method):
    if method.startswith("Explicit"):
        return dict(color="black", linestyle="--")
    if method.startswith("Gauss"):
        return dict(linestyle="-")
    return dict(linestyle="-.")


# Figure 1: final error of the RC circuit for both parameter sets
summary = pd.read_csv(results_dir / "rc_circuit_summary.csv")
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
titles = {"R1_C1": "RC circuit, R = 1, C = 1 (non-stiff)",
          "R100_C1e-6": "RC circuit, R = 100, C = 1e-6 (stiff)"}

for ax, circuit in zip(axes, ["R1_C1", "R100_C1e-6"]):
    for method in methods:
        d = summary[(summary["circuit"] == circuit) & (summary["method"] == method)].sort_values("N")
        N = d["N"].to_numpy()
        err = d["error"].to_numpy()
        stable = err < 1e3          # explicit RK4 blows up for large steps in the stiff case
        ax.loglog(N[stable], err[stable], marker="o", label=method, **style(method))
    ax.set_xlabel("Number of steps N  (T = 0.1)")
    ax.set_ylabel(r"Final error $|U_{C,N} - U_C(T)|$")
    ax.set_title(titles[circuit])
    ax.grid(True, which="both", linestyle="--", alpha=0.5)

axes[1].text(0.42, 0.90, "Explicit RK4 is unstable for N = 50, 100, 200\n(error > 1e180, not shown)",
             transform=axes[1].transAxes, fontsize=9)
axes[1].legend(fontsize=9)
fig.tight_layout()
fig.savefig(plot_dir / "rc_circuit_error.png", dpi=300)


# Figure 2: stiff RC circuit with large steps (N = 50): Gauss-Legendre vs Radau IIA
history = pd.read_csv(results_dir / "rc_circuit_stiff_N50.csv")
fig, ax = plt.subplots(figsize=(10, 6))
exact = history[history["method"] == "Radau IIA s=1"]
t_fine = np.linspace(0, 0.1, 2000)
k, w = 1.0 / (100 * 1e-6), 100 * np.pi
u_fine = (k**2 * np.cos(w * t_fine) + k * w * np.sin(w * t_fine) - k**2 * np.exp(-k * t_fine)) / (k**2 + w**2)
ax.plot(t_fine, u_fine, color="gray", linewidth=3, alpha=0.5, label="exact")
for method in ["Gauss-Legendre s=1", "Radau IIA s=1", "Gauss-Legendre s=2", "Radau IIA s=2"]:
    d = history[history["method"] == method]
    ax.plot(d["time"], d["voltage"], marker="o", markersize=3, label=method, **style(method))
ax.set_xlabel("Time t")
ax.set_ylabel(r"Capacitor voltage $U_C$")
ax.set_title(r"Stiff RC circuit with large steps (N = 50, $\tau k$ = 20)")
ax.grid(True, linestyle="--", alpha=0.5)
ax.legend()
fig.tight_layout()
fig.savefig(plot_dir / "rc_circuit_stiff_N50.png", dpi=300)


# Figure 3: pendulum energy error over time
energy = pd.read_csv(results_dir / "pendulum_energy.csv")
fig, ax = plt.subplots(figsize=(10, 6))
for method in methods:
    d = energy[energy["method"] == method]
    t = d["time"].to_numpy()
    e = np.abs(d["energy_error"].to_numpy())
    ax.semilogy(t[1:], e[1:], label=method, linewidth=1.2, **style(method))
ax.set_xlabel("Time t")
ax.set_ylabel(r"Energy error $|E(t) - E(0)|$")
ax.set_title(r"Pendulum ($l=1$, $g=9.81$, $\alpha_0=\pi/4$), $\tau = 0.1$")
ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend(fontsize=9)
fig.tight_layout()
fig.savefig(plot_dir / "pendulum_energy.png", dpi=300)

print("Plots saved to:", plot_dir)
plt.show()
