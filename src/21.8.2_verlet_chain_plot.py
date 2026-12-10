import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Exercise 21.8.2 f): largest stable time step of Stoermer-Verlet for a chain
# Input: results/21.8.2_verlet_chain/*.csv (written by ./build/task21)
# Independent check of the power iteration: all eigenvalues of -J with numpy.

results_dir = Path("results/21.8.2_verlet_chain")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

summary = pd.read_csv(results_dir / "summary.csv")
J = np.loadtxt(results_dir / "jacobian.csv", delimiter=",")
eig = np.linalg.eigvals(-J)
omega2_numpy = np.max(eig.real)
omega2_power = summary["omega_max_sq"].iloc[0]
tau_numpy = 2 / np.sqrt(omega2_numpy)

print(f"numpy:           omega_max^2 = {omega2_numpy:.12f}, tau_max = {tau_numpy:.10f}")
print(f"power iteration: omega_max^2 = {omega2_power:.12f}, "
      f"relative difference = {(omega2_power - omega2_numpy) / omega2_numpy:.3e}")
print(f"largest imaginary part of the eigenvalues: {np.max(np.abs(eig.imag)):.3e}, "
      f"smallest eigenvalue: {np.min(eig.real):.6f}")
pd.DataFrame({
    "omega_max_sq_numpy": [omega2_numpy],
    "omega_max_sq_power_iteration": [omega2_power],
    "relative_difference": [(omega2_power - omega2_numpy) / omega2_numpy],
    "tau_max_numpy": [tau_numpy],
    "smallest_eigenvalue": [np.min(eig.real)],
    "max_abs_imaginary_part": [np.max(np.abs(eig.imag))],
}).to_csv(results_dir / "numpy_check.csv", index=False, float_format="%.12g")

dev = pd.read_csv(results_dir / "deviation.csv")
bis = pd.read_csv(results_dir / "bisection.csv")
tau_theory = summary["tau_theory"].iloc[0]

fig, axs = plt.subplots(1, 2, figsize=(14, 5.5))

ax = axs[0]
for factor, color in [(0.98, "#257de0"), (1.02, "#f47230")]:
    d = dev[dev["factor"] == factor]
    ax.semilogy(d["step"], d["max_deviation"], color=color, linewidth=1.5,
                label=rf"$\tau = {factor}\,\tau_{{max}}$")
ax.set_xlabel("time step n")
ax.set_ylabel(r"$\max_i |x_i - x_{eq,i}|$")
ax.set_title("Stoermer-Verlet below and above the stability limit")
ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend(fontsize=9, loc="upper left")

ax = axs[1]
ax.semilogy(bis["iteration"], np.abs(bis["tau"] - tau_theory) / tau_theory, "o-",
            color="#257de0", linewidth=1.5, markersize=5)
ax.set_xlabel("bisection step")
ax.set_ylabel(r"$|\tau - 2/\omega_{max}| \;/\; (2/\omega_{max})$")
ax.set_title(r"Bisection: tested $\tau$ approaches $2/\omega_{max}$")
ax.grid(True, which="both", linestyle="--", alpha=0.5)

fig.tight_layout()
output_file = plot_dir / "verlet_stability.png"
fig.savefig(output_file, dpi=300)
print("Plot saved to:", output_file)
plt.show()
