import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Exercise 19.5.3: convergence of Runge-Kutta methods
# Input: results/19.5.3_convergence/convergence.csv (written by ./build/task19)

results_dir = Path("results/19.5.3_convergence")
csv_file = results_dir / "convergence.csv"

plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

data = pd.read_csv(csv_file)

methods = [
    "Explicit RK2 (mid-point)",
    "Explicit RK4 (classical)",
    "Gauss-Legendre s=1",
    "Gauss-Legendre s=2",
    "Gauss-Legendre s=3",
    "Radau IIA s=1",
    "Radau IIA s=2",
    "Radau IIA s=3",
]

# Errors below this value are dominated by rounding errors (machine precision),
# so they are plotted but not used for the fit of the order.
ERROR_FLOOR = 1e-12

fig, ax = plt.subplots(figsize=(12, 7))

print("\nMEASURED CONVERGENCE ORDERS (fit over points with error > 1e-12)")
print("-" * 70)

for method in methods:
    method_data = data[data["method"] == method].sort_values("tau")

    tau = method_data["tau"].to_numpy()
    error = method_data["error"].to_numpy()
    expected = method_data["expected_order"].iloc[0]

    # Fit log(error) = p * log(tau) + c, only above the rounding-error floor
    use = error > ERROR_FLOOR
    slope, intercept = np.polyfit(np.log(tau[use]), np.log(error[use]), 1)

    print(f"{method:28s} Measured order = {slope:.4f} (expected: {expected})")

    linestyle = "--" if method.startswith("Explicit") else "-"
    ax.loglog(
        tau,
        error,
        marker="o",
        linestyle=linestyle,
        linewidth=1.8,
        markersize=5,
        label=f"{method} (order {slope:.2f})"
    )

ax.axhline(ERROR_FLOOR, color="gray", linestyle=":", linewidth=1.2,
           label="1e-12: below this, rounding errors dominate")

# Reverse the x-axis so the curves slope downward from left to right
ax.invert_xaxis()

ax.set_xlabel(r"Step size $\tau$")
ax.set_ylabel(r"Final error $\|y_N-y(T)\|_2$")
ax.set_title("Convergence of Runge-Kutta Methods (mass-spring, $T=2\\pi$)")

ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend(fontsize=9, loc="center left", bbox_to_anchor=(1.01, 0.5))
fig.tight_layout()

output_file = plot_dir / "convergence_orders.png"
fig.savefig(output_file, dpi=300)

print("\nPlot saved to:", output_file)

plt.show()
