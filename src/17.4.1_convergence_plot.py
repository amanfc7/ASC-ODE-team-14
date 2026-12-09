
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Input and output directories
results_dir = Path("results/17.4.1_convergence")
csv_file = results_dir / "convergence_errors.csv"

plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

# Read convergence data
data = pd.read_csv(csv_file)

methods = [
    "Explicit Euler",
    "Improved Euler",
    "Implicit Euler",
    "Crank-Nicolson"
]

expected_orders = {
    "Explicit Euler": 1,
    "Improved Euler": 2,
    "Implicit Euler": 1,
    "Crank-Nicolson": 2
}

fig, ax = plt.subplots(figsize=(9, 6))

print("\nMEASURED CONVERGENCE ORDERS")
print("-" * 55)

for method in methods:
    method_data = data[data["Method"] == method].sort_values("tau")

    tau = method_data["tau"].to_numpy()
    error = method_data["Error"].to_numpy()

    # Fit log(error) = p * log(tau) + c
    slope, intercept = np.polyfit(np.log(tau), np.log(error), 1)

    expected = expected_orders[method]

    print(
        f"{method:20s} "
        f"Measured order = {slope:.4f} "
        f"(expected: {expected})"
    )

    ax.loglog(
        tau,
        error,
        marker="o",
        linewidth=1.8,
        markersize=5,
        label=f"{method} (order {slope:.2f})"
    )

# Reverse the x-axis so the curves slope downward from left to right
ax.invert_xaxis()

ax.set_xlabel(r"Step size $\tau$")
ax.set_ylabel(r"Final error $\|y_N-y(T)\|_2$")
ax.set_title("Convergence of the Time-Stepping Methods")

ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend()
fig.tight_layout()

output_file = plot_dir / "convergence_orders.png"
fig.savefig(output_file, dpi=300)

print("\nPlot saved to:", output_file)

plt.show()
