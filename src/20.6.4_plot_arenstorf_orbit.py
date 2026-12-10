
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

results_dir = Path("results/20.6.4_arenstorf_orbit")
plots_dir = results_dir / "plots"
plots_dir.mkdir(parents=True, exist_ok=True)

data = pd.read_csv(results_dir / "adaptive_orbit.csv")

# Plot 1: Arenstorf orbit trajectory
plt.figure(figsize=(8, 7))

plt.plot(data["x1"], data["x2"], linewidth=1.2)

plt.scatter(
    [data["x1"].iloc[0]],
    [data["x2"].iloc[0]],
    marker="o",
    label="Initial position"
)

plt.scatter(
    [data["x1"].iloc[-1]],
    [data["x2"].iloc[-1]],
    marker="x",
    label="Final position"
)

plt.xlabel(r"$x_1$")
plt.ylabel(r"$x_2$")
plt.title("Arenstorf orbit with adaptive step-size control")
plt.axis("equal")
plt.grid(True)
plt.legend()
plt.tight_layout()

plt.savefig(
    plots_dir / "arenstorf_orbit.png",
    dpi=300
)

plt.show()


# Plot 2: Accepted time-step size over time
# The initial row has tau = 0, so exclude it from the plot.
plot_data = data[data["tau"] > 0]

plt.figure(figsize=(9, 5))

plt.plot(plot_data["t"], plot_data["tau"], linewidth=1.0)

plt.xlabel("Time")
plt.ylabel(r"Time-step size $\tau$")
plt.title("Adaptive time-step size over time")
plt.grid(True)
plt.tight_layout()

plt.savefig(
    plots_dir / "timestep_over_time.png",
    dpi=300
)

plt.show()

print(f"Plots saved in {plots_dir}")
