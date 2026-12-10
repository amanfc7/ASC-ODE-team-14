
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import numpy as np

# Result directories
results_dir = Path("results/20.6.5_oregonator")
plots_dir = results_dir / "plots"
plots_dir.mkdir(parents=True, exist_ok=True)

# Load numerical results
explicit = pd.read_csv(results_dir / "explicit_solution.csv")
implicit = pd.read_csv(results_dir / "implicit_solution.csv")

# Concentrations to plot
concentrations = [
    ("c1", r"$c_1$"),
    ("c2", r"$c_2$"),
    ("c3", r"$c_3$"),
    ("c4", r"$c_4$"),
    ("c5", r"$c_5$")
]

# Create one subplot for each concentration
fig, axes = plt.subplots(
    5, 1,
    figsize=(10, 14),
    sharex=True
)

for ax, (column, label) in zip(axes, concentrations):

    # Keep only positive values for logarithmic plotting.
    explicit_values = explicit[column].where(
        explicit[column] > 0
    )
    implicit_values = implicit[column].where(
        implicit[column] > 0
    )

    ax.semilogy(
        explicit["t"],
        explicit_values,
        label="Bogacki-Shampine 3(2)",
        linewidth=1.0
    )

    ax.semilogy(
        implicit["t"],
        implicit_values,
        "--",
        label="Implicit Euler + Radau IIA",
        linewidth=1.0
    )

    ax.set_ylabel(label)
    ax.grid(True, which="both")
    ax.legend()

axes[-1].set_xlabel("Time")

fig.suptitle(
    "Oregonator concentrations: explicit vs implicit methods"
)

fig.tight_layout()

# Save the figure
plot_file = plots_dir / "concentrations.png"

fig.savefig(
    plot_file,
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print(f"Plot saved to: {plot_file}")
