import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Exercise 21.8.2 e): energy of the pendulum over 1000 periods
# Input: results/21.8.2_pendulum_energy/energy.csv (written by ./build/task21)

results_dir = Path("results/21.8.2_pendulum_energy")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

data = pd.read_csv(results_dir / "energy.csv")
methods = ["Explicit Euler", "Implicit Euler", "Crank-Nicolson", "Stoermer-Verlet"]
COLORS = {"Explicit Euler": "#257de0", "Implicit Euler": "#f47230",
          "Crank-Nicolson": "#00b894", "Stoermer-Verlet": "#6a4ce2"}
E0 = data["energy"].iloc[0]
summary = pd.read_csv(results_dir / "summary.csv")
period = 100 * summary["tau"].iloc[0]     # tau = T/100 in task21

fig, axs = plt.subplots(3, 1, figsize=(12, 13))

# (a) all methods
ax = axs[0]
for m in methods:
    d = data[data["method"] == m]
    ax.plot(d["t"] / period, d["energy"], color=COLORS[m], linewidth=1.5, label=m)
ax.set_yscale("symlog", linthresh=10)
ax.set_ylabel(r"energy $E = \frac{1}{2}\alpha'^2 - \frac{g}{l}\cos\alpha$")
ax.set_title(r"Pendulum, 1000 periods, $\tau = T/100$: all methods (symmetric log scale)")

# (b) the two methods without drift, whole time: min and max of E - E(0) in every period
ax = axs[1]
per_period = pd.read_csv(results_dir / "energy_per_period.csv")
for m in ["Crank-Nicolson", "Stoermer-Verlet"]:
    d = per_period[per_period["method"] == m]
    ax.fill_between(d["period"], d["min_energy"] - E0, d["max_energy"] - E0,
                    color=COLORS[m], alpha=0.35, linewidth=0)
    ax.plot(d["period"], d["min_energy"] - E0, color=COLORS[m], linewidth=1.5,
            label=f"{m}: min and max in each period")
    ax.plot(d["period"], d["max_energy"] - E0, color=COLORS[m], linewidth=1.5)
ax.set_ylabel(r"$E(t) - E(0)$")
ax.set_title("Crank-Nicolson and Stoermer-Verlet: energy error stays bounded (no drift)")

# (c) first 5 periods, every step
ax = axs[2]
for m in ["Crank-Nicolson", "Stoermer-Verlet"]:
    d = data[(data["method"] == m) & (data["t"] <= 5 * period)]
    ax.plot(d["t"] / period, d["energy"] - E0, color=COLORS[m], linewidth=1.5, label=m)
ax.set_ylabel(r"$E(t) - E(0)$")
ax.set_title("First 5 periods: the energy error oscillates with the motion")

for ax in axs:
    ax.set_xlabel("time in periods $t/T$")
    ax.grid(True, which="both", linestyle="--", alpha=0.5)
    ax.legend(fontsize=9, loc="center left", bbox_to_anchor=(1.01, 0.5))

fig.tight_layout()
output_file = plot_dir / "pendulum_energy.png"
fig.savefig(output_file, dpi=300)
print("Plot saved to:", output_file)
plt.show()
