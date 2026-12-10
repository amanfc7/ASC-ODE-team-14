import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# Exercise 21.8.1 b), d): motion of the constrained structures and the constraint check
# Input: results/21.8.1_structures/*.csv (written by ./build/task21)

results_dir = Path("results/21.8.1_structures")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
GRAY = "#9c9c9c"


def load(name):
    data = pd.read_csv(results_dir / f"{name}.csv")
    links = pd.read_csv(results_dir / f"{name}_links.csv")
    fixes = pd.read_csv(results_dir / f"{name}_fixes.csv")
    return data, links, fixes


def node_xy(row, fixes, node, axes=("x", "y")):
    # node >= 0: mass number, node < 0: fix number -1-node
    if node >= 0:
        return [row[f"m{node}_{a}"] for a in axes]
    return [fixes.iloc[-1 - node][a] for a in axes]


def draw_structure(ax, row, links, fixes, color, label=None, axes=("x", "y")):
    for k, link in links.iterrows():
        p1 = node_xy(row, fixes, link.node1, axes)
        p2 = node_xy(row, fixes, link.node2, axes)
        style = "-" if link.kind == "rod" else ":"
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], style, color=color, linewidth=2,
                label=label if k == 0 else None)
    masses = [c[:-2] for c in row.index if c.endswith("_" + axes[0]) and c.startswith("m")]
    ax.plot([row[m + "_" + axes[0]] for m in masses], [row[m + "_" + axes[1]] for m in masses],
            "o", color=color, markersize=6)
    ax.plot(fixes[axes[0]], fixes[axes[1]], "s", color="black", markersize=7)


def plot_constraint(ax, data, label=None, color=COLORS[0]):
    c = data["max_abs_c"].to_numpy()
    use = c > 0   # log scale: leave out exact zeros (t = 0)
    ax.semilogy(data["t"][use], c[use], color=color, linewidth=1, label=label)
    ax.set_xlabel("time t")
    ax.set_ylabel(r"$\max_k |c_k(x)|$")
    ax.grid(True, which="both", linestyle="--", alpha=0.5)


# 1./2. double pendulum: springs vs distance constraints
springs, _, _ = load("double_pendulum_springs")
rods, rod_links, rod_fixes = load("double_pendulum_constraints")

fig, axs = plt.subplots(1, 2, figsize=(13, 5.5))
ax = axs[0]
ax.plot(springs["m1_x"], springs["m1_y"], color=COLORS[0], linewidth=0.8,
        label="mass 2, springs (k = 10, 20)")
ax.plot(rods["m1_x"], rods["m1_y"], color=COLORS[1], linewidth=0.8,
        label="mass 2, distance constraints")
draw_structure(ax, rods.iloc[0], rod_links, rod_fixes, "black", label="start position")
ax.set_aspect("equal")
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Double pendulum, path of the second mass (t = 0..10)")
ax.grid(True, linestyle="--", alpha=0.5)
ax.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)

plot_constraint(axs[1], rods, color=COLORS[1])
axs[1].set_title("Constraint violation, double pendulum with constraints")
fig.tight_layout()
fig.savefig(plot_dir / "double_pendulum.png", dpi=300)

# 3. chain: snapshots
chain, chain_links, chain_fixes = load("chain")
fig, axs = plt.subplots(1, 2, figsize=(13, 5.5))
ax = axs[0]
for i, t in enumerate([0.0, 0.4, 0.8, 1.2, 1.6, 2.0]):
    row = chain.iloc[(chain["t"] - t).abs().argmin()]
    draw_structure(ax, row, chain_links, chain_fixes, COLORS[i], label=f"t = {row.t:.1f}")
ax.set_aspect("equal")
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Chain of 6 masses with distance constraints")
ax.grid(True, linestyle="--", alpha=0.5)
ax.legend(fontsize=9, loc="center left", bbox_to_anchor=(1.01, 0.5))
plot_constraint(axs[1], chain)
axs[1].set_title("Constraint violation, chain")
fig.tight_layout()
fig.savefig(plot_dir / "chain.png", dpi=300)

# 4. spinning top: center of mass
top, top_links, top_fixes = load("spinning_top")
cm = {a: (top[f"m0_{a}"] + top[f"m1_{a}"] + top[f"m2_{a}"]) / 3 for a in "xyz"}
t = top["t"].to_numpy()

# precession rate: slope of the angle of the center of mass in the x-y plane
angle = np.unwrap(np.arctan2(cm["y"], cm["x"]))
rate = np.polyfit(t, angle, 1)[0]
# theory (rigid body): M = 3, h = 1 (center of mass above the tip), R = 0.5, spin 30, tilt 0.3
#   I3 = 3 m R^2 (about the axis),  I1 = 3 m (h^2 + R^2/2) (about a perpendicular axis through the tip)
#   steady precession:  M g h = Omega (I3 omega3 - I1 Omega cos(theta)),  slow root
#   fast-top approximation:  Omega = M g h / (I3 omega3)
M, g, h, R, spin, theta = 3, 9.81, 1.0, 0.5, 30, 0.3
I3 = 3 * R**2
I1 = 3 * (h**2 + R**2 / 2)
steady = (I3 * spin - np.sqrt((I3 * spin)**2 - 4 * I1 * np.cos(theta) * M * g * h)) / (2 * I1 * np.cos(theta))
fast = M * g * h / (I3 * spin)
print(f"Spinning top: measured mean precession rate = {rate:.4f} rad/s, steady precession "
      f"(slow root) = {steady:.4f} rad/s, fast-top approximation = {fast:.4f} rad/s")
pd.DataFrame({"measured_precession_rate": [rate], "steady_precession_slow_root": [steady],
              "fast_top_approximation": [fast]}).to_csv(
    results_dir / "spinning_top_precession.csv", index=False, float_format="%.6f")

fig, axs = plt.subplots(1, 3, figsize=(16, 5))
ax = axs[0]
ax.plot(cm["x"], cm["y"], color=COLORS[0], linewidth=1, label="center of mass")
draw_structure(ax, top.iloc[0], top_links, top_fixes, GRAY, label="top at t = 0 (seen from above)")
ax.set_aspect("equal")
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Spinning top: precession (view from above)")
ax.grid(True, linestyle="--", alpha=0.5)
ax.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.13))
ax = axs[1]
ax.plot(t, cm["z"], color=COLORS[0], linewidth=1)
ax.set_xlabel("time t")
ax.set_ylabel("height of the center of mass")
ax.set_title("Nutation")
ax.grid(True, linestyle="--", alpha=0.5)
plot_constraint(axs[2], top)
axs[2].set_title("Constraint violation, spinning top")
fig.tight_layout()
fig.savefig(plot_dir / "spinning_top.png", dpi=300)

# 5. crane
crane, crane_links, crane_fixes = load("crane")
tip, load_mass = 8, 10       # mass numbers of the jib tip and of the load (see 21.8.1_structures.cpp)
fig, axs = plt.subplots(1, 3, figsize=(17, 5))
ax = axs[0]
draw_structure(ax, crane.iloc[0], crane_links, crane_fixes, GRAY, label="beams (springs) at t = 0")
ax.plot(crane[f"m{load_mass}_x"], crane[f"m{load_mass}_y"], color=COLORS[1], linewidth=1,
        label="path of the load (rope = constraint)")
ax.set_aspect("equal")
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Crane")
ax.grid(True, linestyle="--", alpha=0.5)
ax.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.13))
ax = axs[1]
ax.plot(crane["t"], crane[f"m{tip}_y"] - crane[f"m{tip}_y"].iloc[0], color=COLORS[0], linewidth=1)
ax.set_xlabel("time t")
ax.set_ylabel("vertical displacement of the jib tip")
ax.set_title("Vibration of the jib tip")
ax.grid(True, linestyle="--", alpha=0.5)
plot_constraint(axs[2], crane)
axs[2].set_title("Constraint violation, crane rope")
fig.tight_layout()
fig.savefig(plot_dir / "crane.png", dpi=300)

print("Plots saved to:", plot_dir)
plt.show()
