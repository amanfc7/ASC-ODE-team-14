
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

results_dir = Path("results/17.2.2_time_stepping_methods")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

# Representative cases for comparison
cases = [
    ("short_N1000", "Short simulation (T = 4π, N = 1000)"),
    ("long_N1000", "Long simulation (T = 20π, N = 1000)")
]

# Figure 1: Time evolution
fig, axes = plt.subplots(2, 2, figsize=(13, 8))

for col, (case, title) in enumerate(cases):
    euler = np.loadtxt(results_dir / f"explicit_euler_{case}.txt")
    improved = np.loadtxt(results_dir / f"improved_euler_{case}.txt")

    exact_position = np.cos(euler[:, 0])
    exact_velocity = -np.sin(euler[:, 0])

    # Position
    axes[0, col].plot(euler[:, 0], euler[:, 1], label="Explicit Euler")
    axes[0, col].plot(improved[:, 0], improved[:, 1], label="Improved Euler")
    axes[0, col].plot(euler[:, 0], exact_position, "--", label="Exact solution")
    axes[0, col].set_title(title)
    axes[0, col].set_ylabel("Position")
    axes[0, col].legend()
    axes[0, col].grid()

    # Velocity
    axes[1, col].plot(euler[:, 0], euler[:, 2], label="Explicit Euler")
    axes[1, col].plot(improved[:, 0], improved[:, 2], label="Improved Euler")
    axes[1, col].plot(euler[:, 0], exact_velocity, "--", label="Exact solution")
    axes[1, col].set_xlabel("Time")
    axes[1, col].set_ylabel("Velocity")
    axes[1, col].legend()
    axes[1, col].grid()

fig.suptitle("Mass-Spring System: Time Evolution")
fig.tight_layout()
fig.savefig(plot_dir / "17.2.2_time_evolution_comparison.png", dpi=150)
plt.close(fig)

# Figure 2: Phase plots
phase_step_counts = [500, 1000, 2000]
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

for ax, (duration, T, title) in zip(
    axes,
    [
        ("short", 4.0 * np.pi, "Short simulation (T = 4π)"),
        ("long", 20.0 * np.pi, "Long simulation (T = 20π)")
    ]
):
    exact_time = np.linspace(0.0, T, 2000)
    ax.plot(np.cos(exact_time), -np.sin(exact_time), "k--",
            linewidth=2, label="Exact solution")

    for N in phase_step_counts:
        euler = np.loadtxt(results_dir / f"explicit_euler_{duration}_N{N}.txt")
        improved = np.loadtxt(results_dir / f"improved_euler_{duration}_N{N}.txt")

        ax.plot(
            euler[:, 1], euler[:, 2],
            linestyle="--", linewidth=1.5,
            label=f"Explicit Euler, N={N}"
        )

        styles = {
            500: ("-", "*"),
            1000: ("--", "o"),
            2000: (":", "^")
        }

        linestyle, marker = styles[N]

        ax.plot(
            improved[:, 1], improved[:, 2],
            linestyle=linestyle,
            linewidth=1.8,
            marker=marker,
            markersize=3,
            markevery=100,
            label=f"Improved Euler, N={N}"
        )

    ax.set_title(title)
    ax.set_xlabel("Position")
    ax.set_ylabel("Velocity")
    ax.legend(fontsize=8)
    ax.grid()
    ax.set_aspect("equal", adjustable="datalim")

fig.suptitle("Mass-Spring System: Phase Plots")
fig.tight_layout()
fig.savefig(plot_dir / "17.2.2_phase_plot_comparison.png", dpi=150)
plt.close(fig)

# Figure 3: Convergence comparison
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

for ax, (duration, T, title) in zip(
    axes,
    [
        ("short", 4.0 * np.pi, "Short simulation (T = 4π)"),
        ("long", 20.0 * np.pi, "Long simulation (T = 20π)")
    ]
):
    euler_errors, improved_errors, step_sizes = [], [], []

    for N in [100, 200, 500, 1000, 2000]:
        tau = T / N
        step_sizes.append(tau)

        euler = np.loadtxt(results_dir / f"explicit_euler_{duration}_N{N}.txt")
        improved = np.loadtxt(results_dir / f"improved_euler_{duration}_N{N}.txt")

        exact_x, exact_v = np.cos(T), -np.sin(T)

        euler_error = np.sqrt(
            (euler[-1, 1] - exact_x) ** 2 +
            (euler[-1, 2] - exact_v) ** 2
        )
        improved_error = np.sqrt(
            (improved[-1, 1] - exact_x) ** 2 +
            (improved[-1, 2] - exact_v) ** 2
        )

        euler_errors.append(euler_error)
        improved_errors.append(improved_error)

    step_sizes = np.array(step_sizes)
    euler_errors = np.array(euler_errors)
    improved_errors = np.array(improved_errors)

    ax.loglog(step_sizes, euler_errors, "o-", label="Explicit Euler")
    ax.loglog(step_sizes, improved_errors, "s-", label="Improved Euler")

    # Reference slopes for first- and second-order convergence
    reference_tau = np.array([step_sizes.min(), step_sizes.max()])
    euler_reference = euler_errors[-1] * reference_tau / step_sizes.min()
    improved_reference = improved_errors[-1] * (reference_tau / step_sizes.min()) ** 2

    ax.loglog(reference_tau, euler_reference, "--", label="Reference slope: order 1")
    ax.loglog(reference_tau, improved_reference, "--", label="Reference slope: order 2")

    ax.set_title(title)
    ax.set_xlabel("Step size τ")
    ax.set_ylabel("Final solution error")
    ax.legend()
    ax.grid(True, which="both")

fig.suptitle("Convergence of Explicit Euler and Improved Euler")
fig.tight_layout()
fig.savefig(plot_dir / "17.2.2_convergence_comparison.png", dpi=150)
plt.close(fig)

print("All three comparison figures saved in:", plot_dir)
