
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# Results and plot directories

results_dir = Path("results/17.4.1_time_stepping_methods")
plot_dir = results_dir / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)


# Methods to compare
methods = {
    "Explicit Euler": "explicit_euler",
    "Implicit Euler": "implicit_euler",
    "Crank-Nicolson": "crank_nicolson"
}


# Figure 1: Time evolution

cases = [
    ("short_N1000", "Short simulation (T = 4π, N = 1000)"),
    ("long_N1000", "Long simulation (T = 20π, N = 1000)")
]

fig, axes = plt.subplots(2, 2, figsize=(13, 8))

for col, (case, title) in enumerate(cases):

    data = {}

    for method_name, filename_prefix in methods.items():

        data[method_name] = np.loadtxt(
            results_dir / f"{filename_prefix}_{case}.txt"
        )

    reference_data = data["Explicit Euler"]

    exact_position = np.cos(reference_data[:, 0])
    exact_velocity = -np.sin(reference_data[:, 0])

    # Position
    for method_name, values in data.items():

        axes[0, col].plot(
            values[:, 0],
            values[:, 1],
            label=method_name
        )

    axes[0, col].plot(
        reference_data[:, 0],
        exact_position,
        "k--",
        linewidth=2,
        label="Exact solution"
    )

    axes[0, col].set_title(title)
    axes[0, col].set_ylabel("Position")
    axes[0, col].legend()
    axes[0, col].grid()

    # Velocity
    for method_name, values in data.items():

        axes[1, col].plot(
            values[:, 0],
            values[:, 2],
            label=method_name
        )

    axes[1, col].plot(
        reference_data[:, 0],
        exact_velocity,
        "k--",
        linewidth=2,
        label="Exact solution"
    )

    axes[1, col].set_xlabel("Time")
    axes[1, col].set_ylabel("Velocity")
    axes[1, col].legend()
    axes[1, col].grid()


fig.suptitle("Mass-Spring System: Time Evolution")
fig.tight_layout()
fig.savefig(
    plot_dir / "17.4.1_time_evolution_comparison.png",
    dpi=150
)
plt.close(fig)


# Figure 2: Phase plots

phase_step_counts = [500, 1000, 2000]

# Different line styles distinguish the methods
line_styles = {
    "Explicit Euler": "-",
    "Implicit Euler": "--",
    "Crank-Nicolson": ":"
}

# Different markers distinguish the step counts
markers = {
    500: "o",
    1000: "s",
    2000: "^"
}

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

for ax, (duration, T, title) in zip(
    axes,
    [
        ("short", 4.0 * np.pi, "Short simulation (T = 4π)"),
        ("long", 20.0 * np.pi, "Long simulation (T = 20π)")
    ]
):

    exact_time = np.linspace(0.0, T, 2000)

    ax.plot(
        np.cos(exact_time),
        -np.sin(exact_time),
        "k--",
        linewidth=2,
        label="Exact solution"
    )

    for method_name, filename_prefix in methods.items():

        for N in phase_step_counts:

            values = np.loadtxt(
                results_dir /
                f"{filename_prefix}_{duration}_N{N}.txt"
            )

            ax.plot(
                values[:, 1],
                values[:, 2],
                linestyle=line_styles[method_name],
                marker=markers[N],
                markevery=max(1, len(values) // 15),
                markersize=4,
                linewidth=1.5,
                label=f"{method_name}, N={N}"
            )

    ax.set_title(title)
    ax.set_xlabel("Position")
    ax.set_ylabel("Velocity")
    ax.legend(fontsize=8)
    ax.grid()
    ax.set_aspect("equal", adjustable="datalim")


fig.suptitle("Mass-Spring System: Phase Plots")
fig.tight_layout()
fig.savefig(
    plot_dir / "17.4.1_phase_plot_comparison.png",
    dpi=150
)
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

    errors = {
        method_name: []
        for method_name in methods
    }

    step_sizes = []

    for N in [100, 200, 500, 1000, 2000]:

        tau = T / N
        step_sizes.append(tau)

        # Exact solution at final time
        exact_x = np.cos(T)
        exact_v = -np.sin(T)

        for method_name, filename_prefix in methods.items():

            values = np.loadtxt(
                results_dir /
                f"{filename_prefix}_{duration}_N{N}.txt"
            )

            final_x = values[-1, 1]
            final_v = values[-1, 2]

            # Euclidean error compared with exact solution
            solution_error = np.sqrt(
                (final_x - exact_x) ** 2 +
                (final_v - exact_v) ** 2
            )

            errors[method_name].append(solution_error)

    step_sizes = np.array(step_sizes)

    for method_name, error_values in errors.items():

        ax.loglog(
            step_sizes,
            error_values,
            "o-",
            label=method_name
        )

    # Reference slopes:
    # Explicit Euler: order 1
    # Implicit Euler: order 1
    # Crank-Nicolson: order 2

    reference_tau = np.array([
        step_sizes.min(),
        step_sizes.max()
    ])

    reference_orders = {
        "Explicit Euler": 1,
        "Implicit Euler": 1,
        "Crank-Nicolson": 2
    }

    for method_name, order in reference_orders.items():

        error_values = np.array(errors[method_name])

        # Anchor reference line at the smallest step size
        reference_error = (
            error_values[-1] *
            (reference_tau / step_sizes.min()) ** order
        )

        ax.loglog(
            reference_tau,
            reference_error,
            "--",
            label=f"{method_name} reference: order {order}"
        )

    ax.set_title(title)
    ax.set_xlabel("Step size τ")
    ax.set_ylabel("Final solution error")
    ax.legend(fontsize=8)
    ax.grid(True, which="both")


fig.suptitle("Convergence of the Three Time-Stepping Methods")
fig.tight_layout()
fig.savefig(
    plot_dir / "17.4.1_convergence_comparison.png",
    dpi=150
)
plt.close(fig)


print("All three comparison figures saved in:", plot_dir)
