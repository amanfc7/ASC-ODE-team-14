import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

RESULTS_DIR = "results/17.4.1_electric_network"
PLOT_DIR = os.path.join(RESULTS_DIR, "plots")

os.makedirs(PLOT_DIR, exist_ok=True)

data = pd.read_csv(
    os.path.join(RESULTS_DIR, "electric_network_results.csv")
)

methods = [
    "Explicit Euler",
    "Implicit Euler",
    "Crank-Nicolson",
]

circuits = {
    "R1_C1": {
        "title": "RC circuit: R = 1, C = 1",
        "R": 1.0,
        "C": 1.0,
    },
    "R100_C1e-6": {
        "title": "RC circuit: R = 100, C = 1e-6",
        "R": 100.0,
        "C": 1e-6,
    },
}


def exact_solution(t, R, C):
    """
    Exact solution of:
        Uc' + Uc/(RC) = cos(100*pi*t)/(RC)
        Uc(0) = 0
    """
    omega = 100.0 * np.pi
    a = omega * R * C

    return (
        np.cos(omega * t)
        + a * np.sin(omega * t)
        - np.exp(-t / (R * C))
    ) / (1.0 + a**2)


for circuit_name, parameters in circuits.items():

    circuit_data = data[data["circuit"] == circuit_name]

    fig, axes = plt.subplots(
        3, 1,
        figsize=(12, 12),
        sharex=True
    )

    fig.suptitle(parameters["title"], fontsize=15)

    T = 0.1
    t_exact = np.linspace(0.0, T, 3000)

    R = parameters["R"]
    C = parameters["C"]

    u_exact = exact_solution(t_exact, R, C)

    for ax, method in zip(axes, methods):

        method_data = circuit_data[
            circuit_data["method"] == method
        ]

        for N, group in method_data.groupby("N"):

            group = group.sort_values("time")

            ax.plot(
                group["time"],
                group["voltage"],
                label=f"N = {N}"
            )

        ax.plot(
            t_exact,
            u_exact,
            "k--",
            linewidth=1.5,
            label="Exact solution"
        )

        ax.set_title(method)
        ax.set_ylabel("Capacitor voltage Uc(t) [V]")
        ax.grid(True)
        ax.legend()

        # The explicit method can become unstable for the stiff circuit.
        # Symmetric-log scaling keeps both the oscillations and large
        # unstable values visible.
        if circuit_name == "R100_C1e-6":
            ax.set_yscale("symlog", linthresh=1e-3)

    axes[-1].set_xlabel("Time t [s]")

    plt.tight_layout()

    output_file = os.path.join(
        PLOT_DIR,
        f"{circuit_name}.png"
    )

    plt.savefig(output_file, dpi=200)
    plt.close()

    print(f"Saved {output_file}")


# Display the final voltage results as a table.
summary = pd.read_csv(
    os.path.join(RESULTS_DIR, "electric_network_summary.csv")
)

print("\nFinal capacitor voltages:")
print(
    summary.to_string(
        index=False,
        float_format=lambda x: f"{x:.8e}"
    )
)