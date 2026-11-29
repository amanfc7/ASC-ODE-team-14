
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

methods = ["explicit", "improved", "implicit", "crank"]
step_counts = [50, 100, 200, 500]

output_dir = Path("results")
output_dir.mkdir(exist_ok=True)

for steps in step_counts:
    plt.figure()

    for method in methods:
        filename = output_dir / f"{method}_{steps}.txt"
        data = np.loadtxt(filename)
        t, x, v = data[:, 0], data[:, 1], data[:, 2]

        plt.plot(t, x, label=method.capitalize())

    t_exact = np.linspace(0, 4 * np.pi, 1000)
    plt.plot(t_exact, np.cos(t_exact), "k--", label="Exact")

    plt.xlabel("Time")
    plt.ylabel("Position")
    plt.title(f"Position comparison ({steps} steps)")
    plt.legend()
    plt.grid()
    plt.savefig(output_dir / f"comparison_time_{steps}.png", dpi=150)
    plt.close()

    plt.figure()

    for method in methods:
        filename = output_dir / f"{method}_{steps}.txt"
        data = np.loadtxt(filename)
        x, v = data[:, 1], data[:, 2]

        plt.plot(x, v, label=method.capitalize())

    theta = np.linspace(0, 2 * np.pi, 1000)
    plt.plot(np.cos(theta), -np.sin(theta), "k--", label="Exact")

    plt.xlabel("Position")
    plt.ylabel("Velocity")
    plt.title(f"Phase comparison ({steps} steps)")
    plt.axis("equal")
    plt.legend()
    plt.grid()
    plt.savefig(output_dir / f"comparison_phase_{steps}.png", dpi=150)
    plt.close()

    plt.figure()

    for method in methods:
        filename = output_dir / f"{method}_{steps}.txt"
        data = np.loadtxt(filename)
        t, x, v = data[:, 0], data[:, 1], data[:, 2]

        energy = 0.5 * (x**2 + v**2)
        plt.plot(t, energy, label=method.capitalize())

    plt.axhline(0.5, color="black", linestyle="--", label="Exact")
    plt.xlabel("Time")
    plt.ylabel("Energy")
    plt.title(f"Energy comparison ({steps} steps)")
    plt.legend()
    plt.grid()
    plt.savefig(output_dir / f"comparison_energy_{steps}.png", dpi=150)
    plt.close()

    print(f"Comparison plots saved for {steps} steps.")

print("All combined comparison plots have been generated.")
