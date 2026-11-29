
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# --------------------------------------------------
# Select input files
# --------------------------------------------------

if len(sys.argv) == 2:
    filenames = [Path(sys.argv[1])]
elif len(sys.argv) == 1:
    methods = ["explicit", "improved", "implicit", "crank"]
    step_counts = [50, 100, 200, 500]

    filenames = [
        Path("results") / f"{method}_{steps}.txt"
        for method in methods
        for steps in step_counts
    ]
else:
    print("Usage:")
    print("  python3 demos/plotmassspring.py")
    print("  python3 demos/plotmassspring.py results/explicit_100.txt")
    sys.exit(1)

# --------------------------------------------------
# Process each experiment
# --------------------------------------------------

output_dir = Path("results")
output_dir.mkdir(exist_ok=True)

for filename in filenames:

    if not filename.exists():
        print(f"File not found, skipping: {filename}")
        continue

    data = np.loadtxt(filename)

    t = data[:, 0]
    x = data[:, 1]
    v = data[:, 2]

    # Exact solution
    x_exact = np.cos(t)
    v_exact = -np.sin(t)

    # Energy: E = 1/2 * (v^2 + x^2), for m = k = 1
    energy = 0.5 * (x**2 + v**2)

    name = filename.stem

    # Plot 1: Position and velocity over time
    plt.figure()
    plt.plot(t, x, label="Numerical position")
    plt.plot(t, v, label="Numerical velocity")
    plt.plot(t, x_exact, "--", label="Exact position")
    plt.plot(t, v_exact, "--", label="Exact velocity")
    plt.xlabel("Time")
    plt.ylabel("Value")
    plt.title(f"Mass-Spring Time Evolution: {name}")
    plt.legend()
    plt.grid()
    plt.savefig(output_dir / f"{name}_time.png", dpi=150)
    plt.close()

    # Plot 2: Phase portrait
    plt.figure()
    plt.plot(x, v, label="Numerical trajectory")
    plt.plot(x_exact, v_exact, "--", label="Exact trajectory")
    plt.xlabel("Position")
    plt.ylabel("Velocity")
    plt.title(f"Phase Plot: {name}")
    plt.axis("equal")
    plt.legend()
    plt.grid()
    plt.savefig(output_dir / f"{name}_phase.png", dpi=150)
    plt.close()

    # Plot 3: Energy over time
    plt.figure()
    plt.plot(t, energy, label="Numerical energy")
    plt.axhline(0.5, linestyle="--", label="Exact energy")
    plt.xlabel("Time")
    plt.ylabel("Energy")
    plt.title(f"Energy Evolution: {name}")
    plt.legend()
    plt.grid()
    plt.savefig(output_dir / f"{name}_energy.png", dpi=150)
    plt.close()

    print(f"Plots saved for {name} in {output_dir}/")

print("\nAll plots have been processed.")
