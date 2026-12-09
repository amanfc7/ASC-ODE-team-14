from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


project_dir = Path(__file__).resolve().parents[1]
results_dir = project_dir / "results" / "18.5_legendre_polynomials"
plot_dir = results_dir / "plots"
data_path = results_dir / "legendre_polynomials.txt"
plot_dir.mkdir(parents=True, exist_ok=True)
headers = data_path.read_text().splitlines()[0].split()
data = np.loadtxt(data_path, skiprows=1)
x = data[:, headers.index("x")]
orders = [name for name in headers if name.startswith("P_") and not name.endswith("_deriv")]
colors = plt.get_cmap("tab10", len(orders))

for title, filename, derivative in (
    ("Legendre polynomials, orders 0-5", "legendre_polynomials.png", False),
    ("Legendre polynomial derivatives, orders 0-5", "legendre_derivatives.png", True),
):
    figure, axis = plt.subplots()
    for color_index, name in enumerate(orders):
        column = f"{name}_deriv" if derivative else name
        axis.plot(x, data[:, headers.index(column)], color=colors(color_index), label=name)

    axis.set_xlabel("x")
    axis.set_ylabel("Derivative value" if derivative else "Polynomial value")
    axis.set_title(title)
    axis.grid(True, alpha=0.3)
    axis.legend()
    figure.tight_layout()
    figure.savefig(plot_dir / filename, dpi=150)
    plt.close(figure)

print(f"Saved Legendre plots in {plot_dir}")
