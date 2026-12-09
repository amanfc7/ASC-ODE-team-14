from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial import Legendre


project_dir = Path(__file__).resolve().parents[1]
output_dir = project_dir / "docs" / "pictures"
output_dir.mkdir(parents=True, exist_ok=True)
x = np.linspace(-1.0, 1.0, 500)
orders = range(6)
colors = plt.get_cmap("tab10", len(orders))

for title, filename, derivative in (
    ("Legendre polynomials, orders 0-5", "legendre_polynomials.png", False),
    ("Legendre polynomial derivatives, orders 0-5", "legendre_derivatives.png", True),
):
    figure, axis = plt.subplots()
    for order in orders:
        polynomial = Legendre.basis(order)
        curve = polynomial.deriv()(x) if derivative else polynomial(x)
        axis.plot(x, curve, color=colors(order), label=f"P_{order}")

    axis.set_xlabel("x")
    axis.set_ylabel("Derivative value" if derivative else "Polynomial value")
    axis.set_title(title)
    axis.grid(True, alpha=0.3)
    axis.legend()
    figure.tight_layout()
    figure.savefig(output_dir / filename, dpi=150)
    plt.close(figure)

print(f"Saved Legendre reference plots in {output_dir}")
