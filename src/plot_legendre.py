from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


project_dir = Path(__file__).resolve().parents[1]
data_path = project_dir / "results" / "legendre_polynomials.txt"
headers = data_path.read_text().splitlines()[0].split()
data = np.loadtxt(data_path, skiprows=1)

x = data[:, headers.index("x")]
orders = [name for name in headers if name.startswith("P_") and not name.endswith("_deriv")]
colors = plt.get_cmap("tab10", len(orders))

for title, suffix in (("Legendre polynomials", "polynomials"), ("Legendre polynomial derivatives", "derivatives")):
	figure, axis = plt.subplots()
	for color_index, name in enumerate(orders):
		column = name if suffix == "polynomials" else f"{name}_deriv"
		axis.plot(x, data[:, headers.index(column)], color=colors(color_index), label=name.replace("P_", "Order "))

	axis.set_xlabel("x")
	axis.set_ylabel("Value")
	axis.set_title(title)
	axis.grid(True)
	axis.legend()
	figure.tight_layout()
	figure.savefig(data_path.parent / f"legendre_{suffix}.png", dpi=150)
	plt.close(figure)
