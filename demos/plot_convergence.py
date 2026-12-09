from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


project_dir = Path(__file__).resolve().parents[1]
results_dir = project_dir / "results"
methods = ["explicit", "improved", "implicit", "crank"]
step_counts = np.array([50, 100, 200, 500, 1000])
end_time = 4 * np.pi
step_sizes = end_time / step_counts
fit_mask = step_counts >= 200

figure, axis = plt.subplots()
observed_orders = {}
errors_by_method = {}

for method in methods:
    errors = []
    for steps in step_counts:
        data = np.loadtxt(results_dir / f"{method}_{steps}.txt")
        time, position, velocity = data[:, 0], data[:, 1], data[:, 2]
        exact_position = np.cos(time)
        exact_velocity = -np.sin(time)
        state_error = np.hypot(position - exact_position, velocity - exact_velocity)
        errors.append(np.max(state_error))

    errors = np.asarray(errors)
    errors_by_method[method] = errors
    observed_order = np.polyfit(np.log(step_sizes[fit_mask]), np.log(errors[fit_mask]), 1)[0]
    observed_orders[method] = observed_order
    axis.loglog(
        step_sizes,
        errors,
        marker="o",
        label=f"{method.capitalize()} (fit order {observed_order:.2f})",
    )

for order, anchor_method in ((1, "explicit"), (2, "improved")):
    anchor_error = errors_by_method[anchor_method][-1]
    reference = anchor_error * (step_sizes / step_sizes[-1]) ** order
    axis.loglog(step_sizes, reference, "--", color="0.55", alpha=0.7, label=f"Reference order {order}")

axis.set_xlabel("Step size $\\tau$")
axis.set_ylabel("Maximum state error")
axis.set_title("Mass-spring convergence, $T=4\\pi$")
axis.grid(True, which="both", alpha=0.3)
axis.legend()
figure.tight_layout()
figure.savefig(results_dir / "convergence_order.png", dpi=150)
plt.close(figure)

for method, order in observed_orders.items():
    print(f"{method}: observed order {order:.3f} (fit over 200, 500, 1000 steps)")
print(f"Saved convergence plot to {results_dir / 'convergence_order.png'}")
