from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


project_dir = Path(__file__).resolve().parents[1]
results_dir = project_dir / "results" / "18.6_pendulum"
plot_dir = results_dir / "plots"
data_path = results_dir / "pendulum_trajectory.txt"
plot_dir.mkdir(parents=True, exist_ok=True)
headers = data_path.read_text().splitlines()[0].split()
data = np.loadtxt(data_path, skiprows=1)

columns = {name: data[:, index] for index, name in enumerate(headers)}
time = columns["time"]
angle = columns["angle"]
angular_velocity = columns["angular_velocity"]
length = 1.0
gravity = 9.81

figure, axes = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
axes[0].plot(time, angle, color="tab:blue")
axes[0].set_ylabel("Angle (rad)")
axes[0].set_title("Pendulum state over time")
axes[1].plot(time, angular_velocity, color="tab:orange")
axes[1].set_xlabel("Time (s)")
axes[1].set_ylabel("Angular velocity (rad/s)")
for axis in axes:
	axis.grid(True, alpha=0.3)
figure.tight_layout()
figure.savefig(plot_dir / "pendulum_time.png", dpi=150)
plt.close(figure)

angle_margin = max(0.1, 0.1 * np.ptp(angle))
velocity_margin = max(0.1, 0.1 * np.ptp(angular_velocity))
angle_grid = np.linspace(angle.min() - angle_margin, angle.max() + angle_margin, 30)
velocity_grid = np.linspace(
	angular_velocity.min() - velocity_margin,
	angular_velocity.max() + velocity_margin,
	30,
)
angle_mesh, velocity_mesh = np.meshgrid(angle_grid, velocity_grid)

figure, axis = plt.subplots(figsize=(7, 6))
axis.streamplot(
	angle_grid,
	velocity_grid,
	velocity_mesh,
	-(gravity / length) * np.sin(angle_mesh),
	color="0.75",
	density=1.1,
	linewidth=0.8,
	arrowsize=0.8,
)
axis.plot(angle, angular_velocity, color="tab:blue", label="Numerical trajectory")
axis.set_xlabel("Angle (rad)")
axis.set_ylabel("Angular velocity (rad/s)")
axis.set_title("Pendulum phase portrait and vector field")
axis.grid(True, alpha=0.3)
axis.legend()
figure.tight_layout()
figure.savefig(plot_dir / "pendulum_vector_field.png", dpi=150)
plt.close(figure)

expected_jacobian = {
	"j00": np.zeros_like(angle),
	"j01": np.ones_like(angle),
	"j10": -(gravity / length) * np.cos(angle),
	"j11": np.zeros_like(angle),
}
figure, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True)
for axis, name in zip(axes.flat, ("j00", "j01", "j10", "j11")):
	axis.plot(time, columns[name], label="AutoDiff")
	axis.plot(time, expected_jacobian[name], "--", label="Analytical")
	axis.set_title(f"$J_{{{name[-2]},{name[-1]}}}$")
	axis.grid(True, alpha=0.3)
for axis in axes[-1, :]:
	axis.set_xlabel("Time (s)")
for axis in axes[:, 0]:
	axis.set_ylabel("Jacobian entry")
handles, labels = axes[0, 0].get_legend_handles_labels()
figure.suptitle("AutoDiff and analytical Jacobian")
figure.legend(handles, labels, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 0.94))
figure.tight_layout(rect=(0, 0, 1, 0.9))
figure.savefig(plot_dir / "pendulum_jacobian.png", dpi=150)
plt.close(figure)

print(f"Saved pendulum plots in {plot_dir}")