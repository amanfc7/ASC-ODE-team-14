from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


project_dir = Path(__file__).resolve().parents[1]
data_path = project_dir / "results" / "pendulum_trajectory.txt"
data = np.loadtxt(data_path, skiprows=1)
time = data[:, 0]
angle = data[:, 1]
angular_velocity = data[:, 2]

figure, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
axes[0].plot(time, angle, color="tab:blue", label="Angle")
axes[0].set_ylabel("Angle (rad)")
axes[0].legend()
axes[0].grid(True)

axes[1].plot(time, angular_velocity, color="tab:orange", label="Angular velocity")
axes[1].set_xlabel("Time (s)")
axes[1].set_ylabel("Angular velocity (rad/s)")
axes[1].legend()
axes[1].grid(True)
figure.suptitle("Nonlinear pendulum solution")
figure.tight_layout()
figure.savefig(data_path.parent / "pendulum.png", dpi=150)
plt.close(figure)

figure, axis = plt.subplots(figsize=(7, 6))
axis.plot(angle, angular_velocity, color="tab:green")
axis.set_xlabel("Angle (rad)")
axis.set_ylabel("Angular velocity (rad/s)")
axis.set_title("Pendulum phase portrait")
axis.grid(True)
figure.tight_layout()
figure.savefig(data_path.parent / "pendulum_phase.png", dpi=150)
plt.close(figure)