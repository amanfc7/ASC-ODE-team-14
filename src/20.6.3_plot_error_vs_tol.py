
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

results_dir = Path("results/20.6.3_step_size_control")

data = pd.read_csv(results_dir / "tolerance_results.csv")

plt.figure(figsize=(8, 6))

plt.loglog(
    data["tolerance"],
    data["final_error"],
    "o-",
    label="Bogacki-Shampine 3(2)"
)

plt.loglog(
    data["tolerance"],
    data["tolerance"],
    "--",
    label="Error proportional to tolerance"
)

plt.xlabel("Requested tolerance")
plt.ylabel("Final-time error")
plt.title("Adaptive step-size control: Error vs tolerance")
plt.grid(True, which="both")
plt.legend()
plt.tight_layout()

plt.savefig(
    results_dir / "error_vs_tolerance.png",
    dpi=300
)

plt.show()
