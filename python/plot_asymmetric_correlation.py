from pathlib import Path
import re

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


# Change these values to adjust the visible r range.
X_MIN = 0
X_MAX = 50

DATA_DIR = Path(__file__).resolve().parent
ROOT_DIR = DATA_DIR.parent
OUTPUT_FILE = DATA_DIR / "asymmetric_C_vs_r.png"

# Keep the filenames you want to plot in this list; remove or add entries as needed.
DATA_FILES = [
    #"pfss_asymmetric_ddcorr_L1000_rho0.530_survival.dat",
    "pfss_asymmetric_ddcorr_L1000_rho0.540_survival.dat",
    #"pfss_asymmetric_ddcorr_L1000_rho0.540_survival_ens10.dat",
    "pfss_asymmetric_ddcorr_L1000_rho0.550_survival.dat",
    "pfss_asymmetric_ddcorr_L1000_rho0.650_survival.dat",
    "pfss_asymmetric_ddcorr_L1000_rho0.750_survival.dat",
    "pfss_asymmetric_ddcorr_L1000_rho0.850_survival.dat",
]


def resolve_data_file(file_name: str) -> Path:
    path = Path(file_name)
    if path.is_absolute():
        candidates = [path]
    else:
        candidates = [DATA_DIR / path, ROOT_DIR / path]

    for candidate in candidates:
        if candidate.is_file():
            return candidate

    raise FileNotFoundError(f"Data file not found: {file_name}")


def main() -> None:
    fig, ax = plt.subplots(figsize=(12, 7))
    ax.axhline(0, color="black", linewidth=0.8, alpha=0.7)

    for file_name in DATA_FILES:
        data_file = resolve_data_file(file_name)
        data = np.loadtxt(data_file)
        if data.ndim != 2 or data.shape[1] < 2:
            raise ValueError(f"Expected at least two columns in {data_file}.")

        rho_match = re.search(r"rho([0-9.]+)", data_file.name)
        label = f"rho={rho_match.group(1)}" if rho_match else data_file.stem
        if "_ens10" in data_file.stem:
            label += " (ens10)"

        ax.plot(data[:, 0], data[:, 1], linewidth=1.2, label=label)

    ax.set_xlim(X_MIN, X_MAX)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=10, integer=True))
    ax.set_xlabel("r")
    ax.set_ylabel("C(r)")
    ax.set_title("Asymmetric correlation C(r) vs r")
    ax.grid(True, linestyle="--", linewidth=0.6, alpha=0.35)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    fig.tight_layout()
    fig.savefig(OUTPUT_FILE, dpi=300, bbox_inches="tight")
    plt.show()

    print(f"Saved plot to {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
