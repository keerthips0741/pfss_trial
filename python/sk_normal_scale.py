# -*- coding: utf-8 -*-
"""
Created on Wed Dec  9 14:08:06 2026

@author: pskee
"""


from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

# --------------------------------------------------
# Structure factor calculation
# --------------------------------------------------

def compute_structure_factor(filename, subtract_mean=False, normalize_by_L=False):

    data = np.loadtxt(filename, comments='#')
    r = data[:, 0]
    C_r = data[:, 1]
    L = len(r)

    if subtract_mean:
        C_r = C_r - np.mean(C_r[L//4 : 3*L//4])

    n = np.arange(L)
    k = 2.0 * np.pi * n / L

    if np.array_equal(r, n):
        S_k = np.fft.fft(C_r).real
    else:
        phase_matrix = np.exp(-1j * np.outer(k, r))
        S_k = np.real(phase_matrix @ C_r)

    if normalize_by_L:
        S_k /= L

    return k, S_k


# --------------------------------------------------
# Input files
# --------------------------------------------------

datasets = [
    ("asymmetric", [
        ("../pfss_asymmetric_ddcorr_L1000_rho0.540_survival.dat", "asym=0.54", "asym_0540_Sk.txt"),
        ("pfss_asymmetric_ddcorr_L1000_rho0.550_survival.dat", "asym=0.55", "asym_0550_Sk.txt"),
        ("pfss_asymmetric_ddcorr_L1000_rho0.650_survival.dat", "asym=0.65", "asym_0650_Sk.txt"),
        ("pfss_asymmetric_ddcorr_L1000_rho0.750_survival.dat", "asym=0.75", "asym_0750_Sk.txt"),
        ("pfss_asymmetric_ddcorr_L1000_rho0.850_survival.dat", "asym=0.85", "asym_0850_Sk.txt")
    ]),
    ("asymmetric_L10000", [
        ("FINAL_pfss_asymmetric_corr_L10000_rho0.535000_ens1000_20261013_134438 (1).dat", "asym=0.535", "asym_0535_Sk.txt")
    ]),
    ("symmetric", [
        ("pfss_symmetric_ddcorr_L1000_rho0.550_survival.dat", "sym=0.55", "sym_0550_Sk.txt"),
        ("pfss_symmetric_ddcorr_L1000_rho0.650_survival.dat", "sym=0.65", "sym_0650_Sk.txt"),
        ("pfss_symmetric_ddcorr_L1000_rho0.750_survival.dat", "sym=0.75", "sym_0750_Sk.txt"),
        ("pfss_symmetric_ddcorr_L1000_rho0.850_survival.dat", "sym=0.85", "sym_0850_Sk.txt")
    ])
]

script_dir = Path(__file__).resolve().parent
output_dir = script_dir / "sk_results"
output_dir.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# Calculate and save S(k) for every available dataset
# --------------------------------------------------

for dynamics, files in datasets:
    fig, ax = plt.subplots(figsize=(10, 6))
    fig_log, ax_log = plt.subplots(figsize=(10, 6))
    dynamics_title = dynamics.split("_L", maxsplit=1)[0]

    for filename, label, output_name in files:
        input_path = Path(filename)
        if not input_path.is_absolute():
            input_path = script_dir / input_path
        k, S_k = compute_structure_factor(input_path)
        np.savetxt(
            output_dir / output_name,
            np.column_stack((k, S_k)),
            header="k\tS(k)",
            fmt="%.8f\t%.8e"
        )
        ax.plot(
            k[1:], S_k[1:],
            '+-', markersize=4, linewidth=1.0,
            label=label
        )
        positive = (k > 0) & (S_k > 0)
        ax_log.loglog(
            k[positive], S_k[positive],
            '+', markersize=4,
            label=label
        )
        print(
            f"{dynamics} {label}: plotting {np.count_nonzero(positive)} "
            f"positive points; excluding {len(k) - np.count_nonzero(positive)} "
            "points with k <= 0 or S(k) <= 0 on log-log axes."
        )

    ax.set_xlabel(r"Wavevector $k$", fontsize=14)
    ax.set_ylabel(r"Structure factor $S(k)$", fontsize=14)
    ax.set_title(
        rf"Static Structure Factor ($L={len(k)}$, {dynamics_title})",
        fontsize=15,
        pad=12
    )
    ax.set_xlim(0, 6)
    ax.set_xticks(np.arange(0, 7, 0.5))
    if len(k) == 1000:
        ax.set_ylim(-2.5, 6)
    ax.tick_params(axis='both', labelsize=12)
    ax.grid(True, linestyle='--', linewidth=0.6, alpha=0.35)
    ax.legend(
        fontsize=12,
        loc='center left',
        bbox_to_anchor=(1.02, 0.5),
        frameon=True,
        framealpha=1.0
    )
    fig.subplots_adjust(
        right=0.76,
        left=0.12,
        bottom=0.13,
        top=0.90
    )
    fig.savefig(
        output_dir / f"structure_factor_{dynamics}_linear.png",
        dpi=400,
        bbox_inches='tight'
    )
    plt.close(fig)

    ax_log.set_xlabel(r"Wavevector $k$", fontsize=14)
    ax_log.set_ylabel(r"Structure factor $S(k)$", fontsize=14)
    ax_log.set_title(
        rf"Static Structure Factor ($L={len(k)}$, {dynamics_title}; log-log)",
        fontsize=15,
        pad=12
    )
    ax_log.tick_params(axis='both', labelsize=12)
    ax_log.grid(True, which='both', linestyle='--', linewidth=0.6, alpha=0.35)
    ax_log.legend(
        fontsize=12,
        loc='center left',
        bbox_to_anchor=(1.02, 0.5),
        frameon=True,
        framealpha=1.0
    )
    fig_log.subplots_adjust(
        right=0.76,
        left=0.12,
        bottom=0.13,
        top=0.90
    )
    fig_log.savefig(
        output_dir / f"structure_factor_{dynamics}_loglog.png",
        dpi=400,
        bbox_inches='tight'
    )
    plt.close(fig_log)

print("All structure-factor data and linear/log-log plots saved successfully.")
