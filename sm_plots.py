#!/usr/bin/env python3
# =============================================================================
# STOCHASTIC MODEL TO CHARACTERIZE SITE-SPECIFIC AMPLIFICATION - PLOTTING
#
# Author: Miroslav HALLO
# National Research Institute for Earth Science and Disaster Resilience (NIED)
# E-mail: mhallo@bosai.go.jp
# Tested with: Python 3.14.4 (targeted on 3.9+), Matplotlib 3.11.2, NumPy 2.4.4
# Description: Compute the Stochastic Model (SM) to characterize seismic ground
#              motion amplification between ground surface and reference points
#              (depth or rock outcrop) including stochastic perturbations of
#              local 1D velocity models.
# Method:
# Hallo, M., Bergamo, P., Fäh, D. (2022). Stochastic model to characterize
#      high-frequency ground motion at depth validated by KiK-net vertical
#      array data, Bulletin of the Seismological Society of America, 112(4),
#      1997–2017. https://doi.org/10.1785/0120220038
# Hallo, M., Bergamo, P., Fäh, D. (2024). Multipath transfer-function
#      correction method to predict site-specific amplification at city scale,
#      Seismol. Res. Lett., 95(1), 172-185. https://doi.org/10.1785/0220230213
#
# Copyright (C) 2026 National Research Institute for Earth Science and
#                    Disaster Resilience (NIED)
#
# This program is published under the GNU General Public License (GNU GPL).
#
# This program is free software: you can modify it and/or redistribute it
# or any derivative version under the terms of the GNU General Public
# License as published by the Free Software Foundation, either version 3
# of the License, or (at your option) any later version.
#
# This code is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY. We would like to kindly ask you to acknowledge the authors
# and don't remove their names from the code.
#
# You should have received a copy of the GNU General Public License along
# with this program. If not, see <http://www.gnu.org/licenses/>.
#
# =============================================================================

from pathlib import Path
from typing import Union

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np


# =============================================================================
# FUNCTIONS
# =============================================================================

# Automatic frequency axis limits
def fscale(fmin: float, fmax: float) -> tuple[float, float, np.ndarray]:
    """
    Return frequency axis limits and intelligent ticks.

    Args:
        fmin (float): Min frequency [Hz]
        fmax (float): Max frequency [Hz]
    Returns:
        tuple: amin (float): Min anchored frequency [Hz]
               amax (float): Max anchored frequency [Hz]
               fticks: Intelligent ticks [Hz]
    """
    fmin = float(fmin)
    fmax = float(fmax)

    # Define stable anchor points for axis limits
    stable_limits = np.array(
        [0.000001, 0.000002, 0.000003, 0.000005,
         0.00001, 0.00002, 0.00003, 0.00005,
         0.0001, 0.0002, 0.0003, 0.0005, 0.001, 0.002, 0.003, 0.005,
         0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5,
         1, 2, 3, 5, 10, 20, 30, 50, 100, 200, 300, 500,
         1000, 2000, 3000, 5000, 10000], dtype=float
    )

    # Find closest lower and upper anchor points
    lower_idx = np.where(stable_limits <= fmin)[0]
    upper_idx = np.where(stable_limits >= fmax)[0]

    # If outside the range
    if lower_idx.size > 0:
        amin = stable_limits[lower_idx[-1]]
    else:
        amin = np.min(stable_limits)
    if upper_idx.size > 0:
        amax = stable_limits[upper_idx[0]]
    else:
        amax = np.max(stable_limits)

    # Generate all ticks
    decades = 10.0 ** np.arange(-5, 5)
    giant_prio = np.array([1.0])
    major_prio = np.array([1.0, 2.0, 5.0])
    minor_prio = np.array([3.0, 4.0, 6.0, 8.0])
    detail_prio = np.array([1.5, 2.5, 7.0, 9.0])

    ticks_giant = np.sort(np.outer(giant_prio, decades).flatten())
    ticks_major = np.sort(np.outer(major_prio, decades).flatten())
    ticks_minor = np.sort(np.outer(minor_prio, decades).flatten())
    ticks_detail = np.sort(np.outer(detail_prio, decades).flatten())

    # Select tick set
    ratio = float(amax) / float(amin)
    if ratio > 80.0 and not (amin >= 0.1 and amax <= 50):
        all_ticks = ticks_giant
    elif ratio > 8.0:
        all_ticks = ticks_major
    elif ratio > 2.5:
        all_ticks = np.concatenate([ticks_major, ticks_minor])
    else:
        all_ticks = np.concatenate([ticks_major, ticks_minor, ticks_detail])
    all_ticks = np.sort(all_ticks)

    # Select only ticks that fall within limits
    fticks = all_ticks[(all_ticks >= amin) & (all_ticks <= amax)]

    return float(amin), float(amax), fticks


# -----------------------------------------------------------------------------
# Plot perturbed models
def plot_perturbed_models(depth_out: np.ndarray, vs_out: np.ndarray,
                          rho_out: np.ndarray, fox_out: np.ndarray,
                          inc_out: np.ndarray, ref_depth: float,
                          out_path: Union[Path, str], dpi: int = 600) -> None:
    """
    Plots baseline and perturbed 1D velocity, density, and attenuat. profiles.

    Args:
        depth_out (np.ndarray): Layer top depths for selected realizations [m].
        vs_out (np.ndarray): S-wave velocities for selected realizations [m/s].
        rho_out (np.ndarray): Densities for selected realizations [kg/m3].
        fox_out (np.ndarray): Attenuation values for selected realizations.
        inc_out (np.ndarray): Incident angle perturbations.
        ref_depth (float): Reference depth at the bottom of the profiles [m].
        out_path (Union[Path, str]): Full path for the output figure.
        dpi (int): Dots per inch for output figure.
    Returns:
        None.
    """
    if isinstance(out_path, bool) or not isinstance(out_path, (Path, str)):
        raise ValueError("out_path must be a Path or str.")
    if not (depth_out.shape == vs_out.shape == rho_out.shape == fox_out.shape):
        raise ValueError("*_out arrays must have the same shape.")
    if isinstance(ref_depth, bool) or not isinstance(ref_depth, (int, float)):
        raise ValueError("ref_depth must be a number (float).")
    ref_depth = float(ref_depth)
    if ref_depth != ref_depth or abs(ref_depth) == float("inf"):
        raise ValueError("ref_depth must be a finite number (not NaN or inf).")
    if isinstance(dpi, bool) or not isinstance(dpi, int):
        raise ValueError("dpi must be a number (integer).")

    n_plot, n_lay = vs_out.shape
    if n_plot == 0:
        print("[!] FAIL: No velocity models to plot (empty *_out array)!")
        return

    n_lay2 = 2 * n_lay
    ref_depth_32 = np.float32(ref_depth)

    # Prepare step-profiles for all realizations in *_out
    z_prof = np.empty((n_plot, n_lay2), dtype=np.float32)
    vs_prof = np.empty((n_plot, n_lay2), dtype=np.float32)
    rho_prof = np.empty((n_plot, n_lay2), dtype=np.float32)
    fox_prof = np.empty((n_plot, n_lay2), dtype=np.float32)

    for m in range(n_plot):
        z_prof[m, 0::2] = depth_out[m, :n_lay]
        if n_lay > 1:
            z_prof[m, 1:-1:2] = depth_out[m, 1:n_lay]
        z_prof[m, -1] = ref_depth_32
        vs_prof[m, 0::2] = vs_out[m, :n_lay]
        vs_prof[m, 1::2] = vs_out[m, :n_lay]
        rho_prof[m, 0::2] = rho_out[m, :n_lay]
        rho_prof[m, 1::2] = rho_out[m, :n_lay]
        fox_prof[m, 0::2] = fox_out[m, :n_lay]
        fox_prof[m, 1::2] = fox_out[m, :n_lay]

    # Copper colormap with randomized shift
    base_col = plt.get_cmap("copper", max(n_plot, 1))(np.arange(n_plot))[:, :3]
    rng = np.random.default_rng(0)
    max_shift = max(1, n_plot // 3)
    shift = rng.integers(1, max_shift + 1, size=n_plot)
    color_idx = np.clip(np.arange(n_plot) - shift, 0, max(n_plot - 1, 0))
    colors = base_col[color_idx]

    # Create figure
    gs = gridspec.GridSpec(1, 4)
    px = 18 / 2.54
    py = 12 / 2.54
    plt.rcParams.update({
        'font.size': 8,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'axes.labelsize': 9,
        'axes.titlesize': 9,
        'legend.fontsize': 7,
    })
    fig = plt.figure(figsize=(px, py), facecolor="w")

    # Subplot 1: S-wave velocity (wider panel on the left)
    ax1 = fig.add_subplot(gs[0, 0:2])
    if n_plot > 1:
        ens_idx = min(n_plot - 1, max(1, (2 * n_plot) // 3))
    else:
        ens_idx = 0
    for m in range(1, n_plot):
        ax1.plot(vs_prof[m], z_prof[m], color=colors[m], linewidth=0.9,
                 label='Ensemble' if m == ens_idx else None, zorder=1)
    ax1.plot(vs_prof[0], z_prof[0], "k--", linewidth=1.5,
             label='InModel', zorder=2)
    handles, labels = ax1.get_legend_handles_labels()
    ax1.legend(handles, labels, loc='upper right')
    ax1.set_xlabel("S-wave velocity (m/s)")
    ax1.set_ylabel("Depth (m)")
    ax1.set_ylim(0.0, ref_depth)
    ax1.invert_yaxis()

    # Subplot 2: Density
    ax2 = fig.add_subplot(gs[0, 2])
    for m in range(1, n_plot):
        ax2.plot(rho_prof[m], z_prof[m], color=colors[m], linewidth=0.9,
                 zorder=1)
    ax2.plot(rho_prof[0], z_prof[0], "k--", linewidth=1.5, zorder=2)
    ax2.set_xlabel("Density (kg/m$^3$)")
    # ax2.set_ylabel("Depth (m)")
    ax2.set_ylim(0.0, ref_depth)
    ax2.invert_yaxis()

    # Subplot 3: Attenuation
    ax3 = fig.add_subplot(gs[0, 3])
    for m in range(1, n_plot):
        ax3.plot(fox_prof[m], z_prof[m], color=colors[m], linewidth=0.9,
                 zorder=1)
    ax3.plot(fox_prof[0], z_prof[0], "k--", linewidth=1.5, zorder=2)
    ax3.set_xlabel("Attenuation $\\xi$")
    # ax3.set_ylabel("Depth (m)")
    ax3.set_ylim(0.0, ref_depth)
    ax3.invert_yaxis()

    # Subplot 4 (inset in 3): Incidence angle
    inc_vals = np.asarray(inc_out, dtype=float).ravel()
    inc_fin = inc_vals[np.isfinite(inc_vals)]
    if inc_fin.size > 0:
        hist_ax = ax3.inset_axes([0.12, 0.07, 0.80, 0.15])
        hist_ax.hist(
            inc_fin, bins=np.linspace(0.0, 60.0, 15),
            color="0.45", edgecolor="k", linewidth=0.5,
        )
        hist_ax.set_xlim(0.0, 60.0)
        hist_ax.set_xticks([0, 20, 40, 60])
        hist_ax.set_yticks([])
        hist_ax.set_xlabel("Incident angle (deg)", fontsize=6, labelpad=1)
        hist_ax.tick_params(axis="x", labelsize=6, pad=1)
        hist_ax.set_facecolor((1.0, 1.0, 1.0, 0.85))

    fig.tight_layout()
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=dpi, bbox_inches="tight")
    print(f"[+] SUCCESS: Saved to {out_path}")
    plt.close(fig)


# -----------------------------------------------------------------------------
# Plot stochastic model
def plot_stochastic_model(freqs: np.ndarray, h_out: np.ndarray,
                          ed_out: np.ndarray, esd_mean: np.ndarray,
                          esd_sigma: np.ndarray, ed_mean_log: np.ndarray,
                          ed_sigma_log: np.ndarray, ref_type: str,
                          out_path: Union[Path, str], dpi: int = 600) -> None:
    """
    Plots ensemble transfer curves (left column) and stochastic model
    (right column) for spectral ratio, ESD ratio (dB), and envelope delay.

    Args:
        freqs (np.ndarray): Frequency vector [Hz].
        h_out (np.ndarray): Complex transfer func. for selected realizations.
        ed_out (np.ndarray): Envelope delay for selected realizations [s].
        esd_mean (np.ndarray): Mean ESD ratio across all realizations [dB].
        esd_sigma (np.ndarray): Standard deviation of ESD ratio [dB].
        ed_mean_log (np.ndarray): Mean of log10(ED) across all realizations.
        ed_sigma_log (np.ndarray): Standard deviation of log10(ED).
        ref_type (str): Transfer function type string ('R', 'B', or 'I').
        out_path (Union[Path, str]): Full path for the output figure.
        dpi (int): Dots per inch for output figure.
    Returns:
        None.
    """
    if isinstance(out_path, bool) or not isinstance(out_path, (Path, str)):
        raise ValueError("out_path must be a Path or str.")
    if freqs.ndim != 1:
        raise ValueError(f"freqs must be a 1D array, got {freqs.ndim}D.")
    if freqs.shape[0] < 2:
        raise ValueError(f"Num. of frequencies must be > 1, {freqs.shape[0]}.")
    if not (esd_mean.shape == esd_sigma.shape):
        raise ValueError("esd_* arrays must have the same shape.")
    if not (ed_mean_log.shape == ed_sigma_log.shape):
        raise ValueError("ed_* arrays must have the same shape.")
    if h_out.ndim != 2 or ed_out.ndim != 2:
        raise ValueError("h_out and ed_out must be 2D arrays.")
    if h_out.shape != ed_out.shape:
        raise ValueError("h_out and ed_out must have the same shape.")
    if h_out.shape[1] != freqs.shape[0]:
        raise ValueError("Second dimension of h_out must match freqs.")
    if not isinstance(ref_type, str) or not ref_type.strip():
        raise ValueError("ref_type must be a non-empty string.")
    if isinstance(dpi, bool) or not isinstance(dpi, int):
        raise ValueError("dpi must be a number (integer).")

    n_plot = h_out.shape[0]

    # Amplification: |H|
    amp_out = np.abs(h_out)
    # ESD from transfer function amplitude: 10 * log10(|H|^2) = 20 * log10(|H|)
    esd_out = 20.0 * np.log10(np.maximum(amp_out, np.finfo(np.float32).tiny))

    # Copper colormap with randomized shift
    base_col = plt.get_cmap("copper", max(n_plot, 1))(np.arange(n_plot))[:, :3]
    rng = np.random.default_rng(0)
    max_shift = max(1, n_plot // 3)
    shift = rng.integers(1, max_shift + 1, size=n_plot)
    color_idx = np.clip(np.arange(n_plot) - shift, 0, max(n_plot - 1, 0))
    colors = base_col[color_idx]

    # Stochastic model curves
    spec_ratio = np.sqrt(10.0 ** (esd_mean / 10.0))
    spec_1s_hi = np.sqrt(10.0 ** ((esd_mean + esd_sigma) / 10.0))
    spec_1s_lo = np.sqrt(10.0 ** ((esd_mean - esd_sigma) / 10.0))
    spec_2s_hi = np.sqrt(10.0 ** ((esd_mean + 2.0 * esd_sigma) / 10.0))
    spec_2s_lo = np.sqrt(10.0 ** ((esd_mean - 2.0 * esd_sigma) / 10.0))

    esd_1s_hi = esd_mean + esd_sigma
    esd_1s_lo = esd_mean - esd_sigma
    esd_2s_hi = esd_mean + 2.0 * esd_sigma
    esd_2s_lo = esd_mean - 2.0 * esd_sigma

    ed_mean = 10.0**ed_mean_log
    ed_1s_hi = 10.0 ** (ed_mean_log + ed_sigma_log)
    ed_1s_lo = 10.0 ** (ed_mean_log - ed_sigma_log)
    ed_2s_hi = 10.0 ** (ed_mean_log + 2.0 * ed_sigma_log)
    ed_2s_lo = 10.0 ** (ed_mean_log - 2.0 * ed_sigma_log)

    # Prepare frequency axis and ticks
    amin, amax, fticks = fscale(np.min(freqs), np.max(freqs))
    frange = [amin, amax]

    # Prepare spec_ratio axis and ticks
    lo_fin = spec_2s_lo[np.isfinite(spec_2s_lo)]
    hi_fin = spec_2s_hi[np.isfinite(spec_2s_hi)]
    amprange = [
        float(np.min(lo_fin)) if lo_fin.size > 0 else 0.0,
        float(np.max(hi_fin)) if hi_fin.size > 0 else 20.0,
    ]
    if amprange[1] == amprange[0]:
        amprange[0] == 0.0
        amprange[1] == amprange[1] + 20.0

    # Prepare spec_ratio axis and ticks
    lo_fin = esd_2s_lo[np.isfinite(esd_2s_lo)]
    hi_fin = esd_2s_hi[np.isfinite(esd_2s_hi)]
    esdrange = [
        float(np.min(lo_fin)) if lo_fin.size > 0 else -1.0,
        float(np.max(hi_fin)) if hi_fin.size > 0 else 30.0,
    ]
    if esdrange[1] == esdrange[0]:
        esdrange[0] == -1.0
        esdrange[1] == esdrange[1] + 30.0

    # Prepare ED axis and ticks
    lo_fin = ed_2s_lo[np.isfinite(ed_2s_lo)]
    hi_fin = ed_2s_hi[np.isfinite(ed_2s_hi)]
    edmin, edmax, edticks = fscale(
        float(np.min(lo_fin)) if lo_fin.size > 0 else 0.01,
        float(np.max(hi_fin)) if hi_fin.size > 0 else 10.0,
    )
    edrange = [edmin, edmax]

    # Create figure
    gs = gridspec.GridSpec(3, 2)
    px = 18 / 2.54
    py = 12 / 2.54
    plt.rcParams.update({
        'font.size': 8,
        'xtick.labelsize': 8,
        'ytick.labelsize': 8,
        'axes.labelsize': 9,
        'axes.titlesize': 9,
        'legend.fontsize': 7,
    })
    fig = plt.figure(figsize=(px, py), facecolor="w")

    # Subplot 1: Ensemble spectral ratio
    ax1 = fig.add_subplot(gs[0, 0])
    if n_plot > 1:
        ens_idx = min(n_plot - 1, max(1, (2 * n_plot) // 3))
    else:
        ens_idx = 0
    if n_plot > 0:
        for m in range(1, n_plot):
            ax1.plot(freqs, amp_out[m], color=colors[m], linewidth=0.9,
                     label='Ensemble' if m == ens_idx else None, zorder=1)
        ax1.plot(freqs, amp_out[0], "k--", linewidth=1.5, label='InModel',
                 zorder=2)
    ax1.plot(freqs, spec_ratio, "b-", linewidth=2.0, zorder=3)
    if n_plot > 0:
        handles, labels = ax1.get_legend_handles_labels()
        ax1.legend(handles, labels, loc='upper left')
    if not n_plot > 0:
        ax1.set_ylim(amprange)
    # ax1.set_xlabel("Frequency (Hz)")
    ax1.set_ylabel(f"S/{ref_type} spectral ratio")
    ax1.set_xscale('log')
    ax1.set_xlim(frange)
    ax1.set_xticks(fticks)
    ax1.xaxis.set_major_formatter(ScalarFormatter())
    ax1.ticklabel_format(style='plain', axis='x', useOffset=False)

    # Subplot 2: Stochastic model spectral ratio +-1sigma, +-2sigma
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(freqs, spec_ratio, "b-", linewidth=2.0, label='SM')
    ax2.plot(freqs, spec_1s_hi, "b--", linewidth=1.0, label='Error 1$\\sigma$')
    ax2.plot(freqs, spec_1s_lo, "b--", linewidth=1.0)
    ax2.plot(freqs, spec_2s_hi, "b:", linewidth=0.8, label='Error 2$\\sigma$')
    ax2.plot(freqs, spec_2s_lo, "b:", linewidth=0.8)
    handles, labels = ax2.get_legend_handles_labels()
    ax2.legend(handles, labels, loc='upper left')
    # ax2.set_xlabel("Frequency (Hz)")
    # ax2.set_ylabel(f"S/{ref_type} spectral ratio")
    ax2.set_xscale('log')
    ax2.set_xlim(frange)
    ax2.set_xticks(fticks)
    ax2.xaxis.set_major_formatter(ScalarFormatter())
    ax2.ticklabel_format(style='plain', axis='x', useOffset=False)
    ax2.set_ylim(ax1.get_ylim())

    # Subplot 3: Ensemble ESD ratio (dB)
    ax3 = fig.add_subplot(gs[1, 0])
    if n_plot > 0:
        for m in range(1, n_plot):
            ax3.plot(freqs, esd_out[m], color=colors[m], linewidth=0.9,
                     zorder=1)
        ax3.plot(freqs, esd_out[0], "k--", linewidth=1.5, zorder=2)
    ax3.plot(freqs, esd_mean, "b-", linewidth=2.0, zorder=3)
    if not n_plot > 0:
        ax3.set_ylim(esdrange)
    # ax3.set_xlabel("Frequency (Hz)")
    ax3.set_ylabel(f"S/{ref_type} ESD ratio (dB)")
    ax3.set_xscale('log')
    ax3.set_xlim(frange)
    ax3.set_xticks(fticks)
    ax3.xaxis.set_major_formatter(ScalarFormatter())
    ax3.ticklabel_format(style='plain', axis='x', useOffset=False)

    # Subplot 4: Stochastic model ESD ratio (dB) +-1sigma, +-2sigma
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.plot(freqs, esd_mean, "b-", linewidth=2.0)
    ax4.plot(freqs, esd_1s_hi, "b--", linewidth=1.0)
    ax4.plot(freqs, esd_1s_lo, "b--", linewidth=1.0)
    ax4.plot(freqs, esd_2s_hi, "b:", linewidth=0.8)
    ax4.plot(freqs, esd_2s_lo, "b:", linewidth=0.8)
    # ax4.set_xlabel("Frequency (Hz)")
    # ax4.set_ylabel(f"S/{ref_type} ESD ratio (dB)")
    ax4.set_xscale('log')
    ax4.set_xlim(frange)
    ax4.set_xticks(fticks)
    ax4.xaxis.set_major_formatter(ScalarFormatter())
    ax4.ticklabel_format(style='plain', axis='x', useOffset=False)
    ax4.set_ylim(ax3.get_ylim())

    # Subplot 5: Ensemble envelope delay (s)
    ax5 = fig.add_subplot(gs[2, 0])
    if n_plot > 0:
        for m in range(1, n_plot):
            ax5.plot(freqs, ed_out[m], color=colors[m], linewidth=0.9,
                     zorder=1)
        ax5.plot(freqs, ed_out[0], "k--", linewidth=1.5, zorder=2)
    ax5.plot(freqs, ed_mean, "b-", linewidth=2.0, zorder=3)
    ax5.set_xlabel("Frequency (Hz)")
    ax5.set_ylabel(f"S-{ref_type} envelope delay (s)")
    ax5.set_xscale('log')
    ax5.set_yscale('log')
    ax5.set_xlim(frange)
    ax5.set_xticks(fticks)
    ax5.set_ylim(edrange)
    ax5.set_yticks(edticks)
    ax5.xaxis.set_major_formatter(ScalarFormatter())
    ax5.ticklabel_format(style='plain', axis='x', useOffset=False)
    ax5.yaxis.set_major_formatter(ScalarFormatter())
    ax5.ticklabel_format(style='plain', axis='y', useOffset=False)

    # Subplot 6: Stochastic model envelope delay (s) +-1sigma, +-2sigma
    ax6 = fig.add_subplot(gs[2, 1])
    ax6.plot(freqs, ed_mean, "b-", linewidth=2.0)
    ax6.plot(freqs, ed_1s_hi, "b--", linewidth=1.0)
    ax6.plot(freqs, ed_1s_lo, "b--", linewidth=1.0)
    ax6.plot(freqs, ed_2s_hi, "b:", linewidth=0.8)
    ax6.plot(freqs, ed_2s_lo, "b:", linewidth=0.8)
    ax6.set_xlabel("Frequency (Hz)")
    # ax6.set_ylabel(f"S-{ref_type} envelope delay (s)")
    ax6.set_xscale('log')
    ax6.set_yscale('log')
    ax6.set_xlim(frange)
    ax6.set_xticks(fticks)
    ax6.set_ylim(edrange)
    ax6.set_yticks(edticks)
    ax6.xaxis.set_major_formatter(ScalarFormatter())
    ax6.ticklabel_format(style='plain', axis='x', useOffset=False)
    ax6.yaxis.set_major_formatter(ScalarFormatter())
    ax6.ticklabel_format(style='plain', axis='y', useOffset=False)

    fig.tight_layout()
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_path, dpi=dpi, bbox_inches="tight")
    print(f"[+] SUCCESS: Saved to {out_path}")
    plt.close(fig)
