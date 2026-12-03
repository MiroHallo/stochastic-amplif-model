#!/usr/bin/env python3
# =============================================================================
# STOCHASTIC MODEL TO CHARACTERIZE SITE-SPECIFIC AMPLIFICATION - IN AND OUT
#
# Author: Miroslav HALLO
# National Research Institute for Earth Science and Disaster Resilience (NIED)
# E-mail: mhallo@bosai.go.jp
# Tested with: Python 3.14.4 (targeted on 3.9+), NumPy 2.5.5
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
from typing import Optional, Union

import numpy as np

from sm_class import SiteModelClass


# =============================================================================
# FUNCTIONS
# =============================================================================

# Load a 1D layered model from ASCII text file
def load_1d_model_txt(path: Union[Path, str]) -> SiteModelClass:
    """
    Load a block-formatted 1D layered model from text file.

    Args:
        path (Union[Path, str]): Full path of the text file.
    Returns:
        SiteModelClass:
            lay_depth: Top depth of layers [m].
            lay_vs: Shear wave velocity of layers [m/s].
            lay_rho: Density of layers [kg/m3].
            lay_qs: Shear wave Quality factor [-].
            lay_fox: Damping ratio of layers [-].
            ref_depth: Reference depth [m].
            lay_n: Number of layers above the reference depth.
    """
    if isinstance(path, bool) or not isinstance(path, (Path, str)):
        raise ValueError(
            f"path must be a Path or str\n"
            f"    Got: {type(path).__name__} ('{path}')"
        )

    file_path = Path(path)
    if not file_path.is_file():
        raise FileNotFoundError(f"Input file '{file_path}' not found!")

    # Read the whole text ASCII file
    try:
        with file_path.open("r", encoding="utf-8") as handle:
            raw_lines = handle.readlines()
    except OSError as exc:
        raise RuntimeError(f"Error reading file '{file_path}': {exc}") from exc

    # Evaluate the text line by line
    parsed_lines: list[Optional[list[float]]] = []
    for line_no, raw_line in enumerate(raw_lines, start=1):
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        tokens = line.split()
        if any(token.lower() == "auto" for token in tokens):
            parsed_lines.append(None)
        else:
            try:
                parsed_lines.append([float(token) for token in tokens])
            except ValueError as exc:
                raise ValueError(
                    f"Invalid value in '{file_path}' on line {line_no}: {line}"
                ) from exc

    # Check number of valid lines
    if len(parsed_lines) != 6:
        raise ValueError(
            f"Expected 6 lines in '{file_path}', got {len(parsed_lines)}."
        )

    # Check mandatory lines
    if parsed_lines[0] is None or parsed_lines[1] is None:
        raise ValueError("Mandatory lines 'depth' and 'vs' cannot be 'auto'.")

    # Check number of layers
    layer_rows = parsed_lines[:-1]
    n_layers_raw = len(layer_rows[0])
    for idx, row in enumerate(layer_rows):
        if row is not None and len(row) != n_layers_raw:
            raise ValueError(
                f"Layer row {idx} has {len(row)} values, exp. {n_layers_raw}."
            )

    # Reference depth (ref_depth)
    if parsed_lines[5] is None:
        ref_depth = float("inf")
    elif len(parsed_lines[5]) != 1:
        raise ValueError(
            f"Expected a single value for ref_depth in '{file_path}'."
        )
    else:
        ref_depth = float(parsed_lines[5][0])

    # Rows (lay_depth, lay_vs, lay_rho, lay_qs, lay_fox)
    lay_depth: list[float] = parsed_lines[0]
    lay_vs: list[float] = parsed_lines[1]
    lay_rho: Optional[list[float]] = parsed_lines[2]
    lay_qs: Optional[list[float]] = parsed_lines[3]
    lay_fox: Optional[list[float]] = parsed_lines[4]

    return SiteModelClass(
        lay_depth=lay_depth,
        lay_vs=lay_vs,
        lay_rho=lay_rho,
        lay_qs=lay_qs,
        lay_fox=lay_fox,
        ref_depth=ref_depth
    )


# -----------------------------------------------------------------------------
# Save Stochastic Model into text file
def save_stochastic_model_txt(freqs: np.ndarray, esd_mean: np.ndarray,
                              esd_sigma: np.ndarray, ed_mean_log: np.ndarray,
                              ed_sigma_log: np.ndarray, ref_type: str,
                              base_path: Union[Path, str]) -> None:
    """
    Save the Stochastic Model curves into an ASCII text file.

    Args:
        freqs (np.ndarray): Frequency vector [Hz].
        esd_mean (np.ndarray): Mean ESD ratio across all realizations [dB].
        esd_sigma (np.ndarray): Standard deviation of ESD ratio [dB].
        ed_mean_log (np.ndarray): Mean of log10(ED) across all realizations.
        ed_sigma_log (np.ndarray): Standard deviation of log10(ED).
        ref_type (str): Transfer function type string ('R', 'B', or 'I').
        base_path (Path): Full path for the output files.
    Returns:
        None.
    """
    if isinstance(base_path, bool) or not isinstance(base_path, (Path, str)):
        raise ValueError(
            f"path must be a Path or str\n"
            f"    Got: {type(base_path).__name__} ('{base_path}')"
        )
    if (freqs.ndim != 1 or esd_mean.ndim != 1 or esd_sigma.ndim != 1):
        raise ValueError(
            "freqs, esd_mean, and esd_sigma must be 1D arrays, "
            f"got {freqs.ndim}, {esd_mean.ndim}, {esd_sigma.ndim}."
        )
    if (ed_mean_log.ndim != 1 or ed_sigma_log.ndim != 1):
        raise ValueError(
            "ed_mean_log and ed_sigma_log must be 1D arrays, "
            f"got {ed_mean_log.ndim}, {ed_sigma_log.ndim}."
        )
    if not (freqs.shape == esd_mean.shape == esd_sigma.shape):
        raise ValueError(
            "freqs, esd_mean, and esd_sigma must have the same shape, "
            f"got {freqs.shape}, {esd_mean.shape}, {esd_sigma.shape}."
        )
    if not (freqs.shape == ed_mean_log.shape == ed_sigma_log.shape):
        raise ValueError(
            "freqs, ed_mean_log, and ed_sigma_log must have the same shape, "
            f"got {freqs.shape}, {ed_mean_log.shape}, {ed_sigma_log.shape}."
        )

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

    # Prepare output path
    base_path = Path(base_path)
    base_path.parent.mkdir(parents=True, exist_ok=True)
    mean_path = base_path.with_name(f"{base_path.name}_mean.txt")
    sigma_path = base_path.with_name(f"{base_path.name}_sigma.txt")

    # Format values inside %11.5f column width
    def _format(arr: np.ndarray) -> list[str]:
        return [
            f"{val:11.5f}" if np.isfinite(val) else f"{'NaN':>11s}"
            for val in arr
        ]

    # Prepare headers (mean)
    header_lines = [
        "# STOCHASTIC MODEL OF SITE AMPLIFICATION (Hallo et al., 2022)",
        f"# Frequency | S/{ref_type} ratio | S/{ref_type} ESD ratio | "
        f"S-{ref_type} envelope delay (ED)",
        "# Hz        | -         | dB            | sec",
    ]

    # Prepare data (mean)
    data_lines = [
        f"{c0} {c1} {c2} {c3}"
        for c0, c1, c2, c3 in zip(_format(freqs), _format(spec_ratio),
                                  _format(esd_mean), _format(ed_mean))
    ]

    # Save to text file (mean)
    with open(mean_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(header_lines + data_lines) + "\n")
    print(f"[+] SUCCESS: Results saved to: {mean_path}")

    # Prepare headers (sigma)
    header_lines_s = [
        "# STOCHASTIC MODEL OF SITE AMPLIFICATION: SIGMA (Hallo et al., 2022)",
        f"# Frequency | S/{ref_type} ratio                                    "
        f" | S/{ref_type} ESD ratio (dB)                            "
        f"| S-{ref_type} envelope delay (sec)",
        "# Hz        | +1 sigma  | -1 sigma  | +2 sigma  | -2 sigma  "
        "| +1 sigma  | -1 sigma  | +2 sigma  | -2 sigma  "
        "| +1 sigma  | -1 sigma  | +2 sigma  | -2 sigma"
    ]

    # Prepare data (sigma)
    data_lines_s = [
        f"{c0} {c1} {c2} {c3} {c4} {c5} {c6} {c7} {c8} {c9} {c10} {c11} {c12}"
        for c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12 in zip(
                _format(freqs), _format(spec_1s_hi), _format(spec_1s_lo),
                _format(spec_2s_hi), _format(spec_2s_lo), _format(esd_1s_hi),
                _format(esd_1s_lo), _format(esd_2s_hi), _format(esd_2s_lo),
                _format(ed_1s_hi), _format(ed_1s_lo), _format(ed_2s_hi),
                _format(ed_2s_lo),
            )
    ]

    # Save to text file (sigma)
    with open(sigma_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(header_lines_s + data_lines_s) + "\n")
    print(f"[+] SUCCESS: Results saved to: {sigma_path}")
