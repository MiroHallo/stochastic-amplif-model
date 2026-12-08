#!/usr/bin/env python3
# =============================================================================
# STOCHASTIC MODEL TO CHARACTERIZE SITE-SPECIFIC AMPLIFICATION
#
# Author: Miroslav HALLO
# National Research Institute for Earth Science and Disaster Resilience (NIED)
# E-mail: mhallo@bosai.go.jp
# Tested with: Python 3.14.4 (targeted on 3.9+), Jax 0.12.1, NumPy 2.5.5,
#              psutil 7.2.2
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

import sys
from datetime import datetime
from functools import partial
from pathlib import Path
from typing import Any, Union

import jax
import jax.numpy as jnp
import numpy as np
import psutil

import sm_config as cfg
from sm_class import (TransferType, DensityType, VelocityType, SettingsClass)
from sm_inout import (load_1d_model_txt, save_stochastic_model_txt)
from sm_plots import (plot_perturbed_models, plot_stochastic_model)


# =============================================================================
# FUNCTIONS
# =============================================================================

# Seismic response of damped soil layers to incident SH-wave (one model, JAX)
def resp_sh_jit(
        depth: jnp.ndarray, vs: jnp.ndarray, rho: jnp.ndarray,
        fox: jnp.ndarray, inc: Union[float, jnp.ndarray], freqs: jnp.ndarray,
        transfer_type: TransferType
        ) -> tuple[jnp.ndarray, jnp.ndarray]:
    """
    Compute seismic response of damped soil layers to incident SH-wave.

    Args:
        depth (jnp.ndarray): Top depth of layers [m].
        vs (jnp.ndarray): Shear wave velocity of layers [m/s].
        rho (jnp.ndarray): Density of layers [kg/m3].
        fox (jnp.ndarray): Damping ratio of layers [-].
        inc (float or jnp.ndarray): Wave incidence angle [deg] (one, 0-60).
        freqs (jnp.ndarray): Array of frequencies [Hz].
        transfer_type (TransferType): Type outcrop / borehole / incidence.
    Returns:
        tuple: h_vec (jnp.ndarray): Complex transfer function [-].
               ed_vec (jnp.ndarray): Envelope delay [s].
    """
    # Prepare variables
    df = freqs[1] - freqs[0]
    two_pi_f = 2.0 * jnp.pi * freqs

    # Thickness of layers (last layer is half-space)
    thick = jnp.diff(depth)

    # Complex shear wave velocity and slownesses
    vs_s = vs * (1.0 + 1j * fox)
    h_slow = jnp.sin(jnp.deg2rad(inc)) / vs[-1]
    v_slow = jnp.sqrt((1.0 / (vs_s ** 2)) - (h_slow ** 2))

    # Complex impedance ratio
    vs_s_imp = (vs_s ** 2) * v_slow
    alpha_s = (rho[:-1] * vs_s_imp[:-1]) / (rho[1:] * vs_s_imp[1:])

    a_top = jnp.ones_like(two_pi_f, dtype=jnp.complex64)
    b_top = jnp.ones_like(two_pi_f, dtype=jnp.complex64)

    # Define recursive loop over layers
    def layer_step(carry, layer_inputs):
        a_curr, b_curr = carry
        thick_l, vslow_l, alpha_l = layer_inputs
        # Complex wave number x thickness
        ks_h = two_pi_f * thick_l * vslow_l
        # Amplitudes of up-going and down-going waves
        e_pos = jnp.exp(1j * ks_h)
        e_neg = jnp.exp(-1j * ks_h)
        a_next = (
            0.5 * a_curr * (1.0 + alpha_l) * e_pos
            + 0.5 * b_curr * (1.0 - alpha_l) * e_neg
        )
        b_next = (
            0.5 * a_curr * (1.0 - alpha_l) * e_pos
            + 0.5 * b_curr * (1.0 + alpha_l) * e_neg
        )
        return (a_next, b_next), None

    # Run recursive loop over layers (JAX)
    (a_bot, b_bot), _ = jax.lax.scan(
        layer_step,
        (a_top, b_top),
        (thick, v_slow[:-1], alpha_s),
    )

    # Transfer function type
    if transfer_type == TransferType.B:            # Surface-to-Borehole
        h_vec = (a_top + b_top) / (a_bot + b_bot)
    elif transfer_type == TransferType.I:          # Surface-to-Incidence
        h_vec = 2.0 / a_bot
    elif transfer_type == TransferType.R:          # Surface-to-Outcrop
        h_vec = 1.0 / a_bot
    else:
        raise ValueError(f"Unsupported transfer_type: {transfer_type}")

    # Envelope delay
    y_conj = jnp.conj(h_vec)
    phase_unwrapped = jnp.unwrap(jnp.angle(y_conj))
    d_phase = jnp.diff(phase_unwrapped) / df
    dfi = jnp.concatenate([d_phase[:1], d_phase])
    ed_vec = dfi / (2.0 * jnp.pi)
    # NaN Envelope Delay for cases on the edge of numerical precision
    ed_vec = jnp.where(jnp.abs(h_vec) > 1e-6, ed_vec, jnp.nan)

    return h_vec, ed_vec


# -----------------------------------------------------------------------------
# Stochastic model (one site, all model perturbations, JAX)
@partial(jax.jit, static_argnames=('settings',))
def stochastic_model_jit(
        key: Any, depth0: jnp.ndarray, vs0: jnp.ndarray,
        rho0: jnp.ndarray, fox0: jnp.ndarray, freqs: jnp.ndarray,
        lay_n: int, settings: SettingsClass
        ) -> tuple[jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray,
                   jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray,
                   jnp.ndarray, jnp.ndarray, jnp.ndarray]:
    """
    Compute the Stochastic Model (SM) to characterize seismic ground motion
    amplification between ground surface and reference points (run all
    perturbations at once by JAX)

    Args:
        key (Any): Random generator key (key = jax.random.PRNGKey(seed)).
        depth0 (jnp.ndarray): Top depth of layers [m].
        vs0 (jnp.ndarray): Shear wave velocity of layers [m/s].
        rho0 (jnp.ndarray): Density of layers [kg/m3].
        fox0 (jnp.ndarray): Damping ratio of layers [-].
        freqs (jnp.ndarray): Array of frequencies [Hz].
        lay_n (int): Number of valid layers.
        settings (SettingsClass):
            transfer_type: Transfer Fun. type (outcrop / borehole / incidence).
            density_type: Density perturbation mode switch (auto / naga).
            velocity_type: Velocity pert. mode switch (modulus / velocity).
            freq_start: Frequencies of output spectral curve (start) [Hz].
            freq_end: Frequencies of output spectral curve (end) [Hz].
            freq_n: Number of frequencies of output spectral curve.
            pert_n: Number of perturbed models.
            out_n: Number of output perturbed models for plots.
            pert_vel_1s: Layers' shear modulus / velocity perturbation [%].
            pert_den_1s: Layers' mass density pert. [%] (for auto switch).
            pert_fox_1s: Layers' material damping perturbation [%].
            pert_dep_1s: Layers' thickness perturbation [%].
            pert_inc_1s: Incident angle pert. [deg] (centered on vertical).
    Returns:
        tuple: esd_mean (jnp.ndarray): Mean Energy Spectral Density ratio [dB].
               esd_sigma (jnp.ndarray): 1-sigma standard deviation of ESD [dB].
               ed_mean_log (jnp.ndarray): Mean log10 Envelope Delay [log10(s)].
               ed_sigma_log (jnp.ndarray): 1-sigma standard dev. of log10 ED.
               h_out (jnp.ndarray): Complex transfer functions for out_n models
               ed_out (jnp.ndarray): Envelope delays for first out_n models [s]
               depth_out (jnp.ndarray): Perturbed top depth of layers [m].
               vs_out (jnp.ndarray): Perturbed S-wave velocity of layers [m/s].
               rho_out (jnp.ndarray): Perturbed density of layers [kg/m3].
               fox_out (jnp.ndarray): Perturbed damping ratio of layers [-].
               inc_out (jnp.ndarray): Perturbed incident angles [deg].
    """
    # Validate static array shapes and layer count during JIT tracing
    if depth0.ndim != 1:
        raise ValueError(f"depth0 must be a 1D array, got {depth0.ndim}D.")
    if not (depth0.shape == vs0.shape == rho0.shape == fox0.shape):
        raise ValueError(
            "depth0, vs0, rho0, and fox0 must have the same shape, "
            f"got {depth0.shape}, {vs0.shape}, {rho0.shape}, {fox0.shape}."
        )
    if depth0.shape[0] < 2:
        raise ValueError(
            f"Number of layers must be greater than 1, got {depth0.shape[0]}."
        )
    if freqs.ndim != 1:
        raise ValueError(f"freqs must be a 1D array, got {freqs.ndim}D.")
    if freqs.shape[0] < 2:
        raise ValueError(
            f"Number of frequencies must be greater than 1, {freqs.shape[0]}."
        )

    # Prepare for random perturbations
    s_vel = settings.pert_vel_1s / 100.0
    s_den = settings.pert_den_1s / 100.0
    s_fox = settings.pert_fox_1s / 100.0
    s_dep = settings.pert_dep_1s / 100.0
    s_inc = settings.pert_inc_1s
    nlay = depth0.shape[0]

    # -------------------------------------------
    # Step 1 - Perturb velocity models

    # Generate random numbers
    key_vel, key_den, key_fox, key_dep, key_inc = jax.random.split(key, 5)
    z_vel = jax.random.normal(
        key_vel, shape=(settings.pert_n, nlay), dtype=jnp.float32
    )
    z_den = jax.random.normal(
        key_den, shape=(settings.pert_n, nlay), dtype=jnp.float32
    )
    z_fox = jax.random.normal(
        key_fox, shape=(settings.pert_n, nlay), dtype=jnp.float32
    )
    z_dep = jax.random.normal(
        key_dep, shape=(settings.pert_n, nlay), dtype=jnp.float32
    )
    z_inc = jax.random.normal(
        key_inc, shape=(settings.pert_n,), dtype=jnp.float32
    )

    # Tie padded layers to the last real layer (without recompilation)
    last_idx = jnp.clip(
        jnp.asarray(lay_n, dtype=jnp.int32) - 1, 0, nlay - 1
    )
    idx_row = jnp.arange(nlay, dtype=jnp.int32)[None, :]

    z_vel = jnp.where(
        idx_row > last_idx,
        jax.lax.dynamic_slice_in_dim(z_vel, last_idx, slice_size=1, axis=1),
        z_vel,
    )
    z_den = jnp.where(
        idx_row > last_idx,
        jax.lax.dynamic_slice_in_dim(z_den, last_idx, slice_size=1, axis=1),
        z_den,
    )
    z_fox = jnp.where(
        idx_row > last_idx,
        jax.lax.dynamic_slice_in_dim(z_fox, last_idx, slice_size=1, axis=1),
        z_fox,
    )

    # Random perturbations of physical parameters
    # Perturb density
    rho_pert = rho0[None, :] * jnp.exp(z_den * s_den)
    # Perturb damping
    fox_pert = fox0[None, :] * jnp.exp(z_fox * s_fox)
    # Perturb S-wave velocity or shear modulus
    if settings.velocity_type == VelocityType.VELOCITY:
        vs_pert = vs0[None, :] * jnp.exp(z_vel * s_vel)
    elif settings.velocity_type == VelocityType.MODULUS:
        g0 = (vs0 ** 2) * rho0  # Get shear modulus G0
        g_pert = g0[None, :] * jnp.exp(z_vel * s_vel)
        vs_pert = jnp.sqrt(g_pert / rho_pert)
    else:
        raise ValueError("Invalid velocity perturbation type")

    # Empirical density from Nagashima & Kawase (2021)
    if settings.density_type == DensityType.NAGASHIMA:
        rho_pert = 1000.0 * (1.0 + 0.187 * (vs_pert ** 0.263))

    # Perturb depths of interfaces (through layer thickness)
    h0 = jnp.diff(depth0)
    h_pert = h0[None, :] * jnp.exp(z_dep[:, :-1] * s_dep)
    top0 = jnp.broadcast_to(depth0[0], (settings.pert_n, 1))
    depth_pert = jnp.concatenate(
        [top0, top0 + jnp.cumsum(h_pert, axis=1)], axis=1
    )

    # Incident angle perturbations [deg]
    inc_pert = jnp.clip(
        jnp.abs(60.0 - jnp.abs(jnp.abs(z_inc * s_inc) - 60.0)), 0.0, 60.0
    )

    # Set index 0 to the original unperturbed model
    depth_pert = depth_pert.at[0].set(depth0)
    vs_pert = vs_pert.at[0].set(vs0)
    if settings.density_type == DensityType.NAGASHIMA:
        rho_tmp = 1000.0 * (1.0 + 0.187 * (vs0 ** 0.263))
        rho_pert = rho_pert.at[0].set(rho_tmp)
    else:
        rho_pert = rho_pert.at[0].set(rho0)
    fox_pert = fox_pert.at[0].set(fox0)
    inc_pert = inc_pert.at[0].set(0.0)

    # -------------------------------------------
    # Step 2 - Ensemble of Transfer Functions (all perturbed models, JAX)

    h_all, ed_all = jax.vmap(
        resp_sh_jit, in_axes=(0, 0, 0, 0, 0, None, None)
    )(
        depth_pert, vs_pert, rho_pert, fox_pert, inc_pert,
        freqs, settings.transfer_type
    )

    # -------------------------------------------
    # Step 3 - Stochastic Model

    # Energy spectral density [dB]
    esd_all = 10.0 * jnp.log10(jnp.abs(h_all) ** 2)
    esd_safe = jnp.where(jnp.isfinite(esd_all), esd_all, jnp.nan)
    esd_mean = jnp.nanmean(esd_safe, axis=0)
    esd_sigma = jnp.nanstd(esd_safe, axis=0, ddof=0)

    # Envelope delay in log10 scale
    valid_ed = jnp.isfinite(ed_all) & (ed_all > 0.0)
    ed_safe = jnp.where(valid_ed, ed_all, jnp.nan)
    ed_log_all = jnp.log10(ed_safe)
    ed_mean_log = jnp.nanmean(ed_log_all, axis=0)
    ed_sigma_log = jnp.nanstd(ed_log_all, axis=0, ddof=0)

    # -------------------------------------------
    # First out_n perturbed models (index 0 is the unperturbed baseline model)
    h_out = h_all[: settings.out_n]
    ed_out = ed_all[: settings.out_n]
    depth_out = depth_pert[: settings.out_n]
    vs_out = vs_pert[: settings.out_n]
    rho_out = rho_pert[: settings.out_n]
    fox_out = fox_pert[: settings.out_n]
    inc_out = inc_pert[: settings.out_n]

    return (
        esd_mean, esd_sigma, ed_mean_log, ed_sigma_log,
        h_out, ed_out, depth_out, vs_out, rho_out, fox_out, inc_out
    )


# -----------------------------------------------------------------------------
# Check memory requirements by stochastic model and JAX vectorization
def check_memory_req(freq_n: int, pert_n: int, out_n: int, lay_n: int,
                     pad: int = 20) -> None:
    """
    Estimate and validate RAM/GPU requirements before first JAX execution.

    Args:
        freq_n (int): Number of frequencies of output spectral curve.
        pert_n (int): Number of perturbed models.
        out_n (int): Number of output perturbed models for plots.
        lay_n (int): Number of valid layers of 1D velocity models (max value).
        pad (int): Number of padding layers (default value: 20).
    Returns:
        None.
    """
    if isinstance(freq_n, bool) or not isinstance(freq_n, int) or freq_n <= 0:
        raise ValueError(f"freq_n must be a positive integer, got {freq_n}.")
    if isinstance(pert_n, bool) or not isinstance(pert_n, int) or pert_n <= 0:
        raise ValueError(f"pert_n must be a positive integer, got {pert_n}.")
    if isinstance(out_n, bool) or not isinstance(out_n, int) or out_n < 0:
        raise ValueError(f"out_n must be a non-negative integer, got {out_n}.")
    if isinstance(lay_n, bool) or not isinstance(lay_n, int) or lay_n <= 0:
        raise ValueError(f"lay_n must be a positive integer, got {lay_n}.")
    if isinstance(pad, bool) or not isinstance(pad, int) or pad <= 0:
        raise ValueError(f"pad must be a positive integer, got {pad}.")

    try:
        backend = jax.default_backend()
    except Exception:
        backend = "unknown"

    # Get available system RAM
    available_ram_gb = psutil.virtual_memory().available / 1e9

    # Number of all layers in arrays (valid + pad)
    n_lay = max(pad, int(np.ceil(lay_n / pad) * pad))

    print("[*] Memory Usage Forecast")
    print(f"    Backend:                {backend}")
    print(f"    Frequencies:            {freq_n}")
    print(f"    Perturbations / Output: {pert_n} / {out_n}")
    print(f"    Available System RAM:   {available_ram_gb:.2f} GB")

    # Host output arrays (float32 = 4B, complex64 = 8B)
    out_bytes = (
        (out_n * freq_n * (8 + 4))  # h_out, ed_out
        + (4 * out_n * n_lay * 4)   # depth_out, vs_out, rho_out ..
        + (4 * freq_n * 4)          # esd_mean, esd_sigma, ed_mean_log ..
    )
    out_size_gb = out_bytes / 1e9
    out_size_mb = out_size_gb * 1e3

    # Peak working JAX: (pert_n, freq_n) + (pert_n, n_lay) with XLA buffer
    freq_bytes = pert_n * freq_n * (8 + 5 * 4)  # h_all, ed_all, esd_all ..
    lay_bytes = pert_n * n_lay * (8 * 4)        # z_vel, depth_pert ..
    peak_gb = ((freq_bytes + lay_bytes) * 1.5) / 1e9
    peak_mb = peak_gb * 1e3

    # Display
    print(f"    Layers: {n_lay}:")
    if out_size_gb < 1:
        print(f"    Device-to-host transfer:   {out_size_mb:.2f} MB")
    else:
        print(f"    Device-to-host transfer:   {out_size_gb:.2f} GB")
    if peak_gb < 1:
        print(f"    Peak JAX memory footprint: {peak_mb:.2f} MB")
    else:
        print(f"    Peak JAX memory footprint: {peak_gb:.2f} GB")

    # Check RAM (estimated device-to-host transfer)
    if out_size_gb > available_ram_gb * 0.5:
        raise MemoryError(
            f"Insufficient RAM to run! Transfer requires {out_size_gb:.2f} GB."
        )

    # Check memory footprint (JAX on CPU)
    if backend in ("cpu", "unknown") and peak_gb > available_ram_gb * 0.5:
        raise MemoryError(
            f"Insufficient RAM to run! JAX requires {peak_gb:.2f} GB."
        )

    # Check memory footprint (JAX on GPU)
    if peak_gb > 64.0:
        raise MemoryError(
            f"Memory footprint ({peak_gb:.1f} GB) exceeds hard limit of 64 GB!"
        )
    if peak_gb > 8.0:
        print(
            "    ADVISORY: High memory footprint! Consider reducing number of "
            "model perturbations or number of output frequencies."
        )

    print("[*] SUCCESS: Memory check passed")


# -----------------------------------------------------------------------------
# Main function
def main() -> None:
    """
    Main function for standalone execution.

    - Initialize settings and classes.
    - Read 1D layered velocity model from the INPUT_FILE.
    - Calculates Stochastic Model to predict site-specific amplification.
    - Save results.
    """
    print("-" * 50)

    # Get the directory where the current script is located
    proj_root = Path(__file__).parent.resolve()

    # Create directory for results
    res_dir = proj_root / "results"
    res_dir.mkdir(parents=True, exist_ok=True)

    # Prepare timestamp (Format: yyyyMMdd_HHmmss) and outfile name pattern
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    outfile = f"{timestamp}_sm"

    # Initialize settings from sm_config.py
    print("[*] Initialize settings")
    settings = SettingsClass(
        transfer_type=cfg.TRANSFER_TYPE,
        density_type=cfg.DENSITY_TYPE,
        velocity_type=cfg.VELOCITY_TYPE,
        freq_start=cfg.FREQ_START,
        freq_end=cfg.FREQ_END,
        freq_n=cfg.FREQ_N,
        pert_n=cfg.PERT_N,
        out_n=cfg.OUT_N,
        pert_vel_1s=cfg.PERT_VEL_1S,
        pert_den_1s=cfg.PERT_DEN_1S,
        pert_fox_1s=cfg.PERT_FOX_1S,
        pert_dep_1s=cfg.PERT_DEP_1S,
        pert_inc_1s=cfg.PERT_INC_1S
    )

    # Initialize freqs for JAX
    freqs = settings.generate_freqs_jax()
    freqs_np = np.asarray(freqs)

    # Prepare transfer type string
    ref_type = settings.transfer_type.name

    # -------------------------------------------
    # Check memory requirements for JAX
    print("[*] Check memory requirements")
    check_memory_req(settings.freq_n, settings.pert_n, settings.out_n, 5)

    # -------------------------------------------
    # Read input file with 1D layered velocity model
    print("[*] Read input file")
    input_path = Path(cfg.INPUT_FILE)
    model_1d = load_1d_model_txt(input_path)

    # -------------------------------------------
    # Initialize model for JAX
    print("[*] Initialize velocity model")
    depth, vs, rho, fox = model_1d.generate_arrays_jax()

    # -------------------------------------------
    # Run stochastic model
    print("[*] Calculate stochastic model (JAX)")
    try:
        key = jax.random.key(0)  # Same seed for all (new JAX version)
    except AttributeError:
        key = jax.random.PRNGKey(0)  # Same seed for all (old JAX version)
    (
        esd_mean_j, esd_sigma_j, ed_mean_log_j, ed_sigma_log_j, h_out_j,
        ed_out_j, depth_out_j, vs_out_j, rho_out_j, fox_out_j, inc_out_j
    ) = stochastic_model_jit(
        key=key,
        depth0=depth,
        vs0=vs,
        rho0=rho,
        fox0=fox,
        freqs=freqs,
        lay_n=model_1d.lay_n,
        settings=settings
    )

    # Convert outputs from JAX device arrays to NumPy arrays on host
    esd_mean = np.asarray(esd_mean_j)
    esd_sigma = np.asarray(esd_sigma_j)
    ed_mean_log = np.asarray(ed_mean_log_j)
    ed_sigma_log = np.asarray(ed_sigma_log_j)
    h_out = np.asarray(h_out_j)
    ed_out = np.asarray(ed_out_j)
    depth_out = np.asarray(depth_out_j)
    vs_out = np.asarray(vs_out_j)
    rho_out = np.asarray(rho_out_j)
    fox_out = np.asarray(fox_out_j)
    inc_out = np.asarray(inc_out_j)
    print("[*] SUCCESS: Stochastic model finished (end of JAX)")

    # -------------------------------------------
    # Save stochastic model (SM) to a text file
    print("[*] Save SM to a text file")
    base_path = res_dir / f"{outfile}_stochastic_model"
    save_stochastic_model_txt(freqs_np, esd_mean, esd_sigma, ed_mean_log,
                              ed_sigma_log, ref_type, base_path)

    # -------------------------------------------
    # Plot results
    print("[*] Plot results")
    dpi = 600
    output_path = res_dir / f"{outfile}_perturbed_models.png"
    plot_perturbed_models(depth_out, vs_out, rho_out, fox_out, inc_out,
                          model_1d.ref_depth, output_path, dpi)

    output_path = res_dir / f"{outfile}_stochastic_model.png"
    plot_stochastic_model(freqs_np, h_out, ed_out, esd_mean, esd_sigma,
                          ed_mean_log, ed_sigma_log, ref_type,
                          output_path, dpi)

    print("[*] SUCCESS: All done")


# -----------------------------------------------------------------------------
# Entry point
if __name__ == "__main__":
    try:
        main()
    except (
        FileNotFoundError, ValueError, RuntimeError, MemoryError, OSError
    ) as e:
        print(f"[!] ERROR: {e}")
        sys.exit(1)
