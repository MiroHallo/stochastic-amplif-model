#!/usr/bin/env python3
# =============================================================================
# STOCHASTIC MODEL TO CHARACTERIZE SITE-SPECIFIC AMPLIFICATION - CLASSES
#
# Author: Miroslav HALLO
# National Research Institute for Earth Science and Disaster Resilience (NIED)
# E-mail: mhallo@bosai.go.jp
# Tested with: Python 3.14.4 (targeted on 3.9+), Jax 0.12.1, NumPy 2.5.5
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

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Optional

import jax.numpy as jnp
import numpy as np


# =============================================================================
# CLASSES
# =============================================================================

class TransferType(Enum):
    R = "outcrop"                 # Surface-to-Outcrop Transfer Function
    B = "borehole"                # Surface-to-Borehole Transfer Function
    I = "incidence"  # noqa: E741 - Surface-to-Incidence Transfer Function


class DensityType(Enum):
    AUTOMATIC = "auto"  # Automatic (independent) perturbation of densities
    NAGASHIMA = "naga"  # Densities from relation by Nagashima & Kawase (2021)


class VelocityType(Enum):
    MODULUS = "modulus"    # Direct perturbation of shear modulus
    VELOCITY = "velocity"  # Direct perturbation of shear-wave velocity


@dataclass(frozen=True)
class SettingsClass:
    """
    General configuration container.

    Attributes:
        transfer_type: Transfer Function type (outcrop / borehole / incidence).
        density_type: Density perturbation mode switch (auto / naga).
        velocity_type: Velocity perturbation mode switch (modulus / velocity).
        freq_start: Frequencies of output spectral curve (start) [Hz].
        freq_end: Frequencies of output spectral curve (end) [Hz].
        freq_n: Number of frequencies of output spectral curve.
        pert_n: Number of perturbed models.
        out_n: Number of output perturbed models for plots.
        pert_vel_1s: Layers' shear modulus / velocity perturbation [%].
        pert_den_1s: Layers' mass density perturbation [%] (for auto switch).
        pert_fox_1s: Layers' material damping perturbation [%].
        pert_dep_1s: Layers' thickness perturbation [%].
        pert_inc_1s: Incident angle perturbation [deg] (centered on vertical).
    """
    transfer_type: TransferType = TransferType.R
    density_type: DensityType = DensityType.AUTOMATIC
    velocity_type: VelocityType = VelocityType.MODULUS
    freq_start: float = 0.1
    freq_end: float = 50.0
    freq_n: int = 1000
    pert_n: int = 1000
    out_n: int = 100
    pert_vel_1s: float = 15.0
    pert_den_1s: float = 15.0
    pert_fox_1s: float = 15.0
    pert_dep_1s: float = 15.0
    pert_inc_1s: float = 15.0

    def generate_freqs_jax(self) -> jnp.ndarray:
        """Generate array of frequencies for JAX."""
        return jnp.linspace(
            self.freq_start, self.freq_end, self.freq_n, dtype=jnp.float32
        )

    def __post_init__(self) -> None:
        """Validates configuration parameters and ensures correct types."""
        # Check float constants
        fields = [
            'freq_start', 'freq_end', 'pert_vel_1s', 'pert_den_1s',
            'pert_fox_1s', 'pert_dep_1s', 'pert_inc_1s'
        ]
        for fi in fields:
            value = getattr(self, fi)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(
                    f"{fi} must be a number (float)\n"
                    f"    Got: {type(value).__name__} ('{value}')"
                )
            value = float(value)
            object.__setattr__(self, fi, value)
            if value != value or abs(value) == float("inf"):
                raise ValueError(
                    f"{fi} must be a finite number (not NaN or inf)"
                )

        # Check int constants
        for fi in ['freq_n', 'pert_n', 'out_n']:
            value = getattr(self, fi)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(
                    f"{fi} must be a number (integer)\n"
                    f"    Got: {type(value).__name__} ('{value}')"
                )

        # Check positive values
        abs_fields = [
            'freq_start', 'freq_end', 'freq_n', 'pert_n', 'pert_vel_1s',
            'out_n', 'pert_den_1s', 'pert_fox_1s', 'pert_dep_1s', 'pert_inc_1s'
        ]
        for fi in abs_fields:
            value = getattr(self, fi)
            if value < 0:
                raise ValueError(f"{fi} must be non-negative number")

        # Validate freq_n
        if self.freq_n < 2:
            raise ValueError(
                f"freq_n must be greater than 1\n"
                f"    Got: {self.freq_n}"
            )

        # Validate pert_n
        if self.pert_n < 3:
            raise ValueError(
                f"pert_n must be greater than 2\n"
                f"    Got: {self.pert_n}"
            )

        # Validate pert_inc_1s
        if self.pert_inc_1s > 30:
            raise ValueError(
                f"pert_inc_1s must be smaller or equal to 30.0\n"
                f"    Got: {self.pert_inc_1s}"
            )

        # Validate pert_vel_1s, pert_den_1s, pert_fox_1s, pert_dep_1s
        if (
            self.pert_vel_1s >= 200 or self.pert_den_1s >= 200 or
            self.pert_fox_1s >= 200 or self.pert_dep_1s >= 200
        ):
            raise ValueError("Perturbation must be smaller than 200%")

        # Validate freq_start
        if (self.freq_start < 0.001):
            raise ValueError("freq_start must be greater or equal to 0.001 Hz")

        # Validate freq_end
        if (self.freq_end > 10000):
            raise ValueError("freq_end must be smaller or equal to 10 kHz")

        # Validate freq_start and freq_end
        if self.freq_end <= self.freq_start:
            raise ValueError("freq_end must be greater than freq_start")

        # Validate out_n
        if self.out_n > self.pert_n:
            raise ValueError(
                f"out_n must be smaller or equal to pert_n\n"
                f"    Got: {self.out_n}"
            )

        # Type of the Transfer Function, Density and Velocity perturbation
        enum_fields = [
            ("transfer_type", TransferType, "transfer function type"),
            ("density_type", DensityType, "density perturbation type"),
            ("velocity_type", VelocityType, "velocity perturbation type")
        ]
        for attr_name, enum_cls, label in enum_fields:
            value = getattr(self, attr_name)
            if isinstance(value, str):
                valuelow = value.lower()
                matched = next(
                    (item for item in enum_cls if item.value == valuelow), None
                )
                if matched is not None:
                    value = matched
                    object.__setattr__(self, attr_name, value)
            if not isinstance(value, enum_cls):
                valid_options = [item.value for item in enum_cls]
                raise ValueError(
                    f"Invalid {label}\n"
                    f"    Got: {type(value).__name__} ('{value}')\n"
                    f"    Supported values: {valid_options}"
                )


@dataclass(frozen=True)
class SiteModelClass:
    """
    Configuration container for 1D layered velocity model.

    Attributes:
        lay_depth: Top depth of layers [m].
        lay_vs: Shear wave velocity of layers [m/s].
        lay_rho: Density of layers [kg/m3].
        lay_qs: Shear wave Quality factor [-].
        lay_fox: Damping ratio of layers [-].
        ref_depth: Reference depth [m].
        lay_n: Number of layers above the reference depth.
    """
    lay_depth: Any
    lay_vs: Any
    lay_rho: Optional[Any] = None
    lay_qs: Optional[Any] = None
    lay_fox: Optional[Any] = None
    ref_depth: float = float("inf")
    lay_n: int = field(init=False)

    def generate_arrays_jax(
            self, pad: int = 20
            ) -> tuple[jnp.ndarray, jnp.ndarray, jnp.ndarray, jnp.ndarray]:
        """Returns padded arrays ready for functions (for JAX)."""
        if isinstance(pad, bool) or not isinstance(pad, int) or pad <= 0:
            raise ValueError(
                f"pad must be a positive integer\n"
                f"    Got: {type(pad).__name__} ('{pad}')"
            )

        # Padding arrays (to reduce number of compiled versions by JIT)
        target_n = max(pad, int(np.ceil(self.lay_n / pad) * pad))
        pad_len = target_n - self.lay_n
        if pad_len > 0:
            depth = np.pad(self.lay_depth, (0, pad_len), mode="edge")
            vs = np.pad(self.lay_vs, (0, pad_len), mode="edge")
            rho = np.pad(self.lay_rho, (0, pad_len), mode="edge")
            fox = np.pad(self.lay_fox, (0, pad_len), mode="edge")
        else:
            depth = self.lay_depth
            vs = self.lay_vs
            rho = self.lay_rho
            fox = self.lay_fox

        # Transfer to jnp.ndarray
        return (
            jnp.asarray(depth, dtype=jnp.float32),
            jnp.asarray(vs, dtype=jnp.float32),
            jnp.asarray(rho, dtype=jnp.float32),
            jnp.asarray(fox, dtype=jnp.float32)
        )

    def __post_init__(self) -> None:
        """Validates input arrays and autofill empty ones."""
        # Check 1D arrays
        def _check_1d(name: str, value: Any) -> np.ndarray:
            if isinstance(value, (bool, int, float, str, bytes, dict)):
                raise ValueError(
                    f"{name} must be a 1D array, got {type(value).__name__}"
                )
            try:
                arr = np.asarray(value, dtype=np.float32)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"{name} could not be converted to a array"
                ) from exc
            if arr.dtype == np.object_:
                raise ValueError(f"{name} must not have object dtype")
            if arr.ndim != 1:
                raise ValueError(
                    f"{name} must be a 1D array (got shape {arr.shape})"
                )
            if arr.size == 0:
                raise ValueError(f"{name} must not be empty")
            if not np.issubdtype(arr.dtype, np.number):
                raise ValueError(f"{name} must have a numeric dtype")
            if arr.dtype == np.bool_:
                raise ValueError(f"{name} must not have a boolean dtype")
            if not bool(np.all(np.isfinite(arr))):
                raise ValueError(
                    f"{name} must contain only finite values (no NaN or inf)"
                )
            return arr

        # Depth and shear wave velocity (mandatory)
        depth = _check_1d("lay_depth", self.lay_depth)
        vs = _check_1d("lay_vs", self.lay_vs)

        # Mass density (optional)
        if self.lay_rho is None:
            # Empirical relation by Nagashima & Kawase (2021)
            rho = np.asarray(
                1000.0 * (1.0 + 0.187 * (vs**0.263)), dtype=np.float32
            )
        else:
            rho = _check_1d("lay_rho", self.lay_rho)

        # Shear wave Quality factor (optional)
        if self.lay_qs is None:
            qs = np.maximum(vs / 10.0, 5.0)
        else:
            qs = _check_1d("lay_qs", self.lay_qs)

        # Damping ratio (optional)
        if self.lay_fox is None:
            fox = 1.0 / (2.0 * np.maximum(qs, 1e-6))
        else:
            fox = _check_1d("lay_fox", self.lay_fox)
            if self.lay_qs is None:
                qs = 1.0 / (2.0 * np.maximum(fox, 1e-6))

        # Check the same length
        expected_shape = depth.shape
        for name, arr in (
            ("lay_vs", vs),
            ("lay_rho", rho),
            ("lay_qs", qs),
            ("lay_fox", fox),
        ):
            if arr.shape != expected_shape:
                raise ValueError(
                    f"{name} shape {arr.shape} does not match lay_depth shape"
                )

        # Check physical limits
        if not bool(np.all(vs > 0.0)):
            raise ValueError("lay_vs must contain positive values")
        if not bool(np.all(rho > 0.0)):
            raise ValueError("lay_rho must contain positive values")
        if not bool(np.all(qs > 0.0)):
            raise ValueError("lay_qs must contain positive values")
        if not bool(np.all(fox >= 0.0)):
            raise ValueError("lay_fox must contain non-negative values")
        if not bool(np.all(np.diff(depth) >= 0.0)):
            raise ValueError("lay_depth must be non-decreasing")

        # Keep the last layer when duplicate top depths occur
        if depth.shape[0] > 1:
            keep_mask = np.concatenate([
                depth[:-1] < depth[1:], np.array([True], dtype=np.bool_)
            ])
            depth = depth[keep_mask]
            vs = vs[keep_mask]
            rho = rho[keep_mask]
            qs = qs[keep_mask]
            fox = fox[keep_mask]

        # Check float constants
        for fi in ['ref_depth']:
            value = getattr(self, fi)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ValueError(
                    f"{fi} must be a number (float)\n"
                    f"    Got: {type(value).__name__} ('{value}')"
                )
            value = float(value)
            object.__setattr__(self, fi, value)

        # If ref_depth is NaN or +Inf, replace it with the deepest interface
        if bool(np.isnan(self.ref_depth) or np.isposinf(self.ref_depth)):
            object.__setattr__(self, "ref_depth", float(depth[-1] + 0.5))

        # Reference depth index
        above_ref = depth >= self.ref_depth
        if bool(np.any(above_ref)):
            ir = int(np.flatnonzero(above_ref)[0])
            if ir == 0:
                raise ValueError(
                    "Reference depth is above the shallowest interface"
                )
            depth = depth[:ir]
            vs = vs[:ir]
            rho = rho[:ir]
            qs = qs[:ir]
            fox = fox[:ir]

        # Number of valid layers
        lay_n = int(depth.shape[0])
        if lay_n < 2:
            raise ValueError(
                "The 1d velocity model contains only one layer (half-space)"
            )

        # Final layered model
        object.__setattr__(self, "lay_depth", depth)
        object.__setattr__(self, "lay_vs", vs)
        object.__setattr__(self, "lay_rho", rho)
        object.__setattr__(self, "lay_qs", qs)
        object.__setattr__(self, "lay_fox", fox)
        object.__setattr__(self, "lay_n", lay_n)
