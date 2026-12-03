#!/usr/bin/env python3
# =============================================================================
# STOCHASTIC MODEL TO CHARACTERIZE SITE-SPECIFIC AMPLIFICATION - SETTINGS
#
# Author: Miroslav HALLO
# National Research Institute for Earth Science and Disaster Resilience (NIED)
# E-mail: mhallo@bosai.go.jp
# Tested with: Python 3.14.4 (targeted on 3.9+)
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
# INPUT PARAMETERS
# =============================================================================

# TRANSFER_TYPE - Transfer Function type:
#   "outcrop"  -  Surface-to-Outcrop Transfer Function
#   "borehole"  -  Surface-to-Borehole Transfer Function
#   "incidence"  -  Surface-to-Incidence Transfer Function
TRANSFER_TYPE = "outcrop"

# DENSITY_TYPE - Density perturbation mode switch:
#   "auto"  -  Automatic perturbation of densities
#   "naga"  -  Densities from Nagashima & Kawase (2021)
DENSITY_TYPE = "auto"

# VELOCITY_TYPE - Velocity perturbation mode switch:
#   "modulus"   -  Direct perturbation of shear modulus
#   "velocity"  -  Direct perturbation of shear-wave velocity
VELOCITY_TYPE = "modulus"

# Frequencies of output spectral curve (0.001 Hz - 10 kHz):
FREQ_START = 0.5    # Start frequency [Hz]
FREQ_END = 50.0     # End frequency [Hz]
FREQ_N = 1000       # Number of frequencies

# Number of perturbed models (recommended 1000 - 10000):
PERT_N = 1000

# Number of output perturbed models for plots (0 - PERT_N):
OUT_N = 300

# 1-sigma of random perturbation (recommended 5.0 - 30.0):
PERT_VEL_1S = 15.0  # Layers' shear modulus / velocity perturbation [%]
PERT_DEN_1S = 15.0  # Layers' density perturbation [%] (DENSITY_TYPE = 'auto')
PERT_FOX_1S = 15.0  # Layers' material damping perturbation [%]
PERT_DEP_1S = 15.0  # Layers' thickness perturbation [%]
PERT_INC_1S = 15.0  # Incident angle perturbation [deg] (centered on vertical)

# Input ASCII text file with 1D layered velocity model for standalone run:
INPUT_FILE = 'example_velocity_model.txt'
