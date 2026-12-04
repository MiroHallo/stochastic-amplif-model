# JAX-accelerated stochastic model for physics-based site amplification

A JAX-accelerated Python framework for characterizing seismic ground motion amplification between the ground surface and reference points (borehole, rock outcrop, or incident wavefield). It employs a physics-based method to predict site-specific amplification and duration across a broad frequency range, grounded in an energy-based concept of multipath wave propagation in viscoelastic media with random heterogeneities.

<a href="#cite"><img src="https://img.shields.io/badge/CITE%20AS-grey?style=flat" alt="Cite As"></a>
[![PAPER](https://img.shields.io/badge/PAPER-10.1785%2F0120220038-%23007EC6?style=flat)](https://doi.org/10.1785/0120220038)
[![SOFTWARE](https://img.shields.io/badge/SOFTWARE-10.5281%2Fzenodo.19469179-%23007EC6?style=flat)](https://doi.org/10.5281/zenodo.19469179)

![Python](https://img.shields.io/badge/Python-%233776AB?style=flat&logo=python&logoColor=white)
[![PEP8](https://img.shields.io/badge/code%20style-pep8-brightgreen?style=flat&labelColor=%233776AB)](https://www.python.org/dev/peps/pep-0008/)
![HPC](https://img.shields.io/badge/HPC-JAX%20(CPU%2FGPU%2FTPU)-%234285F4?style=flat)
![MATLAB](https://img.shields.io/badge/MATLAB-%23ED7D31?style=flat)

---

This tool is a high-performance Python framework designed for the computation of a **Stochastic Model (SM)** to quantify seismic ground motion amplification. The implemented physics-based method is based on an energy-based concept of multipath wave propagation in viscoelastic media with random heterogeneities (Hallo et al., 2022, 2024). In particular, it accounts for uncertainties in subsurface properties by utilizing randomly perturbed 1D velocity models. Site amplification is evaluated in the spectral domain and characterized by **Spectral Ratio** (Amplification), **Energy Spectral Density (ESD) Ratio** (expressed in dB), and **Envelope Delay (ED)** (expressed in seconds).

By leveraging JAX for massive parallelization, the framework can evaluate thousands of random perturbations of an input site model simultaneously on both CPU and GPU, scaling seamlessly from large-scale seismological crustal profiles to high-frequency laboratory samples (0.001 Hz - 10 kHz).

### Key Features

* **HPC Ready:** Fully vectorized backend using JAX (XLA) with support for CPU, GPU, and TPU acceleration.
* **Modular Architecture & Dual-Mode Execution:**
  * **Standalone Mode:** Run directly using ASCII 1D velocity models and configuration settings, automatically generating mean and sigma statistical curves and publication-ready figures.
  * **Library Mode:** Cleanly decoupled modules and JIT-compiled core solvers ready to be imported into external Python workflows and inversion loops.
* **Smart Parameter Autofill & Validation:** Validates physical bounds, truncates profiles at the reference depth, and automatically estimates missing parameters (e.g., mass density via Nagashima & Kawase, 2021).
* **Flexible Perturbation Physics:**
  * Three transfer function definitions: **Surface-to-Outcrop**, **Surface-to-Borehole**, and **Surface-to-Incidence**.
  * Stochastic (velocity independent) or empirical density perturbation modes.
  * Direct perturbation of either shear modulus or shear-wave velocity, alongside layer thickness, material damping, and wave incidence angle.
* **Dual-Language Implementation:** Python functions are supplemented with respective MATLAB functions, using identical logic for seamless testing and prototyping.
* **User-Friendly:** Simple ASCII input/output, PEP8-compliant, structured for both researchers and Python beginners, and compatible with **Python 3.9+**.

### Applications
* **Seismic Hazard Assessment:** Site-specific characterization for urban areas and critical infrastructure.
* **Nuclear Safety:** Ground motion prediction for deep geological repositories (nuclear waste storage).
* **Catastrophe Modeling:** Quantification of site effects and spectral amplification for seismic risk assessment.
* **Waveform Prediction:** Full-waveform broadband predictions at various depths.
* **Laboratory Testing:** High-frequency modeling of multipath SH-wave scattering and attenuation in stratified laboratory samples (up to 10 kHz) within the validity regime of 1D layered wave-propagation theory.

## 1 METHODOLOGY

Earthquake ground shaking recorded at the soil surface differs substantially from that measured at depth or on outcropping rock. Typically, soft soil sites exhibit amplification relative to a rock outcrop, whereas a sensor buried at depth records the interference of both upgoing incident waves and downgoing waves reflected from the ground surface. Accurate physics-based modeling of such site-specific effects requires evaluating the relative Surface-to-Reference amplification across a broad frequency range. At high frequencies (> 1 Hz), small-scale subsurface heterogeneities significantly affect the real wavefield and must be accounted for in physical modeling.

A methodology to incorporate these heterogeneities was proposed by **Hallo et al. (2022)** for Surface-to-Borehole SH-wave transfer functions. The approach introduces a **Stochastic Model (SM)** that relates ground motion at depth and at the surface in the Fourier domain. The SM is physics-based, its spectral amplification closely matches empirical 1D site responses, and it enables reliable broadband, full-waveform ground-motion predictions. The method was validated against empirical Surface-to-Borehole amplification curves observed across 144 KiK-net vertical arrays in Japan.

Next, **Hallo et al. (2023)** applied the Surface-to-Borehole Stochastic Model to six Swiss borehole sites. By simulating a scenario earthquake with a 9,975-year return period and predicting the associated broadband waveforms at depth, they demonstrated the applicability of this framework to site-specific seismic hazard assessment for deep geological repositories of nuclear waste.

Finally, **Hallo et al. (2024)** extended the Stochastic Model to **Surface-to-Outcrop** and **Surface-to-Incidence** SH-wave transfer functions; and explained the underlying physical mechanism behind why the stochastic approach reproduces empirical observations: a novel energy-based concept of multipath wave propagation in viscoelastic media with random heterogeneities.

  Hallo, M., Bergamo, P., Fäh, D. (2022). Stochastic model to characterize 
high-frequency ground motion at depth validated by KiK-net vertical array data,
Bulletin of the Seismological Society of America, 112 (4), 1997–2017. [https://doi.org/10.1785/0120220038](https://doi.org/10.1785/0120220038)

  Hallo, M., Imtiaz, A., Koroni, M., Perron, V., Fäh, D. (2023). Characterization 
and modeling of ground motion at depth in soft sedimentary rocks: Application to 
the Swiss Molasse Basin, Soil Dynamics and Earthquake Engineering, 173:108089. 
[https://doi.org/10.1016/j.soildyn.2023.108089](https://doi.org/10.1016/j.soildyn.2023.108089)
  
  Hallo, M., Bergamo, P., Fäh, D. (2024). Multipath transfer-function correction 
method to predict site-specific amplification at city scale, Seismological Research Letters, 95 (1), 172-185. [https://doi.org/10.1785/0220230213](https://doi.org/10.1785/0220230213)

## 2 TECHNICAL IMPLEMENTATION

The computational engine is engineered for maximum throughput by bypassing standard Python execution loops in favor of **XLA (Accelerated Linear Algebra)**:

* **JIT Compilation:** Forward problem evaluation is Just-In-Time (JIT) compiled. This transforms Python code into optimized machine code tailored for the specific hardware (CPU, GPU, or TPU).
* **Vectorized Monte Carlo & Wave Propagation (`vmap` + `lax.scan`):** Instead of iterative Python loops, nested vectorization (`vmap`) evaluates thousands of random model perturbations (Monte Carlo simulation) while `lax.scan` computes recursive viscoelastic wave propagation across layers.
* **Bucketed Padding to Prevent JIT Recompilation:** Designed for seamless integration into external Python loops. It automatically pads layer arrays to dynamically prevent repeated XLA recompilation across varying 1D profiles.
* **Multi-Device Scaling:** Using JAX allows Monte Carlo simulations to be offloaded to GPU/TPU without code changes. On multi-core CPUs, it utilizes available threads via vectorized XLA operations rather than standard multiprocessing overhead.
* **PEP8 & Linting:** The codebase is strictly linted using **Flake8**, ensuring high maintainability.

## 3 PACKAGE CONTENT

1. `sm.py` — Main execution script for the JAX-accelerated Stochastic Model (SM)
2. `sm_config.py` — Configuration module to define parameters of the Stochastic Model
3. `sm_class.py` — Module defining immutable configuration and 1D site model classes
4. `sm_inout.py` — Module for input and output functions (reading and writing ASCII text files)
5. `sm_plots.py` — Module for high-quality visualization of results
6. `example_velocity_model.txt` — Example input ASCII text file with a 1D layered velocity model
7. `requirements.txt` — Pip requirements file for automated installation of dependencies (CPU version)
8. `requirements_cuda.txt` — Pip requirements file for automated installation of dependencies (GPU version)
9. `matlab/sm.m` - MATLAB function for computation of the Stochastic Model (SM)
10. `matlab/respSH.m` - MATLAB function for computation of the SH-wave Transfer Function
11. `matlab/example.m` - MATLAB example script demonstrating both functions

## 4 RELEASE HISTORY (MAJOR VERSIONS)

*   **2.0 — Python/JAX Engine** | December 2026
    *   Python/JAX Engine: Complete transition from MATLAB to a high-performance, vectorized Python 3.9+ backend powered by JAX (`vmap` + `lax.scan`) and XLA compilation for massive parallelization on CPU and GPU.
    *   Zero-Recompilation Architecture: Added bucketed layer padding to prevent repeated XLA recompilation when iterating over 1D velocity models with varying numbers of layers in external Python loops or inversions.
    *   Dual-Mode Design: Restructured into PEP8-compliant modules supporting both standalone execution and direct library integration.
    *   Automated Validation & Publication-Ready Outputs: Built-in physical parameter validation and autofill, standardized ASCII statistical tables, and 600 DPI visualization outputs.
	
*   **1.2 — Updated Release** | February 2023
    *   MATLAB implementation extended with Surface-to-Incidence wavefield option.
    *   Used in publication by Hallo et al. (2024, [https://doi.org/10.1785/0220230213](https://doi.org/10.1785/0220230213))
	
*   **1.0 — Initial Release** | May 2022
    *   Core MATLAB implementation developed from 2020-04 to 2022-05
    *   It included Surface-to-Borehole and Surface-to-Outcrop transfer functions
    *   This version was featured as an electronic supplement for the paper published in Hallo et al. (2022)
    *   Used in publication by Hallo et al. (2022, [https://doi.org/10.1785/0120220038](https://doi.org/10.1785/0120220038)) and Hallo et al. (2023, [https://doi.org/10.1016/j.soildyn.2023.108089](https://doi.org/10.1016/j.soildyn.2023.108089))

## 5 REQUIREMENTS

Python: Version 3.9 or higher (tested on 3.14.4)

Python Libraries: jax, matplotlib, numpy, psutil

Install Python dependencies via pip  (CPU version):

```bash
pip install -r requirements.txt
```

Install Python dependencies via pip  (GPU version):

```bash
pip install -r requirements_cuda.txt
```

MATLAB: Tested on version R2018b, R2025b

MATLAB Toolboxes: Codes do not require any additional Matlab Toolboxes.

## 6 USAGE

### 6.1. Python (JAX) - Standalone Execution

1. Prepare your `example_velocity_model.txt` input ASCII file
2. Configure your simulation parameters in `sm_config.py`
3. Execute Monte Carlo simulation: `python3 sm.py`
4. Check the `results` directory for output figures and the ASCII text files

### 6.2. MATLAB - Standalone Execution

1. Open MATLAB
2. Configure and run the main script: `matlab/example.m`
3. Check resultant files `example_output_1.png`, `example_output_2.png`, and `example_output.dat`

### 6.3. Server Execution
If you run scripts on a server without a graphical user interface (e.g., Linux cluster, Docker container, or cloud instance):
* **Python:** Set `export MPLBACKEND=Agg` (Linux)  or `$env:MPLBACKEND="Agg"` (Windows) before execution
* **MATLAB:** Run with `matlab -nodisplay -nosplash -nodesktop -r "run('example.m'); exit;"`

## 7 EXAMPLE OUTPUT

The computation process is monitored, and the tool informs the user in real-time about the progress:
```text
[*] Initialize settings
[*] Check memory requirements
[*] Memory Usage Forecast
    Backend:                gpu
    Frequencies:            1000
    Perturbations / Output: 1000 / 300
    Available System RAM:   59.68 GB
    Layers: 20:
    Device-to-host transfer:   3.71 MB
    Peak JAX memory footprint: 42.96 MB
[*] SUCCESS: Memory check passed
[*] Read input file
[*] Initialize velocity model
[*] Calculate stochastic model (JAX)
[*] SUCCESS: Stochastic model finished (end of JAX)
[*] Save SM to a text file
[+] SUCCESS: Results saved to: results/20261203_103545_sm_stochastic_model_mean.txt
[+] SUCCESS: Results saved to: results/20261203_103545_sm_stochastic_model_sigma.txt
[*] Plot results
[+] SUCCESS: Saved to results/20261203_103545_sm_perturbed_models.png
[+] SUCCESS: Saved to results/20261203_103545_sm_stochastic_model.png
[*] SUCCESS: All done
```

Regarding the results, the figures below demonstrate a test case using a generic 1D velocity profile. They show the **perturbed 1D velocity models**, the **Surface-to-Outcrop transfer functions**, and the resultant **Stochastic Model (SM)** with uncertainty quantification (1σ and 2σ).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="img/SM_dark.png">
  <source media="(prefers-color-scheme: light)" srcset="img/SM_light.png">
  <img alt="Stochastic Model (SM)" src="img/SM_light.png">
</picture>

## 8 COPYRIGHT

* **Python Implementation:** Copyright (C) 2026 National Research Institute for Earth Science and Disaster Resilience
* **MATLAB Implementation:** Copyright (C) 2020-2023 Swiss Seismological Service, ETH Zurich

This program is published under the GNU General Public License (GNU GPL).

This program is free software: you can modify it and/or redistribute it
or any derivative version under the terms of the GNU General Public
License as published by the Free Software Foundation, either version 3
of the License, or (at your option) any later version.

This code is distributed in the hope that it will be useful, but WITHOUT
ANY WARRANTY. We would like to kindly ask you to acknowledge the authors
and don't remove their names from the code.

You should have received a copy of the GNU General Public License along
with this program. If not, see <http://www.gnu.org/licenses/>.

<a name="cite"></a>
## 9 CITE AS

If you use this tools suite, please cite both the original methodology papers (preferred) and the software version as follows:

### For the methodology (Surface-to-Borehole):
> Hallo, M., Bergamo, P., Fäh, D. (2022). Stochastic model to characterize high-frequency ground motion at depth validated by KiK-net vertical array data. Bulletin of the Seismological Society of America, 112 (4), 1997–2017. [https://doi.org/10.1785/0120220038](https://doi.org/10.1785/0120220038)

### For the methodology (Surface-to-Outcrop):
> Hallo, M., Bergamo, P., Fäh, D. (2024). Multipath transfer-function correction method to predict site-specific amplification at city scale. Seismological Research Letters, 95 (1), 172-185. [https://doi.org/10.1785/0220230213](https://doi.org/10.1785/0220230213)

### For the specific software version:
> Hallo, M. (2026). JAX-accelerated stochastic model for physics-based site amplification (v2.0) [Software]. Zenodo. [https://doi.org/10.5281/zenodo.19469179](https://doi.org/10.5281/zenodo.19469179)