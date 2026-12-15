# Resolved Molecular Gas Proposal Pipeline

A reproducible Python workflow for target selection, multi-band spatial image compositing, emission-line excitation diagnostics, and constraint-based observation scheduling. Built to support Gemini NIFS near-infrared integral-field spectroscopy (IFS) proposals investigating warm molecular gas in post-starburst galaxies (SPOGs).

> **Data Availability Note:** To respect proprietary telescope and collaboration data-sharing policies, raw `.fits` spectral frames and unpublished emission-line flux `.csv` tables have been omitted from this public repository. All reduction notes, analysis scripts, and final publication-grade visualizations are included for reproducibility.

## Key Analytical Components

* **Multi-Band Spatial Reprojection & Image Compositing (`rgb_image.py`):** Aligns and interpolates multi-wavelength raster data onto unified World Coordinate System (WCS) grids (`Astropy`, `reproject`, `spectral-cube`), applies iterative `sigma_clip` outlier rejection, and generates high-DPI Lupton RGB composites with zoomed spatial insets.
* **Optical & Near-IR Diagnostic Modeling (`emission_lines.py`):** Evaluates ionized and warm molecular gas excitation regimes using optical BPT and near-infrared H₂ line-ratio diagnostics (`NumPy`, `Matplotlib`, `Seaborn`).
* **Constraint-Based Observation Scheduling (`plan_obs.py`, `plan_obs_multiple.py`):** Automates target feasibility filtering and scheduling optimization across multi-target catalogs based on airmass thresholds, lunar separation, and seasonal visibility windows (`astroplan`).
* **Radial Profile & Spatial Aperture Extraction (`FWHM_calc/`):** Measures point-spread function Full Width at Half Maximum (`get_fwhm.py`) and generates standardized spatial aperture region files (`get_reg.py`) across 40+ candidate targets.

## Sample Outputs

| Optical & Near-IR Diagnostics | Spatial Target Composite |
| :---: | :---: |
| ![Optical BPT Diagram](final_images/optical_BPT.png) | ![SPOG 21781 Composite](final_images/spog21781.png) |
| ![Near-IR H2 Diagnostic](final_images/h2_diagnostic_diagram.png) | ![SPOG 31389 Composite](final_images/spog31389.png) |

## Repository Structure

```text
├── emission_lines.py         # Optical (BPT) & near-IR (H2) diagnostic modeling
├── rgb_image.py              # WCS reprojection, sigma-clipping, & Lupton RGB composites
├── plan_obs.py               # Single-target visibility & airmass window modeling
├── plan_obs_multiple.py      # Multi-target batch observation scheduling
├── FWHM_calc/
│   ├── get_fwhm.py           # Radial profile FWHM calculation
│   ├── get_reg.py            # Automated spatial region (.reg) generation
│   └── *.dat / *.reg         # Target radial profile tables & aperture definitions
├── final_images/             # Publication & proposal diagnostic visualizations
├── notes.txt                 # Target coordinate tables & WISE/SFR selection criteria
└── ITC_results.pdf           # Integration Time Calculator (ITC) SNR & exposure benchmarks
