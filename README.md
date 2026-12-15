# Resolved Molecular Gas Proposal Pipeline

Python codebase for target selection, observation scheduling, spatial image compositing, and emission-line diagnostics supporting Gemini NIFS integral-field spectroscopy proposals on post-starburst galaxies.

## Repository Structure
- `emission_lines.py` — Optical (BPT) and near-infrared (H₂) emission-line diagnostic modeling.
- `rgb_image.py` — Multi-band WCS coordinate reprojection, sigma-clipping, and Lupton RGB composite generation.
- `plan_obs.py` / `plan_obs_multiple.py` — Automated target visibility, airmass, and observation-window scheduling.
- `FWHM_calc/` — Radial profile FWHM extraction (`get_fwhm.py`) and DS9 spatial region generation (`get_reg.py`).
- `final_images/` — Publication and proposal diagnostic figures.
- `notes.txt` & `ITC_results.pdf` — Target coordinate tables, selection criteria, and Gemini NIFS Integration Time Calculator SNR benchmarks.
