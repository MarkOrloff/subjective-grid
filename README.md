# subjective-grid

Code to reproduce the main-text results of Orloff, Park, Blumwald, Domenech and Boorman, "A cognitive map of subjective value space for human risky choice" (doi: TBD).

It starts from the raw data on OSF and goes through every main-text figure and number. Each script is one step, written to be read top to bottom.

## Running it with a coding agent

To have a coding agent (e.g. Claude Code) set everything up and run it, send it:

```
Clone https://github.com/MarkOrloff/subjective-grid and follow its AGENTS.md to run the analyses of
Orloff et al., "A cognitive map of subjective value space for human risky choice", on this machine.
Check the machine first, and ask me before downloading data, submitting jobs or using large storage.
```

## Data

- **OSF ([osf.io/yxm7s](https://osf.io/yxm7s)):** for the 35 participants in `subjects.txt`, the raw BIDS images (`imaging_raw/`, 28 GB), the T1w images of the second scanning session (`imaging_raw_ses2_T1w/`, which fMRIPrep combines with the first session's into the anatomical template; sub-202 has none) and the task logs (`behavior/`). Step 1 downloads them.
- **This repository (`rois/`):** the ROI masks and the searchlight definition. See `rois/README.md`.
- **NeuroVault ([collection 21751](https://identifiers.org/neurovault.collection:21751)):** the paper's unthresholded group t-maps.

`data/` and `results/` are created inside the repository and are not tracked. Either can be a symlink to scratch space.

## Software

| Step | Software |
|---|---|
| 1 | Python ≥ 3.10.12 (standard library) |
| 2 | fMRIPrep 22.0.1 (container image of `nipreps/fmriprep:22.0.1`, run with Apptainer/Singularity) and a FreeSurfer license |
| 3, 6–9, 11 | MATLAB with the Statistics and Machine Learning, Image Processing and Parallel Computing Toolboxes, plus SPM12 and MarsBaR on the MATLAB path. Step 3 also needs AFNI (`3dresample`, `3dcalc`); step 9 needs MatlabTFCE with its subfolders (`addpath(genpath(...))`); step 5 needs CircStat |
| 4, 12 | R with rstan (tested with 2.32.7), loo, R.matlab, ggplot2 ≥ 3.4, scales, car, psych and ppcor |
| 10 | Python with nilearn 0.10.3, nibabel, numpy, scipy, pandas and matplotlib |

Steps 8 and 9 run on a MATLAB parallel pool (Parallel Computing Toolbox). MATLAB sizes a pool to the whole machine; on a cluster, start one sized to the job first, e.g. `matlab -batch "parpool(8); step9_group"`.

## Running it

Run the steps in order from the repository root. Steps 2, 3, 6, 7 and 8 take one participant ID (e.g. `154`) and can run in parallel across `subjects.txt` (e.g. as cluster job arrays). The others process all participants.

| Step | Command | What it does |
|---|---|---|
| 1 | `python3 step1_download_data.py` | Download and verify the OSF data |
| 2 | `bash step2_fmriprep.sh <id>` | fMRIPrep (set `FMRIPREP_IMG`, `FS_LICENSE`, `NTHREADS`; see header) |
| 3 | `matlab -batch "step3_mask_smooth('<id>')"` | Brain-mask and smooth the BOLD runs |
| 4 | `Rscript step4_choice_models.R` | Stan choice models, iBIC, subjective value spaces |
| 5 | `matlab -batch "step5_behavior"` | RT and choice analyses, decision-vector checks |
| 6 | `matlab -batch "step6_glm_value('<id>')"` | Value-difference GLMs |
| 7 | `matlab -batch "step7_glm_grid('<id>')"` | Grid GLMs (6-fold and 4/5/7/8-fold controls) |
| 8 | `matlab -batch "step8_rsa('<id>')"` | Category GLM and positional-code searchlight RSA |
| 9 | `matlab -batch "step9_group"` | Group t-tests, TFCE (whole brain and small volumes), ROI values |
| 10 | `python3 step10_peak_tables.py` | Clusters and peaks of the TFCE maps |
| 11 | `matlab -batch "step11_roi_stats"` | ROI statistics computed in MATLAB; Figs 4C–D |
| 12 | `Rscript step12_roi_stats.R` | ROI statistics computed in R; Figs 3B–D, 4E, 5A–D |

fMRIPrep 22.0.1 fails partway through a participant (after FreeSurfer, 4–5 h in) when its file paths get too long: the real path of `data/` must be at most 42 characters. If yours is longer, make `data/` a symlink to a shorter folder; step 2 checks this before starting.

To rerun step 2 for a participant, first delete their `data/derivatives/fmriprep/sub-<id>*`, `data/derivatives/freesurfer/sub-<id>/` and `data/derivatives/fmriprep_work/sub-<id>/`.

Runtimes and resources, measured on a Slurm cluster (MATLAB R2023b):

| Step | Time | CPUs | Memory |
|---|---|---|---|
| 1 | about 30 min in total | 1 | under 1 GB |
| 2 | 4.7–7.5 h per participant | 8 | about 30 GB |
| 3 | 15–30 min per participant | 1 | 2 GB |
| 4 | 10–30 min in total | 4 | 3 GB |
| 5 | 2–3 min in total | 1 | 2 GB |
| 6 | 10–20 min per participant | 2 | 6 GB |
| 7 | 15–30 min per participant | 2 | 6 GB |
| 8 | 10–20 min per participant | 4 (pool) | about 30 GB with a 4-worker pool |
| 9 | 15 min in total | 8 (pool) | 13 GB |
| 10–12 | under 3 min each | 1 | under 3 GB |

Disk: about 420 GB for all participants (raw images 26 GB, fMRIPrep outputs 83 GB, FreeSurfer 29 GB, step 3 copies 221 GB, first-level GLMs 62 GB), plus 20–30 GB of fMRIPrep scratch for each participant in step 2 at a time. The brain-masked and smoothed BOLD copies from step 3 are only read by steps 6–8 and can be deleted afterwards; step 3 recreates them.

## Where each result comes from

| Main-text result | Steps | Output |
|---|---|---|
| Fig 1C, model comparison (iBIC) | 4 | `results/models/model_comparison.csv` |
| Stan convergence (R̂, effective N; Methods) | 4 | `results/models/convergence.csv` |
| Fig 1D, value difference: ROI and whole-brain results | 6, 9, 10, 11 | `results/group/value_*/`, `results/stats/step11_roi_stats.csv` |
| Fig 2A–C, RT and choice consistency | 5 | `results/behavior/`, `results/figures/fig2*` |
| Fig 2E, example value spaces | 4 | `results/figures/fig2e_*` |
| Decision-vector angles and on/off-grid distances | 5 | `results/behavior/decision_vectors.csv` |
| Fig 3A, grid-like code: ROI and whole-brain results | 7, 9, 10, 11 | `results/group/grid_*/`, `results/stats/step11_roi_stats.csv` |
| Fig 3B–D, subjective vs objective, 4–8-fold controls, correlations | 12 | `results/stats/step12_roi_stats.csv`, `results/figures/fig3*` |
| Fig 4B, positional code (RSA) maps | 8, 9, 10 | `results/group/rsa_*/` |
| Fig 4C–D, subjective vs objective, distortion groups | 11 | `results/stats/step11_roi_stats.csv`, `results/figures/fig4C*`, `fig4D*` |
| Fig 4E and the left/right EC comparisons | 12 | `results/stats/step12_roi_stats.csv` |
| Fig 5A–D, grid-like vs value-difference codes | 12 | `results/stats/step12_roi_stats.csv`, `results/figures/fig5*` |

## License

MIT (see `LICENSE`).
