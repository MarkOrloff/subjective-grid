# ROIs, masks and searchlights

All files are on the 65 × 77 × 65 grid (3 mm) of the preprocessed BOLD in MNI152NLin2009cAsym space. Each ROI has a MarsBaR ROI (`<roi>_roi.mat`), whose voxels give each participant's ROI estimates (steps 9, 11, 12). ROIs used for small-volume-corrected TFCE (step 9) also have a mask (`<roi>.nii`).

| Files | Region | Source |
|---|---|---|
| `vmPFC_rostral`, `vmPFC_caudal`, `PCC_ventral`, `PCC_dorsal` | Value ROIs: 10 mm spheres | Peaks of Clithero & Rangel (2014), Soc. Cogn. Affect. Neurosci. |
| `value_all.nii` | Joint value ROI (the union of the four) | |
| `funcEC_R`, `funcmPFC` | Functional grid ROIs: right EC, mPFC | Park et al. (2021) |
| `funcEC_L` | Functional grid ROI: left EC | `funcEC_R` mirrored across x = 0 |
| `funcGrid.nii` | Joint functional grid ROI (the union of the three) | |
| `anatEC_L`, `anatEC_R` | Anatomical left and right entorhinal cortex | Jülich atlas |
| `anatmPFC` | Anatomical mPFC: bilateral areas 32d + 32pl | Neubert et al. (2015) |
| `anatGrid.nii` | Joint anatomical ROI (the union of the three) | |
| `wholeBrain.nii` | Group-level analysis mask (float image) | |
| `searchlight_100.mat` | The 100-voxel searchlights of step 8 (`LI`, `voxel`): one per `wholeBrain.nii` voxel | |
