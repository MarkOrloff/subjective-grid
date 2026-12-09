"""Step 10: clusters and peaks of the TFCE maps, as in the paper's tables.

What it does: for the six main maps, lists each cluster with P_TFCE < 0.05 by its peak (P_TFCE, t, cluster size k in
voxels, MNI x, y, z), using nilearn's get_clusters_table for the whole brain (both signs, with up to three sub-peaks
per cluster, k = 0 for sub-peaks) and 18-connected clusters for the small volumes. In the ventral PCC and left EC the
small-volume cut is P_TFCE < 0.1, because their P_TFCE,SVC lie between 0.05 and 0.1.

Inputs:  results/group/<map>/spmT_0001.nii, wholeBrain_tfce1samp_pos.nii, wholeBrain_tfce1samp_neg.nii and
         <roi>_tfce1samp.nii (1 - P_TFCE maps; step 9).
Outputs: results/group/<map>/peaks.tsv (brain_area, laterality, p_tfce, t, k, x, y, z).
Paper:   the whole-brain clusters reported with Fig. 1D (anterior insula, dlPFC, dACC) and the peak coordinates
         reported with Figs. 3A and 4B.
Needs Python 3 with nilearn 0.10 (0.10.3 tested), nibabel, numpy, scipy and pandas.
Run from anywhere: python3 step10_peak_tables.py
"""
from pathlib import Path

import nibabel as nib
import nilearn
import numpy as np
import pandas as pd
from nilearn import image, reporting
from scipy.ndimage import generate_binary_structure, label

ROOT = Path(__file__).resolve().parent
assert nilearn.__version__.startswith("0.10"), "nilearn 0.10 is required (its cluster-table format)"
SMALL_VOLUMES = {
    "value_objective": ["vmPFC_rostral", "PCC_ventral"],
    "value_subjective": ["vmPFC_rostral", "PCC_ventral"],
    "grid_objective": ["funcEC_R", "funcEC_L", "funcmPFC"],
    "grid_subjective": ["funcEC_R", "funcEC_L", "funcmPFC"],
    "rsa_objective": ["anatEC_L", "anatEC_R", "anatmPFC"],
    "rsa_subjective": ["anatEC_L", "anatEC_R", "anatmPFC"],
}
CUT_AT_0_1 = ["PCC_ventral", "anatEC_L"]  # small volumes listed at P_TFCE < 0.1 (the others at < 0.05)


def laterality(x):
    return "R" if x > 0 else "L" if x < 0 else "M"


def whole_brain_peaks(tfce_file, t_img):
    """nilearn's clusters and sub-peaks of a 1 - P_TFCE map, with t read from the t-map at each peak."""
    tfce_img = image.load_img(tfce_file)
    tfce, t = tfce_img.get_fdata(), t_img.get_fdata()
    voxel_volume = np.prod(t_img.header.get_zooms()[:3])
    table = reporting.get_clusters_table(tfce_img, stat_threshold=0.95, cluster_threshold=0, two_sided=False)
    rows = []
    for _, row in table.iterrows():
        i, j, k = np.round(np.linalg.inv(t_img.affine) @ [row.X, row.Y, row.Z, 1])[:3].astype(int)
        size_mm3 = row["Cluster Size (mm3)"]
        rows.append({"brain_area": Path(tfce_file).stem.replace("_tfce1samp", ""), "laterality": laterality(row.X),
                     "p_tfce": 1 - tfce[i, j, k], "t": t[i, j, k],
                     "k": round(float(size_mm3) / voxel_volume) if size_mm3 != "" else 0,  # sub-peaks: k = 0
                     "x": round(row.X), "y": round(row.Y), "z": round(row.Z), "cluster_id": row["Cluster ID"]})
    return rows


def small_volume_peaks(tfce_file, t_img, cut):
    """18-connected clusters of the voxels with 1 - P_TFCE above the cut, each listed by its highest t."""
    tfce, t = image.load_img(tfce_file).get_fdata(), t_img.get_fdata()
    t_in = np.where(tfce > cut, t, 0)
    clusters, n = label(t_in != 0, structure=generate_binary_structure(3, 2))
    rows = []
    for c in range(1, n + 1):
        voxels = np.where(clusters == c)
        peak = np.argmax(t_in[voxels])
        i, j, k = voxels[0][peak], voxels[1][peak], voxels[2][peak]
        x, y, z = (t_img.affine @ [i, j, k, 1])[:3]
        rows.append({"brain_area": Path(tfce_file).stem, "laterality": laterality(x), "p_tfce": 1 - tfce[i, j, k],
                     "t": t[i, j, k], "k": len(voxels[0]), "x": round(x), "y": round(y), "z": round(z)})
    return rows


for name, rois in SMALL_VOLUMES.items():
    group = ROOT / "results" / "group" / name
    t_img = nib.load(group / "spmT_0001.nii")
    rows = whole_brain_peaks(group / "wholeBrain_tfce1samp_neg.nii", t_img)
    rows += whole_brain_peaks(group / "wholeBrain_tfce1samp_pos.nii", t_img)
    for roi in rois:
        rows += small_volume_peaks(group / f"{roi}_tfce1samp.nii", t_img, 0.9 if roi in CUT_AT_0_1 else 0.95)
    columns = ["brain_area", "laterality", "p_tfce", "t", "k", "x", "y", "z"]
    table = pd.DataFrame(rows, columns=columns + ["cluster_id"])  # a map without clusters gives an empty table

    # Order: by area, then cluster, each cluster's main peak before its sub-peaks.
    table["base_cluster"] = table["cluster_id"].astype(str).str.extract(r"(\d+)", expand=False).astype(float)
    table["is_subpeak"] = (table["k"] == 0).astype(int)
    table = table.sort_values(["brain_area", "base_cluster", "is_subpeak", "cluster_id"])
    table = table[columns].round({"p_tfce": 4, "t": 2})
    table.to_csv(group / "peaks.tsv", sep="\t", index=False)
    print(f"{name}: {len(table)} peaks")
