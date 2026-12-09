"""Step 1: download the raw data from OSF (osf.io/yxm7s) into data/.

What it does: for each participant in subjects.txt, downloads the raw BIDS images of the scanning session
(imaging_raw/sub-<id>.tar.gz, about 0.8 GB each, 28 GB in total), the T1w image of the second scanning session
(imaging_raw_ses2_T1w/, used with the first session's T1w for the anatomical template) and the three task logs
(behavior/task1_run<r>_<id>_*.mat). Every file is checked against the SHA-256 that OSF reports; the images are unpacked
into data/bids/ and each archive is deleted after unpacking. Files already in place are skipped, so the script can be
rerun after an interruption.

Inputs: subjects.txt. Needs Python >= 3.10.12 (standard library only) and internet access.
Outputs: data/bids/ (BIDS dataset, incl. dataset_description.json) and data/behavior/ (task logs).
Run from anywhere: python3 step1_download_data.py
"""
import hashlib
import json
import tarfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OSF_FILES = "https://api.osf.io/v2/nodes/yxm7s/files/osfstorage/"


def list_folder(url):
    """All entries of an OSF folder listing (the API returns pages of 10)."""
    entries = []
    while url:
        page = json.load(urllib.request.urlopen(url, timeout=60))
        entries += page["data"]
        url = page["links"]["next"]
    return entries


def download(entry, destination):
    """Download one OSF file, check its SHA-256 against the one OSF reports, then move it into place.
    Writing to a .part file first means an interrupted download is never mistaken for a finished one."""
    partial = destination.with_name(destination.name + ".part")
    urllib.request.urlretrieve(entry["links"]["download"], partial)
    sha256 = hashlib.sha256()
    with open(partial, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            sha256.update(block)
    if sha256.hexdigest() != entry["attributes"]["extra"]["hashes"]["sha256"]:
        raise RuntimeError(f"Checksum mismatch for {destination.name}; rerun to download it again.")
    partial.rename(destination)


subjects = (ROOT / "subjects.txt").read_text().split()
folders = {f["attributes"]["name"]: f["relationships"]["files"]["links"]["related"]["href"]
           for f in list_folder(OSF_FILES)}
images = {f["attributes"]["name"]: f for f in list_folder(folders["imaging_raw"])}
second_t1 = list_folder(folders["imaging_raw_ses2_T1w"])
logs = list_folder(folders["behavior"])

bids = ROOT / "data" / "bids"
behavior = ROOT / "data" / "behavior"
bids.mkdir(parents=True, exist_ok=True)
behavior.mkdir(parents=True, exist_ok=True)
(bids / "dataset_description.json").write_text(
    json.dumps({"Name": "subjective grid (Orloff et al.)", "BIDSVersion": "1.8.0"}, indent=2))

for subject in subjects:
    for log in logs:
        name = log["attributes"]["name"]
        if any(name.startswith(f"task1_run{run}_{subject}_") for run in (1, 2, 3)) and not (behavior / name).exists():
            download(log, behavior / name)

    anat2 = bids / f"sub-{subject}" / "ses-2" / "anat"
    for t1 in second_t1:
        name = t1["attributes"]["name"]
        if name.startswith(f"sub-{subject}_ses-2_T1w") and not (anat2 / name).exists():
            anat2.mkdir(parents=True, exist_ok=True)
            download(t1, anat2 / name)

    # An archive left on disk means its unpacking was interrupted, so it is unpacked again.
    archive = ROOT / "data" / f"sub-{subject}.tar.gz"
    if archive.exists() or not (bids / f"sub-{subject}" / "ses-1").exists():
        if not archive.exists():
            download(images[f"sub-{subject}.tar.gz"], archive)
        with tarfile.open(archive) as tar:
            tar.extractall(bids, filter="data")
        archive.unlink()
    print(f"sub-{subject} done", flush=True)
