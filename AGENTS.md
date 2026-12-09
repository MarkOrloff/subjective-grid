# Instructions for a coding agent

You are running the analyses of Orloff et al., "A cognitive map of subjective value space for human risky choice", from the raw data on OSF. README.md lists what each script produces, the software, and the run order; follow it. These notes cover what README leaves to judgment.

## 1. Check the machine before anything heavy

- **Report to the user:** OS, CPU count, RAM, free disk where the data will go, and whether these are available:
  - Apptainer/Singularity or Docker
  - MATLAB with the Statistics and Machine Learning, Image Processing and Parallel Computing Toolboxes, and a working license
  - R with the packages in README
  - Python ≥ 3.10.12
  - AFNI
  - a FreeSurfer license file (free; fMRIPrep needs it)
- **Disk:** about 420 GB in all (README, "Disk"), plus 20–30 GB for each participant fMRIPrep runs at a time. The real path of `data/` must be at most 42 characters (README).
- **Look for a cluster:**
  - Scheduler: `sbatch`/`squeue` (SLURM), `qsub` (PBS/SGE).
  - Environment modules: `module avail`.
  - Scratch space.
- **If there is a cluster,** run the per-participant steps (2, 3, 6, 7, 8) as job arrays over `subjects.txt`. Otherwise run them locally, one participant at a time.
- **Ask the user, don't guess,** about the partition, account, storage location, MATLAB license or container image.

## 2. Ask before costly or irreversible actions

- Get the user's OK before downloading the data. Tell them the size (about 30 GB) and the destination first.
- Get the user's OK before submitting cluster jobs or starting fMRIPrep. fMRIPrep takes several hours per participant.
- Get the user's OK before using large shared storage or deleting anything.
- `data/` and `results/` can be symlinks to scratch space.

## 3. Run the steps in order

- Each step's header lists its inputs and outputs; check that a step's outputs exist before starting the next.
- The steps can be rerun individually, per participant where they take one.

## 4. Expected variation

Some steps are not bit-for-bit repeatable:

- **fMRIPrep** results differ slightly across runs and machines.
- **Permutation P values** (TFCE and the RSA shuffle null; 1000 permutations each) vary by about ±3·√(p(1 − p)/1000), roughly ±0.02 at P = 0.05.
- **Stan fits** vary within Monte Carlo error.

## 5. Don'ts

- Don't commit data or results.
- Don't upload anything anywhere.
