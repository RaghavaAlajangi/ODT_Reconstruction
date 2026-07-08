# field_tomogram_reconstruction

MATLAB codebase for **Optical Diffraction Tomography (ODT)** — reconstructing 3D refractive index maps of biological samples (e.g., MDCK cells) from interferometric holographic measurements. The pipeline converts raw holographic tomograms into quantitative 3D refractive index volumes.

GPU (CUDA) is required — `gpuArray` is used extensively in `ODTReconstruction` and `ODTIteration`. The `unwrap2` function in [src/unwrap/](src/unwrap/) is a compiled MEX binary (`.mexw32`) for 2D phase unwrapping.

## Repository Layout

```
field_tomogram_reconstruction/
  main.sh                        ← job submission script (only file you edit per experiment)
  src/
    field_retrieval.m            ← Stage 1: hologram demodulation → Field_*_rev2.mat
    tomogram_reconstruction.m    ← Stage 2: ODT reconstruction   → Tomogram_*.mat
    tile_stitch.m                ← Stage 3a: full-volume stitch  → stitched_Tomogram.mat
    tile_stitch_v3.m             ← Stage 3b: per-tile recon + stitch → stitched_Tomogram_v3.mat
    visualize.m                  ← Stage 4: orthogonal slice plots
    ODTReconstruction.m          ← Ewald sphere mapping (Rytov approximation)
    ODTIteration.m               ← Iterative refractive index constraint enforcement
    PhiShift.m                   ← Linear phase tilt removal
    phaseCompensation.m          ← Polynomial phase aberration compensation
    unwrap/                      ← Compiled MEX binary for 2D phase unwrapping
```

## Running the Pipeline

### On HPC (SLURM)

Clone the repo on the cluster, then submit with your data paths:

```bash
git clone <repo-url> field_tomogram_reconstruction
cd field_tomogram_reconstruction

sbatch main.sh \
  --data_dir     /beegfs/home/ralajan/matlab/20260203_Cecile_MDCK \
  --stitch_batch batch02_confluent_1day_differentiation
```

Logs are written to `out.log` and `err.log` in the submission directory. Each stage prints a timestamped status line and the job stops immediately if any stage fails.

### Locally (MATLAB)

Set the three variables and run each stage script directly from the MATLAB command window:

```matlab
spath        = '/path/to/experiment/20260203_Cecile_MDCK';
stitch_batch = 'batch02_confluent_1day_differentiation';
matlab_root  = '/path/to/repo/src';   % or wherever the repo is cloned

addpath(genpath(matlab_root))

run('/path/to/repo/src/field_retrieval.m')
run('/path/to/repo/src/tomogram_reconstruction.m')
run('/path/to/repo/src/tile_stitch.m')
run('/path/to/repo/src/tile_stitch_v3.m')
run('/path/to/repo/src/visualize.m')
```

You can also run individual stages in isolation — each script reads only what was saved by the previous stage, so they are independently restartable.

## Arguments

| Argument | Description |
|---|---|
| `--data_dir` | Experiment folder containing `batch*/` subdirectories |
| `--stitch_batch` | Name of the specific `batch*/` subfolder used by the tile-stitching stages |

Both arguments are required. There are no hardcoded defaults.

## Pipeline Stages

### Stage 1 — Field Retrieval (`field_retrieval.m`)
Iterates over all `batch*/` directories.

- Finds the off-axis hologram carrier frequency via FFT peak detection
- Applies a circular mask (`mk_ellipse`) to isolate the +1 diffraction order
- Demodulates the complex field by shifting in Fourier space
- Divides sample field by background field to extract relative phase/amplitude
- Calls `PhiShift` → `unwrap2` → `phaseCompensation` to flatten and unwrap phase
- Saves `retPhase` and `retAmplitude` as `Field_*_rev2.mat` in each `field_retrieval/` subdirectory

### Stage 2 — Tomogram Reconstruction (`tomogram_reconstruction.m`)
- Loads field retrieval results, filters corrupted/outlier frames into `excludeFrame`
- Calls `ODTReconstruction` to map Rytov fields into 3D Fourier space (Ewald sphere mapping)
- Calls `ODTIteration` for iterative constraint enforcement (non-negativity of refractive index)
- Saves `Reconimg` (3D refractive index volume) as `Tomogram_*.mat`

### Stage 3a — Tile Stitching v1 (`tile_stitch.m`)
- Stitches full-volume tomograms from a mesh scan into a single canvas
- Bidirectional scan pattern: odd rows left-to-right, even rows right-to-left
- Registration uses `xcorr2` on image gradients to find sub-tile offsets
- Saves `stitched_Tomogram.mat`

### Stage 3b — Tile Stitching v3 (`tile_stitch_v3.m`)
- Splits each field retrieval result into spatial tiles, reconstructs each tile independently, then stitches
- Saves per-sample `Tomogram_*_v3.mat` and final `stitched_Tomogram_v3.mat`

### Stage 4 — Visualization (`visualize.m`)
- Displays orthogonal slices (XZ, YZ, XY) and maximum intensity projections for all tomograms

## Key Functions

| File | Role |
|---|---|
| `ODTReconstruction.m` | Ewald sphere mapping: fills 3D Fourier space from 2D holographic projections using Rytov approximation |
| `ODTIteration.m` | Iterative refinement: enforces `n >= n_m` (refractive index ≥ medium) as a physical constraint |
| `PhiShift.m` | Removes linear phase tilt by fitting and subtracting a plane from border pixels |
| `phaseCompensation.m` | Least-squares polynomial fit (degree `n`) to compensate residual phase aberrations; supports masked fitting to exclude cells |

## Key Physical Parameters

These are loaded from the saved `.mat` files and must be consistent across stages:

| Variable | Description |
|---|---|
| `lambda` | Illumination wavelength (µm) |
| `NA` | Numerical aperture of the objective |
| `res` | Pixel size (µm) |
| `n_m = 1.337` | Refractive index of culture medium |
| `n_s` | Expected refractive index of sample (cells ~1.37–1.38) |
| `ZP` | Zero-padded FFT size (`round(1.2 * xx/2) * 2`) |

## Data Layout

```
<experiment_date>/
  batch01_*/
    bg001_Tomog.mat               # background hologram stack  (variable: tomogMap)
    sample001_Tomog.mat           # sample hologram stack      (variable: tomogMap)
    field_retrieval/
      Field_sample001_*_rev2.mat  # retPhase, retAmplitude, NA, lambda, res, ZP
      Tomogram_Field_*_rev2.mat   # Reconimg, res3, res4, lambda
      stitched_Tomogram.mat       # final stitched volume (v1)
      stitched_Tomogram_v3.mat    # final stitched volume (v3)
```
