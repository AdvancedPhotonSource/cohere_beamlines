# aps_34ide: cohere beamline module for APS 34-ID-E

`aps_34ide` lets [cohere](https://github.com/AdvancedPhotonSource/cohere) process Bragg CDI **energy scans**
recorded at APS 34-ID-E with the Dectris EIGER2 CdTe 1M detector. It is a beamline plug-in: cohere-ui calls
it to find and load the scans, read their metadata and compute the measurement geometry. You select it with
`beamline = "aps_34ide"` in the experiment's `conf/config`.

It was adapted from the `aps_34idc` module of cohere_beamlines. The main differences: frames and metadata come from
per-frame NeXus `.h5` files instead of a SPEC file, scans step the **energy** instead of a rocking angle, and the
detector geometry is the **LaueGo detector calibration** (`det_R`, `det_P`) instead of diffractometer angles.

---

## Contents
1. [What data it expects](#1-what-data-it-expects)
2. [Installation](#2-installation)
3. [Quick start](#3-quick-start)
4. [Configuration reference](#4-configuration-reference)
5. [What you get](#5-what-you-get)
6. [The detector calibration (det_R, det_P)](#6-the-detector-calibration-det_r-det_p)
7. [Checks and error messages](#7-checks-and-error-messages)
8. [Limitations and open items](#8-limitations-and-open-items)
9. [How it works](#9-how-it-works)

---

## 1. What data it expects

```
<data_dir>/                      e.g. /net/hpcs34/data34c/Run2026-3/Sandberg_20261201/data
├── AuSTO1_279781/               one folder per scan: <sample>_<scan number>
│   ├── crys_001.h5              one areaDetector NeXus file per frame (= per energy)
│   ├── crys_002.h5
│   ├── ...
│   └── crys_000001.tif ...      .tif copies may sit in the same folder; they are ignored
└── AuSTO1_279782/
```

* The **scan number is the number at the end of the folder name** (`AuSTO1_279781` is scan 279781).
* The **frame number is the number at the end of the file name** (`crys_012.h5` is frame 12). Frames are used in
  that numeric order, which is the order of the energies.
* Hidden files (such as macOS `._crys_001.h5`) are ignored.

Entries read from every `.h5` file:

| Entry | Used for |
|---|---|
| `entry1/data/data` | the frame (int32, stored rows × columns; gap and bad pixels are `-1`) |
| `entry1/scanNum` | checking that the frame belongs to the scan of its folder |
| `entry1/sample/incident_energy` | energy of the frame (keV) |
| `entry1/detector/startx, sizex, starty, sizey` | which part of the detector was saved; it may differ per scan |
| `entry1/sample/Khozu/tilt` | sample rotation (information only) |

Only **energy scans** are supported: the energy must change across the scan (by more than 1 eV), and sample and
detector must stay fixed.

---

## 2. Installation

`aps_34ide` is one folder inside the cohere_beamlines package; this repository
([yguo499/APS_34_IDE](https://github.com/yguo499/APS_34_IDE)) is that folder. A working setup has four pieces,
all installed from source:

| Piece | Repository | Tested commit |
|---|---|---|
| cohere_core (phase retrieval) | [AdvancedPhotonSource/cohere](https://github.com/AdvancedPhotonSource/cohere) | `cb93001` |
| cohere-ui (scripts, GUI, default configs) | [AdvancedPhotonSource/cohere-ui](https://github.com/AdvancedPhotonSource/cohere-ui) | `5fe3fb5` |
| cohere_beamlines (beamline modules) | [AdvancedPhotonSource/cohere_beamlines](https://github.com/AdvancedPhotonSource/cohere_beamlines) | `7bc0313` |
| aps_34ide (this module) | [yguo499/APS_34_IDE](https://github.com/yguo499/APS_34_IDE) | `main` |

Requirements: Python ≥ 3.11, git, conda (or another way to make a Python environment). For GPU reconstruction an
NVIDIA GPU with CUDA 12; without one, cohere runs on the CPU with numpy (much slower).

### Step 1: create a Python environment

```bash
conda create -n cohere python=3.11 pip
```

```bash
conda activate cohere
```

### Step 2: get the code

Make a folder for the sources and clone the three cohere repositories at the tested commits:

```bash
mkdir cohere_src && cd cohere_src
```

```bash
git clone https://github.com/AdvancedPhotonSource/cohere.git && git -C cohere checkout cb93001
```

```bash
git clone https://github.com/AdvancedPhotonSource/cohere-ui.git && git -C cohere-ui checkout 5fe3fb5
```

```bash
git clone https://github.com/AdvancedPhotonSource/cohere_beamlines.git && git -C cohere_beamlines checkout 7bc0313
```

Then clone this repository **into cohere_beamlines as the folder `aps_34ide`** (cohere finds the module by that name):

```bash
git clone https://github.com/yguo499/APS_34_IDE.git cohere_beamlines/src/cohere_beamlines/aps_34ide
```

### Step 3: install

Install the three packages in *editable* mode (`-e`), so they run straight from these folders. This matters:
`experiment_setup` reads its templates from `aps_34ide/configuration/` and cohere-ui's default configs from
`cohere-ui/cohere-defaults/`, and updates are just a `git pull`.

```bash
pip install -e cohere -e cohere-ui -e cohere_beamlines
```

```bash
pip install h5py hdf5plugin
```

For GPU reconstruction (CUDA 12), cupy with its CUDA toolkit extra. cupy compiles GPU kernels at run time and needs
the CUDA headers; without `[ctk]` the reconstruction stops with "Failed to find CUDA headers" unless a system CUDA
toolkit is set up (keep the quotes):

```bash
pip install "cupy-cuda12x[ctk]"
```

### Step 4: check the installation

```bash
python -c "import cohere_beamlines.aps_34ide.instrument as i; print(i.Instrument_aps_34ide)"
```

```bash
python -m cohere_beamlines.aps_34ide.experiment_setup -h
```

The help text should show the sections "create a settings folder (once per beamtime)" and "create an experiment
from a settings folder". For a GPU setup, this should print the number of GPUs (at least 1):

```bash
python -c "import cupy; print(cupy.cuda.runtime.getDeviceCount())"
```

### Updating

To get a newer `aps_34ide` (no reinstall needed with an editable install):

```bash
git -C cohere_beamlines/src/cohere_beamlines/aps_34ide pull
```

### Optional: a short setup command

To type `aps_34ide_setup` instead of `python -m cohere_beamlines.aps_34ide.experiment_setup`, add this line to the
`[project.scripts]` section of `cohere_beamlines/pyproject.toml` and run Step 3's first command again:
`aps_34ide_setup = "cohere_beamlines.aps_34ide.experiment_setup:main"`.

### Example: BYU Office of Research Computing (ORC)

On the ORC cluster, load conda from the module system before Step 1, and run it again (followed by
`conda activate cohere`) in every new login or job:

```bash
module load miniforge3/25.3.1-0
```

This setup was tested there with Python 3.11.18, numpy 2.4.6, xrayutilities 1.8.0, h5py 3.16.0 and cupy for
CUDA 12. Run reconstructions on a GPU node through Slurm (an interactive `salloc` or an `sbatch` job requesting a
GPU with your group's account); the login node is fine for creating experiments and editing configs.

---

## 3. Quick start

The configuration lives in a **settings folder**: one set of config files that you edit once per beamtime and reuse
for every scan. Each experiment is created from it, and only the scan number changes.

```
~/cohere_src/settings/        settings folder (created in Step 1, edited in Step 2)
├── config_instr              data_dir, detector calibration det_R / det_P
├── config_rec                reconstruction: GPU/CPU, device, reconstructions, algorithm, support, ...
├── config_disp               postprocessing: crop, displacement / strain, ...
├── config_prep               beamline preprocessing: max_crop, min_frames, exclude_scans, ...
└── config_data               standard preprocessing: thresholds, binning, aliens, ...

~/cohere_work/AuSTO1_279781/  one experiment per scan (created in Step 3)
└── conf/                     config + copies of the settings files
```

Any folders work; these are the ones used in the examples.

### Step 1: create the settings folder (once per beamtime)

```bash
python -m cohere_beamlines.aps_34ide.experiment_setup --init_settings ~/cohere_src/settings --data_dir /path/to/data
```

This writes the five files from this package's templates and cohere's defaults:
* `config_instr`: `data_dir` filled in, detector `34ideEiger2`, and the detector calibration `det_R`, `det_P` from the
  template (or give `--det_R RX RY RZ --det_P PX PY PZ`; `--darkfield FILE` for an optional bad-pixel frame);
* `config_rec`: cohere's defaults, with the main reconstruction choices set to working values: `processing = "auto"`,
  `device = [0]`, `reconstructions = 1`, `algorithm_sequence = "3*(20*ER+180*HIO)+20*ER"` (change them in Step 2);
* `config_disp`: cohere's defaults; `results_dir` is set for each experiment automatically;
* `config_prep`: cohere-ui's defaults plus `max_crop = [128, 128]` (crop around the Bragg peak);
* `config_data`: cohere-ui's defaults; the intensity threshold is set for each experiment from that scan's background
  (Step 3).

(`config_prep` and `config_data` are copied when cohere-ui is installed from source; otherwise copy them from
`cohere-ui/cohere-defaults`.)

An existing, non-empty settings folder is never overwritten.

### Step 2: adjust the settings (optional, in any text editor)

The settings folder works as created. Change what you need for your data:

| File | What to set |
|---|---|
| `config_rec` | the main reconstruction choices, see the table below. Also: support, twin, genetic algorithm, ... ([section 4](#confconfig_rec-reconstruction-read-by-cohere_reconstruction)) |
| `config_instr` | check that `det_R` and `det_P` are this beamtime's calibration ([section 6](#6-the-detector-calibration-det_r-det_p)) |
| `config_prep` | `max_crop = [128, 128]` is set (crop around the peak); also `min_frames = 61` (skip aborted scans), `exclude_scans` |
| `config_disp` | optional: `Bragg_displacement = "Q"`, `compute_strain = True`, `unwrap = True` for displacement and strain |
| `config_data` | optional: cohere's data cleaning (binning, alien removal, ...). To choose the intensity threshold yourself instead of the per-scan estimate, set `auto_intensity_threshold = False` and `intensity_threshold` |

The main reconstruction choices in `config_rec` (value written by `--init_settings` in brackets):

| Key | Choices |
|---|---|
| `processing` (`"auto"`) | `"cp"` (GPU with cupy), `"torch"` (GPU with torch), `"np"` (CPU with numpy, slow), `"auto"` (best available: cupy, then torch, then numpy) |
| `device` (`[0]`) | GPU ids, e.g. `[0]` or `[0, 1]`, or `"all"`; in a Slurm GPU job `[0]` is the GPU you were given. Not used with `"np"` |
| `reconstructions` (`1`) | number of independent reconstructions from random starts, e.g. `1` to test, `5`-`20` to compare or average |
| `algorithm_sequence` (`"3*(20*ER+180*HIO)+20*ER"`) | iteration sequence: `*` repeats, `+` appends; `ER`, `HIO`, `RAAR`, `SF` (and `ERpc`, `HIOpc` with partial coherence). The written value is cohere's default (620 iterations) |

For example, to force the GPU and run five reconstructions:

```
processing = "cp"
device = [0]
reconstructions = 5
```

### Step 3: create the experiments

For one scan:

```bash
python -m cohere_beamlines.aps_34ide.experiment_setup ~/cohere_work --settings ~/cohere_src/settings --scan 279781
```

The settings are checked first (valid reconstruction choices, `det_R`/`det_P` present, `data_dir` exists); if anything
is wrong, nothing is created and the command lists what to fix. The command prints the reconstruction choices the
experiment uses, e.g. `config_rec: processing auto, device [0], 1 reconstruction, algorithm 3*(20*ER+180*HIO)+20*ER`,
and the intensity threshold it sets from the scan's background, e.g. `config_data: background 11 counts per pixel in
scan AuSTO1_279781; intensity_threshold set to 27.6` (see [Tips for 34-ID-E data](#tips-for-34-id-e-data)). Then
`~/cohere_work/AuSTO1_279781/conf/` is created with a new `config` (scan, `beamline = "aps_34ide"`) and **copies** of
the settings files, so each experiment keeps exactly the settings it was created with. Changing the settings folder
later only affects experiments created afterwards; to change one experiment, edit its own `conf/` files. An
existing experiment is not replaced unless you add `--overwrite`.

For many scans, one experiment each (so they can run as separate jobs):

```bash
for s in 279728 279754 279772 279781; do python -m cohere_beamlines.aps_34ide.experiment_setup ~/cohere_work --settings ~/cohere_src/settings --scan $s; done
```

Or one experiment that processes several scans, each on its own (see `separate_scans` in [section 4](#4-configuration-reference)):

```bash
python -m cohere_beamlines.aps_34ide.experiment_setup ~/cohere_work --settings ~/cohere_src/settings --scan 279728,279754 --separate_scans
```

Other options: `--experiment_id ID` (name before `_<scan>`; default: the sample prefix of the scan folder) and no
`--scan` at all (uses the first scan folder found).

### Step 4: run cohere

Run the four cohere-ui steps on the experiment folder:

```bash
beamline_preprocess ~/cohere_work/AuSTO1_279781
```

```bash
standard_preprocess ~/cohere_work/AuSTO1_279781
```

```bash
cohere_reconstruction ~/cohere_work/AuSTO1_279781
```

```bash
beamline_postprocess ~/cohere_work/AuSTO1_279781
```

For the last step you can instead run this module's postprocess. It runs `beamline_postprocess` and then adds the
d-spacing, the reflection {hkl} and the grain size to `visualization_results.xlsx` (see
[Step 5](#step-5-look-at-the-results)):

```bash
python -m cohere_beamlines.aps_34ide.postprocess ~/cohere_work/AuSTO1_279781
```

or all of them at once:

```bash
cohere_full ~/cohere_work/AuSTO1_279781
```

Or open the experiment in the GUI (`cohere_gui`) and run the same steps from its tabs. The Instrument tab shows the
`aps_34ide` fields; values read from the data are shown in blue, values you set in black. Experiments created in the
GUI instead of with `experiment_setup` get cohere's own default configs; check `config_rec` and `config_instr` there.

Only `beamline_preprocess` and `beamline_postprocess` use this module. Reconstruction settings
(`config_rec`), cropping (`config_prep`) and binning (`config_data`) work as for any cohere beamline.

### Step 5: look at the results

After `beamline_postprocess` the experiment folder holds:

| File | Content |
|---|---|
| `results_phasing/image.npy`, `support.npy`, `metrics.txt` | the reconstruction in array coordinates and its error (`chi`); with several reconstructions one subfolder each (`0/`, `1/`, ...) |
| `results_viz/direct_space_images_AmpPhase.vts` | the crystal's amplitude and phase on lab axes in nm (with several reconstructions in `results_viz/0/`, ...) |
| `results_viz/KiKfQ.vtu` | incident and scattered wave vectors and Q |
| `preprocessed_data/preprocess.xlsx` | position of the intensity maximum and its q-vector (d-spacing) |
| `visualization_results.xlsx` | one row per reconstruction: Ki, Kf, Q, centre of mass of the image; with this module's postprocess also d, {hkl} and grain size (below) |

**d, {hkl} and grain size** in `visualization_results.xlsx`: run this module's postprocess instead of
`beamline_postprocess`, or add the columns to an experiment that was already postprocessed with `--table_only`:

```bash
python -m cohere_beamlines.aps_34ide.postprocess ~/cohere_work/AuSTO1_279781 --table_only
```

| Column | Meaning |
|---|---|
| `d (A)` | d-spacing of the measured Bragg peak, 2π / \|Q\|, at the intensity maximum |
| `2theta (deg)` | scattering angle |
| `hkl`, `h2+k2+l2`, `d hkl (A)`, `d - d hkl (%)` | the reflection family of the cubic lattice set in `config_instr` (`lattice`, `lattice_a`) whose d is closest to the measured d, its d from `lattice_a`, and how much the measured d differs. Without the crystal orientation only the family is known (e.g. `{111}`), not the signs or order of h, k, l |
| `grain volume (nm3)`, `grain diameter (nm)` | volume of the reconstruction's support and the diameter of a sphere with that volume (the support is a little larger than the crystal) |
| `grain size (nm, amplitude > 0.3)` | extent of the crystal (amplitude above `grain_amp_threshold` of its maximum) along its three principal axes, smallest first |
| `voxel (nm)` | real-space step of one voxel along x, y and the energy axis; the y and energy steps are far from perpendicular in this geometry |

Settings folders made before this was added have no `lattice`, `lattice_a` and `grain_amp_threshold` in
`config_instr`; copy the lines from `configuration/config_instr` (otherwise the hkl columns stay empty and the grain
threshold is 0.3).

**Overview figure**: data at the peak frame, counts per frame vs energy, the reconstructed amplitude in three planes
and the phase, one row per experiment (details in [section 5](#overview-figure-of-several-experiments)):

```bash
python -m cohere_beamlines.aps_34ide.plot_scans ~/cohere_work/AuSTO1_279754 ~/cohere_work/AuSTO1_279781 -o overview.png
```

**3D view**: open `results_viz/direct_space_images_AmpPhase.vts` in [ParaView](https://www.paraview.org) (e.g.
contour of `imAmp`, coloured by `imPh`). On a cluster, use a remote desktop (on BYU ORC: an Open OnDemand interactive
desktop) or copy the results to your computer, for example:

```bash
rsync -av byu-orc:cohere_work/AuSTO1_279781/results_viz/ ~/AuSTO1_279781_results_viz/
```

### Tips for 34-ID-E data

Found by reconstructing scans 279754, 279777 and 279781 (one Au crystal on SrTiO3, 61 frames of 5 s, the bottom-right
quarter of the detector saved) with 5 random starts per setting on byu-orc:

* **Background and intensity threshold.** The frames have a flat background of about 11 counts per pixel (5 s
  exposure), probably Ti Kα fluorescence (4.5 keV) from the SrTiO3 substrate passing the Eiger's energy threshold.
  cohere's auto intensity threshold was tuned for 34-ID-C and gives 2 counts here, so the background stays in the data
  and the reconstruction smears out along the energy axis. `experiment_setup` therefore sets
  `intensity_threshold = background + 5·√background` per scan (27.6 for these scans; at least 2). Thresholds of 20-50
  gave the same crystal. At the beamline, raising the detector's energy threshold above the fluorescence would
  remove this background at the source.
* **Crop.** Without `max_crop` cohere reconstructs the whole saved area (540 × 540 × 64 here) and the support grows
  into the noise. With `max_crop = [128, 128]` (or `[192, 192]`, same result in nm) the crystal is compact. In an
  energy scan the Bragg peak moves across the detector with energy (about 2 pixels per 10 eV frame here), so do not crop
  much tighter than the peak's track.
* **Support.** `shrink_wrap_threshold = 0.1` (the default) worked best; `0.15` and `0.2` cut into the crystal (higher
  error), and `shrink_wrap_gauss_sigma = 1.5` made the runs less reproducible.
* **Result.** All three scans give the same crystal, about 90 × 88 × 120 nm (equivalent sphere ≈ 92 nm), χ ≈ 0.024-0.048,
  with amplitude correlations of about 0.91-0.93 between random starts, and the same stripes inside the crystal in
  every setting and scan (twin planes are reported for this sample in the beamtime notes).
* **Genetic algorithm.** With `ga_fast = True` cohere needs an MPI launcher (`mpiexec`); without it the run stops
  with "MPI launcher not found: mpiexec".

---

## 4. Configuration reference

Each experiment's `conf/` folder holds `config` (written by `experiment_setup`) and copies of the settings folder's
files. The tables below apply to both: edit the settings folder for future experiments, or an experiment's own
`conf/` file for that experiment only.

### `conf/config` (main)
| Key | Value for 34-ID-E |
|---|---|
| `beamline` | `"aps_34ide"` |
| `scan` | scan, range or list, e.g. `"279781-279785"` |
| `separate_scans` | `True` to process every scan on its own (`experiment_setup --separate_scans`). Needed when the scans saved different detector areas |
| `separate_scan_ranges`, `multipeak` | as in cohere; scans inside one range are added together |

Note on `converter_ver`: this is not a setting of this module but cohere-ui's version stamp for the config
format. `experiment_setup` and the cohere GUI write it automatically, so you never need to set it, but do not delete
it. If it is missing, cohere-ui treats the experiment as written in an old format and rewrites the config files
(keeping `*_backup` copies). Among other things this moves a `roi` from `config_prep` to `config_instr` as
`det_roi`, which silently drops your crop box, and adds `beamline = "aps_34idc"` if `beamline` is missing.

### `conf/config_instr` (this module)
| Key | Required | Meaning |
|---|---|---|
| `data_dir` | yes | folder holding the `<sample>_<scan>` folders |
| `det_R` | yes | LaueGo detector rotation vector, radians, e.g. `[0.0846661637, -0.979882, -2.97815313]` |
| `det_P` | yes | LaueGo detector translation, mm, e.g. `[-21.057, -28.164, 194.656]`; `det_P[2]` is the perpendicular sample-detector distance |
| `detector` | no | `"34ideEiger2"` (the only detector defined, used by default) |
| `darkfield_filename` | no | a beam-off frame of the **full** detector (1028 × 1062 `.tif`); pixels counting more than 1 are set to 0 in every frame (nothing is subtracted). Gap and bad pixels (`-1`) are removed without it. A 0/1 mask file does not work here: its bad pixels have value 1, which is not more than 1 |
| `det_roi` | no | fallback `[x0, width, y0, height]` of the saved detector area, only for files that do not record it |
| `lattice` | no | cubic lattice of the crystal: `"fcc"` (default in the template, gold), `"bcc"`, `"sc"` or `"diamond"`; used by the postprocess module for the reflection {hkl} |
| `lattice_a` | no | lattice constant in Å, `4.0782` (gold) in the template; used for {hkl} and its expected d |
| `grain_amp_threshold` | no | fraction of the maximum amplitude that counts as crystal for the grain size, `0.3` in the template |
| `energy`, `scanmot`, `scan_step`, `th` | no | read from the data and shown in the GUI for information; do not set them. Setting them does not change the geometry: it always uses the per-frame energies from the files and their median spacing, and `th` is not used. A `scanmot` other than `"monoE"` makes the geometry stop with an error |

Write the elements of `det_R` and `det_P` as decimal numbers (`194.0`, not `194`): the GUI's type check rejects a
list that mixes integers and decimals.

### `conf/config_prep` (cohere, often useful here)
| Key | Meaning |
|---|---|
| `max_crop = [128, 128]` | keep a box of this size around the brightest pixel (set by `--init_settings`). A full Eiger frame is 1028 × 1062 pixels |
| `roi` with `roi_format` | keep a fixed box (relative to the saved detector area) |
| `min_frames = 61` | skip scan folders with fewer `.h5` frames (e.g. aborted scans) |
| `exclude_scans = [279783]` | skip these scans |
| `do_RSM = True` | also save a reciprocal-space map (`rsmlab.npy`, `rsmlab.vts`) |

### `conf/config_data` (cohere's standard preprocessing)
| Key | Meaning |
|---|---|
| `auto_intensity_threshold`, `intensity_threshold` | counts at or below the threshold are set to 0. In the settings folder `auto_intensity_threshold = True` (cohere's default) means: `experiment_setup` replaces it in each experiment with `auto_intensity_threshold = False` and `intensity_threshold` = background + 5·√background of that scan. Set `auto_intensity_threshold = False` and a value in the settings to choose it yourself |
| `binning` (`[1, 1, 1]`) | bin the data in x, y and frames |
| `alien_alg`, `crop_pad`, `shift`, ... | cohere's alien removal, padding/cropping and centring; documented in the file |

### `conf/config_rec` (reconstruction, read by `cohere_reconstruction`)
Created from this package's template (`configuration/config_rec`, cohere's defaults). Every setting is documented
inline in the file.

Main reconstruction choices (value written by `--init_settings` in brackets; experiment creation refuses invalid
values):

| Key | Meaning |
|---|---|
| `processing` (`"auto"`) | library: `"cp"` (GPU, cupy), `"torch"` (GPU, torch), `"np"` (CPU, numpy), `"auto"` (best available) |
| `device` (`[0]`) | GPU ids, e.g. `[0]`, `[0, 1]`, or `"all"`; not used with `"np"` |
| `reconstructions` (`1`) | number of independent reconstructions, each from its own random start |
| `algorithm_sequence` (`"3*(20*ER+180*HIO)+20*ER"`) | iteration sequence: `*` repeats, `+` appends, brackets group. Algorithms: `ER`, `HIO`, `RAAR`, `SF`; `ERpc`, `HIOpc` use partial coherence (needs the `pc_*` settings) |

Other settings you are most likely to edit (template value in brackets):

| Key | Meaning |
|---|---|
| `init_guess` (`"random"`) | starting point: `"random"`, `"continue"` (from earlier results, with `continue_dir`) or `"AI_guess"` (with `AI_trained_model`) |
| `hio_beta` (`.9`), `raar_beta` (`.45`) | feedback parameters of HIO and RAAR |
| `initial_support_area` (`[.5,.5,.5]`) | starting support: the centred fraction of the array in each dimension |
| `shrink_wrap_trigger` (`[1, 1]`) | when the support is recalculated: `[start, every]`, here from iteration 1, every iteration |
| `shrink_wrap_type` (`"GAUSS"`), `shrink_wrap_threshold` (`0.1`), `shrink_wrap_gauss_sigma` (`1.0`) | how the support is recalculated: Gaussian-smoothed amplitude above the threshold times its maximum |
| `twin_trigger` (`[2]`), `twin_halves` (`[0, 0]`) | at iteration 2, zero one half of the array in x and y to remove the twin image |
| `progress_trigger` (`[0, 5]`) | print the iteration and error every 5 iterations |

Off unless you uncomment them: genetic algorithm (`ga_generations`, `ga_metrics`, `ga_breed_modes`, `ga_cullings`,
...), phase constraint (`phc_trigger`, `phc_phase_min`, `phc_phase_max`), partial coherence (`pc_interval`,
`pc_type`, ...), low-pass filter (`lowpass_filter_trigger`, `lowpass_filter_range`), averaging of the last iterations
(`average_trigger`) and live view (`live_trigger`).

Triggers are `[iteration]`, `[start, every]` or `[start, every, stop]`; for example `[20, 5, 40]` acts at iterations
20, 25, 30, 35 and 40.

### `conf/config_disp` (postprocessing, read by `beamline_postprocess`)
Created from this package's template (`configuration/config_disp`, cohere's defaults).

| Key | Meaning |
|---|---|
| `results_dir` | set by `experiment_setup` for each experiment: `<experiment folder>/results_phasing`, where the reconstructions are read from |
| `complex_mode` (`"AmpPhase"`) | arrays saved in `direct_space_images_*.vts`: `"AmpPhase"` (`imAmp`, `imPh`) or `"ReIm"` (`imRe`, `imImag`) |
| `Bragg_displacement` (off) | `"Q"` adds the displacement field, from the phase projected on the measured Bragg peak Q (d = 2π/\|Q\|) |
| `compute_strain` (off) | `True` adds the strain field; needs `Bragg_displacement` |

Other settings (template value in brackets):

| Key | Meaning |
|---|---|
| `crop_type` (`"tight"`), `crop_margin` (`10`), `crop_thresh` (`0.5`) | crop the saved image to where the amplitude is above 0.5 × its maximum, plus 10 voxels on each side |
| `crop_fraction` (off) | with `crop_type = "fraction"`: keep this fraction of each dimension around the maximum, e.g. `[0.3, 0.25, 1]` |
| `unwrap` (off) | also save the unwrapped phase (`imPhUW`); recommended with `Bragg_displacement` |
| `make_twin` (off) | also save the twin image |
| `rampups` (off, `1`) | upsampling used for phase-ramp removal; larger values are slow |
| `interpolation_mode`, `interpolation_resolution` (off) | interpolate the image onto a regular grid, e.g. at the deconvolution resolution (`"min_deconv_res"`) |
| `determine_resolution_type`, `resolution_deconv_contrast` (off) | estimate the resolution in direct and reciprocal space |
| `write_recip` (off) | also save `reciprocal_space.vts` with the phasing data and its inverse Fourier transform |

---

## 5. What you get

The module returns data and geometry to cohere-ui, which writes the files:

| File (in the experiment folder) | Content |
|---|---|
| `preprocessed_data/prep_data.tif` | the cleaned 3D array per scan: x × y × energy frames |
| `preprocessed_data/preprocess.xlsx` | position of the intensity maximum and its q-vector (PeakQ, 1/nm) |
| `rsmlab.npy`, `rsmlab.vts` (with `do_RSM`) | q-vector of every voxel (1/nm, lab frame) |
| after postprocessing: `direct_space_images_*.vts` | the reconstructed crystal on lab axes in nm (open in ParaView) |
| `KiKfQ.vtu` | incident and scattered wave vectors and Q = kf − ki at the Bragg peak |
| `visualization_results.xlsx` | Ki, Kf, Q per reconstruction; with this module's postprocess also d, {hkl}, grain volume, diameter and size, voxel size ([Step 5](#step-5-look-at-the-results)) |

The **lab frame** is the LaueGo beam line frame: **Z along the beam (downstream), Y up**.

Array axes: axis 0 = detector x (columns), axis 1 = detector y (rows), axis 2 = frame (energy). Frames are
transposed from the `.h5` storage so that saved images look like the detector image in ImageJ, as for the other
cohere beamlines.

### Overview figure of several experiments

`plot_scans` makes one figure with a row per experiment: the data at the peak frame (log), the counts per frame
against energy (keV, from the `.h5` files), the reconstructed amplitude in the y-E, x-E and x-y planes, and the phase
(mean removed) in the x-y plane. Slices go through the centre of the support, in array (pixel, frame) coordinates;
with several reconstructions the one with the lowest chi is shown. The title lists the settings if all experiments
share them.

```bash
python -m cohere_beamlines.aps_34ide.plot_scans ~/cohere_work/AuSTO1_279754 ~/cohere_work/AuSTO1_279781 -o overview.png
```

Options: `-o FILE` (default `overview.png`), `--half_width N` (half width of the reconstruction panels in voxels,
default 25), `--title TEXT`.

---

## 6. The detector calibration (det_R, det_P)

The detector position and orientation come from the LaueGo geometry file of the beamtime, for example:

```xml
<Detector N="0">
    <Npixels>1028 1062</Npixels>
    <size unit="mm">77.1 79.65</size>
    <R unit="radian">0.0846661637 -0.979882 -2.97815313</R>
    <P unit="mm">-21.057 -28.164 194.656</P>
</Detector>
```

Copy `R` to `det_R` and `P` to `det_P` in `config_instr` (or in `aps_34ide/configuration/config_instr`, so that
every new experiment gets them). **Update them whenever the detector is recalibrated or moved.** `Npixels` and `size`
must match the detector class (1028 × 1062 pixels of 75 µm); they are not entered.

How a pixel is placed (LaueGo convention):

```
offset of pixel (x, y) from the detector centre (mm):  xd = (x − 513.5) × 0.075,  yd = (y − 530.5) × 0.075
position in the lab (mm):                              XYZ = rotation(det_R) · (xd + Px,  yd + Py,  Pz)
q of that pixel at energy E:                           q = (2π E / hc) · (XYZ / |XYZ| − ẑ)
```

**Sanity check** for a new calibration: take the brightest pixel of a frame on a known reflection and compute its
d-spacing. With the calibration above, the peak of scan 279728 (pixel x = 323, y = 853 at 8.1518 keV) gives
d = 2.331 Å, within 1 % of Au(111) (2.3545 Å):

```python
import numpy as np
import cohere_beamlines.aps_34ide.instrument as ins
geo = ins.LaueGoDetectorGeometry(R=[0.0846661637, -0.979882, -2.97815313], P=[-21.057, -28.164, 194.656],
                                 n_pixels=(1028, 1062), size_mm=(77.1, 79.65))
q = geo.q([323], [853], 8.1518)[0, 0]        # 1/Angstrom, absolute detector pixel (x, y)
print(2 * np.pi / np.linalg.norm(q))         # d-spacing in Angstrom
```

---

## 7. Checks and error messages

The module stops with a message instead of producing wrong results:

| Message (shortened) | Cause | What to do |
|---|---|---|
| `... belongs to scan N, not to scan M. Was the folder name reused?` | a folder holds frames of another scan | move those frames to their own folder, or add the scan to `exclude_scans` |
| `Scans to be combined saved different detector areas ...` | the scans to be added together saved different parts of the detector | combine only scans with the same saved area, or set `separate_scans = True` |
| `saved detector area ... differs ... Was the save ROI changed during the scan?` | the saved area changed in the middle of a scan | exclude the scan, or remove the frames taken before the change |
| `only energy scans (scanmot = "monoE") are supported` | the energy does not change in this scan | not supported: the files hold no per-frame positions of other motors |
| `det_R and det_P ... must be configured in config_instr` | the calibration is missing | add `det_R` and `det_P` |
| `darkfield ... must be a full-detector frame` | the darkfield file is a copy of a partial frame | use a beam-off frame of the whole detector |
| `no .h5 frame files found in ...` | the scan folder holds no `.h5` frames | check `data_dir` and the folder |
| `data_dir directory ... does not exist` | wrong `data_dir` | fix `data_dir` in `config_instr` |

Messages printed without stopping:
* `Metadata of scan N cannot be read; geometry is calculated with scan M`: in postprocessing cohere asks for the
  last configured scan; if that folder is missing or bad, the first readable configured scan is used.
* `Energy does not change in scan N ...`: the scan is not an energy scan.

---

## 8. Limitations and open items

* **Only energy scans** are supported (no rocking-angle scans).
* Scan folders are visited in **name order**: keep folders of different samples in different `data_dir`s, or
  scan ranges that cross another sample's folders can miss scans.
* Scans that saved **different detector areas cannot be added together**.
* Postprocessing (geometry) needs the raw `.h5` folders.
* cohere treats the energy steps as a uniform grid; over a ±0.3 keV scan at 8 keV this approximation is a few
  percent across the scan.
* The detector calibration is labelled "probably correct" in the beamtime notes; confirm it for each beamtime
  (see the sanity check in [section 6](#6-the-detector-calibration-det_r-det_p)).
* The beamline's bad-pixel mask (`mask_eiger_1M_*.npy` / `.tif` in the beamtime's `LaueGo` folder) is not supported
  yet, and it cannot be given as `darkfield_filename` (that option zeroes only pixels with values above 1). Its
  convention (1 = bad or 1 = good) still has to be checked before a mask option is added.
* Verified in full cohere runs on byu-orc (preprocessing, GPU reconstruction, postprocessing to nm); not yet verified:
  the Qt GUI tab, and the genetic algorithm (needs MPI).

---

## 9. How it works

| File | Role |
|---|---|
| `instrument.py` | `create_instr` (called by cohere-ui), finding and checking scans, reading metadata, and the geometry: `LaueGoDetectorGeometry`, `get_pixelQ`, `get_RSM`, `get_geometry` |
| `detectors.py` | `Detector_34ideEiger2`: lists frame files, reads and cleans frames (transpose, `-1` → 0, optional darkfield), stacks them, handles the per-scan saved detector area |
| `diffractometers.py` | fixed facts: beam direction, energy motor name `monoE`, where the sample tilt is stored |
| `instr_schema.py` | fields of the Instrument tab (both GUIs) and their types |
| `beam_tabs.py` | the Qt GUI Instrument tab, built from `instr_schema.py` |
| `experiment_setup.py` | creates the settings folder and the experiments (section 3) |
| `plot_scans.py` | overview figure of several experiments (section 5) |
| `postprocess.py` | `beamline_postprocess` plus d, {hkl} and grain size in `visualization_results.xlsx` (section 3, Step 5) |
| `configuration/config_instr` | template for `conf/config_instr` |
| `configuration/config_rec`, `configuration/config_disp` | templates for `config_rec` and `config_disp` (cohere's defaults; `--init_settings` sets the main `config_rec` choices to working values) |

Order in which cohere uses it:

```
beamline_preprocess:  create_instr → datainfo4scans (find + check scans) → get_scan_array per scan
                      → get_pixelQ (PeakQ) → get_RSM (optional)
standard_preprocess, cohere_reconstruction: work on prep_data.tif only (not this module)
beamline_postprocess: create_instr → get_geometry → crystal on lab axes in nm
```
