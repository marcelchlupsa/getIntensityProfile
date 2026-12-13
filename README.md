# GE5 radial intensity profiles

## Plot an intensity profile from one NPZ

Choose one scan from [the corrected profiles](results/profiles/python_outputs/). Each file already contains a radial profile averaged over 40 omega frames. **Pair `radius_px` with `net_mean_ADU` at the same array indices** to reproduce the main trace in the MATLAB plots. Use `pixels > 0` to select measured bins. The dark subtraction and pixel normalization are already included.

Run this example from the repository root with Python and NumPy. Change `scan` to select another file. Scan 93 is the dark reference and has no corrected archive. Scan 95 is a diagnostic with no detected rings.

```python
from pathlib import Path
import numpy as np

scan = 94
folder = Path("results/profiles/python_outputs")
with np.load(folder / f"dark_after_{scan:06d}.edf.ge5.npz", allow_pickle=False) as data:
    valid = (data["pixels"] > 0) & np.isfinite(data["net_mean_ADU"])
    radius = data["radius_px"][valid]
    intensity = data["net_mean_ADU"][valid]
    flagged = data["pixelsAtCeiling"][valid] > 0
```

To draw the profile with Matplotlib, run the next block in the same session. Orange markers identify bins where at least one pixel reached the detector ceiling. These bins may underestimate the intensity.

```python
import matplotlib.pyplot as plt

plt.plot(radius, intensity, linewidth=1)
plt.scatter(radius[flagged], intensity[flagged], s=12, color="tab:orange")
plt.xlabel("Corrected radius (pixels)")
plt.ylabel("Dark-subtracted mean (ADU per pixel per frame)")
plt.title(f"Scan {scan:06d}")
plt.show()
```

### Choose the axes

| What you want | Array to use |
|---|---|
| Horizontal axis | `radius_px` (pixels), `radius_mm` (mm), `twoTheta_nominal_deg` (2θ in degrees), or `q_nominal_invA` (q in Å⁻¹) |
| Mean intensity | `net_mean_ADU` for the corrected profile or `raw_mean_ADU` to inspect the signal before dark subtraction |
| Total dark-subtracted counts in each bin | `net_sum_ADU_per_frame` averaged over the frames or `net_sum_ADU_all_frames` summed over all 40 frames |
| Coverage and clipping | `pixels` counts contributing pixels. `pixelsAtCeiling` counts those that reached the ceiling in at least one frame. |

All ten arrays have 1,465 entries. Apply the same mask to both axes and update the plot labels if you switch arrays. For example, use `q = data["q_nominal_invA"][valid]` inside the `with` block for an intensity versus q plot. The mean is useful for comparing rings because the number of measured pixels changes with radius. Keep negative corrected intensities. Empty bins have NaN intensities.

The [inspection notebook](results/profiles/python_outputs/inspect_profiles.ipynb) lists the variables in every profile and loads a selected scan into the workspace. The identically named files in [the raw scan folder](npz/) contain detector frames. To build a profile from those files, restore the scans and follow the MATLAB workflow below. It uses scan 93 for the dark correction and the detector mask and geometry to group pixels by radius.

Open [the scan overview](results/overview.png), [individual PNG and CSV profiles](results/profiles/), [the (200) comparison](results/compare_200.png) or [the geometry check](results/geometry_check.png). The original detector files are read-only inputs.

## Raw detector scans

The 34 archives under `npz/` contain the original uncorrected detector data. They use Git LFS and total 4.33 GiB. After cloning, run `git lfs pull` if only pointers are present. Each archive has an 8192-byte `uint8` array named `header` and a little-endian `uint16` array named `frames` in (omega frame, row, column) order. Scan 93 has 10 frames and the other scans have 40. These arrays include all pixels before masking, centering or dark subtraction.

```python
import numpy as np

with np.load("npz/dark_after_000094.edf.ge5.npz") as scan:
    frames = scan["frames"]
    print(frames.shape, frames.dtype)
```

For the MATLAB workflow, run `python restore_ge5.py` with NumPy installed. It checks the SHA-256 hashes in `npz/SHA256SUMS` and reconstructs missing GE5s in the local, Git-ignored `ge5/` folder. Existing GE5 files are verified and left untouched. A complete reconstruction needs about 10.4 GiB of free space.

To regenerate the archives from the original GE5 files, run the following in Windows PowerShell from the project root. The exporter verifies every archive against the corresponding original, including any archives already present.

```powershell
Add-Type -AssemblyName System.IO.Compression
Add-Type -ReferencedAssemblies System.IO.Compression -Path .\RawScanExport.cs
[RawScanExport]::Run($PWD.Path)
```

## Reproduce in MATLAB R2025b

Run these commands from this folder.

```matlab
runProfiles
testProfiles
exportProfilesNpz
detectorSumGif
I = centeredScan(103);
imagesc(I,[0 100])
axis image
colorbar
```

The default run fits distance from scan 94 and writes to `results`. To override the distance, call `runProfiles(distance_mm, energy_keV, "newResults")` with a positive distance and a separate output folder. Pass `[]` for the distance to repeat the fit at a different energy. Use the same output folder argument for tests, NPZs and GIFs. A run replaces generated files of the same name in that folder. The scripts target these scans and this detector orientation. The scan IDs, peak windows, initial center, fit subset and mask need review before use with other data.

Run `exportProfilesNpz` after regenerating the CSVs to refresh the corrected NPZ files. Use `exportProfilesNpz("newResults")` for a different output folder.

## What was fitted

- Each file has an 8192-byte preamble followed by little-endian unsigned 16-bit frames in row-major order. File lengths and frame counts are checked. The cache stores the mean and maximum of each pixel over omega, keyed by input size and modification time. No omega angles or time steps were assumed.
- Scan 93 supplies the dark. In each acquisition the first frame has a lower pedestal. For 40 frames the reference equals the first dark frame plus 39 times the average of dark frames 2 through 10, divided by 40. This assumes the later dark frames are representative. Scan 95 shows no accepted rings and is kept as a diagnostic.
- A fixed mask excludes the central 228 px around the approximate beam position, the beamstop leads, the outer eight pixels, lower column 950 and dark outliers. The mask and effective dark are saved. The central region is unmeasured. Coverage falls toward the corners above about 980 px. Check the pixel count before interpreting those bins.
- For each scan, 72 sectors are sampled at 0.25 px radial spacing near selected peaks. Quadratic interpolation refines each local maximum. A robust least-squares fit estimates center and tilt using scans 103, 108, 113, 118 and 123 with an independent radius for every ring in every scan.
- Only room-temperature scan 94 sets the distance. At 71.676 keV and BCC a = 2.947 Å, the fit minimizes the sum of squared pixel differences between measured mean radii and the predicted radii D tan(2θ) / pitch. Each of (110), (200), (211), (220), (310) and (321) contributes one radius. The code refits center and tilt at the updated distance until the distance converges. All scans share the result, preserving heat-induced peak shifts.
- The [scan 94 overlay](results/distance_reference.png) compares the original 1000 mm estimate with the fitted 1023.94 mm. RMS position error dropped from 19.264 to 0.235 px. Applying the same room-temperature reference to scan 96, held out of the fit, gave 0.176 px RMS. The six scan 94 rings individually imply 1023.37–1024.26 mm. This spread and the assumed energy and lattice parameter limit the absolute accuracy.
- Geometry uses one-based pixel centers, columns increasing to the right and rows increasing down. The detector midpoint is (1024.5, 1024.5). The fitted beam is at (1029.854, 993.714), 1.071 mm right and 6.157 mm above the midpoint. The detector midpoint relative to the beam has the opposite signs in the detector plane.
- With 0.200 mm pixels and a fitted 1023.94 mm distance along the beam to the intercept, total tilt is 0.327°. The positive column and row axes incline downstream by +0.141° and −0.295°, respectively. These are signed axis inclinations. Conversion to software-specific Euler angles requires the target convention. Ring circularity cannot fix rotation about the beam.
- In `calibration.mat`, `g` stores the beam column, beam row and the downstream components of the two detector unit vectors. For pixel offsets x,y from the intercept, let z = g(3)x + g(4)y and L = distance / pitch. The corrected radius in pixels is sqrt(x² + y² − z²) / (1 + z/L). The stored `radius` maps every original pixel. The two centered PNG previews use a nonlinear display scale. `centeredScan` returns signed, bilinearly resampled data for viewing. Integration uses original pixels directly.
- On 22,492 sector peaks in the other scans, RMS deviations from each ring's mean radius were 22.313 px at the detector midpoint, 0.725 px using a separately fitted center only and 0.667 px with tilt. Individual rings may retain texture, strain, spot sampling or distortion effects. These RMS values measure circularity, not uncertainty in absolute geometry.

## Output guide

| File in results | Contents |
|---|---|
| profiles/*.csv and *.png | Per-file radial values and plots. Scan 93 shows raw dark data with corrected columns left undefined. |
| net_profiles.csv | One column per 40-frame scan, with the common radial axis and valid pixel counts. |
| geometry.csv, calibration.mat | Fit parameters, units, radius map, mask, effective dark and comparison fit. |
| distance_reference.csv, distance_reference.png | Scan 94 BCC fit and scan 96 check. The CSV marks the distance fit with `usedForDistance`. The separate `fitScan` flag denotes center and tilt fitting. |
| centered_detector_sums*.gif | Two 2 fps loops with fixed and automatic contrast. Both show 32 scans in filename order, excluding 93 and 95. |
| frames.csv, scans.csv | Acquisition and clipping diagnostics. The per-frame counts use the entire detector. Scan and profile counts use the mask. |
| rings.csv, sector_peaks.csv | Per-ring scatter and accepted sector coordinates with signed errors. Band numbers refer to search windows in inspectRings.m. |
| indexed_rings.csv, distance_check.csv | Approximate assignments and a separate check of distance from each cubic phase for scans 103–126. |
| peak_areas.csv, phase_trends.png | Six isolated reflections in scans 103–126 with local linear backgrounds. |
| compare_200.png | Selected early and late traces. Both peaks within each scan share a vertical scale. |

Each pixel is assigned to the nearest integer corrected radius. Means are per valid pixel per frame in detector ADU. The sums give dark-subtracted counts over measured pixels per frame and across the stack. Empty bins are NaN. Values reaching the observed ceiling of 16349 ADU are retained and flagged by the number of distinct affected pixels. Clipped peaks can underestimate intensity. No gain, absorption, flux, exposure, polarization, solid-angle or missing-azimuth correction was applied.

The angular axis uses 2θ = atan(radius_mm / distance_mm). The q axis uses 4π sin(θ) / λ with λ = 12.39841984 / energy_keV in Å. The nominal beam energy of 71.676 keV gives λ ≈ 0.17297868 Å. Both the CSV and NPZ axes use the updated distance. The existing column names `twoTheta_nominal_deg` and `q_nominal_invA` are retained for compatibility.

## Interpreting the phase trends

The BCC 2.947 Å and FCC 3.69 Å lattice parameters refer to room temperature. For scans 103–126, `indexed_rings.csv` reports each measured radius and its shift from the corresponding room-temperature prediction. The older `distance_check.csv` diagnostic allows a separate free wavelength-to-lattice-parameter ratio and distance per scan and phase. Its estimates depend on small differences in relative ring spacing, so the pipeline uses only the fixed-lattice scan 94 fit for calibration.

Peak areas sum the signed excess over a ±5 px window around each tracked radius with a line fitted to sidebands 7–10 px away. These areas describe relative intensity changes. The limited omega range, clipping, possible exposure changes and texture prevent interpreting them directly as phase fractions.

The experimental history starts with a quench from about 800 °C that retains metastable BCC as the only phase near room temperature. During reheating, FCC nucleates in the intermediate-temperature BCC + FCC region as kinetics become fast enough. The hold is too short for the phases to reach their equilibrium fractions. FCC then starts to dissolve as the sample approaches the solvus.

The [paired (200) traces](results/compare_200.png) show FCC strengthening relative to BCC between scans 97 and 100. In scans 103–125 all three tracked FCC peaks lose area while the three BCC peaks gain area, consistent with FCC dissolution. Scan 126 shows an abrupt shift in peak positions and intensities. A scan-to-temperature log is needed to locate these changes on the heating curve and interpret scan 126. The profiles alone do not establish the nucleation temperature or the solvus.

## Verification

`testProfiles` projects synthetic diffraction cones onto a tilted plane, checks recovery of the geometry, verifies the energy and q axes in the calibration and profile files, checks all 34 profile tables and PNGs, and re-integrates scan 103 directly from all 40 raw frames. The largest difference from the cached calculation was 0.000015 ADU per pixel per frame.
