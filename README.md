# XMM-pipeline
Python pipeline created for XMM-Newton observatory to extract spectrum and lightcurve of X-Ray sources


# XTron5.py Pipeline Documentation

This document provides a comprehensive overview of the **XTron X-ray Data Reduction Pipeline (v5.0)**. The script is designed for automated and interactive processing of XMM-Newton EPIC (pn, MOS1, MOS2) data, specifically optimized for point source analysis.

---

## 1. Initial Setup & Environment

The script automates the standard SAS initialization sequence:

* **ODF Extraction**: Automatically unpacks `[ObsID].TAR` files downloaded from the XMM Archive.
* **Calibration**: Runs `cifbuild` to create the Calibration Index File (`ccf.cif`) and `odfingest` to generate the session summary.
* **Reprocessing**: Executes `epproc` and `emproc` to generate calibrated event lists (`*_cal.fits`).

---

## 2. Global Input Options

When running the full pipeline, the following inputs determine the scientific constraints:

| Input | Description | Default |
| --- | --- | --- |
| **ODF Tar File** | The filename of the raw ODF data archive (e.g., 0804670601.tar.gz). | N/A |
| **Min/Max Energy** | The PI energy range in eV (e.g., 300:10000 for 0.3-10 keV). | 300 / 10000 |
| **Filtering Method** | Choice between automated (`espfilt`) or manual (`standard`) solar flare cleaning. | `espfilt` |
| **Binning Method** | Choice between HEASOFT `optimum` or a fixed integer (e.g., 25 counts/bin). | `optimum` |
| **PN OOT Events** | If `y`, creates a dedicated Out-of-Time event list for PN background subtraction. | `n` |

---

## 3. Detailed Task Functionality

### GTI Filtering (`task_gti`)

Reduces background noise caused by soft proton flares using one of two methods:

* **espfilt**: An automated SAS task that fits a Gaussian to a count rate histogram to determine the stable "un-flared" rate.
* **standard (Manual)**:
1. Generates a high-energy lightcurve (10-12 keV).
2. Launches `dsplot` for visual inspection.
3. **User Action**: Requires the user to input a count rate threshold (e.g., `0.4`). Points above this rate are excluded.



### Spectra Extraction (`task_spectra`)

Extracts source and background spectra into a dedicated `/Spectra` directory:

* **Region Definition**: Automatically opens `ds9` with an image of the field. The user must save `src_[cam].reg` and `bkg_[cam].reg` files.
* **Response Matrices**: Automatically generates RMF (`rmfgen`) and ARF (`arfgen`) files tailored to the source position.
* **Grouping**:
* `optimum`: Uses `ftgrouppha` to apply the Kaastra & Bleeker (2016) optimal binning scheme.
* `integer`: Uses SAS `specgroup` to ensure a minimum number of counts per bin (based on the user input).



### Lightcurve Extraction (`task_lc`)

Generates corrected lightcurves in the `/Lightcurves` directory:

* Extracts raw lightcurves for both source and background regions.
* Runs `epiclccorr` to account for vignetting, PSF losses, dead time, and background subtraction.

### Pile-up Check (`task_pileup`)

* Uses the `epatplot` tool to compare observed versus theoretical distribution of "single" and "double" pixel events.
* Produces a `.ps` file for each camera to diagnose if the source is too bright (causing spectral distortion).

---

## 4. Modular Execution

The script can be executed for specific stages by passing arguments to the CLI:

* `python XTron5.py gti`: Run only GTI filtering.
* `python XTron5.py spectra`: Run only spectral extraction (requires existing cleaned event files).
* `python XTron5.py lc`: Run only lightcurve extraction.
* `python XTron5.py pileup`: Run only pile-up diagnostic.

For these to work, the script file must be located in the working directory.

---

## 5. Scientific Defaults

* **PN**: PATTERN $\le$ 4, FLAG == 0, #XMMEA_EP
* **MOS**: PATTERN $\le$ 12, FLAG == 0, #XMMEA_EM
* **Time Binning**: 100s default for lightcurves.
