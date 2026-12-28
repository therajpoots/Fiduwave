# Limits

This page says what Fiduwave cannot do and what nobody has tested. Read it before you rely on a
number.

## What it is not

- **It is not a medical device.** Do not use it to diagnose, to treat or to watch over a patient. A
  result such as "irregular rhythm" is a hint for research.
- **It does not replace knowledge of the signal.** The rules know common mistakes. An analysis
  without a warning can still answer the wrong question.

## What was not tested

- No result was compared with MATLAB itself, because MATLAB was not available. The functions follow
  its public documentation and were compared with SciPy, NumPy and known formulas instead.
- The heartbeat detectors were scored on five records of the MIT-BIH database, about two and a half
  hours of ECG. Other leads, devices and patients can give other scores.
- Most other methods were tested on signals made by the program itself, whose true answer is known.
  Real recordings are harder.
- The program ran on one computer with Windows 11. Builds for macOS and Linux were never tried.
- Nobody has yet studied whether the rules and the help make people choose better.
- Many rules name a source whose exact wording still has to be compared. The page with the rules
  says which.

## What is missing

- **Files:** HDF5, MATLAB 7.3, SNIRF, XDF, FIF, C3D, Parquet, DICOM and the closed formats of device
  makers, such as `.acq` and `.adicht`; their text exports are read. BIDS folders are not read as a
  whole.
- **Size:** a recording is loaded completely into memory. Half an hour of ECG takes less than a
  second; a night with many channels needs a lot of memory.
- **Live recording** from devices, and anything in real time.
- **Working by hand:** marking beats or sleep stages with the mouse, several raters, video beside
  the signal.
- **EEG:** sources inside the brain, artifact subspace reconstruction and sleep staging.
- **MRI:** the program works on series of volumes that are already reconstructed and aligned. It does
  not register, normalise or segment images.
- **Machine learning:** clustering and simple classifiers exist as blocks. Splitting by person,
  calibration and refusal exist only in the Rust library, without a window. There are no neural
  networks.
- **Regulation:** no user accounts, electronic signatures or validated release.

## Limits of the script language

- Matrices have two dimensions, and arrays of structures have one element.
- Tables, classes (`classdef`), `input` and interactive programs are not available. `readtable`
  returns a structure with one field for each column.
- `single` is stored as `double`.
- Eigenvectors are computed for symmetric matrices only; eigenvalues for all.
- Simulink models and toolboxes cannot be opened. Fiduwave is not connected with The MathWorks, Inc.

## Limits of the Python export

The script repeats filters, spectra and heart rate variability with NumPy and SciPy. Blocks without
an equivalent there are written as comments with their settings, so that nothing is hidden.
