# Feature status by catalogue ID

Legend: **Done** = implemented and tested in this build · **Partial** = usable but incomplete (what is
missing is stated) · **Planned** = designed in `PLAN.md`, not built · **Defined** = data/definition
exists (rule text, help) but it cannot act yet.

The Windows research preview includes **312 processing blocks in 36 categories, 103 checks, 59 templates, 38 synthetic recording types, 97 interactive tutorials and 817 script functions**. Check implementation is not scientific validation. See `docs/RULES.md` for sources pending review, `docs/VALIDATION.md` for evidence and `docs/LIMITS.md` for exclusions. The 501 entries in the MATLAB comparison are a selected inventory, not the full product or proof of numerical parity.

The MATLAB way of working (Phase 6): a command window, a workspace browser and a script editor over
the interpreter, a `script.matlab` block that runs code inside pipelines, script figures in the
Figures window, and `fiduwave script file.m [recording]` on the command line. The interface (Phase 7):
a menu bar, one icon toolbar, a workspace switcher, a status bar with the trust pill, a start screen,
system fonts and icons, dark and light palettes, restyled library, signals, node editor, inspector and
options dialog. Help is attached to the controls and processing definitions.

Performance (same build, 30-minute MIT-BIH record 100 at 360 Hz, 16 threads): statistics lab 6 s
(was over 6 minutes: the jackknife was quadratic), signal measurements 1.2 s (was 1033 s: change-point
search was quadratic), wavelet toolbox 2.1 s (was 33 s: CWT now chunked and parallel), decomposition
4.8 s (was 15 s: EMD stop rule and VMD memory traffic), maths lab 2.6 s (was 4.3 s); DCT and long
convolutions go through the FFT (were quadratic). In the app the timeline, spectrum, histogram, heat
map, report and figures are rebuilt only when the result changes, not every frame.

## Known limitations

- The script language is a subset. No comparison against a MATLAB installation was made. Simulink models cannot be loaded.
- Help coverage tests cannot prove the clarity of the text or usability with every input device.
- Recent files and settings are local to the user account. Projects and reports can include identifiable information.
- Unverified scientific rules and research algorithms must not be used as medical advice.

## Fixed decisions

| Decision | Status |
|---|---|
| Fully offline | Done: no networking crate in the compiled tree (`offline_guard` test); help, templates and rules are compiled in |
| No LLM | Done: all texts are fixed templates |
| Hover help everywhere | Partial: every block, parameter, output and rule has a help entry and a build test enforces it (L8); manual review of all control states is incomplete |
| Written in Rust | Done: 13 library crates, CLI and egui app; Python is used only to generate test fixtures |
| English only | Done |

## Phase 0: Test the idea: **Done**

CLI with Butterworth filters, Pan–Tompkins R peaks, RMSSD; rules that catch planted mistakes on two
public records; SciPy agreement and MIT-BIH checks in `VALIDATION.md`.

## Tier 1

| ID | Status | Notes |
|---|---|---|
| A1 Common formats | Partial | CSV/TXT/TSV, Excel (`.xlsx/.xls`, calamine), MAT v5 (incl. compressed elements and structs; v7.3/HDF5 rejected with a message), WFDB, EDF/EDF+/BDF, NumPy (`.npy` incl. complex), WAV (PCM 8–32 bit, float), raw binary with a layout, Fiduwave JSON. HDF5 and Parquet: not implemented |
| A2 Research formats | Partial | BrainVision (`.vhdr/.eeg/.vmrk`), NIfTI-1/2 (`.nii`, `.nii.gz`) with k-means parcellation into ROI time series, image previews and a sphere ROI. EEGLAB SET, FIF, XDF, C3D, NWB, SNIRF: not implemented |
| A3 Vendor formats | Planned | |
| A4 Clinical formats | Planned | |
| A5 Smart import wizard | Done | fs from timestamps, type from names and spectral shape (incl. audio, fNIRS, BOLD, EOG, gyroscope), unit from names, mains guess, all with confidence and reason |
| A6 Unit handling | Done | dimension-safe conversions (incl. µM, dB, optical density, mm, rad), arbitrary units never converted |
| A7 Sampling-rate check | Done | mismatch, dropped, duplicated, jitter, gaps |
| A8 Raw data protection | Done | read-only importers, BLAKE3 checksum stored and re-checkable |
| A9 BIDS | Planned | |
| A10 Metadata editor | Partial | species, mains, electrode site, filters applied (from EDF), subject; device/gain/reference fields exist in the model but have no editor yet |
| A11 Large-file streaming | Planned | whole file in memory (30 min at 360 Hz runs in < 1 s; a 20-s 16 kHz audio file in < 1 s) |
| A12 Batch import | Partial | batch run over a folder with per-file errors; no cross-file consistency flags yet |
| B1 Multitrack timeline | Done | stacked raw/processed, min–max decimation, beat markers, quality strip, pan/zoom; multi-channel outputs (ICA/EMD/VMD/DWT components, re-referenced channels) as stacked tracks |
| B2 Block editor | Done | Simulink/Blender-style node editor: one input, one output per node, drag, wire, context menus, zoom, searchable node library with drag-and-drop, options dialog with every parameter (numbers, choices, free text, second-input and channel selectors, file paths) |
| B3 Linked views | Done | every result window follows the selected node; all read the same pipeline |
| B4 Before and after overlay | Done | raw overlay plus the removed difference |
| B5 Spectrum and spectrogram | Done | Spectrum window (node spectra or live Welch, log axis), Heat map window (STFT/mel spectrograms, CWT scalograms, connectivity matrices, MRI slices, epochs) |
| B6 Non-destructive editing | Done | undo/redo stack, per-step enable |
| B7 Events and markers | Partial | import (WFDB, EDF+, BrainVision markers), detector events (beats, breaths, SCRs, S1/S2, voice activity, crackles, wheezes), display and listing; manual editing/search not yet |
| B8 Templates | Done | 59 grouped starting pipelines with channel matching and missing-branch handling |
| B9 Guided and expert modes | Done | Guided/Expert segmented control on the toolbar; advanced parameters hidden in guided mode; options dialog shows all |
| B10 Batch run | Done | CLI and app, summary CSV, per-file report folders |
| B11 Publication figures | Done | MATLAB-style figure blocks (`plot.*`: figure/subplot grid, line/scatter/stem/stairs/area/bar, histogram, error bars, image/heat map with colour bar, polar/rose, box plot, pie, quiver/compass, 3-D lines (plot3, time or trajectory), surfaces, meshes and contours (surf/mesh/contour/contourf with view azimuth and elevation), reference lines and text, a right-hand y axis (yyaxis), log axes, limits, colours/line styles/markers, journal sizes in mm, Okabe–Ito palette), a Figures window with azimuth/elevation sliders per 3-D axes, SVG and PNG export |
| B12 Offline desktop app | Done (Windows) | macOS/Linux builds not tested. Rendering needs an OpenGL 2.1+ driver; on a laptop whose Intel driver stops presenting, run the app on the dedicated GPU (Windows graphics settings) |
| X1 IIR filters | Done | Butterworth, Chebyshev I/II, elliptic (Cauer), Bessel (phase-normalised); low/high/band-pass/band-stop; every filter node carries its design for the pole–zero and response windows |
| X2 FIR filters | Done | window method (13 windows incl. Kaiser, Blackman–Harris, Nuttall, flat-top, Tukey, Gaussian, Chebyshev), least squares (`firls`), equiripple Parks–McClellan (`remez`), `kaiserord`, maximally flat FIR and IIR (`maxflat`), constrained least squares (`fircls`, `fircls1`), complex equiripple-type design (`cfirpm`, Lawson IRLS), allpass sections and coupled-allpass lattices (`tf2ca`, `iirgrpdelay`) |
| X3 Filter designer | Done | `zdomain.filter_design` node (all designs) + Frequency response window (magnitude, phase, group delay, log axis) + Pole–zero window (z-plane, stability) + impulse/step response node + response table |
| X4 Mains noise removal | Done | notch, comb, Widrow adaptive sine/cosine canceller, spectral interpolation (with harmonics) |
| X5 Baseline correction | Done | high-pass, polynomial, moving median, wavelet (approximation removal), detrend, LOWESS |
| X6 Smoothing | Done | moving average, median (O(n log w) sliding window), Savitzky–Golay, Gaussian, EWMA, Hampel, LOWESS |
| X7 Resampling | Done | polyphase rational resampling, irregular-to-regular gridding, interpolation to a new rate (10 methods) |
| X8 Fourier analysis | Done | FFT (magnitude/phase), periodogram, full Welch, multitaper (DPSS, sine tapers), Burg / Yule–Walker AR, Lomb–Scargle, DCT, cepstrum, auto/cross-correlation, convolution, derivative/integral |
| X9 Time-frequency | Done | STFT spectrogram, mel spectrogram, CWT scalogram (Morse, Morlet, bump, Ricker) with inverse, DWT/MODWT/SWT/packets with every MATLAB discrete family (Haar, db1–20, sym2–20, coif1–5, bior/rbio 1.1–6.8, dmey, Fejér–Korovkin fk4–fk22) and extension mode, wavelet denoising (sqtwolog/rigrsure/heursure/minimaxi/Bayes), wavelet coherence, Fourier and wavelet synchrosqueezing, Wigner–Ville, Hilbert–Huang, MUSIC/eigenvector spectra, band power over time, Hilbert envelope/phase/frequency |
| X10 Peak detection | Done | height, distance, prominence (SciPy-identical) |
| X11 Segmentation | Done | fixed, sliding, event-locked, beat-locked |
| X12 Decomposition | Done | PCA, FastICA (+ artifact-component cleaning), EMD (MATLAB's relative-tolerance stop rule), EEMD, VMD (chunked, parallel), NMF, factor analysis (`factoran`, varimax) |
| X13 Adaptive filters | Done | LMS, NLMS, RLS, Wiener FIR, adaptive line enhancer, Kalman (level, constant velocity) |
| X14 Nonlinear measures | Done | sample/approximate/permutation/multiscale entropy, DFA, Poincaré (window), Lyapunov, Higuchi/Katz fractal dimension, recurrence measures |
| X15 Coupling measures | Done | correlation (lagged), coherence (+phase), PLV/PLI, phase–amplitude coupling (Tort MI), mutual information, transfer entropy, Granger causality, all-channel connectivity matrices |
| X16 Basic statistics | Done | paired/independent (Welch) t, sign, Mann–Whitney, Wilcoxon, z, variance and homogeneity tests, runs, one- and two-way ANOVA, Kruskal–Wallis, Friedman, Tukey HSD, normality (Shapiro–Wilk, KS, Lilliefors, Jarque–Bera, Anderson–Darling, χ²), contingency (χ², Fisher), correlation (Pearson/Spearman/Kendall/partial/canonical), regression (linear, polynomial, robust, stepwise, ridge, lasso, logistic, Poisson), N-way ANOVA (`anovan`, type III with interactions), random-intercept mixed model, Bland–Altman, concordance, ICC, kappa, effect sizes, power/sample size, bootstrap (parallel) and jackknife (grouped above 2000 samples), distribution fitting, multivariate normal samples, Bonferroni/Holm/FDR |

## Tier 2

| ID | Status | Notes |
|---|---|---|
| C1 Quality index | Done | ECG SQI, generic quality index per window with colour strip |
| C2 Acceptance rate | Done | kept % on every result and the trust bar |
| C3/C4 Artifact detection and labels | Done (generic) | flatline, clipping, baseline jumps, spikes, missing-data map; EEG bad channels; EDA artifacts; fNIRS motion segments; fMRI motion scrubbing |
| C5 Motion-aware cleaning | Partial | fMRI framewise displacement/DVARS scrubbing; wearable accelerometer use planned |
| C6 Few-channel cleaning | Partial | wavelet denoise, EMD/VMD, adaptive reference filtering; no single-channel ICA-type method |
| C7 Cross-signal contamination | Done | ECG template removal from EMG, adaptive reference cancellation, short-channel regression (fNIRS), nuisance regression (fMRI) |
| C8 Bad channel handling | Partial | detection (z-score, correlation), optional drop; interpolation/rank tracking planned |
| C9/C10 Missing data | Done | missing-data map; gap filling with a maximum gap, refused beyond it, filled samples counted |
| C11/C12 Do-no-harm and downstream impact | Planned | |
| C13 Noise stress test | Done | `quality.noise_stress` adds white/mains/baseline noise at set SNRs |
| C14 Contact and wear detection | Partial | fNIRS scalp-coupling index; wearable contact detection planned |
| D1 Shared-clock alignment | Done | offset model |
| D2 Event alignment | Done | least-squares offset + skew |
| D3 Heartbeat alignment | Done | tachogram cross-correlation + pair fit + robust refit |
| D4 Drift correction | Done | skew over the whole recording, piecewise profile |
| D5 Mixed sampling rates | Done | native rates kept; resample onto a time base when needed |
| D6 Sync uncertainty | Done | residual RMS on the trust card |
| D7 Sync sufficiency | Done | per analysis class |
| D8/D9 Context tracks | Planned | metadata context map exists |
| D10 Video | Planned | |
| E1 Full provenance | Done | run record with versions, checksums, parameters, findings, overrides |
| E2 Export to code | Done for the core blocks | standalone NumPy/SciPy script for filters, spectra, HRV; the 147 toolbox/pack blocks are written as parameter comments (no one-line SciPy equivalent) |
| E3 Import from code | Planned | |
| E4 Pipeline versioning | Partial | pipeline hash; no diff/branch UI |
| E5 Methods paragraph | Done | |
| E6 Reporting checklists | Planned | |
| E7 Reproducibility package | Done (folder) | report, record, card, methods, pipeline, script, robustness |
| E8 Tool comparison | Planned | |
| E9 Benchmark centre | Partial | `fiduwave bench` for QRS detection on WFDB records with jitter score |
| H1–H7 Annotation | Planned | |
| I1 Learn more | Done | long-form text in the help window |
| I2–I4 | Partial | Interactive lessons and example recordings included. No course administration. |
| I5 Synthetic generator | Done | 38 recording types with known inputs, including EEG, EMG, ECG, eye movements, sleep and breathing; waveform and expression generators as nodes |
| I6 Accessibility | Partial | AccessKit enabled, keyboard-focus help, Ctrl+Z/Y, F5 |

## Tier 3

| ID | Status | Notes |
|---|---|---|
| F1 Validity checks | Done | 103 checks in the registry (general, ECG/HRV, EMG, EEG, audio, fNIRS, MRI, respiration, EDA, ML); static + dynamic; overrides recorded |
| F2 Robustness test | Done | one-at-a-time and factorial with seeded sampling (F6), parallel |
| F3 Trust card | Done | |
| F4 Conclusion stability | Done | |
| F5 Sensitivity ranking | Done | |
| F6 Smart sampling | Partial | deterministic random subset of the factorial design |
| F7 Pre-registration | Partial | pipeline hash; no freeze/log workflow |
| F8 Implementation explainer | Planned | |
| F9 Refuse to answer | Done | |
| F10–F12 | Planned | |
| G1 Leakage guard | Done | |
| G2 Preprocessing leakage | Partial | scaling only (fitted in fold) |
| G3 Nested validation | Planned | |
| G4 Identity test | Done | |
| G5 Calibration | Done | ECE + reliability bins |
| G6 Abstention | Done | |
| G7–G9, G11, G12 | Planned | |
| G10 Baseline first | Done | logistic baseline |
| G13 Imbalance | Partial | warning + balanced metrics; no in-fold resampling |
| G14 Model card | Done | with shift check |
| L1–L3, L5–L8 | Done | |
| L4 Small picture | Planned | |

## Interface (user requests beyond the catalogue)

| Request | Status |
|---|---|
| Dark mode | Done (default; light mode switchable) |
| Simulink/Blender block diagram, one input / one output per node | Done |
| Options dialog on double-click with every option | Done |
| Node library with searchable boxes | Done (269 blocks, 29 categories) |
| Multiple-window workspace with auto-adjusting docking | Done: egui_tiles: tabs, splits, drag to re-dock, proportional resize; floating mode kept |
| Heat maps, spectrograms, plots | Done: Heat map, Spectrum, Curve, Histogram, Poincaré, Pole–zero, Frequency response, Values & text windows, and the Figures window (subplots, colours, SVG/PNG export) |
| "Everything MATLAB does" (Fourier, z-transform, Taylor, interpolation, wavelets, statistics, curve fitting, optimisation, control, image, symbolic, audio, plots) | Done: 501 of 501 inventoried functions (100%), see `docs/MATLAB-COVERAGE.md`. The last wave added 3-D plots (plot3, surf, mesh, contour, contourf, view), maxflat, fircls, cfirpm, Fejér–Korovkin wavelets, allpass design (tf2ca, iirgrpdelay), factor analysis, the genetic algorithm, N-way ANOVA, mvnrnd and the linear prediction conversions (poly2rc, rc2lar, schurrc, rlevinson and the rest). Known differences from MATLAB: cfirpm uses Lawson's iteratively reweighted least squares instead of the complex Remez exchange, fircls chooses the transition gap itself, 3-D plots are an orthographic projection |
| "It lags a lot" | Done: per-frame work in the app removed (cached timeline pyramid, spectrum, histogram, heat-map limits, report and figure points; no channel clones per frame); quadratic engine steps replaced (change points, jackknife, DCT, long convolutions, CWT memory); EMD, VMD, bootstrap, kernel density, robust regression and the Hilbert block made faster; measured times in the header above and in `VALIDATION.md` |

## Tier 4

| ID | Status | Notes |
|---|---|---|
| N4 Command line and Rust library | Done | every pipeline runs from `fiduwave run`; `fiduwave script` runs MATLAB-language scripts headlessly; the crates are a Rust library |
| N5 Python, R and MATLAB exchange | Partial | MATLAB: `.m` scripts run inside Fiduwave, `.mat` files load and save; Python: exported scripts; R: CSV only |
| others | Planned | see `PLAN.md` section 7 |

## Signal packs

| Pack | Status |
|---|---|
| ECG | Done: Pan–Tompkins, Hamilton, Elgendi, heart-rate signal, resting heart rate and recovery, QRS/QT/QTc/PR/ST intervals, beat classification, arrhythmia screen (research), template beat, SQI, EDR. 12-lead view and full P-QRS-T delineation: planned |
| HRV | Done: time, frequency (Welch, Lomb–Scargle), geometric, nonlinear (extended), multiscale entropy, time-varying, long-term (24-h style), RSA; artifact correction with % shown |
| PPG | Done: pulse detection, morphology, quality, PRV labelling, SpO2 (ratio of ratios, needs calibration), pulse arrival time, derived respiration |
| EMG | Done: envelope, RMS, onsets, features over time, median-frequency fatigue, MVC normalisation, co-contraction, ECG removal, NMF synergies. High-density decomposition: planned |
| EEG | Done: re-referencing, bad channels, ICA cleaning, band powers, Hjorth, spectral edge, aperiodic (1/f) fit, ERP, microstates, spindles/slow waves, asymmetry, epoch rejection, connectivity. ASR and source analysis: planned |
| EDA | Done: tonic/phasic (two methods), SCR detection, event-related SCR, artifact check |
| Respiration | Done: breaths, rate signal, apnoea events, respiration from ECG/PPG |
| Audio / speech | Done: activity, mel spectrogram, MFCC, pitch (YIN, autocorrelation), jitter/shimmer, formants (LPC), spectral features, loudness, spectral-subtraction denoising |
| Heart and lung sounds | Done: Shannon-envelope S1/S2 segmentation (autocorrelation beat period, robust to extra peaks), murmur features, crackles, wheezes, breath cycles |
| fNIRS | Done: optical density, scalp-coupling index, motion correction, MBLL HbO/HbR/HbT (automatic wavelength pairing), short-channel regression, canonical HRF, block average, GLM |
| fMRI / MRI | Done: NIfTI import with ROI parcellation, preprocessing, motion (FD, DVARS, scrubbing), ALFF/fALFF, GLM, seed connectivity, T1/T2* relaxometry fits, k-space ↔ image, slice viewer |
| EOG and tracking | Saccades, fixations, blinks and pupil responses |
| Sleep | Scored hypnograms, EEG spectra and wrist activity estimates. No automatic clinical staging |
| Movement | Gait, tremor, force plate balance and jumps |
| Pressure and impedance | Beat values, waveform, baroreflex, cuff and impedance cardiography estimates |
| Other signals | Glucose range, gastric rhythms, spike detection and sorting; no general chemical sensor calibration |
