# Fiduwave implementation plan

Derived from `feature-catalogue.md` (the requirements source). This file plans **every phase** of the
recommended first version (section 14 of the catalogue) in enough detail to build from, and then the
expansion beyond it. The current build status of every feature ID is in `STATUS.md`.

Fixed decisions (offline, no LLM, hover help everywhere, Rust, English) apply to every line below.

---

## 0. Ground rules for the whole project

| Rule | How it is enforced |
|---|---|
| Everything lives in `E:\Projects\Fiduwave` | Workspace root; `target/` inside it; sample data inside it. |
| Offline forever | No networking crate in any runtime dependency. `tests/offline_guard.rs` parses `Cargo.lock` and fails if a known network crate (reqwest, hyper, ureq, tokio-net, curl, …) appears. Sample data and help texts are compiled into the binaries (`include_str!`). |
| No LLM, no generated prose | All help, warnings and methods text come from fixed templates in `help-texts/*.toml` and `crates/rules`. Same input, same output. |
| Hover help everywhere | Every block, parameter, output, rule and app control has a help ID. A unit test in `crates/pipeline` fails the build when an ID has no help text (L8). |
| Numeric policy | `f64` everywhere in the engine. Filters run as second-order sections. Every public algorithm is compared with a SciPy fixture (see `reference-tests/`) within a stated tolerance. |
| Raw data protection | Importers open files read-only, compute a BLAKE3 checksum, and nothing in the workspace ever writes to an input path (A8). |
| Design for edits | Pipelines are declarative TOML. Blocks are data (definition + help + rules + alternatives) plus one executor function. Adding a block means adding one file, one help entry and one test. |

---

## 1. Phase 0: Test the idea (command-line proof)

**Goal (catalogue):** a small Rust CLI: Butterworth filter, R-peaks, RMSSD and 20 ECG/HRV rules.
**Exit:** results match SciPy and NeuroKit2 definitions; rules catch mistakes that matter on two public datasets.

### Work items

| # | Item | Detail |
|---|---|---|
| 0.1 | Workspace skeleton | `Cargo.toml` workspace, crates listed in `ARCHITECTURE.md`, shared lints, release profile. |
| 0.2 | `dsp-core` filters | Butterworth analog prototype → bilinear transform → second-order sections (lowpass, highpass, bandpass, bandstop). `sosfilt` (direct form II transposed) and `sosfiltfilt` with SciPy-compatible odd-symmetric padding (`padlen = 3·(sections·2+1)`… exactly: SciPy uses `3 * (2 * len(sos) + 1 - min((sos[:,2]==0).sum(), (sos[:,5]==0).sum()))`) and Gustafsson-free initial conditions via `sosfilt_zi`. Target agreement with SciPy ≤ 1e-6 relative. |
| 0.3 | ECG R-peak detector | Pan–Tompkins (1985): bandpass 5–15 Hz (we use the Butterworth SOS form, zero-phase optional), derivative, squaring, moving-window integration (150 ms), adaptive thresholds with signal/noise peak estimates, 200 ms refractory, 360 ms T-wave discrimination, search-back with RR-average criteria. Peak refinement to the local maximum of the filtered ECG within ±50 ms. |
| 0.4 | RR series and HRV time domain | RR from peaks (ms). `mean_rr`, `sdnn` (sample std, ddof=1, as NeuroKit2/Kubios), `rmssd`, `pnn50`, `mean_hr`. |
| 0.5 | Rule engine (first 20+ rules) | `crates/rules`: `Rule`, `Severity`, `Finding`, `SignalState`; checks listed in `RULES.md`. Evaluated statically from pipeline + input metadata and dynamically from data-derived state (rhythm, corrected beats, duration). |
| 0.6 | CLI | `fiduwave run`, `check`, `import`, `synth`, `bench`. |
| 0.7 | Reference fixtures | `reference-tests/make_fixtures.py` (SciPy only; run during development) → `reference-tests/fixtures/*.json`. Rust tests load them. |
| 0.8 | Public-data check | MIT-BIH records 100, 101, 105, 201, 203 in `sample-data/mitdb` (ODC-BY). Detector sensitivity/PPV against `.atr` beat annotations with a 150 ms match window; rhythm rule tested on AF episodes of 201/203. |

### Acceptance tests (automated)

- `butter_sos` coefficients vs SciPy fixture: max abs diff ≤ 1e-9.
- `sosfiltfilt` output vs SciPy on a 10 s synthetic ECG: max abs diff ≤ 1e-6 of signal range.
- RMSSD/SDNN/pNN50 vs NumPy definitions: ≤ 1e-9 relative.
- MIT-BIH 100: Se ≥ 99%, PPV ≥ 99%; record 203 (noisy): Se ≥ 90%, reported, not asserted tightly.
- Rules: planted-error suite (cutoff ≥ Nyquist, downsample without anti-alias, LF on 60 s, HRV on AF segment, PPG labelled HRV, 5–15 Hz band feeding morphology) each produce the expected finding; a correct 5-min pipeline on record 100 produces **no Block** and at most the "LF/HF is not balance" Note.

---

## 2. Phase 1: Core

**Features:** A1, A5–A8, B4, B6, X1–X8, X10, X11, ECG and HRV packs, E1, E2.
**Exit:** results agree with reference tools.

### Work items

| # | Feature | Detail |
|---|---|---|
| 1.1 | A1 formats | CSV/TXT (delimiter sniffing, header detection, time column detection), WFDB (header + formats 212, 16, 24, 32, 80; `.atr` annotation reader), EDF/EDF+ (header, per-signal gain/physical range, record-wise reading, EDF+ TAL annotations), JSON (Fiduwave native). Excel/MAT/HDF5/NumPy/Parquet are planned behind the same `Importer` trait; `.npy` is small and included. |
| 1.2 | A5 smart import | `guess_fs` from timestamp column (median Δt, drift, jitter), `guess_signal_type` from column names and spectral shape (dominant band, QRS energy ratio), `guess_unit` from names. Returns a `Guess` with confidence and the reason, for the user to confirm. |
| 1.3 | A6 units | `Unit` enum with SI scaling; `convert` only between compatible dimensions; arbitrary units never silently converted. |
| 1.4 | A7 sampling-rate check | Compare declared `fs` with timestamps: mismatch > 1%, dropped samples (Δt > 1.5/fs), duplicates (Δt < 0.5/fs), monotonicity. Produces `Gap` entries. |
| 1.5 | A8 raw protection | BLAKE3 checksum stored in `Recording.source`; re-check on run; importers never write. |
| 1.6 | B4 before/after | Executor keeps every intermediate signal; app overlays raw vs processed and plots the difference. |
| 1.7 | B6 non-destructive | Pipeline is data; every step has `enabled`; app keeps an undo stack of pipeline snapshots. |
| 1.8 | X1 IIR | Butterworth, Chebyshev I, Chebyshev II (analog prototypes → bilinear → SOS). Elliptic and Bessel: planned (elliptic needs Jacobi elliptic functions; Bessel needs polynomial root finding). |
| 1.9 | X2 FIR | Window design (Hamming, Hann, Blackman, Kaiser with β from attenuation), `firwin`-compatible; least-squares and Parks–McClellan planned. |
| 1.10 | X3 filter designer | Frequency response (`sosfreqz`), group delay, impulse/step response; order suggestion from `buttord` formula. |
| 1.11 | X4 mains | IIR notch biquad (SciPy `iirnotch` form) at 50/60 Hz with Q; comb (harmonics) by cascading; adaptive/spectral interpolation planned. Data-driven mains frequency estimate for the rule library. |
| 1.12 | X5 baseline | High-pass, polynomial (least squares, Vandermonde + QR-free normal equations with centring), moving-median; spline and wavelet planned. |
| 1.13 | X6 smoothing | Moving average, moving median, Savitzky–Golay (least-squares convolution kernel), Gaussian. |
| 1.14 | X7 resampling | Rational resampling: anti-alias FIR (Kaiser) + polyphase-free upfirdn (upsample by zero insertion, FIR, decimate); irregular-to-regular grid by linear/cubic interpolation. |
| 1.15 | X8 Fourier | FFT via `rustfft`; periodogram; Welch (Hann, 50% overlap, density scaling as SciPy); multitaper and AR planned. |
| 1.16 | X10 peaks | General `find_peaks` with height, prominence (SciPy algorithm), distance/refractory. |
| 1.17 | X11 segmentation | Fixed, sliding, event-locked, beat-locked windows → `Vec<Segment>`. |
| 1.18 | ECG pack | Pan–Tompkins, Hamilton (planned next), beat template averaging, ECG SQI (per-window), ECG-derived respiration (R-amplitude modulation). |
| 1.19 | HRV pack | RR cleaning (Malik 20% rule, Kubios-style threshold 0.25·local median, options interpolate/remove), time domain, frequency domain (cubic interpolation at 4 Hz, Welch, VLF/LF/HF/ULF, absolute, normalised, peak frequencies), nonlinear (SD1, SD2, SD1/SD2, sample entropy m=2, r=0.2·SD). |
| 1.20 | E1 provenance | `RunRecord` JSON: software version, timestamp, OS, source file + checksum, pipeline hash, each step with resolved parameters, findings, overrides, every output with the step that produced it. |
| 1.21 | E2 export to Python | Generates a standalone script (NumPy + SciPy only) reproducing the pipeline, including a pure-Python Pan–Tompkins and the HRV formulas, with the parameters inlined and the expected Fiduwave values as comments for self-check. |

### Acceptance tests

- Each X-feature has a SciPy fixture test (`butter`, `cheby1`, `cheby2`, `firwin`, `iirnotch`, `welch`, `periodogram`, `savgol_filter`, `medfilt`, `resample_poly`, `find_peaks` prominence).
- WFDB reader reproduces first samples of MIT-BIH 100 (known values: MLII starts 995, 995, 995, 995, 995, 995, …; raw ADC units) and annotation count (2274 beats in record 100 incl. all beat types).
- EDF reader round-trip test on a file written by our own writer plus header parse of a hand-built file.
- HRV results on record 100 (5-minute window) compared with the NeuroKit2-definition fixture computed in Python from the same R-peaks: ≤ 1e-6.

---

## 3. Phase 2: Trust

**Features:** F1, F2, F3, F5, F9, C1, C2, E5.
**Exit:** planted errors are caught with few false alarms.

| # | Feature | Detail |
|---|---|---|
| 2.1 | F1 validity checks | Block contract: `requires` (rules with thresholds) and `guarantees` (state changes). Engine propagates `SignalState` through the pipeline, evaluating each rule twice: static (before running) and dynamic (after each step, with data-derived facts). Blocks stop execution unless an `[[override]]` with a reason exists; overrides go into the record and the trust card. |
| 2.2 | F2 robustness | Every parameter can carry `alternatives`. Variant set = one-at-a-time changes (default) or full factorial capped at `max_variants` with deterministic seeded sampling (F6). Variants run in parallel (`rayon`). Result: per-output min/median/max, per-variant table. |
| 2.3 | F3 trust card | For each named output: value, unit, robustness range, number of variants, acceptance rate (kept %), quality summary, findings (blocks/warns/notes), overrides, sync error (if any), and the final verdict `Stable / Unstable / Refused`. Markdown + JSON. |
| 2.4 | F5 sensitivity ranking | For each parameter: max |Δ output| across its alternatives, in output units and as % of baseline; sorted. |
| 2.5 | F9 refuse | Thresholds in block contracts (e.g. kept % < 20%, fewer than 30 RR intervals, AF-suspected rhythm) produce `Refused` with the reason instead of a number. |
| 2.6 | C1 quality index | ECG SQI per window (default 5 s): combines flatline detection, clipping, kurtosis (QRS-like peakedness), spectral power ratio in 5–40 Hz vs total, baseline wander power, and amplitude outliers → 0–1 score with a label (`good / fair / poor / missing`). Per-window strip drawn on the timeline. |
| 2.7 | C2 acceptance rate | Every result carries `kept_percent` = valid windows after SQI threshold and RR cleaning. Shown in the trust bar and the card. |
| 2.8 | E5 methods paragraph | Deterministic template per block, filled with the resolved parameters and the record facts; citations drawn from the block definition. |
| 2.9 | F4 conclusion stability | `Conclusion` = threshold or direction statement on an output (e.g. `rmssd > 30 ms`); stability = fraction of variants where it holds; verdict text fixed. |
| 2.10 | Planted-error suite | `crates/rules/tests/planted_errors.rs`: each planted mistake must be caught; the correct pipelines must not raise Blocks (false-alarm check). |

---

## 4. Phase 3: Interface

**Features:** B1, B2, B3, B8, B9, B10, B12, I1, I5, L1, L2, L3, L6, L8.
**Exit:** students can finish a task without help (user study in Phase 4; here: the task is executable end-to-end in the app).

| # | Feature | Detail |
|---|---|---|
| 3.1 | B12 desktop app | `eframe` (glow backend, no wgpu needed), single executable, no network. |
| 3.2 | B1 timeline | Stacked tracks per channel (raw and processed), shared x-axis, zoom/pan (egui_plot), min/max downsampling per pixel column so 24 h at 360 Hz stays interactive, R-peak markers, quality strip, event markers. |
| 3.3 | B2 block editor | Pipeline shown as a chain of blocks with branches; add/remove/enable/disable/reorder; select to edit in the inspector. (Custom painter, no third-party node-graph crate, to avoid version lock-in.) |
| 3.4 | B3 linked views | Selecting a block highlights its output track; the timeline shows the chosen step's output; both read the same `Pipeline` struct. |
| 3.5 | B8 templates | Shipped TOML pipelines: *Short-term HRV from ECG*, *Clean ECG only*, *EMG envelope*, *PPG pulse rate variability*. |
| 3.6 | B9 guided/expert | Guided mode shows the template questions (signal type, duration, goal) and hides advanced parameters; expert mode shows every parameter and the raw TOML. |
| 3.7 | B10 batch run | Folder → every supported file → same pipeline → table of results with per-file errors; also `fiduwave batch` on the CLI. |
| 3.8 | I1 learn more | Panel in the inspector showing the long-form help (equation, assumptions, citation) for the hovered/selected item. |
| 3.9 | I5 synthetic generator | ECG (McSharry dynamical model with HR, HRV and noise controls, plus simpler Gaussian-template generator), EMG (bandlimited noise bursts), PPG (double-Gaussian pulses), EDA (tonic + SCR bursts), with ground-truth events saved beside the signal. |
| 3.10 | L1–L3 hover help | Every widget passes through `help_ui(id, live_values)` which renders Name / What / For / Right now / Watch out / Learn more from the registry; "Right now" is filled from fixed templates with the current parameter values and signal facts. |
| 3.11 | L5 levels | Student / Researcher / Expert / Off wording selector. |
| 3.12 | L6 keyboard | Help also appears for the focused widget (keyboard navigation) in the help panel; all widgets have accessibility labels (egui AccessKit). |
| 3.13 | L7 search | Keyword search over help registry; result jumps to the block or control. |
| 3.14 | L8 build check | Test enumerates block IDs, parameter IDs, output IDs, rule IDs and app control IDs and fails when any has no help entry. |

---

## 5. Phase 4: Paper

**Deliverables:** user study protocol, benchmark centre, public release package. Study execution requires people and ethics approval; the software side is prepared here.

| # | Item | Detail |
|---|---|---|
| 4.1 | E9 benchmark centre (ECG) | `fiduwave bench mitdb --dir …` reports per record Se, PPV, F1, mean/SD timing error and the jitter-aware score of Porr & Macfarlane (R7: F-score with a tight ±N ms tolerance, we report tolerances 150 ms and 25 ms). Output as Markdown + JSON for the paper table. |
| 4.2 | Planted-error benchmark | A corpus of wrong pipelines (`reference-tests/planted/*.toml`) with the expected findings; CLI reports detection and false-alarm rates. |
| 4.3 | User study protocol | `docs/paper/user-study-protocol.md`: tasks, conditions (checks on/off), measures (invalid analyses, completion, time, SUS), sample size reasoning. |
| 4.4 | Reproducibility | Run record + exported Python + SciPy fixture tables give the "Rust vs reference" table. |
| 4.5 | Release | `cargo build --release` artefacts, `docs/USER-GUIDE.md`, licence file, third-party licence list (`cargo about` or manual). |

---

## 6. Phase 5: Expand

**Features:** D1–D7, PPG and EMG packs, G1–G6.

| # | Feature | Detail |
|---|---|---|
| 5.1 | D1 shared-clock | Offset from absolute timestamps; XDF/LSL reader planned behind the importer trait. |
| 5.2 | D2 event alignment | Match paired event lists (triggers in both devices); least-squares fit `t_b = a + b·t_a` → offset `a`, skew `b`. |
| 5.3 | D3 heartbeat alignment | Cross-correlation of resampled RR tachograms (R19-style) over a lag search → coarse offset; refine with beat-pair matching; drift via piecewise windows. |
| 5.4 | D4 drift | Linear (and piecewise-linear) clock model; residual RMS is the uncertainty. |
| 5.5 | D5 mixed rates | Streams keep native `fs`; alignment produces a time map, resampling only when a block needs a common grid. |
| 5.6 | D6 sync uncertainty | `SyncResult { offset_s, skew_ppm, residual_rms_s, n_pairs }` stored on the recording and carried into the trust card. |
| 5.7 | D7 sufficiency | Table of required timing precision per analysis class (pulse transit time 2 ms, event-related averages 10 ms, HRV windows 1 s, hourly averages 60 s) → Warn/Block. |
| 5.8 | PPG pack | Pulse detection (Elgendi-style: bandpass 0.5–8 Hz, squared, moving averages), pulse rate variability labelled PRV, SpO₂ and PTT planned. |
| 5.9 | EMG pack | Envelope (rectify + lowpass), RMS windows, onset detection (threshold on envelope, min duration), median frequency; MVC normalisation and ECG removal planned. |
| 5.10 | G1–G6 ML | `crates/ml`: subject-grouped split with leakage guard, k-fold grouped CV, in-fold standardisation, logistic-regression baseline, metrics (accuracy, balanced accuracy, F1, AUROC), calibration (ECE, reliability bins), abstention by confidence threshold, identity test (train subject-ID classifier; high accuracy = identity risk). |

---

### Phase 5b: Breadth expansion (done 22 December 2026, on the user's request for "20× more")

| # | Area | What was built |
|---|---|---|
| 5b.1 | Engine (`dsp-core`) | elliptic/Bessel IIR, `firls`/`remez`/`kaiserord`, 13 windows, DCT, cepstrum, Hilbert, group delay, z-plane roots, orthonormal DWT, CWT, STFT/ISTFT, multitaper (DPSS), Burg/Yule–Walker, Lomb–Scargle, coherence/CSD, PLV/PLI/PAC/MI/TE/Granger, LMS/NLMS/RLS/Wiener/Kalman, EMD/EEMD/VMD/NMF/PCA/FastICA, entropies/DFA/Lyapunov/fractal/recurrence, statistics (tests, effect sizes, agreement, corrections), linear algebra (banded and dense solvers, eigen, least squares), expression parser with symbolic differentiation and Taylor series, Levenberg–Marquardt curve fitting, 10 interpolators, LOWESS/EWMA/Hampel, mel/MFCC/pitch/formants/LPC/spectral subtraction |
| 5b.2 | Packs (`biosignal`) | ECG (Hamilton, Elgendi, heart-rate signal, RHR, recovery, intervals, beat classes, arrhythmia screen), HRV (geometric, extended nonlinear, MSE, time-varying, long-term, Lomb, RSA), EEG, EDA, respiration, PPG morphology/SpO2/PAT, EMG features/fatigue/MVC/co-contraction/ECG removal/synergies, audio, lung sounds, phonocardiogram, fNIRS, fMRI/MRI |
| 5b.3 | Formats (`io`) | WAV, NIfTI-1/2 (+ parcellation, previews), BrainVision, MAT v5, Excel, raw binary; complex NPY |
| 5b.4 | Blocks and rules (`pipeline`, `rules`) | 147 new blocks (178 total, 24 categories), second-input/channel/text/path parameter kinds, `Multi`/`Matrix`/`Filter` values, filter designs carried beside filtered signals, 15 new rules (63 total, all implemented) |
| 5b.5 | Help | ~800 new entries (blocks, shared parameter and output texts with fallback resolution, rules, windows); the L8 build test still covers every id |
| 5b.6 | App | egui_tiles docked workspace (tabs, splits, drag, proportional resize) with floating mode; Heat map, Pole–zero, Frequency response, Poincaré, Histogram, Curve, Values & text windows; searchable 24-category library; options dialog for all parameter kinds; multi-track timeline; `--tab/--show/--floating` start flags |
| 5b.7 | Templates | 15 new templates (20 total), each run end-to-end on sample or synthetic data (`VALIDATION.md` §1c) |

### Phase 5c: Figures (done 22 December 2026, on the user's request for "sub plots and plots and colors")

MATLAB-style figure blocks (`plot.*`), the `Figure`/`PlotAxes`/`PlotSeries` value model, the Figures
window (egui_plot) and a self-contained SVG writer with journal sizes; PNG export via viewport capture.

### Phase 5d: MATLAB coverage (done 22 December 2026, on the user's request that "not even 10% of MATLAB" was covered)

A 501-function inventory of the MATLAB toolboxes a biomedical lab uses (Signal Processing, Wavelet,
Statistics and Machine Learning, Curve Fitting, DSP System / Audio, Control System, Image Processing
for MRI slices, Symbolic Math, Optimization, numerics, graphics) was written down in
`tools/matlab_coverage_rows.json` and worked through wave by wave; `docs/MATLAB-COVERAGE.md` is
regenerated from it.

| # | Area | What was built |
|---|---|---|
| 5d.1 | Engine (`dsp-core`) | `measure` (levels, transitions, spectral purity, change points, CUSUM, finddelay/DTW/EDR, envelopes, ridges), `sysid` (AR by four methods, Prony, Steiglitz–McBride, invfreqz/invfreqs, LPC conversions, intfilt, pulse shaping), `filtana` (every conversion, lattice, residues, norms, phase tests, fftfilt/cconv/deconv), `tfa` (czt, Goertzel, cepstra, Wigner–Ville, Fourier synchrosqueezing, HHT, MUSIC/eigenvector, 2-D FFT/conv/xcorr), `waveforms` (pulses, VCO/NCO, coloured noise, modulation, decimate/interp/upfirdn/CIC/multistage/Farrow), `wavelet` rewritten (every MATLAB discrete family incl. coif1–5, bior/rbio 1.1–6.8, dmey; 8 extension modes; MODWT/SWT/packets/best basis; CWT Morse/Morlet/bump/Ricker with inverse; coherence; wavelet synchrosqueezing; denoising rules incl. Bayes; 2-D), `matrix`, `distributions`, `hypothesis`, `regression`, `cluster`, `optim`, `numerics`, `fit` rewritten (library models, robust, bounds, intervals), `interp::csaps`, `audio` (ERB/bark/gammatone/GTCC, descriptors, pitch methods, A/C/K weighting, BS.1770, octave bands, phase vocoder), `control`, `image`, `symbolic` |
| 5d.2 | Blocks (`pipeline`) | 84 new blocks (262 total, 29 categories: + Measurements, Wavelets, Control systems, Image) incl. box/pie/quiver plots and a right-hand y axis; `math.curve_fit` upgraded |
| 5d.3 | Help | ~570 new entries (`blocks-matlab`, `params-matlab`, `outputs-matlab`); L8 test green |
| 5d.4 | Tests | 166 engine unit tests (function-level constants, closed forms, SciPy/PyWavelets tables), `every_matlab_block_runs_with_defaults` (131 block/option cases), 8 new templates run end-to-end; 258 tests in the workspace |
| 5d.5 | Templates | signal measurements, wavelet toolbox tour, statistics lab, control systems, audio toolbox, filter toolbox, figure gallery (28 total) |

Coverage after 5d: 488 of 501 inventoried functions as blocks or options (97%), 6 partial (engine-only
LPC conversions `is2rc`/`lar2rc`/`schurrc`, `mvnrnd`, N-way ANOVA beyond two factors, genetic
algorithm), 7 out of scope (3-D plots, `maxflat`, `fircls`, `cfirpm`, Fejér–Korovkin wavelets, allpass
design, factor analysis).

### Phase 5e: full MATLAB inventory and performance (done 23 December 2026, on the user's request "add full MATLAB and it lacks optimization, it lags a lot")

| # | Area | What was built |
|---|---|---|
| 5e.1 | Engine (`dsp-core`) | `firdesign` (maxflat FIR by Herrmann and generalised Butterworth IIR by Selesnick and Burrus, `fircls`/`fircls1` by least squares with inequality constraints solved through the dual and NNLS, `cfirpm` by Lawson's iteratively reweighted least squares, allpass sections, `tf2ca`, `iirgrpdelay`), `multivariate` (`factoran` by EM maximum likelihood with varimax and regression scores, `anovan` type III with interactions), `optim::genetic_algorithm` and a free-variable LP, Fejér–Korovkin wavelets fk4 to fk22 from the MATLAB tables, `cwt_engine` (chunked, parallel overlap-save CWT with `cwt_grid`, `wsst_grid`, `wcoherence_grid`) |
| 5e.2 | Blocks (`pipeline`) | 7 new blocks (269 total): `filter.allpass`, `sysid.convert`, `stats.factor_analysis`, `stats.anovan`, `generator.mvnrnd`, `plot.plot3`, `plot.surface`; new methods on `filter.design_more` (maxflat, fircls, cfirpm) and `math.optimize` (ga); `Line3` series, `View3D`, surfaces and marching-squares contours in the figure model with both renderers (window and SVG) |
| 5e.3 | Performance | engine: change points with prefix sums (was quadratic), grouped jackknife and parallel bootstrap, selection-based percentiles, binned kernel density, FFT DCT/convolution/correlation, EMD relative-tolerance stop rule, VMD bin-major chunked sweep, parallel EMD envelopes and spline evaluation, DTW/EDR decimation, one analytic signal per Hilbert node, hoisted leverage in robust regression. App: `cache.rs` (min-max pyramid timeline, spectrum, histogram), heat-map limits cache, report cache, figure point and right-axis caches keyed by a result generation; no per-frame channel clones. Measured on MIT-BIH 100: signal measurements 1033 s to 1.2 s, statistics lab over 6 min to 6 s, wavelet toolbox 33 s to 2.1 s, decomposition 15 s to 4.8 s |
| 5e.4 | Help, tests, docs | help entries for every new block, parameter and output (1 720+ entries); `tools/time-templates.ps1`; 12 new engine tests and the 3-D figure checks (270 tests in the workspace); every em dash removed from the project's texts and code on the user's instruction; `MATLAB-COVERAGE.md` regenerated: 501 of 501 |
| 5e.5 | Templates | `figure_3d` (surf, contourf, plot3 over time, plot3 trajectory), 29 total |

Coverage after 5e: 501 of 501 inventoried functions (100%). Known differences from MATLAB are
stated in `STATUS.md` (cfirpm by Lawson IRLS, automatic fircls transition, orthographic 3-D).

Still out of scope (and honestly labelled in `STATUS.md`): ASR, EEG source analysis,
HDF5/SNIRF/XDF/Parquet/vendor/clinical formats, annotation (H), Tier 4, NeuroKit2/MNE/Kubios/MATLAB
comparisons on real data, and Python export of the toolbox blocks beyond parameter comments.

### Phase 6: the MATLAB way of working (planned and built 23 December 2026, on the user's "it is still not close to MATLAB"): **Done**

Coverage of functions was not the gap; the way of working was. MATLAB is a command window with a
language, a workspace of variables, a script editor and plots driven from code. Phase 6 adds exactly
that, in Rust, offline, with the same engine behind every function.

| # | Area | What is built |
|---|---|---|
| 6.1 | `crates/mlang`: language | Lexer (transpose vs string, whitespace rules inside `[ ]` and `{ }`, `...` continuation, `%` and `%{ %}` comments, imaginary literals, command syntax `hold on`), parser (full expression precedence, matrices, cells, `end` in indices, `@` handles and anonymous functions, `[a, b] = f(x)`, `if/elseif/else`, `for`, `while`, `switch/case/otherwise`, `try/catch`, `break/continue/return`, `function` definitions with `varargin/varargout/nargin/nargout`), tree-walking interpreter with MATLAB semantics: column-major matrices, complex numbers, logical arrays, implicit expansion, linear and subscript indexing, growth on assignment, deletion with `[]`, logical masks, cells with `{}` and comma-separated lists, structs with dynamic fields, function handles with captured variables, `error`/`MException` with identifiers, `format short/long`, MATLAB-style display of every value |
| 6.2 | `crates/mlang`: library | 796 built-in functions grouped as MATLAB does: array construction and shape, elementwise mathematics (real and complex), reductions and cumulative functions, sort/find/unique/set functions, linear algebra (`\`, `/`, inv, det, eig, svd, qr, lu, chol, pinv, rank, norm, expm), strings (sprintf/fprintf with the MATLAB format cycle, num2str, strsplit, strjoin, strrep, regexprep with a small regular-expression engine, upper/lower, contains, mat2str), cells and structs (cellfun, arrayfun, cell2mat, num2cell, fieldnames, isfield, struct), signal processing from `dsp-core` (fft/ifft/fftshift, pwelch, periodogram, spectrogram, stft, hilbert, butter/cheby1/cheby2/ellip/fir1/firls/firpm, filter/filtfilt/sosfilt, freqz/grpdelay/impz, tf2sos and friends, decimate/resample/interp1/spline/pchip, xcorr/xcov/conv, findpeaks, detrend, medfilt1, sgolayfilt, windows, wavedec/waverec/cwt/wdenoise, emd/vmd, pca, bandpower/meanfreq/medfreq/snr/thd/sinad, envelope, chirp/square/sawtooth/sinc), statistics (mean/median/mode/std/var/prctile/quantile/skewness/kurtosis/corrcoef/cov/zscore/normalize/movmean family, ttest/ttest2/ranksum/signrank/anova1/kruskalwallis, normpdf/normcdf/norminv and the other distributions, ksdensity, bootstrp, kmeans, polyfit/polyval/roots/fzero/fminsearch/integral/ode45), plotting (figure, subplot, plot, plot3, scatter, stem, stairs, bar, histogram, area, semilogx/semilogy/loglog, errorbar, polarplot, surf, mesh, contour, contourf, imagesc, pcolor, colorbar, colormap, title/xlabel/ylabel/zlabel/legend/grid/axis/xlim/ylim/hold/text/xline/yline/view/sgtitle/yyaxis/boxplot/pie/quiver/compass, saveas/exportgraphics), files (load/save `.mat`, readmatrix/writematrix, csvread/csvwrite, audioread/audiowrite, edfread, importdata), environment (clc, clear, who, whos, help, lookfor, tic/toc, disp, input-free, exist, class, isa, eval, feval, deal, warning, error, assert, rand/randn/randi/rng) |
| 6.3 | Bridge | Every built-in has a one-line help text and signature; `help name` and `lookfor word` print them. Channels of the open recording appear as variables (`MLII`, `V5`, `x`, `t`, `fs`, `rec`); pipeline results appear as `results.<step>` structs; the `script.matlab` block (family "MATLAB script", 270th block) runs code on its input (`x`, `fs`, `t`, `rec`, or `rr`, `peaks`, `f`/`pxx`) and returns `y` as a signal, channels, matrix or numbers (plus the fields of `out`); figures made from code are converted by `pipeline::script_figures` into the Figures window and export as SVG; a 120 s time limit stops runaway loops inside pipelines |
| 6.4 | App | three new dockable windows and a Script workspace: Command window (prompt, Enter runs, Shift+Enter adds a line, history with the arrows, coloured errors with line numbers, Stop, Clear, Reload variables), Workspace (variables with value preview, size and class; click to print), Script editor (syntax colours, New/Open/Save/Save as, Run or F9 on the selection, To pipeline node); scripts run on a worker thread with a cancel flag so the interface never freezes; `--script FILE --run-script` at start-up |
| 6.5 | CLI | `fiduwave script file.m [recording] --out DIR` runs a script without the window and writes its figures |
| 6.6 | Tests and docs | 22 language and library tests in `crates/mlang` (grammar, indexing, cells and structs, control flow, functions and handles, errors, MATLAB display layouts, built-in values, plot model, cancel), script figure conversion test, five `script.matlab` block cases plus an end-to-end block test, `filtfilt_ba` agreement test; user guide chapter "The command window"; `MATLAB-COVERAGE.md` language section |

### Phase 7: a professional interface (planned and built 23 December 2026, on the user's "the UI is really bad"): **Done**

| # | Area | What is built |
|---|---|---|
| 7.1 | Theme | `app/src/theme.rs`: dark and light palettes with consistent surfaces, borders, accent and semantic colours; system fonts read from the local font folder (Segoe UI, Segoe UI Semibold, Consolas and the Segoe MDL2 icon font on Windows, egui's own fonts as fallbacks everywhere); text styles for body, small, heading, title, button and monospace; spacing, corner radius, shadows and widget padding set once for both themes |
| 7.2 | Chrome | `app/src/chrome.rs`: a menu bar (File, Edit, View, Pipeline, Scripting, Help, with shortcuts and recent files) and one icon toolbar replace the three stacked rows of text buttons; the workspace switcher is a segmented control at the right of the menu bar; icons only on narrow windows; a status bar with the trust verdict as a coloured pill, run time, the latest message, busy indicators and the block/function counts; an About box |
| 7.3 | Start screen | shown until a recording is open: open a file, make a test signal, open the command window, try a template on a matching test signal (one click runs it), recent files (kept in the local app-data folder) and the sample data shipped beside the program |
| 7.4 | Panes | icons in tab titles and themed tab bars; the node library as compact rows (colour strip, name, one-line description) under collapsible category headers with counts; the Signals pane as a channel table with colour dots and a context grid; the node editor with rounded shadowed nodes, category colour strips, status badges, port rings, shadowed wires, selected-wire highlight, a dot grid, an icon toolbar (add, options, enable, remove, arrange, fit) and a zoom readout; the timeline with a Fit button and channel summary; inspector and options dialog with section headers, a category strip and icon buttons; multi-line code editor for script parameters; the new controls have hover help except the menu items, the workspace and mode buttons, the Run, Reset and Remove buttons of the options dialog and Close in the About window (the L8 test only checks the ids on its list) |
| 7.5 | Checks | screenshots in `out/` (`ui_*.png`) of every workspace in the dark theme, and of Start, Analyse and Script in the light theme; the help build test extended to the new controls; `cargo test --workspace` 295 tests green |

## 7. Beyond the first version (Tier 2–4 remainder)

Order chosen by dependency and by how many problems in catalogue section 2 each item solves.

1. **Formats**: Excel (`calamine`), MAT v5/v7.3 (own reader; v7.3 needs HDF5), HDF5 (`hdf5-metno`), Parquet, BrainVision, XDF, BIDS (A2, A3, A9). Each importer: read-only, checksum, smart-import guess, test file.
2. **Quality & artifacts** (C3–C8, C11–C14): artifact labels per window with explicit detectors (clipping, flatline, electrode pop, motion via accelerometer), do-no-harm test (run cleaning on clean synthetic data and report the change in downstream outputs), noise stress test (noise bank: baseline wander, muscle, electrode motion at set SNRs).
3. **Reporting** (E4, E6, E7, E8): pipeline diff/branch, HRV and CEDE checklists, zipped reproducibility package, tool comparison (import Kubios/NeuroKit2 exports and explain definitional differences from a fixed table: F8).
4. **Annotation** (H1–H7): keyboard annotation, rater projects, kappa.
5. **Learning** (I2, I3, I4, I6).
6. **Trust extras** (F7, F10–F12): pre-registration freeze (hash of pipeline + timestamp), uncertainty propagation (Monte-Carlo over detection jitter), reviewer mode, error replay.
7. **Tier 4**: audit trail, signatures, validated release, plugins via `wasmtime`, acquisition via `serialport`/`btleplug`, microcontroller export of `dsp-core` (it is `no_std`-ready by design: no allocation in the SOS filter kernel).

---

## 8. Risks and mitigations

| Risk | Mitigation |
|---|---|
| Numerical mismatch with SciPy at the edges (filtfilt padding, prominence) | Reproduce SciPy's exact algorithms; fixtures with several parameter sets. |
| GUI compile time and GPU issues | `glow` backend; the engine and CLI never depend on the GUI. |
| Rule false alarms | Every rule has a false-alarm test on a correct pipeline; severities start conservative (Warn) unless a guideline supports Block. |
| Citation placeholders | Each rule stores `citation_status: Confirmed | ToConfirm`; the app shows "to confirm" rules with a marker; `RULES.md` lists what must be checked. |
| Scope | Blocks are added only with help + rules + test; packs beyond ECG/HRV ship minimal and marked. |

---

## 9. Build order actually followed

1. Docs (this plan, architecture, rules, status).
2. `signal-model`, `dsp-core` (+ fixtures), `io` (CSV, WFDB, EDF, JSON, NPY).
3. `biosignal` (ECG, HRV, SQI, EDR, PPG, EMG, synthetic).
4. `help` + help texts; `rules`; `pipeline` (blocks, executor, Python export, methods text, templates).
5. `robustness`, `provenance`, `sync`, `ml`.
6. `cli`, then `app`.
7. Tests, benchmark on MIT-BIH, `VALIDATION.md`, `STATUS.md`.

## Phase 8: MIT licence, repairs, tutorials and website (28 December 2026)

Goal: every capability is shown working in a short video made from the real program, the same
tutorials play live inside the app, and a website brings them together with a full reference.

| Step | Item | Content |
|---|---|---|
| 8.1 | Licence | `LICENSE` (MIT), MIT in every manifest, the licence and the third-party notices in the About window, `THIRD-PARTY-NOTICES.md` generated from the dependency tree, a test that fails when a dependency has a licence outside the allowed list |
| 8.2 | Repairs | everything under "Known problems" in `STATUS.md`: `tf2sos`, `zp2sos`, `grpdelay`, `cceps`, `barh`, colour maps, colour bar, hover help on every control, clipped texts, readable nodes |
| 8.3 | Headless app | the app crate becomes a library plus a small program; a `Stage` runs the real interface without a window, feeds it real mouse and keyboard events and returns what it would draw; file dialogs take scripted answers |
| 8.4 | Tutorial format | `tutorials/*.tour`: plain text with a title, a set-up and steps (`say`, `click`, `drag`, `type`, `zoom`, `wait run`, ...); parsed by `crates/tour`; a wrong target stops the tour with an error |
| 8.5 | Recorder | `recorder/`: a software rasteriser for the app's meshes, a camera that zooms into the active part, captions, a visible pointer; writes GIF files directly and MP4 through the H.264 encoder of a local Chrome or Edge |
| 8.6 | Test signals | new generators with known truth: EEG, respiration, speech vowels, heart sounds, lung sounds, fNIRS, fMRI, movement; shipped as `sample-data/synthetic` |
| 8.7 | Tutorials | one per capability: start, workspace, import, cleaning, every signal pack, every toolbox, the MATLAB language, trust, sync, reports, command line |
| 8.8 | Block clips | a short clip for every one of the processing blocks, generated from the block's own definition |
| 8.9 | In the app | Help > Tutorials: a searchable list; "Show me" plays a tutorial live in the real interface and then gives the user's work back |
| 8.10 | Website | `website/`: static pages without external requests: start page, tutorials with video, steps and GIF, block reference, function reference with executed examples, rules, command line, licence; built by `site/` from the program's own registry |
| 8.11 | Checks | every tutorial runs in `cargo test` without a window; every control is hovered and must show help; every function example is executed; every link of the website is checked |

Rules for this phase: videos show the real program, never a mock-up; synthetic recordings are named
as synthetic; waiting time that is cut from a video is marked in the video; nothing is published
online without the owner's decision.

## Phase 9: Multiple signals and a portable preview

1. Fit templates to available sensors, prefer relevant channels and explain omitted branches. Keep explicit selections intact.
2. Exercise brain, nerve, muscle, motion, pressure, breathing, sleep and metabolic workflows using model signals and licensed recordings. Check unit conversions and mixed stage/EEG recordings.
3. Check the interactive lessons and render the homepage, tutorial and block media. Verify that each clip has a poster, captions and usable duration.
4. Build the desktop and CLI offline. Include licences and sample attribution in the portable archive. Verify archive integrity, smoke-test the CLI and check the static site before distribution.
5. Before any clinical or performance claim, review outstanding citations and use independent cohorts and reference software. Clinical validation, user studies and full MATLAB interoperability are not release claims.
