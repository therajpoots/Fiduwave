# Validation results

The current Windows workspace run passed 509 tests with no failures. The optional timing benchmark was ignored. Command: `cargo test --offline --locked --workspace --profile fast --no-fail-fast`. This is a software regression check, not clinical validation.

The 10 real-recording tests include eyes open versus closed EEG at Oz, imagined fist movements within one participant, three needle EMG recordings, breathing and pulse against annotations or another sensor, pressures, heart sounds, sleep, oxygen, movement, slow signals and voice. These examples are not an independent cohort. The synthetic and plausibility tests exercise known inputs, unit changes, missing data and inappropriate settings. Sleep regression tests distinguish an EEG spectrum from a sequence of sleep stage codes, even when the codes are listed first.

The tables below document earlier reference experiments and timing runs, not fresh measurements of this build. Reference calculations use SciPy and NumPy for development only. The real-recording sources and changes are documented in `sample-data/README.md`.

## 1. Numerical agreement with SciPy (crate `fiduwave-dsp`)

| Function | Reference | Cases | Max difference | Test |
|---|---|---|---|---|
| Butterworth / Chebyshev I / Chebyshev II design → second-order sections | `scipy.signal.iirfilter(..., output='sos')` | 9 designs (low, high, band-pass, band-stop, orders 1–5, fs 100–1000 Hz) | coefficients ≤ 1e-9 (identical pairing) | `iir_designs_match_scipy_coefficients` |
| `sosfilt`, `sosfiltfilt` (odd padding, `sosfilt_zi`) | `scipy.signal.sosfilt/sosfiltfilt` | 5 filters on a 2000-sample ECG-like signal | ≤ 1e-9 of signal range | `sosfilt_and_sosfiltfilt_match_scipy` |
| IIR notch | `scipy.signal.iirnotch` | 3 | ≤ 1e-12 | `notch_matches_scipy` |
| FIR window design (Hamming, Hann, Blackman, Kaiser) | `scipy.signal.firwin` | 5 | ≤ 1e-12 | `firwin_matches_scipy` |
| Welch PSD (Hann, density/spectrum scaling, constant/linear detrend, zero-padding) and periodogram | `scipy.signal.welch/periodogram` | 4 | ≤ 1e-10 relative | `spectra_match_scipy` |
| Savitzky–Golay (`mode='interp'`), median filter, Gaussian filter | `scipy.signal.savgol_filter/medfilt`, `ndimage.gaussian_filter1d` | 5 | ≤ 1e-9 | `smoothing_matches_scipy` |
| Polyphase resampling (Kaiser β = 5) | `scipy.signal.resample_poly` | 3 ratios (25/36, 2/1, 1/3) | ≤ 1e-10 relative | `resample_poly_matches_scipy` |
| Peak detection (plateaus, height, distance, prominence) | `scipy.signal.find_peaks` | 4 | identical indices, prominences ≤ 1e-12 | `find_peaks_matches_scipy` |
| Monotone cubic interpolation (PCHIP), linear | `scipy.interpolate.PchipInterpolator`, `np.interp` | 1 series, 60 knots | ≤ 1e-9 | `interpolation_matches_scipy` |

## 1b. Numerical agreement for the expansion (inline constants from SciPy 1.x, `dsp-core` unit tests)

| Function | Reference | Max difference |
|---|---|---|
| Elliptic (Cauer) low-pass, order 4, 1 dB / 40 dB → SOS | `scipy.signal.ellip` | ≤ 1e-8 (K(m)/K(1−m) bisection on the degree equation) |
| Bessel low-pass, order 4, phase-normalised → SOS | `scipy.signal.bessel(norm='phase')` | ≤ 1e-9 |
| DPSS tapers (N = 128, NW = 3) | `scipy.signal.windows.dpss` | ≤ 1e-9 (tridiagonal eigenproblem) |
| Parks–McClellan equiripple FIR | `scipy.signal.remez` | ≤ 2e-3 on the coefficients (different exchange stopping rule; same ripple) |
| Chebyshev, Blackman–Harris, Nuttall, flat-top, Tukey, Gaussian, Bohman, Parzen windows | `scipy.signal.windows.*` | ≤ 1e-12 |
| Not-a-knot cubic spline, natural spline, Akima | `scipy.interpolate.CubicSpline/Akima1DInterpolator` | ≤ 1e-9 (banded solver with pivoting, O(n) memory) |
| Normal / t / χ² / F distributions, normal and t quantiles, t-tests, Mann–Whitney, Wilcoxon, ANOVA, Kruskal–Wallis, D'Agostino normality, Holm/FDR | `scipy.stats` | ≤ 1e-9 |
| FastICA (logcosh, symmetric), PCA, Levinson, Jacobi eigen, Householder least squares | `sklearn.FastICA` / NumPy | mixing recovered up to sign and permutation; eigenvalues ≤ 1e-10 |
| Orthonormal periodised DWT (Haar, db2–db4) | perfect reconstruction | ≤ 1e-12 round trip |
| Modulation index (Tort), PLV, coherence, transfer entropy, Granger | analytic synthetic couplings | directions and bands recovered |
| Expression parser, symbolic derivative, Taylor series (exp, sin, ln, …) | closed forms | ≤ 1e-12 on the coefficients |
| Levenberg–Marquardt fits (polynomial, exponential, Gaussian, sine, logistic) | known parameters | recovered to ≤ 1e-6 relative on noiseless data |

## 1c. Synthetic ground truth for the new packs (CLI runs of the shipped templates, `out/testdata`)

| Template | Input | Truth | Result |
|---|---|---|---|
| audio_speech | 16 kHz harmonic voice, f0 = 140 ± 15 Hz vibrato, 1 s on / 0.5 s off | f0 mean 140 Hz; voiced ≈ 0.67 | f0 mean 140.0 Hz, voiced fraction 0.675, 4 activity segments |
| lung_heart_sounds | 4 kHz breath noise bursts at 15/min + S1/S2 clicks at 72 bpm, S1–S2 0.30 s | 15 breaths/min; 72 bpm; systole 0.30 s | 14.96 breaths/min; 72.0 bpm, 24 S1 / 24 S2, systole 0.300 s, diastole 0.533 s |
| respiration | synthetic belt, 15 breaths/min | 15/min | 15.00 breaths/min |
| fnirs_hb | two-wavelength intensity with 1 Hz cardiac pulsation and HRF-like blocks | good coupling | SCI 0.953, HbO/HbR produced with automatic wavelength pairing |
| ecg_full (MIT-BIH 100) | 2273 annotated beats | mean HR ≈ 75.5 bpm | 2273 beats, 98.6% normal, 1.3% premature, QRS 53 ms, mean RR 795 ms |
| eeg_bands | 4-channel pink noise + 10 Hz alpha bursts | alpha dominant | alpha_rel 0.566, PLV connectivity matrix 4 × 4 |
| maths_lab | ECG at 250 Hz | none | spline interpolation to 500 Hz of 75 000 samples in 0.8 s (was a 45 GB dense solve before the banded solver) |

All 29 templates parse, validate and run end-to-end (`all_templates_parse_and_validate`; the CLI runs
above; the seven MATLAB-coverage templates, the figure gallery and the 3-D figure also run on synthetic
data in `matlab_templates_run_end_to_end`, which also checks that the 3-D figure carries a surface,
a filled contour image with its iso-lines and three 3-D axes). A 1-s moving median over an 80 000-sample signal takes 0.13 s (sliding sorted window), down
from 5.5 s.

## 2. HRV definitions (crate `fiduwave-biosignal`)

Time-domain (mean RR, SDNN n−1, RMSSD, pNN50, SDSD, CVNN, mean HR), Poincaré (SD1, SD2) and sample
entropy (m = 2, r = 0.2·SD) agree with the NumPy definitions to ≤ 1e-9 relative; frequency-domain
(PCHIP 4 Hz → mean removal → Welch 120 s → trapezoid VLF/LF/HF, peaks, normalised units) to ≤ 1e-7
(`hrv_matches_numpy_definitions`).

## 3. Ground truth: MIT-BIH Arrhythmia Database (PhysioNet, ODC-BY)

`fiduwave bench --dir sample-data/mitdb` (channel MLII, default Pan–Tompkins settings, 150 ms match
window as in ANSI/AAMI EC57; beats = N L R B A a J S V r F e j n E / f Q):

| Record | Beats | Detected | Se | PPV | F1 | Timing bias | Timing SD | F1 @ 25 ms |
|---|---|---|---|---|---|---|---|---|
| 100 | 2273 | 2273 | 1.0000 | 1.0000 | 1.0000 | 0.2 ms | 1.3 ms | 0.9996 |
| 101 | 1865 | 1868 | 0.9989 | 0.9973 | 0.9981 | 1.5 ms | 1.4 ms | 0.9981 |
| 105 | 2572 | 2618 | 0.9957 | 0.9782 | 0.9869 | 0.8 ms | 8.0 ms | 0.9807 |
| 201 | 1963 | 1912 | 0.9740 | 1.0000 | 0.9868 | −1.0 ms | 2.6 ms | 0.9853 |
| 203 | 2980 | 2934 | 0.9775 | 0.9928 | 0.9851 | −3.0 ms | 18.4 ms | 0.8343 |

The "F1 @ 25 ms" column is the jitter-aware score in the spirit of Porr & Macfarlane (2024, R7):
record 203 (multiform PVCs, heavy noise) loses most of its score to timing jitter, not to missed beats.

Synthetic ECG (McSharry model, 250 Hz, 5 min, noise 0.02 mV): detector Se and PPV > 0.97 at a 50 ms
tolerance; the HRV template recovers the true RMSSD within 10% (`hrv_template_recovers_synthetic_truth`).

## 4. Planted errors (F1): `planted_errors_are_caught`

| Planted mistake | Rule | Severity | Caught |
|---|---|---|---|
| Low-pass cutoff above Nyquist | GEN-001 | Block | yes (run refused before computing) |
| LF/HF on a 60 s recording | ECG-004 | Block | yes |
| Downsampling the raw ECG without anti-aliasing | GEN-002 | Block | yes; the same step after a 40 Hz band-pass is correctly allowed |
| RR interpolation at 0.5 Hz | ECG-016 | Block | yes |
| 10 s Welch window for VLF | GEN-008 | Block | yes |
| 5–15 Hz detection band feeding the average beat | ECG-001 | Block | yes |
| 100 Hz ECG | ECG-009 | Warn | yes |
| PPG intervals labelled HRV | ECG-010 | Warn + relabelled PRV | yes |
| Rat recording with human bands | ECG-011 | Block | yes |
| 30% ectopic beats | ECG-003 / ECG-013 | Block at the HRV step (refused, F9) | yes |
| Override with a reason | none | run proceeds; override on the card and in the methods text | yes |

False alarms: the untouched template on clean synthetic data and on MIT-BIH 100 (5 min) raises
**no Block** and no refusal (6 notes: zero-phase order, band-pass true order, LF/HF caveat, detrending,
SDNN length, entropy settings).

## 5. End-to-end on MIT-BIH 100 (30 min, `fiduwave run hrv_short_term … --robust`)

RMSSD 56.21 ms, SDNN 46.43 ms, pNN50 9.56%, LF 105 ms², HF 735 ms², breathing 0.30 Hz,
kept 100%, 0.35% intervals corrected, 2273 beats. Robustness over 30 one-at-a-time variants:
range 31.1–64.1 ms; the artifact-correction threshold and rule are the most influential settings
(up to 45%); the conclusion "RMSSD > 20 ms" holds in 31 of 31 variants (**stable**).

## 6. Export to code (E2)

`repeat_analysis.py` written by Fiduwave (NumPy + SciPy only) re-run on the same synthetic CSV
reproduces every output of the Rust run to ≤ 3e-13 (RMSSD, SDNN, pNN50, LF, HF, SD1, sample entropy,
corrected %).

## 6b. MATLAB-coverage engine checks (crate `fiduwave-dsp`, unit tests; 178 tests)

Function-level checks of the work added for `docs/MATLAB-COVERAGE.md`, each against a published
constant, a closed-form answer or a SciPy/MATLAB-documented value:

| Area | Check | Result |
|---|---|---|
| Wavelet filters | db2/db4 coefficients vs SciPy `daub`; sym5/sym8 vs the MATLAB tables; CDF 9/7 (`bior4.4`) vs the published taps; coif1–5, dmey orthonormality and the PyWavelets tables (`reference-tests/external`); Fejér–Korovkin fk4–fk22 from the MATLAB R2022b tables (fk4 also equals the waveslim values) | ≤ 1e-9; dmey (an FIR approximation) reconstructs to 2e-2; the published fk8 table is orthonormal only to 2e-9 and is kept as published |
| Perfect reconstruction | `wavedec`/`waverec` for haar, db2/4/9, sym4/7, coif1–5, bior 1.3/2.2/3.5/4.4/5.5/6.8, rbio 2.4/4.4/5.5/6.8, fk4/8/22 × 8 extension modes × odd/even lengths | ≤ 1e-9 (fk: ≤ 1e-7) |
| Chunked CWT | the chunked, parallel overlap-save CWT engine against the direct full-length transform on a 60 000-sample chirp (`chunked_cwt_matches_the_direct_transform`) | < 1e-4 |
| MODWT / SWT / packets | round trips, MRA additivity, energy preservation, best-basis reconstruction | ≤ 1e-9 |
| Denoising | sqtwolog, rigrsure, heursure, minimaxi and Bayes thresholds halve the error on `heavisine` + noise | pass |
| CWT | peak at the tone frequency for Morse/Morlet/bump/Ricker; `icwt` relative error < 1e-3 (Morlet and Morse); band-limited inverse removes the out-of-band tone | pass |
| Centre frequencies | `centfrq`: db2 0.667, db4 0.714, haar 0.996 (MATLAB values) | ≤ 0.01 |
| Wavelet coherence / synchrosqueezing | coherence > 0.9 at a shared 5 Hz tone, < 0.9 away from it; `wsst` concentrates > 90% of the energy within 1 Hz of a 10 Hz tone | pass |
| Measurements | state levels, rise/fall/settling/overshoot on a known pulse train; SNR/THD/SINAD/SFDR on a known three-tone signal; `finddelay` recovers a planted lag; DTW of a stretched copy | exact / ≤ tolerance |
| Filter design & analysis | `buttord`/`cheb1ord`/`cheb2ord`/`ellipord` orders vs SciPy; `yulewalk`/`fir2` responses; `tf2sos`/`sos2tf`/`tf2zpk`/`tf2latc` round trips; minimum/linear/allpass phase flags | pass |
| maxflat, fircls, cfirpm, allpass | `maxflat` IIR with nb = na equals the Butterworth of the same order; the FIR `maxflat` response is monotone with the right −3 dB point; `fircls`/`fircls1` responses stay inside their upper and lower bounds on a dense grid (≤ 5e-4 between grid points); `cfirpm` one-sided (complex) design passes the positive band and stops the negative one; `tf2ca` splits a Butterworth into two allpass sections whose average reproduces the filter (deviation < 1e-6); `iirgrpdelay` flattens a planted group-delay ripple | pass |
| System identification | AR by Burg/Yule–Walker/covariance recovers planted poles; Prony and Steiglitz–McBride recover an impulse response; LPC conversions (`poly2rc`, `rc2poly`, `poly2ac`, `rc2lar`, `rc2is`, Schur) round-trip | ≤ 1e-9 |
| Time–frequency | Wigner–Ville and Fourier synchrosqueezing concentrate a tone; `ifsst` inverts; Hilbert–Huang IMFs; MUSIC/root-MUSIC find two planted sinusoids | pass |
| Multirate | CIC steady state and first null; multistage decimation ÷20 vs the exact tone (< 0.02); Farrow fractional delay of a ramp exact; NCO frequency and phase | pass |
| Statistics | normality tests accept normal and reject uniform samples; categorical, variance and runs tests; two-way ANOVA, Friedman and Tukey HSD on textbook examples; Tukey q (Gauss–Legendre `ptukey`/`qtukey`) vs tables; Cohen d = 1.265 on a known pair; t-test power 0.80 at n = 64, d = 0.5 and the matching sample size 64 (G*Power values); Kendall and partial correlation; `anovan` on a balanced 3 × 2 design with one active factor and the interaction: the correct degrees of freedom (2, 1, 2, error 54), factor A significant (p < 1e-6) and factor B not; `factoran` recovers a planted two-factor loading structure (varimax, communalities > 0.5) and refuses more factors than the Lederman bound allows; `mvnrnd` sample mean matches the request | pass |
| Percentiles, bootstrap, jackknife | selection-based percentiles equal the sorted definition at seven probabilities (NaN ignored); the parallel bootstrap of the mean gives a 95% interval that contains 0 with the expected width; the grouped jackknife of the mean on 20 000 samples is unbiased and its standard error equals sd/sqrt(n) within 20% | ≤ 1e-12 / pass |
| Kernel density | the binned evaluation used above two million sample-point products agrees with the exact Gaussian sum on 60 000 normal samples | < 1e-4 |
| Distributions | MLE fits recover the parameters of generated samples (normal, lognormal, gamma, Weibull, beta, Poisson, …); pdf/cdf/icdf consistency; KS density integrates to 1; bootstrap CI contains the truth | pass |
| Regression & mixed models | OLS vs closed form incl. SE/t/p/CI; ridge/lasso shrinkage; logistic/Poisson IRLS; random-intercept EM recovers the group SD and ICC | pass |
| Clustering & classification | k-medoids/linkage/DBSCAN/GMM recover planted clusters; cophenetic correlation; silhouette and CH/DB indices; k-NN/naive Bayes/LDA/QDA/tree/SVM accuracy on separable data; subject-grouped cross-validation | pass |
| Curve fitting | every library model (exp1/2, gaussN, sinN, power1/2, ratMN, weibull, fourierN, polyN) recovers its generating parameters; robust fits ignore planted outliers; `csaps` matches the cubic spline at p = 1 and the regression line at p = 0 | pass |
| Optimisation & ODEs | Rosenbrock minimum (Nelder–Mead, BFGS, PSO, genetic algorithm within 1e-2); Brent root and minimum; NNLS; simplex LP vs a textbook optimum, a free-variable LP through its dual; penalty `fmincon`; Dormand–Prince on a known ODE | ≤ 1e-6 |
| Matrices | SVD/QR/LU/Cholesky reconstruct; eigenvalues of symmetric and non-symmetric matrices; pinv, rank, cond, null/orth, expm of a rotation generator | ≤ 1e-9 |
| Audio | A-weighting 0 dB at 1 kHz, −19.1 dB at 100 Hz, −2.5 dB at 10 kHz and C-weighting −3 dB at 31.5 Hz (IEC 61672 table); K-weighting +0.69 dB at 1 kHz; BS.1770 integrated loudness of a −20 dBFS 1 kHz sine = −23 LUFS and true peak −20 dBTP; octave-band peak at 1 kHz; gammatone band selection; descriptors and pitch methods on known tones; phase vocoder keeps pitch and changes length | pass |
| Control | second-order system: damping and natural frequency exact, overshoot vs the analytic value, rise/settling times in the expected windows; margins and root locus of a known loop; `c2d` zoh pole = e^(−T/τ), Tustin ↔ `d2c` round trip, step response vs 1 − e^(−t); `minreal` cancels a common factor; Nyquist point of 1/(s+1) at ω = 1 | ≤ 1e-9 / pass |
| Image | Otsu threshold on a bimodal image; Sobel/Canny edges of a step; region labelling and properties; phase correlation recovers a planted shift; CLAHE/histeq ranges | pass |
| Symbolic & numerics | integration rule table vs numeric quadrature; expand/factor round trips; Laplace and z-transform table entries; partial fractions vs SciPy `residue`; `polyscale`/`polystab`; moving statistics with MATLAB endpoint shrinking; Grubbs/GESD outliers | pass |
| Transforms | FFT-based DCT-II/DCT-III against the direct sums for lengths 1 to 256 and their round trip; FFT convolution against the direct sum for 3000 × 2000 points; FFT cross-correlation against the direct sums | ≤ 1e-8 |
| Figures | SVG writer: subplots, legend, ticks, log axes, box plot, pie, quiver and a right-hand axis (`svg_has_subplots_legend_and_ticks`); 3-D: surface quads of a saddle, a helix as a 3-D line, and the marching-squares contour of a bump giving a closed ring of 4 segments (`svg_draws_3d_axes`) | pass |

Block level: `every_matlab_block_runs_with_defaults` runs 155 block/option combinations (every
MATLAB-coverage block, incl. the new wavelet families, CIC/multistage/Farrow/NCO, Bayes denoising,
polyscale/polystab, random draws, the box/pie/quiver/yyaxis plots, maxflat/fircls/cfirpm/allpass
designs, the LTI conversions, factor analysis, anovan, mvnrnd, the genetic algorithm, the fk14
wavelet and the plot3/surface plots) on a synthetic recording and requires status Ok; the help build
test covers every new block, parameter and output.

## 6c. Speed (release build, MIT-BIH 100: 30 min at 360 Hz, 650 000 samples, 16 threads)

`tools/time-templates.ps1` runs every template through the CLI and lists the steps that take more
than a second. Before and after the performance work of 23 December 2026:

| Template | Before | After | What changed |
|---|---|---|---|
| signal_measurements | 1033 s | 1.2 s | change-point search with prefix sums (was quadratic); DTW/EDR decimate to `max_points` |
| statistics_lab | over 6 min (stopped) | 6.2 s | leave-one-out jackknife was quadratic in the sample count: grouped jackknife above 2000 samples; parallel bootstrap; percentiles by selection instead of a sort; binned kernel density; robust regression hoists the leverage and selects the MAD |
| wavelet_toolbox | 33 s | 2.1 s | chunked, parallel overlap-save CWT (8192-sample chunks) instead of one 1 GB full-length transform; `wsst` and coherence on the same grid |
| decomposition | 15.2 s | 4.8 s | EMD stops on MATLAB's relative tolerance instead of a per-sample ratio that never converged (8.0 s to 1.4 s); VMD works on the positive half spectrum, bin-major and chunked across cores (6.9 s to 2.9 s) |
| maths_lab | 4.3 s | 2.6 s | one analytic signal shared by envelope, phase and frequency; autocorrelation through the FFT |
| every other template | ≤ 1.6 s | ≤ 1 s | |

Also made linear or n log n: DCT-II/III (one FFT, Makhoul), convolution and cross-correlation above a
few million operations (FFT), spline evaluation on all cores for long query grids. In the app, the
timeline is drawn from a cached min-max pyramid, and the Welch spectrum, histogram, heat-map colour
limits, report text and decimated figure points are computed once per result instead of every frame;
pipelines run on a worker thread so the window stays responsive while a step runs.

## 6d. The MATLAB language (crate `fiduwave-mlang`, 22 tests, plus pipeline and dsp tests)

`crates/mlang/tests/language.rs` runs scripts and compares the variables they leave behind with
expected values. MATLAB itself was never run, because it is not installed on the build machine: the
expected values were worked out by hand or follow the documented behaviour of MATLAB. "MATLAB" in the
last column means that documented behaviour, not a MATLAB output:

| Test | What is checked | Reference value |
|---|---|---|
| arithmetic and ranges | precedence (`-2^2 = -4`, `2^3^2 = 64`, `2^-1`), ranges with negative steps, `.^` reductions, matrix product | hand-computed |
| matrix literals and strings | transpose vs string rule (`[1 -2]` has two elements, `[1 - 2]` one), `'it''s'`, char codes, char column | MATLAB rules |
| indexing | `end`, growth on assignment, deletion with `[]`, logical masks in column-major order (`a(a > 12)` on `magic(4)` gives `16 14 15 13`), column deletion | MATLAB |
| cells and structs | brace indexing, `cellfun` with and without `UniformOutput`, dynamic fields, `fieldnames`, `rmfield`, `deal` | MATLAB |
| control flow and functions | `for`/`while`/`switch` (cell cases), recursion, multiple outputs, captured variables in anonymous functions, `for` over matrix columns | MATLAB |
| varargs and handles | `nargin`, `varargout`, `feval`, `str2func`, `func2str` text (`@(t)t+1`) | MATLAB |
| errors | `error('id:x', fmt, ...)` caught with `identifier` and `message`, line numbers in errors, index out of range, undefined name, dimension mismatch | MATLAB messages |
| display | `x = 3` prints `     3` (width 6), `[1.5 2.25]` prints with four decimals, `disp(pi)`, `fprintf('%5.2f|%d')`, `num2str(pi, 8)`, `sprintf('%g', 1e-5)`, `mat2str`, `int32(7) / int32(2) = 4`, `true + true = 2` | MATLAB |
| built-in values | `std([2 4 4 4 5 5 7 9]) = 2.1381`, `mod(-7, 3) = 2`, `rem(-7, 3) = -1`, `[1 2; 3 4] \ [5; 6] = [-4; 4.5]`, `polyfit`, `roots`, `trapz`, `interp1`, `kron`, `rank(magic(4)) = 3`, `var(x, 1)` | MATLAB |
| strings and regular expressions | `regexprep`, `regexp` tokens and matches, `strsplit`, `num2str([1 2 3]) = '1  2  3'`, `sprintf('%d,', [1 2 3])`, `dec2bin`, `strfind` | MATLAB |
| signal functions | FFT peak bin, `filtfilt` with `butter(2, 0.2)` attenuating a 5 Hz tone to 0.941 (= 1 / (1 + 0.5^4)), `pwelch` peak at 5 Hz with MATLAB's default segment length and NFFT, `hilbert` envelope, `findpeaks` count, `xcorr` peak, `decimate`/`resample` lengths, `wavedec` bookkeeping | analytic / MATLAB defaults |
| statistics | `prctile` and `quantile` (MATLAB definition), `zscore`, skewness 0.65625 and kurtosis 2.78125 of `[2 4 4 4 5 5 7 9]`, `ttest`, `corrcoef`, `normcdf(0)`, `norminv(0.975)`, `expcdf` | MATLAB |
| plot model | figures, subplots, line specs (`'r--'`, `LineWidth`), `hold on`, titles, labels, legends, `stem`, `imagesc` + `colorbar` + `colormap`, `surf` with `view`, `close all` | MATLAB semantics |
| workspace commands | `clear`, `exist`, `evalc('whos')`, `help`, `is_function`, builtin count above 450 | |
| cancel | a `while true` loop stops with "Operation terminated by user." when the cancel flag is set | |

`crates/mlang/src` unit tests cover the lexer, parser, operators, indexing, formatting and the
regular-expression engine. `pipeline::script_figures` has a conversion test (legend names, colours,
images, box plots from raw samples, pie slices, contours); `matlab_blocks.rs` runs five
`script.matlab` cases (signal, numbers, channels, RR intervals, figures and printed text) and an
end-to-end test that checks the output signal, the `out.*` scalars, the printed text and the
converted figure. `dsp-core` checks `filtfilt_ba` (direct form with steady-state initial conditions,
the MATLAB `filtfilt(b, a, x)` path) against `sosfiltfilt` of the same Butterworth band-pass to
1e-6.

Measured on MIT-BIH 100 (650 000 samples) on 24 December 2026: `docs/examples/ecg_demo.m` (band-pass
`filtfilt`, `findpeaks`, RR statistics, three subplots and a Welch plot) finds 2273 beats, and the
reference annotations hold 2273. All but one agree within 50 ms. RMSSD over every interval is 61.4 ms,
against 63.2 ms from the annotations. The command-line run takes 0.3 s including the figure files.
The first version of this script set its threshold from the largest sample of the recording and found
only 2071 beats (RMSSD 501.1 ms), which was wrong.

## 7. Offline guarantee

`cli/tests/offline_guard.rs` checks the compiled dependency tree (`cargo tree -e normal`) against a
deny list of networking crates (reqwest, hyper, tokio, rustls, …): none present.

## 8. Not yet verified

- Agreement with NeuroKit2 and Kubios on real recordings (fixtures used NumPy definitions; NeuroKit2
  was not installed on the build machine).
- The user study (Phase 4): protocol in `docs/paper/user-study-protocol.md`.
- Rules marked *ToConfirm* in `docs/RULES.md` still need their citation checked against the primary source.
- 24-hour files: a 30-minute MIT-BIH file runs in ≈ 0.4 s (debug build, release faster); longer files
  are loaded fully into memory (streaming, A11, is not implemented).
- The 147 toolbox and pack blocks added in the expansion are verified against SciPy/analytic constants
  at function level and against synthetic ground truth at template level; they have not yet been
  compared with NeuroKit2, MNE, Praat or Kubios on real recordings.
- Python export (E2) covers the core blocks; toolbox and pack blocks appear as parameter comments.
- The MATLAB-coverage blocks are checked against constants, closed forms and SciPy at function level
  (§6b) and for running on synthetic data at block level; they have not been compared number-for-number
  with MATLAB itself (not installed), except where the MATLAB documentation gives the value.
