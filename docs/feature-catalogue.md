# Fiduwave: Biomedical Signal Processing Suite

*Signals you can trust.*

The name joins **fiducial** and **wave**. Fiducial comes from the Latin for trust, and fiducial points are the landmarks marked on a heartbeat (P, Q, R, S, T).

**An offline desktop app, written in Rust, to import, synchronise, clean, analyse and report any biomedical signal, which also tells you when a result should not be trusted.**

Status: feature catalogue for scoping. Nothing here is built yet.
Evidence last checked: 22 December 2026.

(This file is the requirements source given by the project owner. It is kept verbatim. The implementation plan derived from it is in `PLAN.md`; the status of every ID is tracked in `STATUS.md`.)

---

## Fixed decisions

These are settled. Every feature below must respect them.

| # | Decision | What it means |
|---|---|---|
| 1 | **Fully offline** | No account, no telemetry, no cloud, no internet at any point. It installs from a file or USB stick and works with the network unplugged. |
| 2 | **No LLM** | No chatbot and no generated text. Every check, warning and explanation is fixed, reviewed and gives the same output every time. |
| 3 | **Hover help everywhere** | Pointing at any button, block, setting or result explains in plain language what it is and what it is for. See [Hover help](#l-hover-help). |
| 4 | **Written in Rust** | The signal engine, rule engine and interface are all Rust. No Python is needed to run the app. See [Architecture](#11-architecture). |
| 5 | **English only** | The interface and all help texts are in simple English. |

---

## Contents

1. [How to use this file](#1-how-to-use-this-file)
2. [What researchers struggle with](#2-what-researchers-struggle-with)
3. [What existing tools already cover](#3-what-existing-tools-already-cover)
4. [Tier 1: Must have](#4-tier-1-must-have)
5. [Tier 2: Professional grade](#5-tier-2-professional-grade)
6. [Tier 3: Differentiators](#6-tier-3-differentiators)
7. [Tier 4: Billion-dollar platform](#7-tier-4-billion-dollar-platform)
8. [Signal packs](#8-signal-packs)
9. [Validity rule library](#9-validity-rule-library)
10. [Interface concept](#10-interface-concept)
11. [Architecture](#11-architecture)
12. [Proving that it works](#12-proving-that-it-works)
13. [What not to build](#13-what-not-to-build)
14. [Recommended first version](#14-recommended-first-version)
15. [Limits of this evidence](#15-limits-of-this-evidence)
16. [References](#16-references)

---

## 1. How to use this file

Every feature has an ID, so you can say "keep D3, drop F7".

| Column | Meaning |
|---|---|
| **Effort** | S = days, M = weeks, L = months, XL = a team for many months. These are rough estimates, not quotes. |
| **Basis** | R-numbers point to the [references](#16-references). "Judgment" means standard engineering practice or my own proposal, with no paper cited. |
| **Pick** | Empty, for your decision: Yes, No or Later. |

**Tiers**

- **Tier 1:** without these, nobody can use the software.
- **Tier 2:** without these, serious labs will not switch to it.
- **Tier 3:** the reasons to choose it, and the source of a paper.
- **Tier 4:** what a large, well-funded company would add.

---

## 2. What researchers struggle with

Ordered by how directly each problem could be solved by software.

| # | Problem | What the evidence says | Features |
|---|---|---|---|
| P1 | **Results change with processing choices** | Across 128 EEG preprocessing pipelines, 2.6% to 42.4% of decoder predictions flipped, depending on the dataset [R5]. No single pipeline was best across all criteria in a 43-pipeline ERP comparison [R32]. | F1 to F7 |
| P2 | **Tools disagree with each other** | Automated HRV pipelines matched Kubios well for heart rate (r = 0.91 to 0.99) but less well for HRV (r = 0.66 to 0.87) [R6]. RMSSD and SD1, often treated as equivalent, differed by over 10 ms in the worst very short segments [R8]. | E8, E9, F8 |
| P3 | **Published accuracy hides real weakness** | Pan-Tompkins reached 98.9% sensitivity on clean seated ECG but scored 75.3% when beat-timing error was included [R7]. | E9, C13 |
| P4 | **Synchronising devices** | Over 70% of researchers surveyed had difficulty syncing data from different sources, finding errors and combining devices [R1]. A review of 32 stress datasets names sampling rates, device latency and temporal drift as the causes [R10]. | D1 to D10 |
| P5 | **Incompatible file formats** | Sensor software stores data in many different formats, which blocks script sharing [R25]. The BIDS standard also states that EMG makers have no single agreed raw format [R26]. | A1 to A10 |
| P6 | **Artifacts, mainly in wearables** | Few wearable EEG studies address the specific artifacts of dry electrodes and movement, and motion sensors are underused for detecting them [R14]. Real-time EDA artifact handling in wearables has not been validated [R16]. | C1 to C14 |
| P7 | **Cleaning may damage the signal, and few check** | Of 199 single-channel EEG cleaning methods, only 21 were tested for changes to clean input, and 3 for harm to downstream analysis on clean input [R15]. | C11, C12 |
| P8 | **Data leakage in machine learning** | An Alzheimer's EEG model fell from 99.8% to 53.0% accuracy when subjects were properly separated. Only 17 of 63 reviewed papers clearly avoided this leakage [R9]. The same problem recurs in wearable ECG [R11]. | G1 to G4 |
| P9 | **AI models with no uncertainty or explanation** | In 85 ECG deep learning studies, 0% addressed uncertainty and 9.4% explainability [R12]. A separate survey of 55 ECG studies found calibration in 5.5% and robustness testing in 14.5% [R13]. | G5 to G10 |
| P10 | **Hard to learn, poorly documented** | Researchers said tools were hard to learn and lacked clear instructions. Almost all behavioral scientists wanted a graphical interface [R1]. | B1 to B12, I1 to I6, L1 to L8 |
| P11 | **Analysis steps are not recorded** | Existing tools often cannot archive the analysis pathway [R1]. | E1 to E7 |
| P12 | **Incomplete methods reporting** | EMG experts needed a 40-item checklist to fix reporting [R22]. HRV has its own guidelines and checklists [R23, R24]. Wearable ECG papers seldom report resampling, and report normalisation inconsistently [R11]. | E5, E6 |
| P13 | **Human labels disagree** | Sleep-stage agreement was κ = 0.71 across seven centres [R21] and only κ = 0.36 in intensive care patients [R20]. | H1 to H7 |
| P14 | **Missing data handled badly** | FDA officials say sponsors often plan for missing data only at subject level, and that missingness is rarely random [R27]. | C9, C10, J6 |
| P15 | **Validation in the wrong population** | FDA officials named lack of algorithm validation in the target population as the most common deficiency [R27]. | J5, J7 |
| P16 | **Context is lost** | Heart rate rises in both an exam and exercise. Most tools cannot analyse the recording context [R1]. | D8, D9 |
| P17 | **Built for small lab files** | Tools designed for short lab recordings struggle with long ambulatory data [R1]. | A11, A12, K1 |
| P18 | **AI-written code fails silently** | In a biomedical R benchmark, 96.9% of runs that ended in a silent error showed no R error at the last execution [R30]. | F1. This is also why the app has no LLM. |

---

## 3. What existing tools already cover

Read this before claiming novelty.

| Tool | Already does | Gap you could fill |
|---|---|---|
| **BrainFusion** (2025) [R2] | Drag-and-drop workflow for EEG, ECG, EMG and fNIRS. Checks block types and connections. Machine learning. Exports standalone apps. | Offline only. No EDA or respiration support. Its paper describes no checks on scientific parameters and no robustness analysis. |
| **M³-Platform** (2026) [R3] | One interface for EEG, fNIRS and eye tracking, with a user study. | The abstract mentions no ECG, EMG or EDA. |
| **PyNoetic** (2025) [R4] | No-code flowchart for EEG brain-computer interfaces. | EEG only. |
| **EasyBCI Agent** (2026) [R31] | AI agent that plans and runs preprocessing, with quality checks and automatic repair. | Measured only on EEG. No visual editor described and no robustness analysis. |
| **SMART** (2025) [R28] | Guides users in defining alternative pipelines. | Does not process signals. You compute results elsewhere. |
| **Comet** (2026) [R39] | Multiverse analysis with a graphical interface. | Built for brain network neuroscience (fMRI connectivity). |
| **Acan et al. pipeline** (2026) [R17] | No-code synchronisation of two devices. | Needs both devices to record the same signal. |
| **Biobabel** (2026) [R25] | Reads the major biosignal file formats in Python. | A code library with no interface. You could build on it. |
| **SLAM, CardioMark** [R36, R37] | Biosignal and ECG annotation. | Annotation only. |
| **EEGLAB, Brainstorm, MNE, FieldTrip, SPM** [R29] | Mature EEG and MEG analysis. | Focused on brain signals. |
| **NeuroKit2, BioSPPy** | Strong Python functions for ECG, EDA, EMG and more. | Code only. Use them as engines, not rivals. |
| **AcqKnowledge, LabChart, Kubios** | Polished commercial products. | Closed code. |

**The open space:** I did not find one tool that combines scientific validity checks, automatic robustness testing, multi-device synchronisation and full provenance across several signal types. That is an absence in my search, not proof that none exists.

---

## 4. Tier 1: Must have

### A. Import and data handling

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| A1 | Common formats | CSV, TXT, Excel, MAT, EDF/EDF+, BDF, WFDB, HDF5, NumPy, Parquet | M | R25 | |
| A2 | Research formats | BrainVision, EEGLAB SET, FIF, XDF, C3D, NWB, SNIRF | M | Judgment | |
| A3 | Vendor formats | BIOPAC ACQ, LabChart, Empatica, OpenSignals, OpenBCI, Polar, Shimmer, Delsys | L | R1, R25 | |
| A4 | Clinical formats | DICOM waveform, SCP-ECG, HL7 aECG, Philips and GE XML | L | R34 | |
| A5 | Smart import wizard | Guesses columns, sampling rate, units and signal type, then asks the user to confirm | M | Judgment | |
| A6 | Unit handling | Stores V, mV, µV, µS and arbitrary units with the data and converts safely | S | Judgment | |
| A7 | Sampling-rate check | Compares the stated rate with timestamps and detects dropped or duplicated samples | S | R10 | |
| A8 | Raw data protection | Original files are never modified. Checksums detect any change. | S | Judgment | |
| A9 | BIDS import and export | Reads and writes BIDS folders, including the EMG extension | M | R26, R29 | |
| A10 | Metadata editor | Subject, session, electrode position, device, gain, reference, filters already applied | M | R22, R24 | |
| A11 | Large-file streaming | Opens recordings of many hours without loading them fully into memory | L | R1 | |
| A12 | Batch import | Loads a whole study and flags files that do not match the others | M | R1 | |

### B. Viewing and basic editing

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| B1 | Multitrack timeline | Audition-style stacked signals with smooth zoom and pan | L | R1 | |
| B2 | Block editor | Simulink-style graph of processing steps | L | R2, R4 | |
| B3 | Linked views | The timeline and the block graph show the same pipeline and stay in step | L | Judgment | |
| B4 | Before and after overlay | Compares raw and processed signals, and plots what was removed | S | R15 | |
| B5 | Spectrum and spectrogram | Live view for the selected region | M | Judgment | |
| B6 | Non-destructive editing | Unlimited undo. Every step can be switched off. | M | Judgment | |
| B7 | Events and markers | Import, add, edit and search | S | Judgment | |
| B8 | Templates | One-click starting pipelines for common tasks | S | R1 | |
| B9 | Guided and expert modes | Beginners see questions. Experts see every parameter. | M | R1 | |
| B10 | Batch run | Applies one pipeline to all subjects with a progress and error list | M | R1 | |
| B11 | Publication figures | Vector export with journal sizes, fonts and colour-blind safe palettes | M | Judgment | |
| B12 | Offline desktop app | Windows, macOS and Linux. One installer, no internet, no Python, no account | M | R1 | |

### Core processing

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| X1 | IIR filters | Butterworth, Chebyshev I and II, elliptic, Bessel: low, high, band-pass and band-stop | S | Judgment | |
| X2 | FIR filters | Window, least squares and equiripple designs | S | Judgment | |
| X3 | Filter designer | Live magnitude, phase, impulse and step response. Suggests an order from the required attenuation. | M | Judgment | |
| X4 | Mains noise removal | 50/60 Hz notch, comb, adaptive and spectral interpolation | S | Judgment | |
| X5 | Baseline correction | High-pass, polynomial, median, spline, wavelet | S | R11 | |
| X6 | Smoothing | Moving average, median, Savitzky-Golay, Gaussian | S | Judgment | |
| X7 | Resampling | Anti-aliased up and down sampling, irregular to regular grids | S | R11 | |
| X8 | Fourier analysis | FFT, Welch, multitaper, periodogram, autoregressive spectrum | S | Judgment | |
| X9 | Time-frequency | STFT, continuous and discrete wavelets, Hilbert, synchrosqueezing | M | Judgment | |
| X10 | Peak and event detection | General detectors with threshold, prominence and refractory settings | S | Judgment | |
| X11 | Segmentation | Fixed, sliding, event-locked and beat-locked windows | S | Judgment | |
| X12 | Decomposition | PCA, ICA, EMD, EEMD, VMD, NMF | M | Judgment | |
| X13 | Adaptive filters | LMS, NLMS, RLS, Kalman, Wiener | M | Judgment | |
| X14 | Nonlinear measures | Sample, approximate, permutation and multiscale entropy, DFA, Poincaré, Lyapunov, fractal dimension, recurrence | M | Judgment | |
| X15 | Coupling measures | Correlation, coherence, phase locking, transfer entropy, Granger causality | M | R2 | |
| X16 | Basic statistics | Paired and group tests, mixed models, effect sizes, multiple-comparison correction | M | Judgment | |

---

## 5. Tier 2: Professional grade

### C. Signal quality and artifacts

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| C1 | Quality index per window | A score for each signal type, shown as a colour strip on the timeline | M | R11 | |
| C2 | Acceptance rate always shown | Reports how much data was kept beside every quality result, since reviews find this is often missing | S | R11 | |
| C3 | Automatic artifact detection | Motion, electrode pop, clipping, flatline, blink, muscle, mains, baseline jump | L | R14, R16 | |
| C4 | Artifact type labels | Says what the artifact is. Only 2 of 58 reviewed wearable EEG studies addressed category identification. | L | R14 | |
| C5 | Motion-aware cleaning | Uses an accelerometer or gyroscope to find and reduce movement artifacts | M | R14, R16 | |
| C6 | Few-channel cleaning | Methods suited to 1 to 8 channels, where standard ICA is weak | L | R15 | |
| C7 | Cross-signal contamination | Removes ECG from EMG or EEG, EMG from EEG, and respiration from ECG | M | Judgment | |
| C8 | Bad channel handling | Detection, interpolation and rank tracking | M | Judgment | |
| C9 | Missing-data map | Shows when, how much and, if known, why data is missing | M | R27 | |
| C10 | Gap filling with limits | Fills short gaps, refuses long ones and marks filled samples forever | M | R27 | |
| C11 | **Do-no-harm test** | Runs the cleaning step on clean data and measures what it damages | M | R15 | |
| C12 | **Downstream impact test** | Shows how each cleaning step changes the final result, not only the waveform | M | R15 | |
| C13 | Noise stress test | Adds realistic noise at set levels and shows where the method breaks | M | R7 | |
| C14 | Contact and wear detection | Detects a device that is off the body, plus poor contact where impedance or pressure is recorded | M | R38, R40 | |

### D. Synchronisation and context

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| D1 | Shared-clock alignment | Aligns streams with common timestamps or LSL/XDF | M | R35 | |
| D2 | Event alignment | Aligns with trigger pulses, taps, jumps, light flashes or sound | M | R10 | |
| D3 | Heartbeat alignment | Aligns independent cardiac devices through beat intervals. One 2026 method reported timing errors of 0.21 to 0.40 ms in vivo. | M | R19 | |
| D4 | Clock drift correction | Estimates offset and skew over the recording, not only at the start | M | R10, R18 | |
| D5 | Mixed sampling rates | Keeps each stream at its native rate until alignment is needed | M | R10 | |
| D6 | **Sync uncertainty** | Reports the likely timing error, such as ±8 ms, and carries it into later results | L | Proposal, builds on R19 | |
| D7 | **Sync sufficiency check** | Warns if the timing error is too large for the chosen analysis. Pulse transit time needs far tighter timing than hourly averages. | M | Proposal | |
| D8 | Context tracks | Activity, posture, location, medication, temperature, sleep and diary entries on the timeline | M | R1 | |
| D9 | Context-aware analysis | Compares like with like, for example only seated periods | M | R1 | |
| D10 | Video and audio sync | Plays video beside the signals with frame-level alignment | L | R10 | |

### E. Reproducibility and reporting

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| E1 | Full provenance | Every number links back to its raw samples, steps, parameters and software versions | L | R1, R29 | |
| E2 | Export to code | Writes a readable Python script that repeats the analysis outside the app. The app itself does not need Python. | L | R29 | |
| E3 | Import from code | Reads supported Python pipelines back into blocks | XL | Judgment | |
| E4 | Pipeline versioning | Compare, branch and restore pipelines. Exportable to Git. | M | Judgment | |
| E5 | Methods paragraph | Drafts the methods text from what was actually run | M | R11, R22 | |
| E6 | Reporting checklists | Fills CEDE-Check for EMG and HRV checklists, and lists what is missing | M | R22, R23, R24 | |
| E7 | Reproducibility package | One file with pipeline, environment, checksums and results. Raw data is optional. | M | R29 | |
| E8 | Tool comparison mode | Loads results exported from Kubios, NeuroKit2 or another tool and explains differences from ours | L | R6, R8 | |
| E9 | Benchmark centre | Scores every algorithm on public datasets, including timing error and noise | L | R7, R11 | |

### H. Annotation

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| H1 | Fast annotation | Keyboard-driven beats, events, sleep stages and artifacts | M | R36, R37 | |
| H2 | Multi-rater projects | Blinded raters, assignment and progress tracking | M | R20, R21 | |
| H3 | Agreement statistics | Kappa, timing agreement and per-class disagreement | S | R20, R21 | |
| H4 | Adjudication | A senior rater settles disagreements, and the original labels are kept | M | Judgment | |
| H5 | Model-assisted labelling | A small local model proposes labels and the human accepts or corrects them. Not an LLM. | L | Judgment | |
| H6 | Soft labels | Keeps disagreement as information instead of forcing one answer | M | Judgment | |
| H7 | Active learning | Sends the most informative segments to raters first | M | Judgment | |

### I. Learning and support

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| I1 | Learn more panel | Opens from any hover box. Shows the equation, assumptions, a picture and the key paper, all stored in the app. | M | R1 | |
| I2 | Interactive lessons | Aliasing, filter order, ringing, leakage and more, on real signals | M | R1 | |
| I3 | Lab-course mode | Assignments, locked settings, auto-marking and student reports | M | Judgment | |
| I4 | Sample data library | Small public datasets shipped with the installer, where their licences allow, with suggested exercises | S | Judgment | |
| I5 | Synthetic signal generator | ECG, EEG, EMG, PPG and EDA with known ground truth and adjustable noise | M | Judgment | |
| I6 | Accessibility | Keyboard use, screen-reader labels, scalable text and colour-blind safe views | M | Judgment | |

---

## 6. Tier 3: Differentiators

This tier holds your novelty. F1 to F4 are the strongest paper candidates.

### F. Trust engine

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| F1 | **Scientific validity checks** | Every block declares what it needs and what it guarantees. The app blocks or warns when a step breaks a rule. See the [rule library](#9-validity-rule-library). | L | Proposal, motivated by P1 and P18 | |
| F2 | **Automatic robustness test** | Reruns the analysis with other defensible settings and shows the range of results | L | R5, R28, R32 | |
| F3 | **Trust report per result** | One card with the value, range, data quality, acceptance rate, broken rules and sync error | M | Proposal | |
| F4 | **Conclusion stability** | Answers "does my finding survive?" and not only "does the number move?" | L | R5, R33 | |
| F5 | Sensitivity ranking | Shows which setting changes the result most, so the user knows what to justify | M | R5 | |
| F6 | Smart sampling of alternatives | Tests a representative subset when there are too many pipelines to run | L | R41 | |
| F7 | Pre-registration export | Freezes the plan before results are seen and logs later changes | M | R28, R29 | |
| F8 | Implementation difference explainer | Explains why two tools give different values, such as a different RMSSD or SD1 assumption | L | R8 | |
| F9 | Refuse to answer | Returns "not enough valid data" instead of a misleading number | S | Proposal | |
| F10 | Uncertainty propagation | Carries noise, detection and timing error through to the final value | XL | Proposal | |
| F11 | Reviewer mode | A co-author or reviewer opens the package, replays each step and tests alternatives | L | Proposal | |
| F12 | Error replay | Plants a known fault in a copy of the user's data to show whether the pipeline would notice | L | Proposal | |

### G. Trustworthy machine learning

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| G1 | **Leakage guard** | Splits by subject by default and blocks the same person in training and test sets | M | R9, R11 | |
| G2 | Preprocessing leakage check | Finds scaling, feature selection or ICA fitted on test data | M | R9 | |
| G3 | Nested validation | Separates tuning from final testing | M | Judgment | |
| G4 | Identity test | Checks whether the model recognises the person instead of the disease | M | R9 | |
| G5 | Calibration | Checks whether 80% confidence means 80% correct | S | R13 | |
| G6 | Uncertainty and abstention | The model can say "I am not sure" | M | R12, R13 | |
| G7 | Explanations on the waveform | Highlights the signal regions that drove the prediction, with a sanity check | M | R12 | |
| G8 | External validation wizard | Tests on another dataset, device or site and reports the drop | M | R11, R13 | |
| G9 | Subgroup performance | Results by age, sex, skin tone, device and severity where data exists | M | R13, R27 | |
| G10 | Simple baseline first | Always compares a deep model with a classical one. A 2026 review found no architecture consistently best for wearable ECG. | S | R11 | |
| G11 | Local model files | Loads pretrained biosignal models from a file on disk, with their licence, training data and limits. Nothing is downloaded. | L | Judgment | |
| G12 | No-code training | Classical and deep models on extracted features or raw windows | L | R2 | |
| G13 | Class imbalance handling | Correct resampling inside folds, with metrics suited to rare events | S | R12 | |
| G14 | Model card | Records purpose, data, performance and known failures | S | Judgment | |

### L. Hover help

Full design and sample texts are in [section 10](#10-interface-concept).

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| L1 | **Hover help on every control** | Explains what it is and what it is for, in one or two plain sentences | M | R1 | |
| L2 | **Help on results too** | Hovering RMSSD, a plot axis or a warning explains that number, axis or warning | M | R1 | |
| L3 | Live values in the help | Uses the current settings: "This keeps 0.5 to 40 Hz. Your signal is sampled at 250 Hz, so this is allowed." Built from fixed templates. | M | Proposal | |
| L4 | Small picture | Shows a before and after sketch for filters and cleaning steps | M | Proposal | |
| L5 | Three detail levels | Student, researcher and expert wording. Experts can shorten it or turn it off. | M | Judgment | |
| L6 | Works without a mouse | Appears on keyboard focus and on long press for touch screens, and is readable by screen readers | M | Judgment | |
| L7 | Offline help search | Type "remove mains hum" and it finds the right button by keywords. No AI. | S | Judgment | |
| L8 | No control without help | The build fails if any button, setting or output has no help text | S | Proposal | |

---

## 7. Tier 4: Billion-dollar platform

### J. Clinical trials and regulation

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| J1 | Audit trail | Who changed what, when and why, protected against editing | L | Judgment | |
| J2 | Electronic signatures and roles | Designed toward 21 CFR Part 11 and similar rules | L | Judgment | |
| J3 | Validated release | A locked version with test evidence for regulated users | XL | Judgment | |
| J4 | Medical device route | IEC 62304, ISO 14971 and ISO 13485 processes for any clinical module | XL | Judgment | |
| J5 | Digital endpoint builder | Links the health concept, population, algorithm, validation and endpoint | L | R27 | |
| J6 | Missing-data plan | Defines rules at sample, window, day and subject level, with sensitivity analysis | M | R27 | |
| J7 | Population match report | Compares the validation group with the intended patients | M | R27 | |
| J8 | Wear-time dashboard | Compliance and signal-quality summary from files imported from each trial site | L | R27 | |

### K. Scale, sharing and privacy, all offline

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| K1 | Full use of the local machine | Uses every CPU core, and the GPU where it helps. A command-line version runs large batches on a lab server. | L | R1 | |
| K2 | File-based teamwork | Share a project as one file. Compare and merge two people's versions without a server. | L | Judgment | |
| K3 | Send the pipeline, not the data | Another hospital runs your pipeline file on its own machine and returns only summary results | M | R43 | |
| K4 | De-identification | Removes names, dates and hidden identifiers, and warns that ECG and EEG can identify a person | L | R9 | |
| K5 | Encrypted projects | Password-protected project files on the local disk | M | R12 | |
| K6 | Consent tracking | Links each recording to its permitted uses | M | Judgment | |
| K7 | FAIR export folder | Prepares a complete, checked folder that you can upload to a repository yourself. None of 32 reviewed stress datasets explicitly stated FAIR adherence. | M | R10 | |
| K8 | Hospital files | Imports FHIR and HL7 files exported by the hospital. No live connection. | L | R34 | |

### M. Acquisition, real time and hardware

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| M1 | Live recording | From USB, serial and Bluetooth devices. Lab Streaming Layer would be a separate optional module, because it uses the local network. | L | R35 | |
| M2 | Low-cost board support | ESP32, Arduino, ADS1299 and OpenBCI drivers | M | Judgment | |
| M3 | Live quality coaching | "Electrode 3 is loose, press it down" during recording | M | R1, R16 | |
| M4 | Real-time pipelines | Causal processing with measured delay. BrainFusion lists real-time use as a limitation. | XL | R2 | |
| M5 | Offline and real-time comparison | Shows how much accuracy the causal version loses | M | Proposal | |
| M6 | Export to microcontroller | The same Rust filter code runs on supported boards such as ESP32, with a memory estimate | L | Judgment | |
| M7 | Closed-loop output | Triggers stimulation or feedback, for research use only | XL | Judgment | |
| M8 | Device comparison lab | Bland-Altman, concordance and spectral agreement between two devices | M | R17 | |

### N. Ecosystem and business

| ID | Feature | What it does | Effort | Basis | Pick |
|---|---|---|---|---|---|
| N1 | Plugin system | Community blocks installed from a file, run in a sandbox with no network or disk access by default. Must include hover help. | L | R1 | |
| N2 | Validation badges | Shows what each plugin was tested on and how it scored | M | R1 | |
| N3 | Pipeline library | A shipped collection of published pipelines. Others are added by opening a file. | M | R1 | |
| N4 | Command line and Rust library | Everything in the app can also be run from a script | M | R1 | |
| N5 | Python, R and MATLAB exchange | Moves data and results through open files | M | Judgment | |
| N6 | Long-term support | Yearly stable release, migration tools and a promise to open old projects | L | Judgment | |
| N7 | Open core | Free and open for research. Paid for validated releases, support and training. | n/a | Judgment | |
| N8 | Training and certification | Courses for universities and companies | L | Judgment | |

---

## 8. Signal packs

Each pack adds import presets, quality checks, algorithms, templates and rules. Contents are standard practice unless a reference is given.

| Pack | Contents | Priority |
|---|---|---|
| **ECG** | Pan-Tompkins, Hamilton, Elgendi, EngZee, WQRS and wavelet detectors, P-QRS-T delineation, ST and QT with rate correction, ectopic beat handling, 12-lead view, arrhythmia screening for research | First |
| **HRV** | Time, frequency and nonlinear measures, artifact correction with percentage shown, respiration check, ultra-short validity warnings, 24-hour analysis | First |
| **PPG** | Pulse detection, morphology, pulse rate variability labelled separately from HRV, SpO2 where both wavelengths exist, pulse transit time. High-frequency HRV from PPG needs caution during motion [R42]. | Second |
| **EMG** | Envelope, RMS, onset, MVC normalisation, median frequency and fatigue, co-contraction, synergies, ECG removal, high-density decomposition later | Second |
| **EEG** | Referencing, ICA, ASR, epochs and ERP, band power, aperiodic component, microstates, connectivity. Source analysis much later, because it must be written in Rust | Third |
| **EDA** | Tonic and phasic separation with several methods compared, response detection, temperature and motion checks [R16] | Third |
| **Respiration** | Rate, depth, apnoea events, respiration estimated from ECG or PPG | Third |
| **EOG and eye tracking** | Blinks, saccades, fixations, pupil size | Later |
| **Sleep** | Staging, spindles, slow waves, hypnogram, multi-rater scoring | Later |
| **Motion** | Gait events, activity, posture, tremor | Later |
| **Heart and lung sounds** | S1 and S2 segmentation, murmur features, wheeze and crackle detection | Later |
| **Blood pressure and haemodynamics** | Beat detection, baroreflex sensitivity, pulse wave analysis | Later |
| **fNIRS** | Optical density, HbO and HbR, motion correction, short-channel regression | Later |
| **Bioimpedance and ICG** | PEP, LVET, stroke volume estimates, body composition | Later |
| **Wearable chemical sensors** | Glucose, lactate and sweat trends with calibration, drift and lag correction | Later |
| **Intracranial and spikes** | Spike detection and sorting, high-frequency oscillations | Later |

---

## 9. Validity rule library

The core of F1. Each rule has a severity: **Block**, **Warn** or **Note**. Users can override a rule, and the override is recorded in the report.

These are starting rules from general signal-processing knowledge. **Confirm each one against a guideline or primary paper before coding it**, and store that citation with the rule.

### General

| Rule | Severity |
|---|---|
| A filter cutoff must be below half the sampling rate. | Block |
| Downsampling needs an anti-aliasing filter first. | Block |
| Forward-backward filtering squares the magnitude response: the effective order doubles, and the attenuation at the cutoff becomes about 6 dB instead of 3 dB. | Note |
| In many libraries, a band-pass of order N is actually order 2N. Show the true order. | Note |
| High-order or narrow IIR filters should use second-order sections to avoid numerical instability. | Warn |
| Forward-backward filters use future samples, so they cannot run in real time. | Block in live mode |
| Filter continuous data before cutting short epochs, or edge effects contaminate each epoch. | Warn |
| Frequency resolution must be finer than the band being measured. | Block |
| Hilbert phase is meaningful only for a narrow-band signal. | Warn |
| The mains filter must match the country: 50 or 60 Hz. | Warn |
| Entropy values are comparable only with the same length, tolerance and embedding settings. | Warn |
| Filtering before Granger causality can distort the result. | Warn |
| Many tests need multiple-comparison correction. | Warn |

### ECG and HRV

| Rule | Severity |
|---|---|
| A narrow QRS detection filter (about 5 to 15 Hz) must not feed ST, QT or P-wave measurements. | Block |
| A causal 0.5 Hz high-pass can distort the ST segment. | Warn |
| HRV must not be computed as normal sinus variability during atrial fibrillation or frequent ectopic beats. | Block |
| LF power needs at least about 2 minutes, and 5 minutes is the usual standard. | Block below limit |
| ULF needs about 24 hours. | Block |
| SDNN can be compared only between recordings of equal length. | Warn |
| Breathing outside 0.15 to 0.40 Hz makes the standard HF band misleading. | Warn |
| LF/HF should not be presented as a simple sympathetic to parasympathetic balance. | Note |
| A low ECG sampling rate adds beat-timing error, which matters most when HRV is low. | Warn |
| Pulse rate variability from PPG must not be labelled HRV. | Warn |
| Human HRV bands must not be applied directly to animals [R23]. | Block |

### EMG

| Rule | Severity |
|---|---|
| Surface EMG sampled below about 1000 Hz may lose content. | Warn |
| Rectify before low-pass filtering to get an envelope. | Block |
| Comparing amplitude between people or sessions needs normalisation. | Warn |
| A 50/60 Hz notch also removes real EMG energy. | Note |
| Median frequency as a fatigue measure is unreliable in fast dynamic movement without suitable methods. | Warn |
| Trunk and chest EMG should be checked for ECG contamination. | Warn |

### EEG

| Rule | Severity |
|---|---|
| ICA needs enough data for the channel count, and the rank falls after average referencing or interpolation. | Warn |
| Strong high-pass filtering can create false ERP components. | Warn |
| Scalp gamma power may be muscle activity. | Warn |
| Sensor-level connectivity can reflect volume conduction. | Warn |
| Phase-amplitude coupling needs an amplitude filter wide enough to include the modulation sidebands. | Block |

### Machine learning

| Rule | Severity |
|---|---|
| The same subject must not appear in training and test sets when claiming performance on new people [R9]. | Block |
| Scaling, feature selection and oversampling must be fitted inside the training fold. | Block |
| Accuracy alone must not be reported for imbalanced classes. | Warn |
| A model used on a different device or sampling rate needs revalidation. | Warn |

---

## 10. Interface concept

```
+--------------------------------------------------------------------+
|  Project | Import | Sync | Clean | Analyse | Trust | Report         |
+-----------+--------------------------------------------+-----------+
| SIGNALS   |  TIMELINE (Audition style)                 | INSPECTOR |
|  ECG      |  ECG   ~~^~~~^~~~^~~~^~~                   |  Filter   |
|  PPG      |  PPG   ~~/\~~/\~~/\~~/\~                   |  0.5-40Hz |
|  EDA      |  EDA   ____/~~~~\______                    |  Order: 4 |
|  Motion   |  Quality [green][green][red][green]        |  True: 8  |
|           |--------------------------------------------|           |
| CONTEXT   |  BLOCKS (Simulink style)                   | ! 1 rule  |
|  Seated   |  [Import]->[Sync]->[Filter]->[R-peaks]     |   to      |
|  Walking  |                         \->[HRV]->[Report] |   review  |
+-----------+--------------------------------------------+-----------+
|  TRUST: RMSSD 42 ms | range 38 to 51 | kept 91% | stable           |
+--------------------------------------------------------------------+
```

The numbers in this sketch are illustrative.

**Three ways to use the same project**

1. **Student:** picks a goal, answers simple questions, and sees each step explained.
2. **Researcher:** builds with blocks or the timeline, then reviews the trust report.
3. **Expert:** sees every parameter, runs the command line, or exports the pipeline as Python.

### Hover help design

**What each hover box contains**

1. **Name**
2. **What it is**, in one sentence with no jargon
3. **What it is for**, in one sentence
4. **Right now:** what it will do with the current settings and signal
5. **Watch out**, only when there is a real risk
6. **Learn more**, which opens the full offline page

**Behaviour**

- Appears after about half a second, so it does not flicker.
- Never covers the control it describes.
- Can be pinned open while the user works.
- A greyed-out button explains **why** it is unavailable and how to enable it.
- Help levels: Student, Researcher, Expert, Off.

**Writing rules**

- Two short sentences first. Details go in Learn more.
- Explain any technical word the first time it appears.
- Say what it does to the signal, not only its name.
- Every text is checked by a signal-processing expert and by one beginner.

**Sample texts**

| Control | What it is | What it is for | Watch out |
|---|---|---|---|
| **Import** | Opens a recording from your computer. | Start here. Your original file is never changed. | |
| **Low-pass filter** | Keeps slow changes and removes fast ones. | Removing high-frequency noise, such as muscle noise on an ECG. | Set too low, it also flattens sharp peaks. |
| **High-pass filter** | Keeps fast changes and removes slow ones. | Removing slow drift caused by breathing or movement. | Set too high, it changes the ST part of an ECG. |
| **Band-pass filter** | Keeps only the range between two frequencies. | Keeping the part of the signal you care about. | The right range depends on the signal type. |
| **Notch filter** | Removes one narrow frequency. | Removing the hum from mains electricity. | Use 50 Hz in Pakistan and Europe, and 60 Hz in the USA. |
| **Butterworth** | A filter type that treats all kept frequencies evenly. | A safe general choice when you do not want ripples. | |
| **Filter order** | How sharply the filter cuts. | A higher order separates wanted and unwanted frequencies more strictly. | Too high can cause ringing near sharp peaks. |
| **Zero-phase** | Filters forwards, then backwards, so peaks do not shift in time. | Any work where timing matters, such as beat detection. | It doubles the real order and cannot run live. |
| **Fourier transform (FFT)** | Shows which frequencies the signal contains. | Finding rhythms, or finding noise such as mains hum. | It does not show when each frequency happened. |
| **Spectrogram** | Shows how the frequencies change over time. | Signals that change, such as sleep EEG. | Better time detail means worse frequency detail. |
| **Resample** | Changes how many points per second the signal has. | Making two signals match, or making a file smaller. | |
| **Pan-Tompkins** | Finds the heartbeats in an ECG. | Getting heart rate and beat-to-beat times. | Check the marked beats if the recording is noisy. |
| **RMSSD** | How much the time between heartbeats changes from one beat to the next. | A common short-term heart rate variability measure. | One wrongly detected beat can change it a lot. |
| **ICA** | Separates mixed channels into independent sources. | Removing eye blinks from EEG. | Needs several channels and enough data. |
| **Envelope** | A smooth outline of the signal's strength. | Seeing when a muscle is active in EMG. | |
| **Sync** | Lines up recordings from different devices. | Comparing signals that were recorded together. | Check the timing error shown beside it. |
| **Signal quality** | A score for how usable each part of the recording is. | Deciding which parts to keep. | |
| **Robustness test** | Repeats your analysis with other reasonable settings. | Checking that your result does not depend on one choice. | Takes longer on large files. |
| **Export report** | Saves your results, settings and warnings. | Your thesis, paper or lab record. | |

---

## 11. Architecture

All Rust, one installable app, no network.

### Suggested building blocks

Package existence and latest versions were checked on crates.io on 22 December 2026. They have not been tested together. Check every licence before shipping.

| Layer | Suggested choice | Notes |
|---|---|---|
| Interface | `egui` with `eframe` and `wgpu` | Pure Rust, no web browser inside. Built-in hover boxes. Alternative: `slint`. |
| Plots | `egui_plot` first, then custom `wgpu` drawing | Long recordings need custom drawing and downsampled views |
| Block editor | `egui-snarl` | Node graph for the Simulink-style view |
| Arrays and maths | `ndarray`, `nalgebra`, `faer` | |
| Fourier | `rustfft`, `realfft` | Actively maintained |
| Filters | Own crate, compared with `sci-rs` and `biquad` | `sci-rs` mirrors parts of SciPy, but its last release was in November 2024 |
| Biosignal functions | Own crates. Evaluate `cardio-rs` (HRV) and `exg` (EEG) first | Both are young. Validate before trusting them. |
| Parallel work | `rayon` | Uses all CPU cores |
| Files | `csv`, `calamine`, `hdf5-metno`, `zarrs` | EDF packages exist (`edfplus`, `edf-reader`), but plan to write and test your own reader |
| Classical machine learning | `linfa` | |
| Local neural networks | `tract-onnx` | Pure Rust. Runs model files from disk. |
| Statistics | `statrs` plus own mixed models | Mixed models are a real gap to plan for |
| Plugins | `wasmtime` | Sandboxed, installed from a file |
| Integrity and signing | `blake3`, `ed25519-dalek` | Checksums and signed reports |
| PDF reports | `printpdf` | |
| Devices | `serialport`, `btleplug` | |

### Project layout

```
app/              desktop interface, hover help display
cli/              command-line version
crates/
  dsp-core/       filters and transforms, can also run on microcontrollers
  signal-model/   recordings, units, sampling rates, events, gaps
  io/             file readers and writers
  biosignal/      ECG, HRV, EMG, EEG, PPG and EDA algorithms
  sync/           alignment and drift correction
  rules/          validity checks
  robustness/     reruns with alternative settings
  provenance/     history, checksums, export
  help/           all help texts and offline search
help-texts/       all help texts, in English
reference-tests/  expected results made with SciPy, NeuroKit2 and MNE
```

### The main cost of choosing Rust

NeuroKit2, MNE, BioSPPy and SciPy are Python libraries, so the app cannot simply reuse them. The algorithms must be written or validated in Rust.

- **Cost:** more work before the first useful version, especially for EEG, statistics and file formats.
- **Gain:** one fast, installable app, safe handling of long recordings, and the same filter code on a microcontroller.
- **How to stay safe:** use the Python tools **during development only**. Save their outputs as test files, and make every Rust function match them within a stated tolerance.
- **For the paper:** a published table of Rust against reference results is useful evidence.

### Guaranteeing "offline"

- No networking package in the app. An automated check fails the build if one is added.
- Tests run with the network disabled.
- Updates are installed from a signed file that the user downloads separately.
- Help, sample data and models are inside the installer or loaded from disk.

### Example block definition

Rules and help live beside each block, so a block cannot exist without them.

```toml
id = "hrv.frequency_domain"
version = "1.0.0"
citation = "add DOI"

[input]
type = "rr_intervals"
unit = "ms"

[help]
name = "Frequency-domain HRV"
what = "Splits the changes in your heartbeat timing into slow and fast rhythms."
purpose = "Studying how breathing and slower body rhythms affect the heart."
watch_out = "Needs at least about 2 minutes of clean recording."

[[requires]]
rule = "min_duration_s"
value = 120
severity = "block"

[[requires]]
rule = "rhythm"
value = "sinus"
severity = "block"

[[requires]]
rule = "corrected_beats_percent_max"
value = 5            # placeholder: set from a cited guideline
severity = "warn"

[parameters.interpolation_hz]
default = 4
alternatives = [2, 8]
help = "How many evenly spaced points per second are made from your heartbeats."
```

The `alternatives` field is what the robustness test (F2) uses to build other defensible pipelines.

---

## 12. Proving that it works

| Test | Question | Measure |
|---|---|---|
| Numerical agreement | Does the Rust engine match reference tools under matched settings? | Difference from SciPy, NeuroKit2, MNE and Kubios |
| Ground truth | Are the algorithms correct? | Synthetic signals with known answers, and annotated PhysioNet data |
| Planted errors | Do the checks catch real mistakes? | Detection rate and false alarm rate, against plain Python scripts and BrainFusion |
| User study | Do people make fewer invalid analyses? | Novices and experts, with and without checks |
| Usability | Can a beginner finish a task? | Completion, time and System Usability Scale |
| Hover help | Does it help beginners choose correctly? | Correct choices with help on and help off |
| Offline | Does everything work with no network? | Full test run on a disconnected machine |
| Reproducibility | Does an exported project give the same result elsewhere? | Across operating systems and versions |
| Scale | Does it handle long data? | Time and memory for a 24-hour multichannel file |

**Main claim to test:** scientific validity checks reduce the number of invalid analyses without blocking valid ones.

False alarms matter as much as detections. If the tool warns too often, people will ignore it.

---

## 13. What not to build

- **A copy of every algorithm in MATLAB.** In Rust, each one must be written and validated, so add them only when a user needs them.
- **Automatic diagnosis.** It triggers medical device regulation and needs clinical trials.
- **Any LLM, chatbot or cloud service.** Ruled out by the fixed decisions.
- **All 16 signal packs at once.** Each one needs its own expert rules.
- **A single "trust score" from 0 to 100.** It hides the reason. Show the separate facts instead.

---

## 14. Recommended first version

For one developer or a small team, aiming at a paper.

| Phase | Build | Move on when |
|---|---|---|
| **0. Test the idea** | A small Rust command-line tool: Butterworth filter, R-peaks, RMSSD and 20 ECG and HRV rules | Results match SciPy and NeuroKit2, and the rules catch mistakes that matter on two public datasets |
| **1. Core** | A1, A5 to A8, B4, B6, X1 to X8, X10, X11, ECG and HRV packs, E1, E2 | Results agree with reference tools |
| **2. Trust** | F1, F2, F3, F5, F9, C1, C2, E5 | Planted errors are caught with few false alarms |
| **3. Interface** | B1, B2, B3, B8, B9, B10, B12, I1, I5, L1, L2, L3, L6, L8 | Students can finish a task without help |
| **4. Paper** | User study, benchmark, public release | Submission |
| **5. Expand** | D1 to D7, PPG and EMG packs, G1 to G6 | Real users ask for them |

**The smallest set that is still novel:** F1, F2, F3 and E2, on ECG and HRV, with L1 hover help from the first screen.

---

## 15. Limits of this evidence

- Many papers were read as abstracts or as automatic summaries, as marked in the references. Check any number in the original before you publish it.
- Some 2026 sources are preprints or conference papers.
- IEEE Xplore, Scopus and Web of Science were not searched directly.
- "Gap you could fill" reflects what the cited papers describe. The software itself was not installed or tested, and newer versions may have added features.
- Rust packages were checked for existence and latest version, not tested.
- Effort sizes and items marked "Judgment" or "Proposal" are not taken from the literature.
- Regulatory items need advice from a qualified specialist.

---

## 16. References

**How it was read:** Full = full text. Summary = automatic summary of the full text. Abstract = abstract or search excerpt only.

| Ref | Source | Read |
|---|---|---|
| R1 | Dunn et al. 2025. Building an open-source community to enhance autonomic nervous system signal analysis: DBDP-autonomic. *Frontiers in Digital Health*. [10.3389/fdgth.2024.1467424](https://doi.org/10.3389/fdgth.2024.1467424) | Full |
| R2 | Li et al. 2025. BrainFusion: a low-code, reproducible, and deployable software framework. *Advanced Science*. [10.1002/advs.202417408](https://doi.org/10.1002/advs.202417408) | Full |
| R3 | Zhou et al. 2026. M³-Platform: an open-source unified GUI framework for multimodal physiological signal analysis. *Computer Methods and Programs in Biomedicine*. [10.1016/j.cmpb.2026.109720](https://doi.org/10.1016/j.cmpb.2026.109720) | Abstract |
| R4 | Singh et al. 2025. PyNoetic: a modular Python framework for no-code development of EEG brain-computer interfaces. Preprint. [arXiv:2509.00670](https://doi.org/10.48550/arXiv.2509.00670) | Summary |
| R5 | Hou et al. 2026. Same brain, different prediction: how preprocessing choices undermine EEG decoding reliability. Preprint. [arXiv:2605.07212](https://doi.org/10.48550/arXiv.2605.07212) | Summary |
| R6 | Schmaußer et al. 2025. Automated batch processing of diurnal cardiac activity. *Journal of Biological Rhythms*. [10.1177/07487304251348516](https://doi.org/10.1177/07487304251348516) | Abstract |
| R7 | Porr and Macfarlane 2024. A new QRS detector stress test combining temporal jitter and F-score. *PLoS ONE*. [10.1371/journal.pone.0309739](https://doi.org/10.1371/journal.pone.0309739) | Full |
| R8 | Toivonen et al. Discrepancies between implementations of common HRV metrics. *Computing in Cardiology 2026*, accepted paper. [PDF](https://cinc.org/2026/Program/accepted/162.pdf) | Summary |
| R9 | Brookshire et al. 2024. Data leakage in deep learning studies of translational EEG. *Frontiers in Neuroscience*. [10.3389/fnins.2024.1373515](https://doi.org/10.3389/fnins.2024.1373515) | Full |
| R10 | Chatzaki and Tsiknakis 2025. An overview of stress analysis based on physiological signals: systematic review of open datasets. *Sensors*. [10.3390/s25237108](https://doi.org/10.3390/s25237108) | Full, key sections |
| R11 | Puszkarski 2026. Automated analysis of wearable ECG: machine learning methods, preprocessing pipelines, and benchmark datasets. *Physiological Measurement*. [10.1088/1361-6579/ae8b71](https://doi.org/10.1088/1361-6579/ae8b71) | Summary, first part |
| R12 | Bulbul et al. 2026. Deep learning for ECG-based cardiovascular disease diagnosis: a systematic review and meta-analysis. *Artificial Intelligence Review*. [10.1007/s10462-025-11479-1](https://doi.org/10.1007/s10462-025-11479-1) | Abstract |
| R13 | Khan and He 2026. ECG time-series modeling under dataset shift: a structured survey. *IMNS 2026*. [10.1109/imns67862.2026.11655307](https://doi.org/10.1109/imns67862.2026.11655307) | Abstract |
| R14 | Arpaïa et al. 2025. A systematic review of techniques for artifact detection and artifact category identification in EEG from wearable devices. *Sensors*. [10.3390/s25185770](https://doi.org/10.3390/s25185770) | Abstract |
| R15 | Shaikh et al. 2026. Single-channel EEG denoising and artifact removal: a systematic scoping review. *Journal of Neural Engineering*. [10.1088/1741-2552/aeb0ce](https://doi.org/10.1088/1741-2552/aeb0ce) | Abstract |
| R16 | Bari et al. 2026. Electrodermal activity measurements: a review of artifacts. *Physiological Measurement*. [10.1088/1361-6579/ae7bae](https://doi.org/10.1088/1361-6579/ae7bae) | Summary |
| R17 | Acan et al. 2026. Standardized synchronization and validation pipeline for physiological biomarkers across multiple devices. *Behavior Research Methods*. [10.3758/s13428-026-03097-8](https://doi.org/10.3758/s13428-026-03097-8) | Abstract |
| R18 | Fruet et al. 2026. Multimodal data synchronization: a high-level software methodology for heterogeneous devices. *BMC Biomedical Engineering*. [10.1186/s42490-026-00114-x](https://doi.org/10.1186/s42490-026-00114-x) | Abstract |
| R19 | Ben Abdessalem 2026. A software-only framework for synchronization of independently clocked cardiac-linked biomedical sensors. *Measurement Science and Technology*. [10.1088/1361-6501/ae6a09](https://doi.org/10.1088/1361-6501/ae6a09) | Abstract |
| R20 | Reinke et al. 2025. Inter-rater disagreement in manual scoring of intensive care unit sleep data. *BMC Research Notes*. [10.1186/s13104-025-07198-z](https://doi.org/10.1186/s13104-025-07198-z) | Abstract |
| R21 | Nikkonen et al. 2023. Multicentre sleep-stage scoring agreement in the Sleep Revolution project. *Journal of Sleep Research*. [10.1111/jsr.13956](https://doi.org/10.1111/jsr.13956) | Abstract |
| R22 | Besomi et al. 2024. CEDE-Check: checklist for reporting and critically appraising studies using EMG. *Journal of Electromyography and Kinesiology*. [10.1016/j.jelekin.2024.102874](https://doi.org/10.1016/j.jelekin.2024.102874) | Abstract |
| R23 | Kazdağlı and Özel 2026. A reporting checklist for human and animal heart rate variability research. *Pflügers Archiv*. [10.1007/s00424-026-03210-y](https://doi.org/10.1007/s00424-026-03210-y) | Abstract |
| R24 | Quigley et al. 2024. Publication guidelines for human heart rate and heart rate variability studies in psychophysiology, Part 1. *Psychophysiology*. [10.1111/psyp.14604](https://doi.org/10.1111/psyp.14604) | Abstract |
| R25 | van Vugt 2026. Biobabel: a unified interface for reading diverse physiology file formats. *Journal of Open Research Software*. [10.5334/jors.724](https://doi.org/10.5334/jors.724) | Abstract |
| R26 | BIDS specification: electromyography. [Specification page](https://bids-specification.readthedocs.io/en/stable/modality-specific-files/electromyography.html) | Excerpt |
| R27 | Al-Faruque 2026. FDA officials review best practices for validating digitally derived endpoints. *RAPS*, news report. [Article](https://www.raps.org/resource/fda-officials-review-best-practices-for-validating-digitally-derived-endpoints.html) | Summary |
| R28 | Short et al. 2025. The Systematic Multiverse Analysis Registration Tool (SMART) for defining multiverse analyses. *Royal Society Open Science*. [10.1098/rsos.250800](https://doi.org/10.1098/rsos.250800) | Full, key sections |
| R29 | Medani and Cassani 2026. Open-source software and pipelines for generalizable and reproducible EEG analysis: an overview. Preprint. [arXiv:2610.34047](https://arxiv.org/pdf/2610.34047) | Summary |
| R30 | RBioBench: an execution-based benchmark for biomedical R code generation. 2026. Preprint. [arXiv:2612.02482](https://doi.org/10.48550/arXiv.2612.02482) | Excerpt |
| R31 | EasyBCI Agent: towards universal neural data preprocessing for brain-computer interfaces. 2026. Preprint. [arXiv:2607.29007](https://doi.org/10.48550/arXiv.2607.29007) | Summary |
| R32 | Huang et al. 2025. No single best pipeline: multiverse analysis of EEG preprocessing for n-back working memory tasks. *Psychophysiology*. [10.1111/psyp.70197](https://doi.org/10.1111/psyp.70197) | Abstract |
| R33 | Delity et al. 2026. A multiverse approach to heat-evoked skin conductance analysis. *Pain*. [10.1097/j.pain.0000000000003996](https://doi.org/10.1097/j.pain.0000000000003996) | Abstract |
| R34 | Duranteau and Popoff 2026. Data integration and systems interoperability: the prerequisite for artificial intelligence in anesthesiology. *Current Opinion in Anaesthesiology*. [10.1097/aco.0000000000001625](https://doi.org/10.1097/aco.0000000000001625) | Abstract |
| R35 | Yue et al. 2026. Real-time multi-sensor data collection and processing: insights from an expert panel survey (8 experts). *USAARL-TECH-TR-2026-07*. [Report](https://usaarl.health.mil/assets/docs/techReports/2026-07.pdf) | Summary |
| R43 | Ranjbaran et al. 2026. Federated artificial intelligence approaches for wearables and health devices. *Smart Health*. [10.1016/j.smhl.2026.100663](https://doi.org/10.1016/j.smhl.2026.100663) | Abstract |
| R36 | Kraus et al. 2024. SLAM: a thin-client for interoperable annotation and biomedical signal handling. *SoftwareX*. [10.1016/j.softx.2024.101795](https://doi.org/10.1016/j.softx.2024.101795) | Abstract |
| R37 | Abdel-Rahman et al. 2025. CardioMark: an open-source MATLAB toolbox for ECG annotation. *SoftwareX*. [10.1016/j.softx.2025.102423](https://doi.org/10.1016/j.softx.2025.102423) | Abstract |
| R38 | Montañez-Becerra et al. 2026. MyoProBand: a modular multimodal wearable for forearm sEMG and contextual sensing. *Sensors*. [10.3390/s26227184](https://doi.org/10.3390/s26227184) | Abstract |
| R39 | Burkhardt and Gießing 2026. The Comet Toolbox: improving robustness in network neuroscience through multiverse analysis. *Imaging Neuroscience*. [10.1162/IMAG.a.1122](https://doi.org/10.1162/IMAG.a.1122) | Excerpt |
| R40 | Yang et al. 2026. Mechanical contact conditions in wearable reflectance photoplethysmography: scoping review. *JMIR mHealth and uHealth*. [10.2196/99333](https://doi.org/10.2196/99333) | Abstract |
| R41 | Short et al. 2025. Lost in a large EEG multiverse? Comparing sampling approaches for representative pipeline selection. *Journal of Neuroscience Methods*. [10.1016/j.jneumeth.2025.110564](https://doi.org/10.1016/j.jneumeth.2025.110564) | Abstract |
| R42 | Gao et al. 2025. Signal quality assessment and reconstruction of PPG-derived signals for heart rate and variability estimation in in-vehicle applications. *Sensors*. [10.3390/s25247556](https://doi.org/10.3390/s25247556) | Abstract |
