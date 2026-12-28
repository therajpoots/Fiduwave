# Validity rule library (F1)

Every rule has an ID, a severity, the condition the engine checks, the block(s) it applies to, and a
citation status. **`ToConfirm` rules must be checked against a guideline or primary paper before a
release that claims literature support**; the engine still runs them because they encode standard
signal-processing practice. The app shows the status beside each finding.

Severities: **Block** stops the run unless overridden with a recorded reason. **Warn** lets the run
continue and appears on the trust card. **Note** is information attached to the result.

Status column: *Implemented* = the engine evaluates it today and a test covers it. All 103 rules of this
build are implemented (the `rules` test asserts the count); `fiduwave rules` prints the live list.

## General

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| GEN-001 | Filter cutoff below half the sampling rate | Block | any cutoff ≥ fs/2 | Implemented | Nyquist–Shannon; ToConfirm wording |
| GEN-002 | Anti-aliasing before downsampling | Block | resample target < fs and `anti_alias = false` and facts.band.high > target/2 | Implemented | Nyquist; ToConfirm |
| GEN-003 | Zero-phase doubles the order; ≈6 dB at cutoff | Note | zero_phase = true on an IIR filter | Implemented | SciPy `sosfiltfilt` docs; ToConfirm |
| GEN-004 | Band-pass of order N is 2N | Note | bandpass/bandstop block | Implemented | SciPy `butter` docs; ToConfirm |
| GEN-005 | High-order or narrow IIR needs second-order sections | Warn | order > 8 or relative bandwidth < 1% (exported code must keep SOS) | Implemented | ToConfirm |
| GEN-006 | Zero-phase filters cannot run live | Block (live mode) | zero_phase and ctx.live | Implemented (no live mode yet) | none |
| GEN-007 | Filter before epoching | Warn | filter block on facts.epoched = true | Implemented | ToConfirm (Widmann 2015 for EEG) |
| GEN-008 | Frequency resolution finer than the measured band | Block | Welch Δf = fs_interp/nperseg > narrowest band width requested | Implemented | ToConfirm |
| GEN-009 | Hilbert phase needs a narrow band | Warn | `transform.hilbert` phase/frequency output on an input whose band is wider than about one octave (or unfiltered) | Implemented | ToConfirm (Boashash 1992) |
| GEN-010 | Mains filter must match the country | Warn | notch_hz differs from metadata.mains_hz, or from the estimated mains peak in the raw spectrum | Implemented | none |
| GEN-011 | Entropy values comparable only with equal settings | Note | nonlinear block: settings recorded; Warn in batch when lengths differ > 10% | Implemented (Note) | ToConfirm |
| GEN-012 | Filtering before Granger causality | Warn | `coupling.granger` on a band-limited input | Implemented | ToConfirm (Barnett & Seth 2011) |
| GEN-013 | Multiple comparisons | Warn | `stats.compare` with n_comparisons > 1 and no correction; any significant ANOVA | Implemented | Benjamini & Hochberg 1995 |
| GEN-014 | Spectral resolution coarser than the band | Block | band-power blocks: window resolution > narrowest requested band | Implemented | ToConfirm |
| GEN-015 | Interpolating above the original rate adds no information | Note | `math.interpolate` with target_fs > fs | Implemented | Nyquist–Shannon |
| GEN-016 | Expression produced non-finite values | Block | expression / generator outputs NaN or ±∞ (dynamic) | Implemented | none |
| GEN-017 | Taylor polynomial used outside its radius of convergence | Warn | `math.taylor`: plotted half-range > ratio-test radius estimate | Implemented | Taylor's theorem |
| GEN-018 | IIR filter is unstable | Block | `zdomain.transfer_function` / designs with a pole outside the unit circle | Implemented | Oppenheim & Schafer |
| GEN-019 | Second input must share the sampling rate | Block | any two-input block whose inputs differ in fs | Implemented | none |

## ECG and HRV

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| ECG-001 | Narrow QRS filter must not feed morphology (ST/QT/P) | Block | facts.band within [≥4, ≤20] Hz feeding `ecg.template_beat` or any block with `needs_morphology` | Implemented | ToConfirm (AHA 2007 diagnostic bandwidth 0.05–150 Hz) |
| ECG-002 | Causal 0.5 Hz high-pass distorts ST | Warn | ECG, high-pass ≥ 0.5 Hz, zero_phase = false | Implemented | ToConfirm (AHA 2007) |
| ECG-003 | No HRV during AF or frequent ectopy | Block | rhythm events contain AF in the window, or ectopic fraction > 20%, or RR irregularity index indicates AF | Implemented | Task Force 1996; ToConfirm thresholds |
| ECG-004 | LF needs ≥ 2 min, 5 min standard | Block < 120 s, Warn < 300 s | RR duration | Implemented | Task Force 1996; ToConfirm |
| ECG-005 | ULF needs ≈ 24 h | Block | ULF requested and duration < 20 h | Implemented | Task Force 1996 |
| ECG-006 | SDNN comparable only for equal lengths | Warn | batch: durations differ > 10%; single run: Note | Implemented | Task Force 1996 |
| ECG-007 | Breathing outside 0.15–0.40 Hz | Warn | respiration channel or ECG-derived respiration peak outside band | Implemented | ToConfirm |
| ECG-008 | LF/HF is not sympathovagal balance | Note | LF/HF output present | Implemented | Billman 2013; ToConfirm |
| ECG-009 | Low sampling rate adds timing error | Warn | fs < 250 Hz (strong wording < 125 Hz) | Implemented | Task Force 1996 |
| ECG-010 | PRV from PPG is not HRV | Warn | signal_type = PPG feeding HRV; outputs renamed PRV | Implemented | ToConfirm |
| ECG-011 | Human bands not for animals | Block | metadata.species ≠ Human with default bands | Implemented | R23 |
| ECG-012 | Implausible RR intervals | Warn | any RR < 300 ms or > 2000 ms before cleaning | Implemented | ToConfirm |
| ECG-013 | Corrected beats limit | Warn > 5%, Block > 20% | corrected_pct | Implemented | placeholder from catalogue; ToConfirm |
| ECG-014 | Detector input already narrow-band | Note | ecg.rpeaks input band narrower than 5–15 Hz | Implemented | none |
| ECG-015 | Ultra-short recording | Warn < 60 s, Block < 10 intervals | RR duration / count | Implemented | ToConfirm (Shaffer 2017) |
| ECG-016 | RR interpolation rate must exceed 2 × HF upper edge | Block | interpolation_hz < 2 × hf_high | Implemented | Nyquist |
| ECG-017 | Detector refractory period | Warn | refractory_ms < 200 or > 400 | Implemented | Pan–Tompkins 1985 |
| ECG-018 | Acceptance rate | Warn < 50%, Block (refuse) < 20% | kept_pct from SQI + cleaning | Implemented | Proposal (F9) |
| ECG-019 | Arbitrary units with amplitude outputs | Note | unit = Au and an amplitude output | Implemented | none |
| ECG-020 | RR series detrended before spectrum | Note | frequency-domain block | Implemented | none |

## EMG

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| EMG-001 | Surface EMG below 1000 Hz | Warn | signal_type = EMG and fs < 1000 | Implemented | ToConfirm (SENIAM) |
| EMG-002 | Rectify before low-pass envelope | Block | low-pass < 20 Hz on non-rectified EMG feeding `emg.rms`/`emg.onset` | Implemented | ToConfirm |
| EMG-003 | Amplitude comparison needs normalisation | Warn | batch of EMG amplitude outputs without `emg.normalise` | Implemented (Note single run) | R22 |
| EMG-004 | Notch removes EMG energy | Note | notch on EMG | Implemented | none |
| EMG-005 | Median frequency unreliable in dynamic movement | Warn | `emg.median_frequency` / `emg.fatigue` when the context activity is dynamic (walking, running, cycling…) | Implemented | ToConfirm (Bonato et al. 2001) |
| EMG-006 | Trunk EMG: check ECG contamination | Warn | electrode_site contains trunk/chest/abdomen/back | Implemented | ToConfirm |

## EEG

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| EEG-001 | ICA needs enough data for the channel count; rank falls after average reference/interpolation | Warn | `decomp.ica*`: samples < 20·k²; average re-reference followed by ICA with k = channel count | Implemented | ToConfirm (Onton & Makeig 2006) |
| EEG-002 | Strong high-pass can create false ERP components | Warn | `eeg.erp` on an input high-passed above 0.3 Hz | Implemented | ToConfirm (Tanner, Morgan-Short & Luck 2015) |
| EEG-003 | Scalp gamma may be muscle | Warn | band-power blocks on EEG reporting gamma / high gamma | Implemented | ToConfirm (Whitham et al. 2007) |
| EEG-004 | Sensor-level connectivity can be volume conduction | Warn | coherence / phase sync / connectivity on EEG | Implemented | ToConfirm (Nolte et al. 2004; Stam et al. 2007) |
| EEG-005 | PAC amplitude filter must include modulation sidebands | Block | `coupling.pac`: amplitude band width < 2 × highest phase frequency | Implemented | ToConfirm (Aru et al. 2015) |
| EEG-006 | EEG sampled below 2.5 × the highest band | Warn | band powers requested up to high_hz with fs < 2.5·high_hz | Implemented | Nyquist–Shannon |

## Audio, lung and heart sounds

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| AUD-001 | Audio analysis needs an audio sampling rate | Block | speech/lung/heart-sound blocks with fs below the method's minimum (e.g. 4 kHz for lung sounds, 8 kHz for speech) | Implemented | ToConfirm (Sovijärvi et al. 2000, CORSA) |
| AUD-002 | Pitch range must fit the frame length | Warn | `audio.pitch`: frame < 2 / f_min | Implemented | ToConfirm (de Cheveigné & Kawahara 2002) |

## fNIRS

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| NIR-001 | MBLL needs two different wavelengths and a plausible DPF | Block | wavelengths on the same side of 805 nm or closer than 40 nm; DPF outside 3–9 | Implemented | ToConfirm (Scholkmann & Wolf 2013) |
| NIR-002 | Poor scalp coupling | Warn | `fnirs.sci` result below 0.75 (dynamic) | Implemented | ToConfirm (Pollonini et al. 2014) |

## fMRI

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| MRI-001 | BOLD band-pass must be below half the volume rate | Block | `fmri.preprocess` / `fmri.alff`: high_hz ≥ 1 / (2·TR) | Implemented | Nyquist–Shannon |
| MRI-002 | Too few volumes for a stable connectivity estimate | Warn | `fmri.seed_connectivity` with fewer than 150 volumes | Implemented | ToConfirm (Birn et al. 2013) |

## Respiration and EDA

| ID | Rule | Severity | Condition checked | Status | Citation |
|---|---|---|---|---|---|
| RSP-001 | Breathing rate outside the detector's band | Warn | estimated breathing rate outside 3–60 breaths/min (dynamic) | Implemented | none |
| EDA-001 | EDA sampled too slowly for SCR shape | Warn | EDA blocks with fs < 4 Hz | Implemented | ToConfirm (Boucsein 2012) |

## EEG and nerve cells, second part

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| EEG-007 | A map from few electrodes is mostly guessed | Warn | Between the electrodes of a map the colours are calculated. With fewer than 16 electrodes most of the picture is. Watches `eeg.topography`. | Implemented | Perrin et al. 1989 (ToConfirm) |
| EEG-008 | The time of rest must be longer than the wavelets | Warn | A wavelet of a low frequency is long. When the time before the event is shorter, the answer leaks into the rest it is compared with. Watches `eeg.rhythms`. | Implemented | Roach & Mathalon 2008 (ToConfirm) |
| EEG-009 | Component windows are fixed before the analysis | Note | Whoever looks for a peak in the averaged response and then measures it there will always find one. Watches `eeg.components`. | Implemented | Luck & Gaspelin 2017 (ToConfirm) |
| EEG-010 | Classification no better than guessing | Warn | With few trials, guessing alone reaches much more than 50% now and then. Watches `bci.motor_imagery`. | Implemented | Combrisson & Jerbi 2015 (ToConfirm) |
| SPK-001 | Spikes need fast sampling | Block | A spike lasts about a millisecond. Slow recordings, such as field potentials, do not contain it. Watches `spikes.detect`. | Implemented | common practice |
| SPK-002 | Spikes closer than a cell can recover | Warn | After a spike a cell is silent for 2 ms or more. Shorter intervals show that the group holds several cells. Watches `spikes.sort, spikes.train`. | Implemented | Hill, Mehta & Kleinfeld 2011 (ToConfirm) |
| SPK-003 | A filtered spike looks like a ripple | Note | A band-pass filter answers to every sharp edge with a short oscillation. Watches `ieeg.ripples`. | Implemented | Bénar et al. 2010 (ToConfirm) |
| SPK-004 | Fast oscillations need fast sampling | Warn | To show waves of 500 Hz well, a recording needs about four samples for each of them. Watches `ieeg.ripples`. | Implemented | Staba et al. 2002 (ToConfirm) |

## Eyes

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| EYE-001 | Saccades need fast sampling | Block | A small saccade lasts 30 ms. Slow trackers see it as one jump and cannot tell its speed. Watches `eye.saccades`. | Implemented | Inchingolo & Spanio 1985 (ToConfirm) |
| EYE-002 | Electrodes give volts, not degrees | Note | How many microvolts belong to one degree differs from person to person and with the light. Watches `eye.saccades on EOG`. | Implemented | common practice |
| EYE-003 | A high-pass filter distorts the gaze | Warn | It pulls the signal back to zero while the eye looks to the side, so every fixation becomes a slope. Watches `eye.saccades`. | Implemented | common practice |
| EYE-004 | Too few valid samples of the pupil | Warn | After taking out blinks and lost samples too little is left. Watches `eye.pupil`. | Implemented | Kret & Sjak-Shie 2019 (ToConfirm) |

## EMG and movement, second part

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| EMG-007 | Speed along the fibres needs fast sampling | Warn | The delay between two electrodes is only 2 to 3 ms, a few samples at the usual rates. Watches `emg.conduction`. | Implemented | Farina & Merletti 2004 (ToConfirm) |
| EMG-008 | Speed outside what muscle fibres can do | Warn | Muscle fibres carry potentials at 3 to 5 m/s. A speed far away from this comes from wrong electrodes, not from the muscle. Watches `emg.conduction`. | Implemented | Farina & Merletti 2004 (ToConfirm) |
| MOT-001 | Steps need at least 20 samples a second | Block | Each step has a sharp shock and two of them come in a second. Watches `motion.steps, motion.gait`. | Implemented | common practice |
| MOT-002 | Tremor band against the sampling rate | Block | A rhythm can only be seen when the recording has clearly more than two samples for each of its waves. Watches `motion.tremor`. | Implemented | Nyquist–Shannon sampling theorem |
| MOT-003 | Too few strides for the regularity | Warn | The likeness of the strides settles only after several of them. Watches `motion.gait`. | Implemented | Moe-Nilssen & Helbostad 2004 (ToConfirm) |
| MOT-004 | The sensor at rest does not show one g | Warn | At rest an accelerometer measures gravity alone, which is 1 g in every direction. Watches `motion.strength`. | Implemented | van Hees et al. 2014 (ToConfirm) |
| MOT-005 | Activity limits belong to one place on the body | Note | The same walk gives other values at the wrist than at the hip. Watches `motion.activity`. | Implemented | Hildebrand et al. 2014 |
| MOT-006 | Two ways to the height of a jump must agree | Warn | The push and the time in the air give the height in two ways. A difference comes from bent knees, from movement in the quiet second or from slow sampling. Watches `motion.jump`. | Implemented | Linthorne 2001; Street et al. 2001 (ToConfirm) |
| MOT-007 | Balance needs long recordings of equal length | Warn | The path grows with every second, and slow sway shows only after half a minute. Watches `motion.balance`. | Implemented | Carpenter et al. 2001 (ToConfirm) |

## Blood pressure, flow and heart sounds

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| PCG-001 | Heart sounds that hardly stand out | Warn | The loudness of one beat is hardly like that of the next, or many beats lack one of the two sounds. Watches `pcg.s1s2`. | Implemented | Springer, Tarassenko & Clifford 2016 (ToConfirm) |
| BPR-001 | The shape of the pressure wave needs fast sampling | Warn | The rise of the pulse takes a tenth of a second and the notch even less. Watches `bp.waveform`. | Implemented | common practice |
| BPR-002 | The baroreflex needs minutes and enough sequences | Block | Slow waves of the pressure last ten seconds, and only some of them make a usable run of beats. Watches `bp.baroreflex`. | Implemented | Laude et al. 2004 (ToConfirm) |
| BPR-003 | Stroke volume from impedance is a model | Note | The chest is treated as a cylinder full of blood. This is good for changes and poor for absolute values. Watches `icg.beats`. | Implemented | Kubicek et al. 1966 (ToConfirm) |
| BPR-004 | Pressures that no arm shows | Warn | A pulse below 10 mmHg, or a pressure above 300, comes from the sensor and not from the body. Watches `bp.beats`. | Implemented | common practice |
| BPR-005 | Implausible times of the heart valve | Warn | The heart pumps for 200 to 400 ms after a preparation of 60 to 150 ms. Watches `icg.beats`. | Implemented | common practice |
| BPR-006 | Cuff pressures rest on fixed shares | Note | Only the mean pressure is measured. Systolic and diastolic pressure come from shares that every maker chooses. Watches `bp.cuff`. | Implemented | Geddes et al. 1982 (ToConfirm) |

## Breathing, second part

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| RSP-002 | Litres need a calibrated flow | Block | The sum of a flow in litres a second is a volume. The sum of anything else is not. Watches `resp.volumes, resp.spirometry`. | Implemented | common practice |
| RSP-003 | More air in than out | Warn | Over several breaths as much air comes out as goes in, apart from a few percent. Watches `resp.volumes`. | Implemented | common practice |
| RSP-004 | Acceptability of a forced breath | Warn | The breath must start at once and go on until nothing comes out. Watches `resp.spirometry`. | Implemented | Graham et al. 2019 (ATS and ERS) |
| RSP-005 | Oximeter too slow for short falls | Warn | Devices that average over many seconds hide short falls of the oxygen. Watches `resp.desaturation`. | Implemented | Berry et al. 2012 (AASM) (ToConfirm) |

## Sleep and daily rhythm

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| SLP-001 | Epochs without a sleep stage | Warn | Epochs that nobody has scored count as time in bed, but not as sleep. Watches `sleep.night`. | Implemented | common practice |
| SLP-002 | Sleep stages are defined for 30 s | Warn | The rules of sleep scoring look at pieces of 30 s. Watches `sleep.night`. | Implemented | AASM scoring manual (ToConfirm) |
| SLP-003 | Movement counts belong to one device | Note | Each maker counts movement in its own way. Watches `sleep.wrist`. | Implemented | Cole et al. 1992 (ToConfirm) |
| SLP-004 | A rhythm needs whole periods | Block | A wave can be fitted to half a day, but it says nothing about the other half. Watches `rhythm.cosinor`. | Implemented | Cornelissen 2014 (ToConfirm) |
| SLP-005 | Likeness of the days needs five days | Warn | With two or three days one odd day decides. Watches `rhythm.rest_activity`. | Implemented | van Someren et al. 1999 (ToConfirm) |

## Glucose and stomach

| ID | Rule | Severity | What it says | Status | Citation |
|---|---|---|---|---|---|
| GLU-001 | Glucose numbers need 14 days with 70% of the data | Warn | Fewer days do not stand for the usual life of a person. Watches `glucose.metrics`. | Implemented | Battelino et al. 2019 |
| GLU-002 | Glucose needs its unit | Block | 100 mg/dL is normal, 100 mmol/L is impossible. Watches `glucose.metrics`. | Implemented | common practice |
| GLU-003 | The stomach needs half an hour | Warn | Three waves a minute give 90 waves in half an hour, just enough to judge their rhythm. Watches `stomach.rhythm`. | Implemented | Yin & Chen 2013 (ToConfirm) |

## Machine learning (`crates/ml`)

| ID | Rule | Severity | Condition checked | Status |
|---|---|---|---|---|
| ML-001 | Same subject in train and test | Block | `split_by_subject` guard; `check_leakage` on any split | Implemented |
| ML-002 | Scaling/selection fitted inside the fold | Block | `Standardizer::fit` only accepts the training fold; `cross_validate` enforces | Implemented |
| ML-003 | Accuracy alone for imbalanced classes | Warn | minority share < 30% and only accuracy requested | Implemented |
| ML-004 | Different device/sampling rate needs revalidation | Warn | model card fs/device ≠ data | Implemented |
