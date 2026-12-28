# User study protocol (Phase 4), draft for ethics submission

**Main claim to test:** scientific validity checks (F1) reduce the number of invalid analyses without
blocking valid ones, and hover help (L1–L3) helps beginners choose correctly.

## Design

Between-subjects, two conditions, same software build:

- **Checks ON**: rules, trust card and hover help enabled (default build).
- **Checks OFF**: rules evaluated silently (logged, not shown), hover help off. Implemented by a
  hidden command-line switch `--study-blind` that keeps everything else identical.

Participants: 24 novices (students after one signal-processing course) and 12 experts
(≥ 2 published HRV/EMG analyses). Stratified random allocation to conditions (12 + 6 per condition).
Sample size reasoning: a planted-error detection difference of 40 percentage points with SD 30 gives
power 0.8 at α = 0.05 with 12 per group (two-sided t-test); experts are exploratory.

## Tasks (45 minutes)

1. Import an ECG (synthetic, 100 Hz, 90 s, with 50 Hz hum) and report RMSSD and LF/HF.
   Planted traps: too short for LF (ECG-004), low sampling rate (ECG-009), mains mismatch (GEN-010).
2. Compare HRV between two recordings of different length (ECG-006 note) one of which has 25 % ectopic
   beats (ECG-003/ECG-013 block).
3. Compute an EMG envelope from a 500 Hz recording with a low-pass placed before rectification
   (EMG-001, EMG-002).
4. Free task: "find the breathing rate in this recording" (help search, I5 synthetic respiration).

## Measures

| Measure | How |
|---|---|
| Invalid analyses | Count of reported numbers that violate a Block rule (scored from the run records, which log every finding in both conditions) |
| Valid analyses blocked | Count of correct pipelines the participant abandoned because of a warning (think-aloud + log) |
| Task completion and time | Per task |
| Correct choices with help | Multiple-choice checks embedded in tasks (e.g. "which notch frequency?") |
| Usability | System Usability Scale after the session |
| Warning fatigue | Number of warnings ignored vs acted upon (log) |

## Logging

The app writes an anonymised session log (timestamps, actions, findings shown/hidden, overrides) to a
local file chosen by the experimenter. No network, no personal data; participant codes only.

## Analysis plan (pre-registered)

- Primary: invalid analyses per participant, ON vs OFF, Mann–Whitney U.
- Secondary: completion, time, SUS, correct choices: t-tests or Mann–Whitney as appropriate.
- Report false-alarm rate: warnings judged irrelevant by the expert panel / total warnings.
