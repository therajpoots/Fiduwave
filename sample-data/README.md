# Sample recordings

Three folders:

- `real`: recordings of people from public databases, one or more for every kind of body signal
- `mitdb`: five records of the MIT-BIH Arrhythmia Database, with the beats marked by heart specialists
- `synthetic`: signals calculated by Fiduwave itself, so the right answer is known

The licence of Fiduwave (MIT) covers the synthetic signals. The recordings of people belong to their
authors and are passed on under the licences named here. When you publish something that you made with
them, cite the authors.

## Recordings of people (`real`)

| File | What it is | Source |
|---|---|---|
| `emg-healthy`, `emg-neuropathy`, `emg-myopathy` | needle EMG of the shin muscle: a healthy person, one with a nerve disease, one with a muscle disease | Examples of Electromyograms, [10.13026/C24S3D](https://doi.org/10.13026/C24S3D), ODC-BY 1.0 |
| `eeg-eyes-open.edf`, `eeg-eyes-closed.edf` | 64 EEG channels, one minute each (subject 1, runs 1 and 2) | EEG Motor Movement/Imagery Dataset, [10.13026/C28G6P](https://doi.org/10.13026/C28G6P), ODC-BY 1.0 |
| `eeg-imagined-fists.edf` | 45 times a person imagines closing the left or the right fist (subject 7, runs 4, 8 and 12) | the same dataset |
| `sleep-stages.edf` | the stages of a whole night, scored by a sleep laboratory (st7022j0) | Sleep-EDF Database, [10.13026/C2C30J](https://doi.org/10.13026/C2C30J), ODC-BY 1.0 |
| `sleep-eeg.edf` | 20 minutes of deep and light sleep from the same night: EEG, eyes, chin | the same database |
| `intensive-care-pulse-breath` | pulse wave, breathing and ECG in intensive care, with every breath marked by two people (bidmc01) | BIDMC PPG and Respiration Dataset, [10.13026/C2208R](https://doi.org/10.13026/C2208R), ODC-BY 1.0 |
| `intensive-care-pressures` | pressure in an artery, in the artery of the lung and in a vein, with ECG, breathing and CO2 (mgh016, minutes 20 to 25) | MGH/MF Waveform Database, [10.13026/C26K5Q](https://doi.org/10.13026/C26K5Q), ODC-BY 1.0 |
| `heart-normal.wav`, `heart-mitral-prolapse.wav` | heart sounds with a healthy valve (a0094) and with a prolapse of the mitral valve (a0002) | PhysioNet/Computing in Cardiology Challenge 2016, training set a, [Liu et al. 2016](https://doi.org/10.1088/0967-3334/37/12/2181), ODC-BY 1.0 |
| `voice-healthy`, `voice-hyperkinetic` | the vowel "a" from a healthy voice and from a strained one (voice002 and voice001) | VOICED Database, [10.13026/C25Q2N](https://doi.org/10.13026/C25Q2N), ODC-BY 1.0 |
| `wrist-stress`, `wrist-stress-oxygen` | movement, skin temperature, skin conductance, oxygen and heart rate at rest, in stress and in motion (subject 1) | Non-EEG Dataset for Assessment of Neurological Status, [10.13026/C26Q2Z](https://doi.org/10.13026/C26Q2Z), ODC-BY 1.0 |
| `oxygen-night.csv` | oxygen saturation in a night with severe sleep apnoea (a01r) | Apnea-ECG Database, [10.13026/C23W2R](https://doi.org/10.13026/C23W2R), ODC-BY 1.0 |
| `balance-open-firm`, `balance-closed-foam` | quiet standing on a force plate: open eyes on firm ground, closed eyes on foam (BDS00013, BDS00022) | Human Balance Evaluation Database, [10.13026/C2WW2W](https://doi.org/10.13026/C2WW2W), ODC-BY 1.0 |
| `tremor-stimulator.csv` | speed of a finger in Parkinson's disease with the brain stimulator off and on (s8) | Effect of Deep Brain Stimulation on Parkinsonian Tremor, [10.13026/C2D097](https://doi.org/10.13026/C2D097), ODC-BY 1.0 |
| `glucose-dexcom.csv` | nine days of a glucose sensor, exactly as the device exports them (subject 1) | BIG IDEAs Lab Glycemic Variability and Wearable Device Data 1.0.0, [10.13026/d742-0j82](https://doi.org/10.13026/d742-0j82), ODC-BY 1.0 |
| `heartbeat-intervals-day.csv` | the time between heartbeats over most of a day of a healthy person (file 009) | RR interval time series from healthy subjects, [10.13026/51yd-d219](https://doi.org/10.13026/51yd-d219), CC BY 4.0 |
| `stomach-fasting.csv` | electrical slow waves of an empty stomach, three electrodes (subject 1) | Electrogastrography dataset, [10.5281/zenodo.3878435](https://doi.org/10.5281/zenodo.3878435), CC BY 4.0 |

What was changed: files were renamed and channels got plain names; units that the header left out were
added (g and microsiemens for the wrist sensor); long recordings were cut to the stretch named above; the
three runs of imagined fists were joined, with 27 of the 64 electrodes; the oxygen saturation keeps every
100th sample, because the device gave one value per second; text tables got a line with names. The values themselves were not changed.

## Heartbeats with labels (`mitdb`)

Records 100, 101, 105, 201 and 203 of the MIT-BIH Arrhythmia Database: 30 minutes of a two-channel ECG each,
with every beat marked by at least two heart specialists. Moody GB, Mark RG. The impact of the MIT-BIH
Arrhythmia Database. IEEE Eng in Med and Biol 20(3):45-50 (2001),
[10.13026/C2F305](https://doi.org/10.13026/C2F305), ODC-BY 1.0. The files are unchanged.

## Databases of PhysioNet

Everything except the stomach recording comes from PhysioNet, whose authors ask for these citations:

- Goldberger A, Amaral L, Glass L, et al. PhysioBank, PhysioToolkit, and PhysioNet: components of a new
  research resource for complex physiologic signals. Circulation 101(23):e215-e220 (2000).
- Pollard T, Moody BE, Lehman L, et al. PhysioNet as a global platform for biomedical research. Nature
  Health (2026). [10.1038/s44360-026-00096-z](https://doi.org/10.1038/s44360-026-00096-z)

Licences: [ODC-BY 1.0](https://opendatacommons.org/licenses/by/1-0/),
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Calculated signals (`synthetic`)

Made with `fiduwave synth`, so everybody can make them again. The heartbeats, breaths, spikes and answers
in them were put there on purpose, and the tests of the program look for exactly those.

None of these recordings is meant for medical decisions.
