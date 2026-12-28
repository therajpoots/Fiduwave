# Fiduwave

[Website](https://therajpoots.github.io/Fiduwave/) · [Watch all 97 tutorials](https://therajpoots.github.io/Fiduwave/tutorials/) · [Explore 312 blocks](https://therajpoots.github.io/Fiduwave/blocks/) · [Windows x64 download](https://github.com/therajpoots/Fiduwave/releases/latest)

*Signals you can trust.* A free, offline program for biomedical signals: open, synchronise, clean, analyse
and report them, and find out when a result should not be trusted. Written in Rust, under the MIT licence.

![Brain, muscles, blood pressure and a night of sleep, each with its own pipeline](website/media/home-hero.gif)

## Every signal of the body

| | |
|---|---|
| **Brain and nerves** | EEG at rest and after a stimulus (P300), imagined movement, flickering lights, anaesthesia, single nerve cells, ripples, fNIRS, fMRI, pictures from an MRI file |
| **Eyes** | jumps, rests and blinks from electrodes or a tracker, the size of the pupil |
| **Muscles and movement** | EMG with onsets and fatigue, needle EMG, reflexes, speed of the muscle fibres, walking, tremor, balance, jumps |
| **Heart and blood** | ECG, heart rate variability, heartbeat intervals of a chest strap, pulse wave, blood pressure and its reflex, impedance cardiography, cuff, heart sounds |
| **Breath and voice** | breathing, lung function, CO2, oxygen at night, lung sounds, speech |
| **Sleep, skin and metabolism** | hypnogram, a week on the wrist, skin conductance, glucose, stomach, many sensors at once |

![Imagined fists from a real EEG](website/media/brain-imagined.gif)

## What it does

- **312 processing blocks** that are connected like in a block diagram: one way in, one way out, every setting
  explained when you point at it
- **59 ready pipelines** that fit themselves to your recording: other channel names are found, steps without a
  sensor are left out
- **103 rules** that stop what cannot be right, such as the slow waves of heart rate variability from one
  minute of data, and say why
- **A robustness test** that repeats the analysis with other reasonable settings and shows how far the number
  moves
- **MATLAB-style scripting**: a command window, a script editor, 817 functions and figures with subplots
- **Reports** with a methods text, figures as SVG, checksums, and a Python script for supported steps. Unsupported steps are listed as comments
- **No network, no account, no AI model that talks.** Every text in the program was written by hand and is the
  same every time

![Would other settings change the answer?](website/media/trust-robustness.gif)

It is a tool for research and teaching. It is **not a medical device**, and it makes no diagnosis.

## Start

Windows 10 or 11, 64 bit:

1. Unpack `fiduwave-0.1.0-windows-x64.zip` into any folder.
2. Start `fiduwave-app.exe`. Nothing is installed.
3. Click a signal of the body on the start screen, or open one of the recordings of real people that come with
   the program.

The website in the folder `website` has 97 filmed tutorials, a page for every block with a short film, all
rules and all functions. Open `website/index.html`; it works without a server. The tutorials also play inside
the program, with real clicks in the real window.

![Build your own pipeline](website/media/start-build-pipeline.gif)

On the command line:

```powershell
fiduwave import sample-data\real\eeg-eyes-closed.edf
fiduwave run eeg_bands sample-data\real\eeg-eyes-closed.edf --channel Oz --robust
fiduwave run night_oxygen sample-data\real\oxygen-night.csv --out report
fiduwave script docs\examples\ecg_demo.m sample-data\mitdb\100.hea
```

## Build it yourself

Rust 1.95 or newer:

```powershell
cargo build --release --package fiduwave-app --package fiduwave
cargo test --workspace
```

On Windows with the GNU toolchain a current MinGW-w64 must be in the path; `build.ps1` takes care of that on
machines where an old one stands in front. Linux and macOS should work and have not been tested.

## How far can it be trusted?

- Filters, spectra and statistics agree with SciPy within stated limits.
- 38 kinds of calculated signals have a known answer, and the pipelines must find it.
- Recordings of real people from 15 public databases are part of the tests. Results are held against what the
  authors of the recording say, or against another sensor of the same recording.
- Nothing was compared with MATLAB itself, and no clinical study was made.

The numbers are in [docs/VALIDATION.md](docs/VALIDATION.md), what is missing is in
[docs/LIMITS.md](docs/LIMITS.md).

## Folders

| Folder | Content |
|---|---|
| `app`, `cli` | the program with its window, and the command line |
| `crates` | the engine: signals, files, mathematics, body signals, rules, pipelines, robustness, reports, the script language |
| `help-texts` | every explanation in the program |
| `pipelines` | the ready pipelines, small text files |
| `sample-data` | recordings to try, with [their sources](sample-data/README.md) |
| `tutorials`, `recorder`, `site` | the scripts of the tutorials, the program that films them, and the program that makes the website |
| `docs` | [guide](docs/USER-GUIDE.md), [architecture](docs/ARCHITECTURE.md), [rules](docs/RULES.md), [status of every feature](docs/STATUS.md), [plan](docs/PLAN.md) |

Contributions are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md). To cite the program, use
[CITATION.cff](CITATION.cff).

## Licence

The code is free under the [MIT licence](LICENSE). The packages inside and their licences are listed in
[THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md). The recordings of people in `sample-data` belong to their
authors and are passed on under ODC-BY 1.0 or CC BY 4.0; [their README](sample-data/README.md) names each
source.
