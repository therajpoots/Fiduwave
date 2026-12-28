# Fiduwave

[Animated tutorials](#animated-tutorials) · [Block demos](#block-demos) · [Website](https://therajpoots.github.io/Fiduwave/) · [Watch all 97 tutorials](https://therajpoots.github.io/Fiduwave/tutorials/) · [Explore 312 blocks](https://therajpoots.github.io/Fiduwave/blocks/) · [Windows x64 download](https://github.com/therajpoots/Fiduwave/releases/latest)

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

On the command line:

```powershell
fiduwave import sample-data\real\eeg-eyes-closed.edf
fiduwave run eeg_bands sample-data\real\eeg-eyes-closed.edf --channel Oz --robust
fiduwave run night_oxygen sample-data\real\oxygen-night.csv --out report
fiduwave script docs\examples\ecg_demo.m sample-data\mitdb\100.hea
```

## Animated tutorials

Open a topic to watch the lessons here. For pause, playback speed and a written walkthrough, choose **Video and instructions**.

<details>
<summary><strong>Start here</strong> (7)</summary>

<strong>Your first trustworthy result</strong> · 33 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-first-result.html)

![Your first trustworthy result](website/media/start-first-result.gif)

<strong>A tour of the window</strong> · 25 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-window.html)

![A tour of the window](website/media/start-window.gif)

<strong>Make a test signal</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-test-signal.html)

![Make a test signal](website/media/start-test-signal.gif)

<strong>Let the program explain itself</strong> · 21 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-hover-help.html)

![Let the program explain itself](website/media/start-hover-help.gif)

<strong>Build your own pipeline</strong> · 27 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-build-pipeline.html)

![Build your own pipeline](website/media/start-build-pipeline.gif)

<strong>Fifty-nine ready pipelines</strong> · 17 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-templates.html)

![Fifty-nine ready pipelines](website/media/start-templates.gif)

<strong>Stop today, go on tomorrow</strong> · 15 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/start-continue.html)

![Stop today, go on tomorrow](website/media/start-continue.gif)

</details>

<details>
<summary><strong>Workspace</strong> (6)</summary>

<strong>Read a signal on the timeline</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/workspace-timeline.html)

![Read a signal on the timeline](website/media/workspace-timeline.gif)

<strong>Work with nodes and connections</strong> · 32 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/workspace-nodes.html)

![Work with nodes and connections](website/media/workspace-nodes.gif)

<strong>Every option of a step</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/workspace-options.html)

![Every option of a step](website/media/workspace-options.gif)

<strong>Arrange the panes</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/workspace-panes.html)

![Arrange the panes](website/media/workspace-panes.gif)

<strong>See a result from every side</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/workspace-views.html)

![See a result from every side](website/media/workspace-views.gif)

<strong>Work faster</strong> · 32 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/workspace-quick.html)

![Work faster](website/media/workspace-quick.gif)

</details>

<details>
<summary><strong>Import</strong> (4)</summary>

<strong>Open any file</strong> · 21 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/import-files.html)

![Open any file](website/media/import-files.gif)

<strong>Missing samples do not go unnoticed</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/import-gaps.html)

![Missing samples do not go unnoticed](website/media/import-gaps.gif)

<strong>Events and markers</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/import-events.html)

![Events and markers](website/media/import-events.gif)

<strong>When a file does not say everything</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/import-settings.html)

![When a file does not say everything](website/media/import-settings.gif)

</details>

<details>
<summary><strong>Clean the signal</strong> (8)</summary>

<strong>Filters you can see through</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-filters.html)

![Filters you can see through](website/media/clean-filters.gif)

<strong>Get rid of mains hum</strong> · 21 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-mains.html)

![Get rid of mains hum](website/media/clean-mains.gif)

<strong>Straighten and smooth</strong> · 18 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-baseline-smooth.html)

![Straighten and smooth](website/media/clean-baseline-smooth.gif)

<strong>How good is this signal?</strong> · 18 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-quality.html)

![How good is this signal?](website/media/clean-quality.gif)

<strong>Remove movement with an accelerometer</strong> · 16 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-adaptive.html)

![Remove movement with an accelerometer](website/media/clean-adaptive.gif)

<strong>Change the sampling rate safely</strong> · 17 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-rate.html)

![Change the sampling rate safely](website/media/clean-rate.gif)

<strong>Denoise with wavelets</strong> · 17 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-wavelet.html)

![Denoise with wavelets](website/media/clean-wavelet.gif)

<strong>Design a filter from its specification</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/clean-design.html)

![Design a filter from its specification](website/media/clean-design.gif)

</details>

<details>
<summary><strong>Brain</strong> (9)</summary>

<strong>Rhythms of the brain</strong> · 17 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-rhythms.html)

![Rhythms of the brain](website/media/brain-rhythms.gif)

<strong>A map of the alpha rhythm</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-map.html)

![A map of the alpha rhythm](website/media/brain-map.gif)

<strong>Remove eye blinks from EEG</strong> · 26 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-blinks.html)

![Remove eye blinks from EEG](website/media/brain-blinks.gif)

<strong>The answer to a rare tone (P300)</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-p300.html)

![The answer to a rare tone (P300)](website/media/brain-p300.gif)

<strong>Read imagined movements</strong> · 18 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-imagined.html)

![Read imagined movements](website/media/brain-imagined.gif)

<strong>Two cells behind one electrode</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-cells.html)

![Two cells behind one electrode](website/media/brain-cells.gif)

<strong>Blood oxygen in the brain</strong> · 29 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-fnirs.html)

![Blood oxygen in the brain](website/media/brain-fnirs.gif)

<strong>Networks and tasks in fMRI</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-fmri.html)

![Networks and tasks in fMRI](website/media/brain-fmri.gif)

<strong>Pictures from an MRI file</strong> · 31 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/brain-mri.html)

![Pictures from an MRI file](website/media/brain-mri.gif)

</details>

<details>
<summary><strong>Eyes</strong> (1)</summary>

<strong>Where the eyes jump</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/eyes-follow.html)

![Where the eyes jump](website/media/eyes-follow.gif)

</details>

<details>
<summary><strong>Muscles and movement</strong> (6)</summary>

<strong>Muscle activity</strong> · 32 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/move-emg.html)

![Muscle activity](website/media/move-emg.gif)

<strong>A needle in three muscles</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/move-needle.html)

![A needle in three muscles](website/media/move-needle.gif)

<strong>Walking with EMG of the leg</strong> · 25 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/move-walk.html)

![Walking with EMG of the leg](website/media/move-walk.gif)

<strong>Tremor with the stimulator off and on</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/move-tremor.html)

![Tremor with the stimulator off and on](website/media/move-tremor.gif)

<strong>Standing still and jumping</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/move-balance.html)

![Standing still and jumping](website/media/move-balance.gif)

<strong>A nerve answers twice</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/move-reflex.html)

![A nerve answers twice](website/media/move-reflex.gif)

</details>

<details>
<summary><strong>Heart and blood</strong> (9)</summary>

<strong>Find the heartbeats in an ECG</strong> · 18 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-beats.html)

![Find the heartbeats in an ECG](website/media/heart-beats.gif)

<strong>Intervals and rhythm</strong> · 18 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-rhythm.html)

![Intervals and rhythm](website/media/heart-rhythm.gif)

<strong>Heart rate variability</strong> · 31 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-hrv.html)

![Heart rate variability](website/media/heart-hrv.gif)

<strong>HRV beyond RMSSD</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-hrv-advanced.html)

![HRV beyond RMSSD](website/media/heart-hrv-advanced.gif)

<strong>Heartbeats from a strap or a watch</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-intervals.html)

![Heartbeats from a strap or a watch](website/media/heart-intervals.gif)

<strong>The pulse wave</strong> · 33 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-pulse.html)

![The pulse wave](website/media/heart-pulse.gif)

<strong>Blood pressure of every beat</strong> · 29 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-pressure.html)

![Blood pressure of every beat](website/media/heart-pressure.gif)

<strong>How much blood does the heart move?</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-impedance.html)

![How much blood does the heart move?](website/media/heart-impedance.gif)

<strong>Heart sounds</strong> · 30 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/heart-sounds.html)

![Heart sounds](website/media/heart-sounds.gif)

</details>

<details>
<summary><strong>Breath and voice</strong> (5)</summary>

<strong>Breathing</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/breath-breathing.html)

![Breathing](website/media/breath-breathing.gif)

<strong>A lung function test</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/breath-lung-function.html)

![A lung function test](website/media/breath-lung-function.gif)

<strong>A night with too little oxygen</strong> · 17 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/breath-night.html)

![A night with too little oxygen](website/media/breath-night.gif)

<strong>Lung sounds</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/breath-lung-sounds.html)

![Lung sounds](website/media/breath-lung-sounds.gif)

<strong>A voice under the microscope</strong> · 29 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/breath-voice.html)

![A voice under the microscope](website/media/breath-voice.gif)

</details>

<details>
<summary><strong>Sleep, skin and metabolism</strong> (4)</summary>

<strong>What a night is made of</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/body-sleep.html)

![What a night is made of](website/media/body-sleep.gif)

<strong>Skin conductance</strong> · 25 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/body-skin.html)

![Skin conductance](website/media/body-skin.gif)

<strong>Glucose and the stomach</strong> · 25 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/body-glucose.html)

![Glucose and the stomach](website/media/body-glucose.gif)

<strong>Many sensors at once</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/body-wearable.html)

![Many sensors at once](website/media/body-wearable.gif)

</details>

<details>
<summary><strong>Mathematics</strong> (15)</summary>

<strong>Which frequencies are inside?</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-spectrum.html)

![Which frequencies are inside?](website/media/math-spectrum.gif)

<strong>When does which frequency happen?</strong> · 25 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-time-frequency.html)

![When does which frequency happen?](website/media/math-time-frequency.gif)

<strong>The world of wavelets</strong> · 29 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-wavelets.html)

![The world of wavelets](website/media/math-wavelets.gif)

<strong>Take a signal apart</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-decomposition.html)

![Take a signal apart](website/media/math-decomposition.gif)

<strong>Poles, zeros and transfer functions</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-zdomain.html)

![Poles, zeros and transfer functions](website/media/math-zdomain.gif)

<strong>Envelope, autocorrelation, derivative</strong> · 21 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-transforms.html)

![Envelope, autocorrelation, derivative](website/media/math-transforms.gif)

<strong>Taylor series, integrals and equations</strong> · 35 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-calculus.html)

![Taylor series, integrals and equations](website/media/math-calculus.gif)

<strong>Fit a curve, fill the gaps between points</strong> · 26 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-curve-fit.html)

![Fit a curve, fill the gaps between points](website/media/math-curve-fit.gif)

<strong>Is the difference real?</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-statistics.html)

![Is the difference real?](website/media/math-statistics.gif)

<strong>Regression, clusters and classifiers</strong> · 26 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-regression.html)

![Regression, clusters and classifiers](website/media/math-regression.gif)

<strong>Do two signals belong together?</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-coupling.html)

![Do two signals belong together?](website/media/math-coupling.gif)

<strong>Measure pulses, edges and changes</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-measurements.html)

![Measure pulses, edges and changes](website/media/math-measurements.gif)

<strong>Control systems</strong> · 27 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-control.html)

![Control systems](website/media/math-control.gif)

<strong>Find the best value</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-optimise.html)

![Find the best value](website/media/math-optimise.gif)

<strong>Write your own formula</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/math-formula.html)

![Write your own formula](website/media/math-formula.gif)

</details>

<details>
<summary><strong>Figures</strong> (3)</summary>

<strong>Figures with subplots</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/figures-subplots.html)

![Figures with subplots](website/media/figures-subplots.gif)

<strong>Surfaces and 3-D lines</strong> · 25 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/figures-3d.html)

![Surfaces and 3-D lines](website/media/figures-3d.gif)

<strong>Figures for a paper</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/figures-export.html)

![Figures for a paper](website/media/figures-export.gif)

</details>

<details>
<summary><strong>MATLAB language</strong> (7)</summary>

<strong>The command window</strong> · 32 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-command-window.html)

![The command window](website/media/matlab-command-window.gif)

<strong>Matrices</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-matrices.html)

![Matrices](website/media/matlab-matrices.gif)

<strong>Signal processing with commands</strong> · 22 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-signals.html)

![Signal processing with commands](website/media/matlab-signals.gif)

<strong>Plots with commands</strong> · 26 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-plots.html)

![Plots with commands](website/media/matlab-plots.gif)

<strong>Scripts in the editor</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-editor.html)

![Scripts in the editor](website/media/matlab-editor.gif)

<strong>Your script as a pipeline step</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-script-block.html)

![Your script as a pipeline step](website/media/matlab-script-block.gif)

<strong>Text, cells, structures and functions</strong> · 26 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/matlab-data.html)

![Text, cells, structures and functions](website/media/matlab-data.gif)

</details>

<details>
<summary><strong>Trust</strong> (5)</summary>

<strong>When the program says no</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/trust-rules.html)

![When the program says no](website/media/trust-rules.gif)

<strong>The trust card</strong> · 24 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/trust-card.html)

![The trust card](website/media/trust-card.gif)

<strong>Would other settings change the answer?</strong> · 23 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/trust-robustness.html)

![Would other settings change the answer?](website/media/trust-robustness.gif)

<strong>Does your conclusion survive?</strong> · 26 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/trust-conclusion.html)

![Does your conclusion survive?](website/media/trust-conclusion.gif)

<strong>Test your pipeline with noise</strong> · 28 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/trust-noise.html)

![Test your pipeline with noise](website/media/trust-noise.gif)

</details>

<details>
<summary><strong>Synchronise</strong> (1)</summary>

<strong>Two devices, one clock</strong> · 30 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/sync-devices.html)

![Two devices, one clock](website/media/sync-devices.gif)

</details>

<details>
<summary><strong>Share</strong> (4)</summary>

<strong>A report with one click</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/share-report.html)

![A report with one click](website/media/share-report.gif)

<strong>Repeat it in Python</strong> · 13 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/share-python.html)

![Repeat it in Python](website/media/share-python.gif)

<strong>Save and share a pipeline</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/share-pipelines.html)

![Save and share a pipeline](website/media/share-pipelines.gif)

<strong>One pipeline, many recordings</strong> · 21 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/share-batch.html)

![One pipeline, many recordings](website/media/share-batch.gif)

</details>

<details>
<summary><strong>Command line</strong> (3)</summary>

<strong>The command line</strong> · 18 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/cli-first.html)

![The command line](website/media/cli-first.gif)

<strong>Batch runs and checks</strong> · 19 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/cli-batch.html)

![Batch runs and checks](website/media/cli-batch.gif)

<strong>Scripts and test signals from the command line</strong> · 20 s · [Video and instructions](https://therajpoots.github.io/Fiduwave/tutorials/cli-scripts.html)

![Scripts and test signals from the command line](website/media/cli-scripts.gif)

</details>

## Block demos

Choose a category to see each block in the workspace. [Browse the full block reference](https://therajpoots.github.io/Fiduwave/blocks/).

<details>
<summary><strong>Signal generators</strong> (7)</summary>

<strong>Waveform generator</strong> · 8 s

![Waveform generator](website/media/block-gen-waveform.gif)

<strong>Expression generator</strong> · 8 s

![Expression generator](website/media/block-gen-expression.gif)

<strong>Pick a channel</strong> · 8 s

![Pick a channel](website/media/block-source-channel.gif)

<strong>All channels</strong> · 8 s

![All channels](website/media/block-source-all-channels.gif)

<strong>Pulse, oscillator and noise generators</strong> · 10 s

![Pulse, oscillator and noise generators](website/media/block-generator-waveforms.gif)

<strong>Wavelet test signals (blocks, bumps, heavisine, doppler) with noise</strong> · 9 s

![Wavelet test signals (blocks, bumps, heavisine, doppler) with noise](website/media/block-generator-wnoise.gif)

<strong>Multivariate normal random channels</strong> · 10 s

![Multivariate normal random channels](website/media/block-generator-mvnrnd.gif)

</details>

<details>
<summary><strong>Filters</strong> (18)</summary>

<strong>Low-pass filter</strong> · 6 s

![Low-pass filter](website/media/block-filter-lowpass.gif)

<strong>High-pass filter</strong> · 6 s

![High-pass filter](website/media/block-filter-highpass.gif)

<strong>Band-pass filter</strong> · 6 s

![Band-pass filter](website/media/block-filter-bandpass.gif)

<strong>Band-stop filter</strong> · 7 s

![Band-stop filter](website/media/block-filter-bandstop.gif)

<strong>Notch filter</strong> · 6 s

![Notch filter](website/media/block-filter-notch.gif)

<strong>FIR filter</strong> · 8 s

![FIR filter](website/media/block-filter-fir.gif)

<strong>Adaptive filter (reference input)</strong> · 11 s

![Adaptive filter (reference input)](website/media/block-filter-adaptive.gif)

<strong>Adaptive mains canceller</strong> · 9 s

![Adaptive mains canceller](website/media/block-filter-adaptive-mains.gif)

<strong>Adaptive line enhancer</strong> · 9 s

![Adaptive line enhancer](website/media/block-filter-line-enhancer.gif)

<strong>Kalman smoother</strong> · 9 s

![Kalman smoother](website/media/block-filter-kalman.gif)

<strong>Comb notch (mains + harmonics)</strong> · 8 s

![Comb notch (mains + harmonics)](website/media/block-filter-comb.gif)

<strong>Spectral interpolation (mains)</strong> · 9 s

![Spectral interpolation (mains)](website/media/block-filter-spectral-interpolation.gif)

<strong>Savitzky–Golay smoothing / derivative</strong> · 8 s

![Savitzky–Golay smoothing / derivative](website/media/block-filter-savgol.gif)

<strong>More filter designs (Yule–Walker, fir2, pulse shaping, half-band, peak, maxflat, constrained LS, complex equiripple)</strong> · 11 s

![More filter designs (Yule–Walker, fir2, pulse shaping, half-band, peak, maxflat, constrained LS, complex equiripple)](website/media/block-filter-design-more.gif)

<strong>Allpass tools (sections, coupled-allpass split, group-delay equaliser)</strong> · 11 s

![Allpass tools (sections, coupled-allpass split, group-delay equaliser)](website/media/block-filter-allpass.gif)

<strong>Minimum filter order for a specification</strong> · 10 s

![Minimum filter order for a specification](website/media/block-filter-order-estimate.gif)

<strong>Filter analysis and conversions (zpk, sos, state space, lattice, residues, phase)</strong> · 10 s

![Filter analysis and conversions (zpk, sos, state space, lattice, residues, phase)](website/media/block-filter-analyze.gif)

<strong>Apply a filter another way (FFT, lattice, initial conditions, circular, deconvolution, fractional delay)</strong> · 11 s

![Apply a filter another way (FFT, lattice, initial conditions, circular, deconvolution, fractional delay)](website/media/block-filter-apply-more.gif)

</details>

<details>
<summary><strong>Preprocessing</strong> (13)</summary>

<strong>Baseline removal</strong> · 7 s

![Baseline removal](website/media/block-baseline-remove.gif)

<strong>Smoothing</strong> · 6 s

![Smoothing](website/media/block-smooth.gif)

<strong>Resample</strong> · 6 s

![Resample](website/media/block-resample.gif)

<strong>Detrend</strong> · 7 s

![Detrend](website/media/block-preprocess-detrend.gif)

<strong>Outlier repair (Hampel)</strong> · 8 s

![Outlier repair (Hampel)](website/media/block-preprocess-outliers.gif)

<strong>LOWESS smoothing</strong> · 7 s

![LOWESS smoothing](website/media/block-preprocess-lowess.gif)

<strong>Exponential smoothing</strong> · 8 s

![Exponential smoothing](website/media/block-preprocess-ewma.gif)

<strong>Convert units / apply gain</strong> · 8 s

![Convert units / apply gain](website/media/block-preprocess-units.gif)

<strong>Re-reference channels</strong> · 8 s

![Re-reference channels](website/media/block-preprocess-rereference.gif)

<strong>Rectify</strong> · 7 s

![Rectify](website/media/block-preprocess-rectify.gif)

<strong>Wavelet denoise</strong> · 7 s

![Wavelet denoise](website/media/block-timefreq-wavelet-denoise.gif)

<strong>Wavelet baseline removal</strong> · 7 s

![Wavelet baseline removal](website/media/block-timefreq-wavelet-baseline.gif)

<strong>Rate conversion (decimate, interp, upsample, downsample, upfirdn, CIC, multistage)</strong> · 10 s

![Rate conversion (decimate, interp, upsample, downsample, upfirdn, CIC, multistage)](website/media/block-preprocess-rate.gif)

</details>

<details>
<summary><strong>Quality &amp; artifacts</strong> (4)</summary>

<strong>Quality index (any signal)</strong> · 9 s

![Quality index (any signal)](website/media/block-quality-index.gif)

<strong>Artifact events</strong> · 8 s

![Artifact events](website/media/block-quality-artifacts.gif)

<strong>Noise stress test (add noise)</strong> · 7 s

![Noise stress test (add noise)](website/media/block-quality-noise-stress.gif)

<strong>Missing-data map</strong> · 7 s

![Missing-data map](website/media/block-quality-missing-map.gif)

</details>

<details>
<summary><strong>Math &amp; interpolation</strong> (26)</summary>

<strong>Expression (point-wise)</strong> · 8 s

![Expression (point-wise)](website/media/block-math-expression.gif)

<strong>Taylor series</strong> · 10 s

![Taylor series](website/media/block-math-taylor.gif)

<strong>Arithmetic (two signals or a constant)</strong> · 8 s

![Arithmetic (two signals or a constant)](website/media/block-math-arithmetic.gif)

<strong>Point-wise function</strong> · 7 s

![Point-wise function](website/media/block-math-pointwise.gif)

<strong>Normalise</strong> · 7 s

![Normalise](website/media/block-math-normalize.gif)

<strong>Interpolate / change rate</strong> · 8 s

![Interpolate / change rate](website/media/block-math-interpolate.gif)

<strong>Fill gaps (with limits)</strong> · 8 s

![Fill gaps (with limits)](website/media/block-math-fill-gaps.gif)

<strong>Curve fit</strong> · 9 s

![Curve fit](website/media/block-math-curve-fit.gif)

<strong>Segment into windows</strong> · 8 s

![Segment into windows](website/media/block-math-segment.gif)

<strong>Histogram</strong> · 7 s

![Histogram](website/media/block-math-histogram.gif)

<strong>Descriptive statistics</strong> · 7 s

![Descriptive statistics](website/media/block-math-describe.gif)

<strong>Crop in time</strong> · 6 s

![Crop in time](website/media/block-math-crop.gif)

<strong>Select one channel</strong> · 7 s

![Select one channel](website/media/block-multi-select.gif)

<strong>Combine channels</strong> · 7 s

![Combine channels](website/media/block-multi-combine.gif)

<strong>Smoothing spline</strong> · 9 s

![Smoothing spline](website/media/block-math-smoothing-spline.gif)

<strong>Optimisation (Nelder–Mead, Brent, BFGS, constrained, particle swarm, genetic algorithm, root)</strong> · 10 s

![Optimisation (Nelder–Mead, Brent, BFGS, constrained, particle swarm, genetic algorithm, root)](website/media/block-math-optimize.gif)

<strong>Linear programming (simplex)</strong> · 7 s

![Linear programming (simplex)](website/media/block-math-linprog.gif)

<strong>Solve an ODE system (ode45)</strong> · 10 s

![Solve an ODE system (ode45)](website/media/block-math-ode.gif)

<strong>Polynomial algebra (roots, poly, polyval, polyder, polyint, conv, deconv, polyscale, polystab)</strong> · 10 s

![Polynomial algebra (roots, poly, polyval, polyder, polyint, conv, deconv, polyscale, polystab)](website/media/block-math-polynomial.gif)

<strong>Calculus on samples (gradient, Laplacian, diff, cumulative sums/products/extrema, integral)</strong> · 9 s

![Calculus on samples (gradient, Laplacian, diff, cumulative sums/products/extrema, integral)](website/media/block-math-calculus.gif)

<strong>Moving statistics (mean, median, std, var, max, min, sum, MAD, range, RMS)</strong> · 9 s

![Moving statistics (mean, median, std, var, max, min, sum, MAD, range, RMS)](website/media/block-math-moving.gif)

<strong>Detect and fill outliers</strong> · 10 s

![Detect and fill outliers](website/media/block-math-outliers.gif)

<strong>Normalise (z-score, range, centre, scale, unit norm, median/IQR, max-abs)</strong> · 10 s

![Normalise (z-score, range, centre, scale, unit norm, median/IQR, max-abs)](website/media/block-math-normalize-more.gif)

<strong>Matrix decompositions and properties</strong> · 10 s

![Matrix decompositions and properties](website/media/block-math-matrix.gif)

<strong>Resample a matrix on a finer or coarser grid</strong> · 7 s

![Resample a matrix on a finer or coarser grid](website/media/block-math-interp2.gif)

<strong>Symbolic helpers (integrate, differentiate, expand, factor, solve, limit, Taylor, Laplace, z-transform, partial fractions)</strong> · 10 s

![Symbolic helpers (integrate, differentiate, expand, factor, solve, limit, Taylor, Laplace, z-transform, partial fractions)](website/media/block-math-symbolic.gif)

</details>

<details>
<summary><strong>Transforms &amp; z-domain</strong> (17)</summary>

<strong>FFT (magnitude &amp; phase)</strong> · 8 s

![FFT (magnitude &amp; phase)](website/media/block-fft-spectrum.gif)

<strong>Discrete cosine transform</strong> · 8 s

![Discrete cosine transform](website/media/block-transform-dct.gif)

<strong>Hilbert: envelope / phase / frequency</strong> · 8 s

![Hilbert: envelope / phase / frequency](website/media/block-transform-hilbert.gif)

<strong>Real cepstrum</strong> · 8 s

![Real cepstrum](website/media/block-transform-cepstrum.gif)

<strong>Autocorrelation</strong> · 7 s

![Autocorrelation](website/media/block-transform-autocorrelation.gif)

<strong>Cross-correlation</strong> · 7 s

![Cross-correlation](website/media/block-transform-cross-correlation.gif)

<strong>Convolution</strong> · 7 s

![Convolution](website/media/block-transform-convolve.gif)

<strong>Derivative</strong> · 6 s

![Derivative](website/media/block-transform-derivative.gif)

<strong>Integral (cumulative)</strong> · 8 s

![Integral (cumulative)](website/media/block-transform-integrate.gif)

<strong>Filter designer (IIR &amp; FIR)</strong> · 10 s

![Filter designer (IIR &amp; FIR)](website/media/block-zdomain-filter-design.gif)

<strong>Transfer function H(z) = B(z)/A(z)</strong> · 8 s

![Transfer function H(z) = B(z)/A(z)](website/media/block-zdomain-transfer-function.gif)

<strong>Zeros of a signal&#x27;s z-transform</strong> · 8 s

![Zeros of a signal&#x27;s z-transform](website/media/block-zdomain-signal-zeros.gif)

<strong>Impulse &amp; step response</strong> · 7 s

![Impulse &amp; step response](website/media/block-zdomain-impulse-step.gif)

<strong>Frequency response table</strong> · 7 s

![Frequency response table](website/media/block-zdomain-response-table.gif)

<strong>Fit a transfer function to a response (Prony, Steiglitz–McBride, invfreqz)</strong> · 11 s

![Fit a transfer function to a response (Prony, Steiglitz–McBride, invfreqz)](website/media/block-sysid-identify.gif)

<strong>More transforms (chirp-z zoom, Goertzel, cepstrum, DFT matrix, 2-D FFT/convolution, data matrices, cross-covariance)</strong> · 11 s

![More transforms (chirp-z zoom, Goertzel, cepstrum, DFT matrix, 2-D FFT/convolution, data matrices, cross-covariance)](website/media/block-transform-more.gif)

<strong>Modulate / demodulate (AM, DSB-SC, SSB, FM, PM)</strong> · 9 s

![Modulate / demodulate (AM, DSB-SC, SSB, FM, PM)](website/media/block-transform-modulate.gif)

</details>

<details>
<summary><strong>Spectra</strong> (12)</summary>

<strong>Periodogram</strong> · 6 s

![Periodogram](website/media/block-spectrum-periodogram.gif)

<strong>Welch PSD (all windows)</strong> · 6 s

![Welch PSD (all windows)](website/media/block-spectrum-welch-full.gif)

<strong>Multitaper PSD</strong> · 8 s

![Multitaper PSD](website/media/block-spectrum-multitaper.gif)

<strong>Autoregressive PSD (Burg / Yule–Walker)</strong> · 8 s

![Autoregressive PSD (Burg / Yule–Walker)](website/media/block-spectrum-ar.gif)

<strong>Lomb–Scargle (uneven samples)</strong> · 7 s

![Lomb–Scargle (uneven samples)](website/media/block-spectrum-lomb-scargle.gif)

<strong>Band powers (custom bands)</strong> · 7 s

![Band powers (custom bands)](website/media/block-spectrum-band-powers.gif)

<strong>Spectral peak &amp; SNR</strong> · 8 s

![Spectral peak &amp; SNR](website/media/block-spectrum-peak.gif)

<strong>Spectral shape</strong> · 7 s

![Spectral shape](website/media/block-spectrum-shape.gif)

<strong>Aperiodic (1/f) fit &amp; peaks</strong> · 7 s

![Aperiodic (1/f) fit &amp; peaks](website/media/block-spectrum-aperiodic.gif)

<strong>Power spectrum (Welch)</strong> · 7 s

![Power spectrum (Welch)](website/media/block-spectrum-welch.gif)

<strong>AR model (Yule–Walker, Burg, covariance) and lattice forms</strong> · 11 s

![AR model (Yule–Walker, Burg, covariance) and lattice forms](website/media/block-sysid-ar-model.gif)

<strong>Linear prediction conversions (rc, lar, is, ac, poly)</strong> · 11 s

![Linear prediction conversions (rc, lar, is, ac, poly)](website/media/block-sysid-convert.gif)

</details>

<details>
<summary><strong>Time and frequency</strong> (6)</summary>

<strong>Spectrogram (STFT)</strong> · 7 s

![Spectrogram (STFT)](website/media/block-timefreq-spectrogram.gif)

<strong>Scalogram (continuous wavelet)</strong> · 8 s

![Scalogram (continuous wavelet)](website/media/block-timefreq-cwt.gif)

<strong>Wavelet decomposition (DWT levels)</strong> · 8 s

![Wavelet decomposition (DWT levels)](website/media/block-timefreq-dwt.gif)

<strong>Mel spectrogram</strong> · 7 s

![Mel spectrogram](website/media/block-timefreq-mel-spectrogram.gif)

<strong>Band power over time</strong> · 7 s

![Band power over time](website/media/block-timefreq-band-power-over-time.gif)

<strong>Advanced time–frequency views (synchrosqueezing, Wigner–Ville, Hilbert–Huang, MUSIC, cross spectrogram, transfer function)</strong> · 11 s

![Advanced time–frequency views (synchrosqueezing, Wigner–Ville, Hilbert–Huang, MUSIC, cross spectrogram, transfer function)](website/media/block-timefreq-advanced.gif)

</details>

<details>
<summary><strong>Decomposition</strong> (7)</summary>

<strong>PCA</strong> · 8 s

![PCA](website/media/block-decomp-pca.gif)

<strong>ICA (FastICA)</strong> · 8 s

![ICA (FastICA)](website/media/block-decomp-ica.gif)

<strong>ICA artifact removal</strong> · 7 s

![ICA artifact removal](website/media/block-decomp-ica-clean.gif)

<strong>Empirical mode decomposition</strong> · 7 s

![Empirical mode decomposition](website/media/block-decomp-emd.gif)

<strong>Ensemble EMD</strong> · 6 s

![Ensemble EMD](website/media/block-decomp-eemd.gif)

<strong>Variational mode decomposition</strong> · 7 s

![Variational mode decomposition](website/media/block-decomp-vmd.gif)

<strong>Non-negative matrix factorisation</strong> · 8 s

![Non-negative matrix factorisation](website/media/block-decomp-nmf.gif)

</details>

<details>
<summary><strong>Statistics &amp; agreement</strong> (20)</summary>

<strong>Compare two sets (t / rank tests)</strong> · 8 s

![Compare two sets (t / rank tests)](website/media/block-stats-compare.gif)

<strong>Correlation (Pearson &amp; Spearman)</strong> · 7 s

![Correlation (Pearson &amp; Spearman)](website/media/block-stats-correlation.gif)

<strong>Trend over time (linear regression)</strong> · 7 s

![Trend over time (linear regression)](website/media/block-stats-trend.gif)

<strong>Bland–Altman &amp; concordance</strong> · 7 s

![Bland–Altman &amp; concordance](website/media/block-stats-bland-altman.gif)

<strong>Normality check</strong> · 7 s

![Normality check](website/media/block-stats-normality.gif)

<strong>Multiple-comparison correction</strong> · 7 s

![Multiple-comparison correction](website/media/block-stats-correct-pvalues.gif)

<strong>One-way ANOVA &amp; Kruskal–Wallis</strong> · 6 s

![One-way ANOVA &amp; Kruskal–Wallis](website/media/block-stats-anova.gif)

<strong>More descriptive statistics (moments, means, mode, tabulate, histcounts)</strong> · 9 s

![More descriptive statistics (moments, means, mode, tabulate, histcounts)](website/media/block-stats-describe-more.gif)

<strong>Normality and goodness-of-fit tests (KS, Lilliefors, Jarque–Bera, Anderson–Darling, χ²)</strong> · 10 s

![Normality and goodness-of-fit tests (KS, Lilliefors, Jarque–Bera, Anderson–Darling, χ²)](website/media/block-stats-normality-more.gif)

<strong>More group tests (sign, KS2, variance, Levene, runs, z, Friedman, two-way ANOVA) with effect sizes and power</strong> · 10 s

![More group tests (sign, KS2, variance, Levene, runs, z, Friedman, two-way ANOVA) with effect sizes and power](website/media/block-stats-compare-more.gif)

<strong>Post-hoc pairwise comparisons (Tukey HSD)</strong> · 9 s

![Post-hoc pairwise comparisons (Tukey HSD)](website/media/block-stats-posthoc.gif)

<strong>Fit a probability distribution (pdf, cdf, quantiles, kernel density, Q–Q)</strong> · 10 s

![Fit a probability distribution (pdf, cdf, quantiles, kernel density, Q–Q)](website/media/block-stats-distribution.gif)

<strong>Factor analysis (maximum likelihood, varimax)</strong> · 11 s

![Factor analysis (maximum likelihood, varimax)](website/media/block-stats-factor-analysis.gif)

<strong>N-way ANOVA (several factors)</strong> · 10 s

![N-way ANOVA (several factors)](website/media/block-stats-anovan.gif)

<strong>Bootstrap and jackknife of a statistic</strong> · 10 s

![Bootstrap and jackknife of a statistic](website/media/block-stats-resample.gif)

<strong>Kendall, partial and canonical correlation</strong> · 11 s

![Kendall, partial and canonical correlation](website/media/block-stats-correlation-more.gif)

<strong>Regression (linear, polynomial, robust, stepwise, ridge, lasso, logistic, Poisson)</strong> · 10 s

![Regression (linear, polynomial, robust, stepwise, ridge, lasso, logistic, Poisson)](website/media/block-stats-regression.gif)

<strong>Linear mixed model with a random intercept per subject</strong> · 10 s

![Linear mixed model with a random intercept per subject](website/media/block-stats-mixed-model.gif)

<strong>Clustering (k-means, k-medoids, hierarchical, DBSCAN, GMM, MDS, evaluation)</strong> · 9 s

![Clustering (k-means, k-medoids, hierarchical, DBSCAN, GMM, MDS, evaluation)](website/media/block-stats-cluster.gif)

<strong>Classifier with cross-validation (kNN, tree, naive Bayes, LDA/QDA, SVM)</strong> · 10 s

![Classifier with cross-validation (kNN, tree, naive Bayes, LDA/QDA, SVM)](website/media/block-stats-classify.gif)

</details>

<details>
<summary><strong>Coupling &amp; connectivity</strong> (7)</summary>

<strong>Coherence</strong> · 8 s

![Coherence](website/media/block-coupling-coherence.gif)

<strong>Phase locking (PLV / PLI)</strong> · 7 s

![Phase locking (PLV / PLI)](website/media/block-coupling-phase-sync.gif)

<strong>Phase–amplitude coupling</strong> · 7 s

![Phase–amplitude coupling](website/media/block-coupling-pac.gif)

<strong>Mutual information &amp; transfer entropy</strong> · 8 s

![Mutual information &amp; transfer entropy](website/media/block-coupling-information.gif)

<strong>Granger causality</strong> · 7 s

![Granger causality](website/media/block-coupling-granger.gif)

<strong>Lagged correlation</strong> · 6 s

![Lagged correlation](website/media/block-coupling-lagged-correlation.gif)

<strong>Connectivity matrix (all channels)</strong> · 7 s

![Connectivity matrix (all channels)](website/media/block-coupling-connectivity.gif)

</details>

<details>
<summary><strong>EEG</strong> (13)</summary>

<strong>EEG band powers &amp; Hjorth</strong> · 8 s

![EEG band powers &amp; Hjorth](website/media/block-eeg-band-powers.gif)

<strong>Event-related potential</strong> · 7 s

![Event-related potential](website/media/block-eeg-erp.gif)

<strong>Microstates</strong> · 7 s

![Microstates](website/media/block-eeg-microstates.gif)

<strong>Bad channel detection</strong> · 6 s

![Bad channel detection](website/media/block-eeg-bad-channels.gif)

<strong>Sleep spindles &amp; slow waves</strong> · 6 s

![Sleep spindles &amp; slow waves](website/media/block-eeg-sleep-events.gif)

<strong>Frontal asymmetry</strong> · 7 s

![Frontal asymmetry](website/media/block-eeg-asymmetry.gif)

<strong>Epoch rejection by amplitude</strong> · 6 s

![Epoch rejection by amplitude](website/media/block-eeg-epoch-reject.gif)

<strong>Map of the scalp</strong> · 6 s

![Map of the scalp](website/media/block-eeg-topography.gif)

<strong>Rhythms after an event (ERSP, ITC)</strong> · 8 s

![Rhythms after an event (ERSP, ITC)](website/media/block-eeg-rhythms.gif)

<strong>Peaks of a response (N1, P3 ...)</strong> · 6 s

![Peaks of a response (N1, P3 ...)](website/media/block-eeg-components.gif)

<strong>Burst suppression</strong> · 6 s

![Burst suppression](website/media/block-eeg-suppression.gif)

<strong>Imagined movement (CSP)</strong> · 9 s

![Imagined movement (CSP)](website/media/block-bci-motor-imagery.gif)

<strong>Flicker recognition (SSVEP, CCA)</strong> · 7 s

![Flicker recognition (SSVEP, CCA)](website/media/block-bci-flicker.gif)

</details>

<details>
<summary><strong>Nerve cells</strong> (5)</summary>

<strong>Spike detection</strong> · 7 s

![Spike detection](website/media/block-spikes-detect.gif)

<strong>Spike sorting into units</strong> · 7 s

![Spike sorting into units](website/media/block-spikes-sort.gif)

<strong>Spike train statistics</strong> · 7 s

![Spike train statistics](website/media/block-spikes-train.gif)

<strong>Answer to an event (raster, PSTH)</strong> · 8 s

![Answer to an event (raster, PSTH)](website/media/block-spikes-psth.gif)

<strong>Fast oscillations (ripples, HFO)</strong> · 7 s

![Fast oscillations (ripples, HFO)](website/media/block-ieeg-ripples.gif)

</details>

<details>
<summary><strong>fNIRS</strong> (8)</summary>

<strong>Optical density</strong> · 6 s

![Optical density](website/media/block-fnirs-optical-density.gif)

<strong>Modified Beer–Lambert (HbO/HbR)</strong> · 6 s

![Modified Beer–Lambert (HbO/HbR)](website/media/block-fnirs-mbll.gif)

<strong>Scalp coupling index</strong> · 6 s

![Scalp coupling index](website/media/block-fnirs-sci.gif)

<strong>Motion artifact correction</strong> · 6 s

![Motion artifact correction](website/media/block-fnirs-motion-correct.gif)

<strong>Short-channel regression</strong> · 6 s

![Short-channel regression](website/media/block-fnirs-short-channel.gif)

<strong>Block average</strong> · 6 s

![Block average](website/media/block-fnirs-block-average.gif)

<strong>GLM with canonical HRF</strong> · 10 s

![GLM with canonical HRF](website/media/block-fnirs-glm.gif)

<strong>Canonical HRF</strong> · 6 s

![Canonical HRF](website/media/block-fnirs-hrf.gif)

</details>

<details>
<summary><strong>fMRI / MRI</strong> (9)</summary>

<strong>BOLD preprocessing</strong> · 7 s

![BOLD preprocessing](website/media/block-fmri-preprocess.gif)

<strong>Motion metrics (FD, DVARS)</strong> · 6 s

![Motion metrics (FD, DVARS)](website/media/block-fmri-motion.gif)

<strong>Scrub high-motion volumes</strong> · 6 s

![Scrub high-motion volumes](website/media/block-fmri-scrub.gif)

<strong>ALFF / fALFF</strong> · 6 s

![ALFF / fALFF](website/media/block-fmri-alff.gif)

<strong>Task GLM (canonical HRF)</strong> · 8 s

![Task GLM (canonical HRF)](website/media/block-fmri-glm.gif)

<strong>Seed-based connectivity</strong> · 7 s

![Seed-based connectivity](website/media/block-fmri-seed-connectivity.gif)

<strong>T2* / T1 relaxometry fit</strong> · 8 s

![T2* / T1 relaxometry fit](website/media/block-mri-relaxometry.gif)

<strong>MRI slice viewer</strong> · 8 s

![MRI slice viewer](website/media/block-mri-slice.gif)

<strong>k-space reconstruction (2-D IFFT)</strong> · 8 s

![k-space reconstruction (2-D IFFT)](website/media/block-mri-kspace.gif)

</details>

<details>
<summary><strong>Eyes</strong> (3)</summary>

<strong>Blinks</strong> · 7 s

![Blinks](website/media/block-eye-blinks.gif)

<strong>Saccades and fixations</strong> · 7 s

![Saccades and fixations](website/media/block-eye-saccades.gif)

<strong>Pupil: blinks out, answer to events</strong> · 7 s

![Pupil: blinks out, answer to events](website/media/block-eye-pupil.gif)

</details>

<details>
<summary><strong>General</strong> (1)</summary>

<strong>Peak detection</strong> · 6 s

![Peak detection](website/media/block-peaks-general.gif)

</details>

<details>
<summary><strong>PPG</strong> (6)</summary>

<strong>Pulse detection (PPG)</strong> · 7 s

![Pulse detection (PPG)](website/media/block-ppg-pulses.gif)

<strong>Pulse morphology</strong> · 8 s

![Pulse morphology](website/media/block-ppg-morphology.gif)

<strong>Pulse quality (template match)</strong> · 6 s

![Pulse quality (template match)](website/media/block-ppg-quality.gif)

<strong>SpO2 (red + infrared)</strong> · 7 s

![SpO2 (red + infrared)](website/media/block-ppg-spo2.gif)

<strong>Pulse arrival time (ECG → PPG)</strong> · 7 s

![Pulse arrival time (ECG → PPG)](website/media/block-ppg-pat.gif)

<strong>Respiration from PPG</strong> · 7 s

![Respiration from PPG](website/media/block-ppg-derived-respiration.gif)

</details>

<details>
<summary><strong>EMG</strong> (15)</summary>

<strong>EMG envelope</strong> · 6 s

![EMG envelope](website/media/block-emg-envelope.gif)

<strong>EMG RMS</strong> · 6 s

![EMG RMS](website/media/block-emg-rms.gif)

<strong>EMG onset detection</strong> · 6 s

![EMG onset detection](website/media/block-emg-onsets.gif)

<strong>EMG median frequency</strong> · 7 s

![EMG median frequency](website/media/block-emg-median-frequency.gif)

<strong>EMG feature set</strong> · 8 s

![EMG feature set](website/media/block-emg-features.gif)

<strong>Fatigue (median-frequency slope)</strong> · 6 s

![Fatigue (median-frequency slope)](website/media/block-emg-fatigue.gif)

<strong>Normalise to MVC</strong> · 7 s

![Normalise to MVC](website/media/block-emg-normalise-mvc.gif)

<strong>Co-contraction index</strong> · 6 s

![Co-contraction index](website/media/block-emg-cocontraction.gif)

<strong>Remove ECG from EMG (template)</strong> · 6 s

![Remove ECG from EMG (template)](website/media/block-emg-remove-ecg.gif)

<strong>Muscle synergies (NMF)</strong> · 6 s

![Muscle synergies (NMF)](website/media/block-emg-synergies.gif)

<strong>Teager-Kaiser energy</strong> · 7 s

![Teager-Kaiser energy](website/media/block-emg-energy.gif)

<strong>Activity over the movement cycle</strong> · 7 s

![Activity over the movement cycle](website/media/block-emg-cycles.gif)

<strong>Speed along the muscle fibres</strong> · 8 s

![Speed along the muscle fibres](website/media/block-emg-conduction.gif)

<strong>Turns and amplitudes (needle EMG)</strong> · 8 s

![Turns and amplitudes (needle EMG)](website/media/block-emg-turns.gif)

<strong>Stimulated nerve (M and H wave)</strong> · 7 s

![Stimulated nerve (M and H wave)](website/media/block-emg-evoked.gif)

</details>

<details>
<summary><strong>Movement &amp; gait</strong> (8)</summary>

<strong>Movement strength (all axes)</strong> · 7 s

![Movement strength (all axes)](website/media/block-motion-strength.gif)

<strong>Steps and cadence</strong> · 6 s

![Steps and cadence](website/media/block-motion-steps.gif)

<strong>Regularity and symmetry of walking</strong> · 7 s

![Regularity and symmetry of walking](website/media/block-motion-gait.gif)

<strong>Activity levels (minutes)</strong> · 7 s

![Activity levels (minutes)](website/media/block-motion-activity.gif)

<strong>Tremor (frequency, size)</strong> · 7 s

![Tremor (frequency, size)](website/media/block-motion-tremor.gif)

<strong>Posture (lean, pitch, roll)</strong> · 7 s

![Posture (lean, pitch, roll)](website/media/block-motion-posture.gif)

<strong>Balance (centre of pressure)</strong> · 7 s

![Balance (centre of pressure)](website/media/block-motion-balance.gif)

<strong>Jump height and power</strong> · 6 s

![Jump height and power](website/media/block-motion-jump.gif)

</details>

<details>
<summary><strong>ECG</strong> (11)</summary>

<strong>R-peak detection (Pan–Tompkins)</strong> · 6 s

![R-peak detection (Pan–Tompkins)](website/media/block-ecg-rpeaks.gif)

<strong>ECG signal quality</strong> · 6 s

![ECG signal quality](website/media/block-ecg-quality.gif)

<strong>Average beat</strong> · 6 s

![Average beat](website/media/block-ecg-template-beat.gif)

<strong>Breathing from the ECG</strong> · 7 s

![Breathing from the ECG](website/media/block-ecg-respiration.gif)

<strong>R-peaks (Hamilton / Elgendi)</strong> · 6 s

![R-peaks (Hamilton / Elgendi)](website/media/block-ecg-detect.gif)

<strong>Heart rate signal</strong> · 7 s

![Heart rate signal](website/media/block-ecg-heart-rate.gif)

<strong>Resting heart rate</strong> · 8 s

![Resting heart rate](website/media/block-ecg-resting-hr.gif)

<strong>Heart-rate recovery</strong> · 6 s

![Heart-rate recovery](website/media/block-ecg-hr-recovery.gif)

<strong>Intervals: QRS, QT/QTc, PR, ST</strong> · 7 s

![Intervals: QRS, QT/QTc, PR, ST](website/media/block-ecg-intervals.gif)

<strong>Beat classification (RR + shape)</strong> · 7 s

![Beat classification (RR + shape)](website/media/block-ecg-classify-beats.gif)

<strong>Arrhythmia screen (research)</strong> · 8 s

![Arrhythmia screen (research)](website/media/block-ecg-arrhythmia-screen.gif)

</details>

<details>
<summary><strong>HRV</strong> (11)</summary>

<strong>RR artifact correction</strong> · 7 s

![RR artifact correction](website/media/block-hrv-clean.gif)

<strong>Time-domain HRV</strong> · 6 s

![Time-domain HRV](website/media/block-hrv-time-domain.gif)

<strong>Frequency-domain HRV</strong> · 7 s

![Frequency-domain HRV](website/media/block-hrv-frequency-domain.gif)

<strong>Nonlinear HRV</strong> · 7 s

![Nonlinear HRV](website/media/block-hrv-nonlinear.gif)

<strong>Geometric HRV (triangular index, TINN)</strong> · 6 s

![Geometric HRV (triangular index, TINN)](website/media/block-hrv-geometric.gif)

<strong>Nonlinear HRV (DFA, entropies, fractal)</strong> · 8 s

![Nonlinear HRV (DFA, entropies, fractal)](website/media/block-hrv-nonlinear-extended.gif)

<strong>Multiscale entropy</strong> · 6 s

![Multiscale entropy](website/media/block-hrv-mse.gif)

<strong>Time-varying HRV</strong> · 6 s

![Time-varying HRV](website/media/block-hrv-time-varying.gif)

<strong>Long-term HRV (SDANN, ULF)</strong> · 6 s

![Long-term HRV (SDANN, ULF)](website/media/block-hrv-long-term.gif)

<strong>Frequency-domain HRV (Lomb–Scargle)</strong> · 7 s

![Frequency-domain HRV (Lomb–Scargle)](website/media/block-hrv-frequency-lomb.gif)

<strong>Respiratory sinus arrhythmia (peak–valley)</strong> · 7 s

![Respiratory sinus arrhythmia (peak–valley)](website/media/block-hrv-rsa.gif)

</details>

<details>
<summary><strong>Blood pressure &amp; flow</strong> (5)</summary>

<strong>Pressure of every beat</strong> · 6 s

![Pressure of every beat](website/media/block-bp-beats.gif)

<strong>Shape of the pressure wave</strong> · 7 s

![Shape of the pressure wave](website/media/block-bp-waveform.gif)

<strong>Baroreflex sensitivity</strong> · 7 s

![Baroreflex sensitivity](website/media/block-bp-baroreflex.gif)

<strong>Impedance cardiography (PEP, LVET, stroke volume)</strong> · 8 s

![Impedance cardiography (PEP, LVET, stroke volume)](website/media/block-icg-beats.gif)

<strong>Pressure from a cuff (oscillometry)</strong> · 7 s

![Pressure from a cuff (oscillometry)](website/media/block-bp-cuff.gif)

</details>

<details>
<summary><strong>Heart sounds (PCG)</strong> (2)</summary>

<strong>Shannon energy envelope</strong> · 6 s

![Shannon energy envelope](website/media/block-pcg-envelope.gif)

<strong>S1/S2 segmentation &amp; murmur features</strong> · 8 s

![S1/S2 segmentation &amp; murmur features](website/media/block-pcg-s1s2.gif)

</details>

<details>
<summary><strong>Respiration</strong> (7)</summary>

<strong>Breath detection &amp; rate</strong> · 7 s

![Breath detection &amp; rate](website/media/block-resp-breaths.gif)

<strong>Respiratory rate signal</strong> · 6 s

![Respiratory rate signal](website/media/block-resp-rate-signal.gif)

<strong>Apnoea-like events (research)</strong> · 7 s

![Apnoea-like events (research)](website/media/block-resp-apnoea.gif)

<strong>Tidal volume and ventilation</strong> · 6 s

![Tidal volume and ventilation](website/media/block-resp-volumes.gif)

<strong>Lung function test (FEV1, FVC)</strong> · 8 s

![Lung function test (FEV1, FVC)](website/media/block-resp-spirometry.gif)

<strong>CO2 of every breath (capnogram)</strong> · 7 s

![CO2 of every breath (capnogram)](website/media/block-resp-capnogram.gif)

<strong>Oxygen falls (desaturations)</strong> · 7 s

![Oxygen falls (desaturations)](website/media/block-resp-desaturation.gif)

</details>

<details>
<summary><strong>Lung sounds</strong> (2)</summary>

<strong>Crackles &amp; wheezes</strong> · 7 s

![Crackles &amp; wheezes](website/media/block-lung-adventitious.gif)

<strong>Breath cycles from sound</strong> · 6 s

![Breath cycles from sound](website/media/block-lung-breath-cycles.gif)

</details>

<details>
<summary><strong>Audio &amp; speech</strong> (15)</summary>

<strong>Frame features (RMS, ZCR, spectral)</strong> · 7 s

![Frame features (RMS, ZCR, spectral)](website/media/block-audio-features.gif)

<strong>MFCC</strong> · 6 s

![MFCC](website/media/block-audio-mfcc.gif)

<strong>Pitch (f0), jitter &amp; shimmer</strong> · 7 s

![Pitch (f0), jitter &amp; shimmer](website/media/block-audio-pitch.gif)

<strong>Formants (LPC)</strong> · 8 s

![Formants (LPC)](website/media/block-audio-formants.gif)

<strong>Voice / sound activity</strong> · 6 s

![Voice / sound activity](website/media/block-audio-activity.gif)

<strong>Loudness &amp; clipping</strong> · 6 s

![Loudness &amp; clipping](website/media/block-audio-loudness.gif)

<strong>Spectral subtraction denoise</strong> · 7 s

![Spectral subtraction denoise](website/media/block-audio-denoise.gif)

<strong>Gammatone cepstral coefficients with deltas</strong> · 9 s

![Gammatone cepstral coefficients with deltas](website/media/block-audio-gtcc.gif)

<strong>Spectral descriptors per frame (centroid, spread, skewness, kurtosis, entropy, crest, slope, decrease, flatness, rolloff)</strong> · 9 s

![Spectral descriptors per frame (centroid, spread, skewness, kurtosis, entropy, crest, slope, decrease, flatness, rolloff)](website/media/block-audio-descriptors.gif)

<strong>Pitch by PEF, cepstrum, LHS or SRH with harmonic ratio</strong> · 9 s

![Pitch by PEF, cepstrum, LHS or SRH with harmonic ratio](website/media/block-audio-pitch-methods.gif)

<strong>Integrated loudness (ITU-R BS.1770 / EBU R128)</strong> · 9 s

![Integrated loudness (ITU-R BS.1770 / EBU R128)](website/media/block-audio-loudness-bs1770.gif)

<strong>Frequency weighting (A, C, K)</strong> · 8 s

![Frequency weighting (A, C, K)](website/media/block-audio-weighting.gif)

<strong>Octave and third-octave band levels</strong> · 7 s

![Octave and third-octave band levels](website/media/block-audio-bands.gif)

<strong>Auditory filter banks (gammatone, mel, bark, ERB)</strong> · 7 s

![Auditory filter banks (gammatone, mel, bark, ERB)](website/media/block-audio-filterbank.gif)

<strong>Time stretch / pitch shift (phase vocoder)</strong> · 8 s

![Time stretch / pitch shift (phase vocoder)](website/media/block-audio-time-pitch.gif)

</details>

<details>
<summary><strong>Sleep &amp; daily rhythm</strong> (4)</summary>

<strong>Summary of a night (hypnogram)</strong> · 7 s

![Summary of a night (hypnogram)](website/media/block-sleep-night.gif)

<strong>Sleep from wrist movement</strong> · 6 s

![Sleep from wrist movement](website/media/block-sleep-wrist.gif)

<strong>Daily rhythm (cosinor)</strong> · 7 s

![Daily rhythm (cosinor)](website/media/block-rhythm-cosinor.gif)

<strong>Rest and activity (IS, IV, L5, M10)</strong> · 6 s

![Rest and activity (IS, IV, L5, M10)](website/media/block-rhythm-rest-activity.gif)

</details>

<details>
<summary><strong>EDA</strong> (4)</summary>

<strong>Tonic / phasic decomposition</strong> · 6 s

![Tonic / phasic decomposition](website/media/block-eda-decompose.gif)

<strong>Skin conductance responses</strong> · 7 s

![Skin conductance responses](website/media/block-eda-scr.gif)

<strong>Event-related SCR</strong> · 6 s

![Event-related SCR](website/media/block-eda-event-related.gif)

<strong>EDA artifact check</strong> · 6 s

![EDA artifact check](website/media/block-eda-artifacts.gif)

</details>

<details>
<summary><strong>Glucose &amp; stomach</strong> (2)</summary>

<strong>Glucose: time in range, variability</strong> · 6 s

![Glucose: time in range, variability](website/media/block-glucose-metrics.gif)

<strong>Slow waves of the stomach (EGG)</strong> · 7 s

![Slow waves of the stomach (EGG)](website/media/block-stomach-rhythm.gif)

</details>

<details>
<summary><strong>Figures &amp; plots</strong> (14)</summary>

<strong>Plot (line / scatter / stem / stairs / area / bar)</strong> · 11 s

![Plot (line / scatter / stem / stairs / area / bar)](website/media/block-plot-signal.gif)

<strong>Plot spectrum</strong> · 8 s

![Plot spectrum](website/media/block-plot-spectrum.gif)

<strong>Plot y against x (second input)</strong> · 8 s

![Plot y against x (second input)](website/media/block-plot-xy.gif)

<strong>Histogram plot</strong> · 7 s

![Histogram plot](website/media/block-plot-histogram.gif)

<strong>Error-bar plot (mean ± spread per window)</strong> · 7 s

![Error-bar plot (mean ± spread per window)](website/media/block-plot-errorbar.gif)

<strong>Image / heat map plot</strong> · 9 s

![Image / heat map plot](website/media/block-plot-image.gif)

<strong>Polar plot / rose plot</strong> · 8 s

![Polar plot / rose plot](website/media/block-plot-polar.gif)

<strong>Box plot (one box per channel, window or row)</strong> · 10 s

![Box plot (one box per channel, window or row)](website/media/block-plot-boxplot.gif)

<strong>Pie chart (share of each value, channel energy or value band)</strong> · 11 s

![Pie chart (share of each value, channel energy or value band)](website/media/block-plot-pie.gif)

<strong>Arrow plot of two signals (quiver / compass / trajectory)</strong> · 11 s

![Arrow plot of two signals (quiver / compass / trajectory)](website/media/block-plot-quiver.gif)

<strong>3-D line plot (plot3)</strong> · 11 s

![3-D line plot (plot3)](website/media/block-plot-plot3.gif)

<strong>Surface, mesh and contour plots of a matrix</strong> · 11 s

![Surface, mesh and contour plots of a matrix](website/media/block-plot-surface.gif)

<strong>Reference lines and text (xline / yline / text)</strong> · 9 s

![Reference lines and text (xline / yline / text)](website/media/block-plot-reference.gif)

<strong>Figure properties (size, font, palette)</strong> · 10 s

![Figure properties (size, font, palette)](website/media/block-plot-figure.gif)

</details>

<details>
<summary><strong>Measurements</strong> (9)</summary>

<strong>Signal levels (peak-to-peak, RMS, crest, state levels, zero-crossing rate)</strong> · 10 s

![Signal levels (peak-to-peak, RMS, crest, state levels, zero-crossing rate)](website/media/block-measure-levels.gif)

<strong>Transitions and pulses (rise/fall time, overshoot, duty cycle)</strong> · 10 s

![Transitions and pulses (rise/fall time, overshoot, duty cycle)](website/media/block-measure-transitions.gif)

<strong>Spectral measurements (mean/median frequency, bandwidth, THD, SNR, SFDR)</strong> · 9 s

![Spectral measurements (mean/median frequency, bandwidth, THD, SNR, SFDR)](website/media/block-measure-spectral.gif)

<strong>Change points and CUSUM</strong> · 11 s

![Change points and CUSUM](website/media/block-measure-change-points.gif)

<strong>Align two signals (delay, DTW, template search)</strong> · 10 s

![Align two signals (delay, DTW, template search)](website/media/block-measure-alignment.gif)

<strong>Envelopes and time-varying descriptors</strong> · 10 s

![Envelopes and time-varying descriptors](website/media/block-measure-envelope.gif)

<strong>Window as a signal with its metrics</strong> · 10 s

![Window as a signal with its metrics](website/media/block-measure-window-metrics.gif)

<strong>Time–frequency ridge</strong> · 10 s

![Time–frequency ridge](website/media/block-measure-ridge.gif)

<strong>Table of events with signal values</strong> · 9 s

![Table of events with signal values](website/media/block-measure-event-table.gif)

</details>

<details>
<summary><strong>Wavelets</strong> (9)</summary>

<strong>Wavelet decomposition (all families, extension modes, components)</strong> · 11 s

![Wavelet decomposition (all families, extension modes, components)](website/media/block-wavelet-decompose.gif)

<strong>Wavelet denoising (SURE, minimax, universal; hard/soft)</strong> · 10 s

![Wavelet denoising (SURE, minimax, universal; hard/soft)](website/media/block-wavelet-denoise.gif)

<strong>MODWT / SWT and multiresolution analysis</strong> · 10 s

![MODWT / SWT and multiresolution analysis](website/media/block-wavelet-modwt.gif)

<strong>Wavelet packets and best basis</strong> · 11 s

![Wavelet packets and best basis](website/media/block-wavelet-packets.gif)

<strong>Continuous wavelet transform (Morse, Morlet, bump) with inverse</strong> · 10 s

![Continuous wavelet transform (Morse, Morlet, bump) with inverse](website/media/block-wavelet-cwt.gif)

<strong>Wavelet coherence between two signals</strong> · 10 s

![Wavelet coherence between two signals](website/media/block-wavelet-coherence.gif)

<strong>Wavelet synchrosqueezed transform</strong> · 10 s

![Wavelet synchrosqueezed transform](website/media/block-wavelet-synchrosqueeze.gif)

<strong>Wavelet and scaling functions, filters and centre frequency</strong> · 10 s

![Wavelet and scaling functions, filters and centre frequency](website/media/block-wavelet-function.gif)

<strong>2-D wavelet transform and denoising of an image</strong> · 9 s

![2-D wavelet transform and denoising of an image](website/media/block-wavelet-image.gif)

</details>

<details>
<summary><strong>Control systems</strong> (1)</summary>

<strong>Transfer-function analysis (Bode, Nyquist, Nichols, step, impulse, lsim, root locus, margins, c2d/d2c, connections)</strong> · 10 s

![Transfer-function analysis (Bode, Nyquist, Nichols, step, impulse, lsim, root locus, margins, c2d/d2c, connections)](website/media/block-control-analyze.gif)

</details>

<details>
<summary><strong>Image (MRI slices)</strong> (10)</summary>

<strong>Image filter (Gaussian, mean, median, std, range, entropy, Sobel, Laplacian, custom kernel)</strong> · 9 s

![Image filter (Gaussian, mean, median, std, range, entropy, Sobel, Laplacian, custom kernel)](website/media/block-image-filter.gif)

<strong>Contrast (imadjust, histogram equalisation, CLAHE)</strong> · 8 s

![Contrast (imadjust, histogram equalisation, CLAHE)](website/media/block-image-contrast.gif)

<strong>Threshold and morphology</strong> · 9 s

![Threshold and morphology](website/media/block-image-threshold.gif)

<strong>Connected regions and their properties</strong> · 9 s

![Connected regions and their properties](website/media/block-image-regions.gif)

<strong>Resize, rotate, translate, transpose</strong> · 7 s

![Resize, rotate, translate, transpose](website/media/block-image-geometry.gif)

<strong>Edges and gradients (Canny, Sobel)</strong> · 7 s

![Edges and gradients (Canny, Sobel)](website/media/block-image-edges.gif)

<strong>Distance transform</strong> · 7 s

![Distance transform](website/media/block-image-distance.gif)

<strong>Register two images (translation by phase correlation)</strong> · 8 s

![Register two images (translation by phase correlation)](website/media/block-image-register.gif)

<strong>Region-of-interest statistics</strong> · 9 s

![Region-of-interest statistics](website/media/block-image-roi.gif)

<strong>Image histogram</strong> · 6 s

![Image histogram](website/media/block-image-histogram.gif)

</details>

<details>
<summary><strong>MATLAB script</strong> (1)</summary>

<strong>MATLAB script</strong> · 11 s

![MATLAB script](website/media/block-script-matlab.gif)

</details>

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
