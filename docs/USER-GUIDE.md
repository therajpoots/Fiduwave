# User guide

This guide describes the whole program in the order in which you meet it. To learn by watching, press
**Tutorials** in the toolbar: 97 of them play in your own window. For the first steps read
`docs/GET-STARTED.md`; for what the program cannot do read `docs/LIMITS.md`.

## Tutorial controls

Playback at 1x now takes half the original time. Press `+` or `-` to change speed, Space to pause or resume, and Esc to leave the lesson. The website also has playback controls. A GIF has fixed timing; open the video for speed control.

## The window

The first screen offers four things: open a recording, make a test signal, use the command window,
watch a tutorial. Below them are sample recordings and the files you opened last. If you worked before,
*Go on where you stopped* brings back the recording, the pipeline, the script and the layout.

Above the panes are the menus, the toolbar and eight **workspaces**: Project, Import, Sync, Clean,
Analyse, Script, Trust and Report. A workspace is only an arrangement of panes for one kind of work;
the recording and the pipeline stay the same. The line at the bottom shows the **main result**, how much
of the data was kept, and what the program did last.

Every pane is a tab. Drag it to another place, pull at the gap between two panes to resize them,
double-click the tab to see one pane alone. *View > Windows* opens and closes panes, *View > Reset
layout* puts everything back. The theme is dark or light, and `Ctrl` with plus or minus changes the
size of all text.

| Pane | What it shows |
|---|---|
| Signals | the channels with their kind, rate and length, the context (species, mains, electrode site), the check of the timestamps, the events |
| Node library | all blocks by category, with a search |
| Timeline | the raw signal, the result of the chosen step and what it removed, one above the other; events, detected points, quality |
| Node editor | the pipeline |
| Inspector | settings and results of the chosen step, the main result, the conclusion check |
| Values | every number of the chosen step with its unit and meaning |
| Figures | plots made by plot blocks, by analysis blocks and by scripts |
| Heat map, Spectrum, Curve, Poincaré, Histogram, Response, Pole-zero | the view that fits the chosen step; it comes forward by itself |
| Findings | what the validity rules say about this run |
| Trust card | can you believe the main result? |
| Report | the report before you save it |
| Sync | bring a second device onto the same clock |
| Commands, Script editor, Variables | the script language |
| Help | explains what is under the pointer |

## Open a recording

Press **Open** (`Ctrl+O`) or drop a file on the window. The program reads CSV and text, including the
exports of AcqKnowledge, LabChart, OpenSignals, OpenBCI, Shimmer, Polar and Empatica; Excel; MATLAB
`.mat` (saved with `-v7` or older); EEGLAB `.set`; EDF, EDF+ and BDF; WFDB (PhysioNet); BrainVision;
WAV; NIfTI; NumPy `.npy`; raw numbers; and its own JSON. The file itself is never changed, and its
checksum goes into every report.

When a file does not say how fast it was sampled, a window asks. It shows the first rows, guesses names,
kinds and units, and tells which heart rate each sampling rate would give, so that a wrong one is seen
at once. *Import settings* in the pane Signals opens this window again later.

*Test signal* makes one of 13 kinds of signal from a computer model. The true answer is known and marked,
which is a good way to learn a method or to check a pipeline.

### Heartbeat interval files

A list of intervals is not a uniformly sampled waveform. Select the heartbeat interval option on import, confirm the time unit and inspect the correction percentage. On the command line use `--fs intervals` for interval lists. Do not use this option for ECG amplitudes or absolute beat timestamps.

## Build a pipeline

A pipeline is a chain of steps. Each step takes one input on its left and gives one result on its right.
**Templates** holds 59 ready pipelines, grouped by signal. To build your own:

- Click a block in the node library: it comes behind the chosen step. Drag it onto the canvas to put it
  where you want, or onto a wire to put it in between.
- Or double-click the empty canvas and type what you need, such as *notch* or *remove mains hum*.
- Drag from the right side of a step to the left side of another to connect them. What does not fit is
  refused with the reason.
- A step that cannot use its input turns red and says what it needs. The Inspector offers the steps that
  would give it; one click repairs the pipeline.
- Double-click a step for all its options, with their explanation, default, limits and the alternatives
  that the robustness test tries.
- Some blocks compare two signals. Choose the second one in their settings; its wire is dashed.

`Ctrl+D` copies a step with its settings, *Enable/disable* leaves a step out without removing it, and
`Ctrl+Z` takes back anything.

## Run it

Press **Run** (`F5`). With **Live** switched on, every change runs by itself. *Stop* ends a long job; the
last result stays on the screen.

Before anything is computed, the **validity rules** look at the pipeline and the recording. A rule can
*note* something, *warn*, or *block* the run, for example when a filter limit lies above half the sampling
rate. The pane Findings says what is wrong and what to do. If you have a good reason, you can override
a rule; the reason is printed in the report.

A step may also refuse to answer: heart rate variability is not computed during atrial fibrillation,
because the number would describe the arrhythmia.

## Can you trust the number?

The **trust card** shows the main result with the share of the data that was used, the beats that were
corrected, and the rules that were broken. The program chooses the main result itself (the first number
of the last step that measures something) until you choose another one in the Inspector.

**Robustness** repeats the analysis with other settings that are also reasonable. The card then shows the
range of all results and which setting moves them most: that is the choice to justify in your methods.

Under *Conclusion check* you can write the sentence that matters to you, such as *RMSSD > 20*. The card
says in how many of the variants it holds.

## Save and share

- **Report** writes a folder: the report, every number, the settings, the checksum of the recording, the
  text for your methods section, the figures and a Python script that repeats the analysis.
- **Python** writes only the script. It needs NumPy and SciPy. Blocks without an equivalent there are
  written as comments, so that nothing is hidden.
- `Ctrl+S` saves the pipeline as a small text file that can be read, compared and sent to others.
- *File > Batch run on a folder* runs the pipeline on every recording of a folder. One table shows the
  main result of each; a click on a name opens it.
- Figures are saved as SVG or as PNG with 150 to 600 dots per inch, in the width of a journal column.

## Two devices, two clocks

The workspace **Sync** lines up a second recording of the same heart. The program finds the difference
in start time and in clock speed from the heartbeats that both recorded, and tells how exact the result
is and for which analyses that is enough.

## Commands and scripts

The program understands the MATLAB language. The recording is there as `x` (the chosen channel), `t`,
`fs` and `rec`; the results of the pipeline are in `results.<step>`. Type into the pane Commands, or write
a script and run it with `F9`. `Tab` completes names, `help name` explains a function, `lookfor word` finds
one. 817 functions are built in: matrices, texts, cells and structures, files, filters, spectra, wavelets,
statistics, optimisation and plots. `docs/MATLAB-COVERAGE.md` lists them, and `docs/LIMITS.md` says what
is different.

The block *MATLAB script* runs a script as a step of the pipeline. What it leaves in `y` goes on to the
next step.

## Help

Rest the pointer on anything. A box says what it is, what it is for, what it does right now with your
settings, and what to watch out for. Choose at the bottom right how much you want to read: Student,
Researcher, Expert or Off. *Search help* finds a tool when you know what you want but not its name.
*Help > Keyboard and mouse* lists every shortcut.

**Guided** mode hides the settings that are rarely needed, **Expert** mode shows all of them and the notes
of the rules.

## The command line

`fiduwave.exe` does the same without a window. `fiduwave --help` and `fiduwave <command> --help` explain
everything.

```
fiduwave import   file.csv --fs 250            what is in the file?
fiduwave synth    ecg --duration 300 --out ecg.csv
fiduwave templates                             fiduwave blocks        fiduwave rules
fiduwave check    hrv_short_term ecg.csv       only the rules
fiduwave run      hrv_short_term ecg.csv --robust --out report
fiduwave batch    hrv_short_term folder --out reports
fiduwave plot     figure_ecg_overview ecg.csv --out figures
fiduwave script   analysis.m ecg.csv --out figures
fiduwave sync     first.csv second.csv
fiduwave export-python hrv_short_term --out repeat.py
fiduwave bench    --dir sample-data/mitdb --method all
fiduwave help-search remove mains hum
```

The desktop program takes options as well, for example
`fiduwave-app --open ecg.csv --template hrv_short_term --run --tab Trust`.

## What the program stores

Settings, the list of recent files and the last session are in `%LOCALAPPDATA%\Fiduwave`. The session
holds the path of the recording, not its data. Nothing leaves your computer: there is no network code in
the program. Delete the folder to forget everything.
