# Get started

You need a computer with Windows 10 or 11 (64 bit) and a graphics driver with OpenGL. You do not
need an account, a network, Python or MATLAB.

## Install

[Download the portable Windows x64 archive](~/download/fiduwave-0.1.0-windows-x64.zip)

There is nothing to install. Unpack the archive into a folder of your own, for example on a USB
stick, and start `fiduwave-app.exe`. The folder also holds the command line program `fiduwave.exe`
and the folder `sample-data` with recordings to try.

[SHA-256 checksum](~/download/fiduwave-0.1.0-windows-x64.zip.sha256)

This preview is unsigned. Verify the source and checksum before running it. If in doubt, build it from reviewed source instead.

If the window stays white on a laptop with two graphics chips, open *Graphics settings* in Windows
and give `fiduwave-app.exe` the dedicated chip.

## Your first result

{film: start-first-result | From a recording to a checked result}

1. Under **Recordings of people**, choose **EEG, closed eyes**. This opens a one-minute, 64-channel example.
2. Choose **Templates** and **Band powers and connectivity**. In Signals, select **Oz**, at the back of the head.
3. Press **Run** or `F5`. Select **bands**, then **Values**. Compare relative alpha power with the peak near 10 Hz in the spectrum.
4. In **Trust**, check the warnings and how much data was used. Press **Test the robustness** to see the range under alternative settings. A narrow range does not rule out bias.
5. Open **EEG, open eyes**, repeat with the same channel and compare. For a different example, start **Needle EMG, healthy** and inspect turns and amplitudes.
6. Use **Report** to keep settings, checksums and results. Python export only reproduces supported steps; read the comments for omitted operations.

Point at anything that you do not know. A box explains what it is, what it is for, and what it does
with your present settings.

## Learn it from the program

Press **Tutorials** in the toolbar. Each tutorial plays in your own window: the program moves the
pointer, presses the buttons and explains every step. You can stop it at any moment and go on by
yourself. The same tutorials are on this site as films.

A good order for the first hour:

1. *Your first trustworthy result*
2. *A tour of the window*
3. *Let the program explain itself*
4. *Build your own pipeline*
5. *The trust card*
6. The film of the signal you work with

## Your own recording

The program opens CSV and text (also as AcqKnowledge, LabChart, OpenSignals, OpenBCI, Shimmer, Polar
and Empatica write it), Excel, MATLAB (`-v7`), EEGLAB, EDF and BDF, WFDB, BrainVision, WAV, NIfTI and
NumPy files. When a file does not say how fast it was sampled, a window asks for the rate and shows
at once whether the heart rate would be possible with it.

After opening, the program shows what it believes each channel is and why. Correct it in the pane
*Signals* if it is wrong: rules and defaults depend on the kind of signal, the mains frequency of
your country and the species. *Import settings* in the same pane lets you rename channels, change
units and choose another time column.

The next time you start the program, *Go on where you stopped* opens the same recording with the
same settings.

## Build it from the source

You need Rust 1.95 or later from https://rustup.rs. Then, in the folder of the project:

```powershell
cargo build --release
.\target\release\fiduwave-app.exe
```

The first build downloads the packages it needs and takes some minutes. After that everything works
without a network. `cargo test --workspace` runs all tests.
