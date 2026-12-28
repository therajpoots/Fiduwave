# Fiduwave architecture

All Rust. One workspace. No network. The engine never depends on the GUI.

```
E:\Projects\Fiduwave
├─ Cargo.toml                 workspace
├─ app/                       fiduwave-app  (eframe desktop interface: theme.rs palettes/fonts/icons, chrome.rs menu bar/toolbar/
│                             status bar/start screen, dock.rs = egui_tiles workspace, console_ui.rs = command window/workspace/
│                             editor, node_editor.rs, figures_ui.rs, views.rs = result windows)
├─ cli/                       fiduwave      (command line)
├─ crates/
│  ├─ signal-model/           Recording, Channel, Unit, SignalType, Event, Gap, QualityStrip, SignalState facts
│  ├─ dsp-core/               filters (IIR all families, FIR window/firls/remez), filtfilt, transforms, wavelets, PSD (Welch,
│  │                          multitaper, AR, Lomb), adaptive, nonlinear, coupling, decomposition, stats, linalg, expr/Taylor, fit
│  ├─ io/                     CSV/TXT, Excel, MAT, WFDB (+ annotations), EDF/EDF+, BrainVision, NPY, WAV, NIfTI, raw, JSON; smart import
│  ├─ biosignal/              ECG, HRV, PPG, EMG, EEG, EDA, respiration, audio, lung, PCG, fNIRS, fMRI packs, synthetic generators
│  ├─ help/                   help registry (TOML, compiled in), levels, templates, search
│  ├─ rules/                  Rule library, Severity, Finding, SignalState, engine
│  ├─ pipeline/               Block definitions + executors, Pipeline TOML, executor, run record, Python export, methods text, templates
│  ├─ robustness/             alternatives → variants → ranges, sensitivity ranking, conclusion stability
│  ├─ provenance/             software info, checksums, trust card rendering, report writers
│  ├─ sync/                   shared clock, event and heartbeat alignment, drift, uncertainty, sufficiency
│  ├─ ml/                     grouped splits with leakage guard, in-fold scaling, logistic baseline, metrics, calibration, abstention, identity test
│  └─ mlang/                  MATLAB-language interpreter: lexer, parser, tree-walking interpreter, value model, 817 built-ins over
│                             dsp-core/io/signal-model, plot model, host helpers (recording as variables)
├─ help-texts/                *.toml, one entry per block/parameter/output/rule/control
├─ reference-tests/           make_fixtures.py (SciPy, development only) + fixtures/*.json
├─ sample-data/               mitdb/ (PhysioNet, ODC-BY), synthetic/
└─ docs/
```

## Data model (`signal-model`)

```rust
Recording { id, source: Option<SourceFile{path,bytes,blake3}>, channels: Vec<Channel>, events: Vec<Event>, gaps: Vec<Gap>, metadata: Metadata }
Channel   { name, signal_type: SignalType, unit: Unit, fs: f64, start_s: f64, data: Vec<f64>, facts: SignalFacts }
Event     { time_s, label, duration_s: Option<f64>, channel: Option<usize>, source: EventSource }
Gap       { start_s, end_s, reason: GapReason, filled: bool }
Metadata  { subject, session, device, species: Species, mains_hz: Option<f64>, electrode_site, filters_applied, notes }
SignalFacts (what we know about a signal; propagated and updated by every block):
  band: Option<(f64,f64)>  passband after filtering  (low = highest high-pass, high = lowest low-pass)
  zero_phase: bool, rectified: bool, antialiased_to: Option<f64>, notch_hz: Vec<f64>,
  epoched: bool, kind: DataKind { Samples | Peaks | RrIntervals | Spectrum | Scalars }
```

## Block contract (`pipeline`)

A block is a `BlockDef`:

```rust
BlockDef { id, version, name, category, citation, inputs: Vec<DataKind>, output: DataKind,
           params: Vec<ParamDef{ id, default: ParamValue, alternatives: Vec<ParamValue>, min, max, help_id }>,
           requires: Vec<RuleRef>,   // rule ids evaluated for this block
           guarantees: fn(&SignalFacts, &Params) -> SignalFacts,
           run: fn(&Inputs, &Params, &Ctx) -> Result<Value, BlockError>,
           python: fn(&Params, in_var, out_var) -> String, // E2
           methods: fn(&Params) -> String }                // E5
```

Blocks live in `crates/pipeline/src/blocks/*.rs`, one file each. The registry is a function `registry()`
returning all `BlockDef`s; the L8 test walks it and demands help for every id/param/output.

## Pipeline file (TOML)

```toml
[pipeline]
name = "Short-term HRV from ECG"
version = 1
target = "hrv_time.rmssd"      # the main output shown in the trust bar

[[step]]
id = "filt"
block = "filter.bandpass"
input = "ecg"                   # "ecg" = channel of the recording; otherwise a step id
enabled = true
[step.params]
low_hz = 0.5
high_hz = 40.0
order = 4
design = "butterworth"
zero_phase = true

[[step]]
id = "peaks"
block = "ecg.rpeaks"
input = "filt"

[[override]]
rule = "ECG-009"
reason = "Device cannot sample faster; result reported as exploratory."
```

## Execution

1. Resolve the DAG by `input` references; topological order.
2. **Static check**: propagate `SignalFacts` from the input channel through `guarantees`, evaluating each block's `requires` rules with the parameters. Any `Block` finding without an override stops the run before computing (F1).
3. **Run** each step; after each step, evaluate the dynamic rules (facts that depend on data: duration, rhythm, corrected beats %, kept %, breathing rate, mains peak).
4. Produce a `RunRecord` (E1) with every intermediate `Value`, findings, overrides and outputs.
5. Robustness (F2) reruns steps 1–4 for every variant in parallel.
6. Trust card (F3) composes value + range + kept % + findings + sync error + stability verdict.

## Values

```rust
Value::Signal(Channel)                        samples at fs
Value::Peaks{ idx: Vec<usize>, fs }           sample indices
Value::Rr{ t_s: Vec<f64>, rr_ms: Vec<f64>, corrected_pct, n_removed, rhythm }
Value::Spectrum{ f_hz, pxx, unit }
Value::Scalars(BTreeMap<String, Scalar{value, unit, help_id}>)
Value::Refused{ reason }                      F9
```

## Help (`help`)

`help-texts/*.toml` compiled in with `include_str!`. Entry:

```toml
[entries."filter.bandpass"]
name = "Band-pass filter"
what = "Keeps only the range between two frequencies."
purpose = "Keeping the part of the signal you care about."
right_now = "This keeps {low_hz} to {high_hz} Hz. Your signal is sampled at {fs} Hz, so the highest allowed cutoff is {nyquist} Hz."
watch_out = "The right range depends on the signal type."
learn_more = "..."     # markdown, offline
student = "..."        # optional simpler wording
expert = "..."         # optional terse wording
```

`help::render(id, &vars, level)` fills `{placeholders}` from a `HashMap` (never free text).

## Offline guarantee

`tests/offline_guard.rs` (workspace test) reads `Cargo.lock` and fails if any crate from a deny-list of
networking crates is present. The app also has no feature that opens a URL.

## Numeric conventions

- Time in seconds (`f64`), frequencies in Hz, RR in ms, amplitudes in the channel's `Unit`.
- Filters are designed as second-order sections; `sosfiltfilt` reproduces SciPy padding.
- Welch: Hann window, 50% overlap, `density` scaling, one-sided.
- HRV: SDNN uses the sample standard deviation (ddof = 1); RMSSD = √(mean(ΔRR²)); pNN50 = 100·#(|ΔRR| > 50 ms)/#ΔRR.

## Values that flow between blocks (expansion)

`Value` carries `Signal`, `Peaks`, `Rr`, `Spectrum`, `Scalars`, `Waveform`, `Quality`, `Refused`, and since the
expansion `Multi` (a list of channels: components, levels, re-referenced sets), `Matrix` (spectrograms,
scalograms, connectivity, epochs, tables, images; with axes and labels) and `Filter` (a designed filter: SOS or
b/a, order, zero-phase flag). A step output may also carry an `extra` value (the filter design beside a filtered
signal, the phase beside a magnitude spectrum) and a `text` report. Blocks declare one input kind and one output
kind; a block that needs a filter design accepts the `extra` design of a filtering block, and a second input is
named by the `second_input` (step id) or `other_channel` (channel name) parameter so that every node keeps one
input port and one output port in the editor.

## Figures

Plot blocks (`plot.*`) pass their input through and append a `PlotAxes` (figure name, subplot grid and index,
labels, limits, log flags, series with `SeriesKind` line/scatter/stem/stairs/bar/area/errorbar/histogram/
boxplot/pie/quiver/line3 and a `PlotStyle`, optional image, optional surface matrix, an optional `View3D`
(azimuth, elevation, mode surf/mesh/line, z label), reference lines, texts, `right_axis` series and `y2_label`)
to `StepOutput::plots`. `Figure::assemble` merges the axes of a run by (figure, grid, index) in pipeline order,
"hold on", and assigns palette colours. Two renderers read the same model: the Figures window (egui_plot,
with `custom_y_axes` for the right-hand axis) and the SVG writer in `provenance::figures` (journal sizes in mm,
dark/light). `PlotAxes::series_on_left_axis` maps right-axis series onto the left scale so both renderers draw
one plot area with two tick scales.

3-D axes are an orthographic projection shared by both renderers (`value::project3`, `box_edges`,
`surface_quads`, `contour_segments`): the data box is normalised to [-1, 1]^3, rotated by azimuth and elevation
and drawn in a 2-D plot area whose axes are hidden; the box edges and the axis names with their ranges are
drawn as projected lines and texts. Surfaces are reduced to at most 64 × 64 cells and sorted back to front
(painter's algorithm); the Figures window paints them as one raw `egui::Mesh` underneath the plot's lines
(egui_plot polygons feather their edges and sliver cells seen edge-on would throw spikes), the SVG writer as
filled paths. Contours come from marching squares on the full matrix. The window keeps azimuth and elevation
per axes in `FiguresState::views`, so the sliders turn the view without rerunning the pipeline.

## MATLAB-coverage engine modules (`dsp-core`)

`measure`, `sysid`, `filtana`, `tfa`, `waveforms` (incl. multirate), `wavelet` (all discrete families, CWT,
coherence, synchrosqueezing, packets, denoising, 2-D), `matrix`, `distributions`, `hypothesis`, `regression`,
`cluster`, `optim`, `numerics`, `fit`, `interp` (csaps), `audio`, `control`, `image`, `symbolic`. Every module
is plain Rust over `Vec<f64>` with no external numeric crate, so the same code runs in the CLI, the app and a
future microcontroller target; blocks in `pipeline/src/blocks/toolbox_*.rs` wrap them with help and rules. The
function-level inventory and status live in `tools/matlab_coverage_rows.json` → `docs/MATLAB-COVERAGE.md`.

## Performance rules (engine and app)

The engine must stay linear or n log n in the number of samples for every block that runs on a whole recording:
change points use prefix sums, the jackknife switches to a grouped (delete-d) form above 2000 samples, the
bootstrap draws its replicates in parallel with per-replicate seeds, percentiles use selection, kernel density
bins long inputs, DCT/convolution/correlation go through the FFT above a few million operations, the CWT is an
overlap-save transform on 8192-sample chunks run on all cores (`wavelet::cwt_engine`), VMD keeps the mode spectra
bin-major on the positive half spectrum and sweeps them in chunks across cores, EMD stops on MATLAB's relative
tolerance, and DTW/EDR decimate to a bounded number of points. `tools/time-templates.ps1` reports the steps of
every template that take more than a second on the 30-minute MIT-BIH record and is run before a release.

The app must not do per-frame work that depends on the recording length. `App` keeps a `result_gen` counter
that changes whenever the result or the recording changes; every view derives its cache key from it:
`cache::TimelineCache` (a min-max pyramid per track, `cache::MinMaxPyramid`, from which any zoom level is drawn
with at most two points per pixel column), `cache::SpectrumData` (Welch once per key), `cache::HistogramData`,
`views::HeatCache` (texture and colour limits), the report markdown and, in the Figures window,
`FiguresState::points` (decimated points per series and view) and `mapped` (right-axis series). Pipelines run on
a worker thread and report through a channel, so the interface keeps drawing while a step computes.

## Windows (app)

Every editor is a `dock::Pane`; `App::draw_pane` dispatches to the drawing function, and the same function is
used by the docked workspace (egui_tiles tree, presets per workspace tab) and by the floating mode. Result
windows (Spectrum, Heat map, Pole–zero, Frequency response, Poincaré, Histogram, Curve, Values & text, Figures) show
the selected node's output when it has one of the right kind, else the last node in pipeline order that does.


## The MATLAB language (`mlang`)

`crates/mlang` is a self-contained interpreter for the MATLAB language. It depends on
`dsp-core`, `io` and `signal-model` only, never on `pipeline` or the app, so the dependency graph
stays a tree: `pipeline` depends on `mlang` (the `script.matlab` block and the figure converter
`pipeline::script_figures`), and the app and the CLI depend on both.

```
lexer.rs      tokens with the transpose-versus-string rule, whitespace element separation inside [ ] { },
              line continuation, % and %{ %} comments, imaginary and hexadecimal literals
parser.rs     precedence climbing (|| && | & comparisons : + - * / \ .* ./ .\ unary ^ .^ ' .'), matrices,
              cells, `end` inside index arguments only, anonymous functions, command syntax, functions
ast.rs        Expr, LValue, Stmt, FuncDef, Program
value.rs      Matrix (column-major, optional imaginary part, logical flag, integer class), Cell, Struct,
              FuncHandle, Value
index.rs      indexing, growth, deletion, logical masks, comma-separated lists
ops.rs        implicit expansion, complex arithmetic, matrix * / \ ^, concatenation, ranges
interp.rs     frames, globals, user functions (varargin/varargout/nargin/nargout), try/catch,
              cancel flag checked every 256 statements, optional wall-clock limit, output buffer
format.rs     MATLAB display layouts (format short/long, scale factors), num2str, sprintf, mat2str
plot.rs       FigureDoc/AxesDoc/SeriesDoc: the figure model that plotting commands build
builtins/     core, strings (+ a backtracking regex engine), cells, env, io (MAT v5 read/write), signal,
              stats, plotting: `reg!(table, name, signature, help, category, fn)` entries with one-line
              help each; `help`, `lookfor` and the app's help search read them
host.rs       a Recording as MATLAB variables (`x`, `t`, `fs`, `rec`, one variable per channel)
```

Scripts run on a worker thread in the app (`console_ui.rs`): the interpreter is moved into the
thread and back, the Stop button sets its `Arc<AtomicBool>`; inside pipelines the block runs the
interpreter in place with a 120 s limit. Graphics commands return their handle only when an
output is requested, so `plot(x)` as a statement does not set `ans`, as in MATLAB.

## Interface theme (app)

`theme.rs` holds both palettes (surfaces, borders, text, accent, semantic colours), installs the
system fonts found in the local font folder (Segoe UI, Segoe UI Semibold, Consolas, Segoe MDL2
Assets for icons; egui's bundled fonts remain as fallbacks), the text styles and spacing, and a
few shared widgets (tool buttons that collapse to icons on narrow windows, segmented controls,
pills, section headers, cards). Every colour in the panes comes from `theme::palette(dark)`, so a
theme change restyles the whole window at once.

## Template fitting and tutorial playback

`crates/pipeline/src/fit.rs` adapts a copy of a template to available channels and markers. Explicit channel choices take priority. For a sleep recording that contains both an EEG and numeric stages, the EEG supplies the spectral branches while the stage block reads scored events or the stage channel. A hypnogram alone does not produce a spectrum.

`crates/tour` supplies the timing shared by the desktop and the recorder. The development recorder uses the actual interface and a local browser encoder over loopback. Neither the browser nor the encoder is part of the desktop analysis runtime. The site builder reads the registry and local recordings to make static pages.
