# Working on Fiduwave

Thank you for helping. This page says how the project is built and what every change must keep.

## Build and test

You need Rust 1.95 or later (https://rustup.rs). On Windows, macOS and Linux:

```
cargo build --release
cargo test --workspace
```

Only Windows 11 has been tried so far. `build.ps1` is a helper for Windows computers with an old
MinGW on the path; everybody else can ignore it. While you work, the profile `fast` saves time:
`cargo test --workspace --profile fast`.

## What must stay true

- **Offline.** No crate that opens a network connection. A test reads `Cargo.lock` and fails if one
  appears.
- **No generated texts.** Every sentence that the program shows is written by a person and is part
  of the source.
- **Everything explains itself.** Every block, setting, result, rule and button has a help text in
  `help-texts/`. Tests fail when one is missing. Write one or two short sentences in simple English,
  and say what it does to the signal.
- **Honest numbers.** A new method comes with a test against something known: a formula, a published
  value, another program or a signal whose answer is known. When a method cannot answer, it says so
  and gives no number.
- **No silent changes.** The original file is never written. Whatever is filled, cut or corrected is
  counted and shown.

## Where things are

| Folder | What is in it |
|---|---|
| `crates/signal-model` | recordings, channels, units, events, gaps |
| `crates/dsp-core` | filters, transforms, spectra, wavelets, statistics, everything that is only mathematics |
| `crates/biosignal` | methods for ECG, HRV, PPG, EMG, EEG and the other signals, and the test signals |
| `crates/io` | file readers |
| `crates/pipeline` | the blocks, pipeline files, running them, the Python export |
| `crates/rules` | the validity rules |
| `crates/robustness`, `crates/provenance` | other reasonable settings, the trust card and the reports |
| `crates/sync`, `crates/ml` | several devices, checks for machine learning |
| `crates/mlang` | the script language |
| `crates/help`, `help-texts` | all help texts and their search |
| `crates/tour`, `tutorials` | the tutorials |
| `app`, `cli` | the desktop program and the command line |
| `recorder`, `site`, `website` | the films, the generator of the website and its result |

`docs/ARCHITECTURE.md` describes how they work together.

## Add a block

1. Write the method in `dsp-core` or `biosignal`, with a test against a known answer.
2. Add a `BlockDef` in `crates/pipeline/src/blocks/`: its id, name, source, settings with their
   limits and sensible alternatives (the robustness test uses those), its results and its rules.
3. Add the help texts for the block, every setting and every result in `help-texts/`.
4. Run the tests. They try the block on every test signal, with every choice of its settings, and on
   strange input such as silence or three samples.

## Add a tutorial

A tutorial is a text file in `tutorials/`. The same file is played inside the program, recorded as a
film and printed on the website. The head of `crates/tour/src/lib.rs` explains the format. Then:

```
cargo run --release --package fiduwave-recorder -- check my-tutorial
cargo run --release --package fiduwave-recorder -- sheet tutorials/my-tutorial.tour
cargo run --release --package fiduwave-recorder -- record my-tutorial --out website/media
cargo run --release --package fiduwave-site -- build
```

`check` plays it and reports every step that does not find its button. `sheet` shows all captions
with their pictures at one glance. `record` needs Google Chrome or Microsoft Edge on the computer,
because the films are encoded there.

## Licence

Fiduwave is under the MIT licence. By sending a change you agree that it is published under the same
licence.
