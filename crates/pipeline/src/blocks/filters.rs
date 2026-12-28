//! Filter blocks: IIR low/high/band-pass, band-stop, notch and FIR.

use super::{facts_from_channel, fmt, py, show};
use crate::{BlockDef, Category, FilterDesign, ParamDef, RunInput, StepOutput, Value};
use fiduwave_dsp::fir::{Window, filter_zero_phase_fir, firwin};
use fiduwave_dsp::iir::{FilterKind, IirDesign, design, iirnotch, sosfilt, sosfiltfilt, true_order};
use fiduwave_signal_model::{DataKind, Params, ParamsExt, SignalFacts};

const DESIGNS: &[&str] = &["butterworth", "chebyshev1", "chebyshev2", "elliptic", "bessel"];

fn design_from(params: &Params) -> IirDesign {
    IirDesign::from_params(params.str_or("design", "butterworth"), params.f64_or("ripple_db", 1.0), params.f64_or("stop_db", 40.0))
}

fn apply_iir(input: &RunInput, params: &Params, kind: FilterKind, cutoffs: &[f64]) -> Result<StepOutput, String> {
    let ch = input.value.as_signal().ok_or("this filter needs a sampled signal")?;
    let order = params.usize_or("order", 4);
    let zero_phase = params.bool_or("zero_phase", true);
    let sos = design(kind, design_from(params), order, cutoffs, ch.fs).map_err(|e| e.to_string())?;
    let data = if zero_phase { sosfiltfilt(&sos, &ch.data).map_err(|e| e.to_string())? } else { sosfilt(&sos, &ch.data) };
    let mut out = ch.clone();
    out.data = data;
    let facts = guarantee_iir(input.facts, params, kind, cutoffs);
    let facts = facts_from_channel(&facts, &out);
    let design = FilterDesign {
        name: format!("{} {} order {}", design_from(params).name(), kind.as_str(), order),
        fs: ch.fs,
        sos: Some(sos),
        b: Vec::new(),
        a: Vec::new(),
        order,
        zero_phase,
        description: format!(
            "{} at {} Hz{}",
            kind.as_str(),
            cutoffs.iter().map(|c| fmt(*c)).collect::<Vec<_>>().join("–"),
            if zero_phase { ", applied forwards and backwards" } else { ", causal" }
        ),
    };
    Ok(StepOutput::signal(out, facts).with_extra(Value::Filter(design)))
}

fn guarantee_iir(facts: &SignalFacts, params: &Params, kind: FilterKind, cutoffs: &[f64]) -> SignalFacts {
    let mut f = facts.clone();
    let (cur_low, cur_high) = f.band.unwrap_or((0.0, f.fs / 2.0));
    f.band = Some(match kind {
        FilterKind::Lowpass => (cur_low, cur_high.min(cutoffs[0])),
        FilterKind::Highpass => (cur_low.max(cutoffs[0]), cur_high),
        FilterKind::Bandpass => (cur_low.max(cutoffs[0]), cur_high.min(cutoffs[1])),
        FilterKind::Bandstop => (cur_low, cur_high),
    });
    if kind == FilterKind::Bandstop {
        f.notch_hz.push(0.5 * (cutoffs[0] + cutoffs[1]));
    }
    f.zero_phase = params.bool_or("zero_phase", true);
    f
}

fn python_iir(params: &Params, kind: FilterKind, cutoff_expr: &str, in_var: &str, out_var: &str) -> String {
    let order = params.usize_or("order", 4);
    let zero_phase = params.bool_or("zero_phase", true);
    let rp = py(params, "ripple_db").replace("None", "1.0");
    let rs = py(params, "stop_db").replace("None", "40.0");
    let ftype = match design_from(params) {
        IirDesign::Chebyshev1 { .. } => format!("ftype='cheby1', rp={rp}"),
        IirDesign::Chebyshev2 { .. } => format!("ftype='cheby2', rs={rs}"),
        IirDesign::Elliptic { .. } => format!("ftype='ellip', rp={rp}, rs={rs}"),
        IirDesign::Bessel => "ftype='bessel'".to_string(),
        IirDesign::Butterworth => "ftype='butter'".to_string(),
    };
    let apply = if zero_phase { "sosfiltfilt" } else { "sosfilt" };
    format!(
        "sos = signal.iirfilter({order}, {cutoff_expr}, btype='{}', {ftype}, fs=fs, output='sos')\n{out_var} = signal.{apply}(sos, {in_var})",
        kind.as_str()
    )
}

fn methods_iir(params: &Params, kind: FilterKind, cutoff_text: &str) -> String {
    let order = params.usize_or("order", 4);
    let zero_phase = params.bool_or("zero_phase", true);
    let design = show(params, "design");
    let to = true_order(kind, order, zero_phase);
    format!(
        "The signal was {} filtered ({} design, order {}{}; effective order {}) at {}.",
        kind.as_str().replace("pass", "-pass").replace("stop", "-stop"),
        design,
        order,
        if zero_phase { ", applied forwards and backwards for zero phase" } else { ", causal" },
        to,
        cutoff_text
    )
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        BlockDef {
            id: "filter.lowpass",
            name: "Low-pass filter",
            category: Category::Filter,
            citation: "Oppenheim & Schafer, Discrete-Time Signal Processing",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::num("cutoff_hz", 40.0, &[30.0, 50.0], 0.001, 100000.0),
                ParamDef::int("order", 4, &[2, 6], 1, 16),
                ParamDef::choice("design", "butterworth", &[], DESIGNS).advanced(),
                ParamDef::num("ripple_db", 1.0, &[], 0.01, 10.0).advanced(),
                ParamDef::num("stop_db", 40.0, &[], 10.0, 120.0).advanced(),
                ParamDef::boolean("zero_phase", true, &[]).advanced(),
            ],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-003", "GEN-005", "GEN-006", "GEN-007"],
            guarantees: |f, p| guarantee_iir(f, p, FilterKind::Lowpass, &[p.f64_or("cutoff_hz", 40.0)]),
            run: |i, p| apply_iir(i, p, FilterKind::Lowpass, &[p.f64_or("cutoff_hz", 40.0)]),
            python: |p, i, o| python_iir(p, FilterKind::Lowpass, &py(p, "cutoff_hz"), i, o),
            methods: |p, _| methods_iir(p, FilterKind::Lowpass, &format!("{} Hz", show(p, "cutoff_hz"))),
        },
        BlockDef {
            id: "filter.highpass",
            name: "High-pass filter",
            category: Category::Filter,
            citation: "Kligfield et al. 2007 (AHA/ACC/HRS ECG standardisation)",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::num("cutoff_hz", 0.5, &[0.3, 0.67], 0.0001, 100000.0),
                ParamDef::int("order", 2, &[4], 1, 16),
                ParamDef::choice("design", "butterworth", &[], DESIGNS).advanced(),
                ParamDef::num("ripple_db", 1.0, &[], 0.01, 10.0).advanced(),
                ParamDef::num("stop_db", 40.0, &[], 10.0, 120.0).advanced(),
                ParamDef::boolean("zero_phase", true, &[]).advanced(),
            ],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-003", "GEN-005", "GEN-006", "GEN-007", "ECG-002"],
            guarantees: |f, p| guarantee_iir(f, p, FilterKind::Highpass, &[p.f64_or("cutoff_hz", 0.5)]),
            run: |i, p| apply_iir(i, p, FilterKind::Highpass, &[p.f64_or("cutoff_hz", 0.5)]),
            python: |p, i, o| python_iir(p, FilterKind::Highpass, &py(p, "cutoff_hz"), i, o),
            methods: |p, _| methods_iir(p, FilterKind::Highpass, &format!("{} Hz", show(p, "cutoff_hz"))),
        },
        BlockDef {
            id: "filter.bandpass",
            name: "Band-pass filter",
            category: Category::Filter,
            citation: "Oppenheim & Schafer, Discrete-Time Signal Processing",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::num("low_hz", 0.5, &[0.3, 0.67], 0.0001, 100000.0),
                ParamDef::num("high_hz", 40.0, &[30.0, 50.0], 0.001, 100000.0),
                ParamDef::int("order", 4, &[2, 6], 1, 16),
                ParamDef::choice("design", "butterworth", &[], DESIGNS).advanced(),
                ParamDef::num("ripple_db", 1.0, &[], 0.01, 10.0).advanced(),
                ParamDef::num("stop_db", 40.0, &[], 10.0, 120.0).advanced(),
                ParamDef::boolean("zero_phase", true, &[]).advanced(),
            ],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-003", "GEN-004", "GEN-005", "GEN-006", "GEN-007", "ECG-002"],
            guarantees: |f, p| guarantee_iir(f, p, FilterKind::Bandpass, &[p.f64_or("low_hz", 0.5), p.f64_or("high_hz", 40.0)]),
            run: |i, p| apply_iir(i, p, FilterKind::Bandpass, &[p.f64_or("low_hz", 0.5), p.f64_or("high_hz", 40.0)]),
            python: |p, i, o| python_iir(p, FilterKind::Bandpass, &format!("[{}, {}]", py(p, "low_hz"), py(p, "high_hz")), i, o),
            methods: |p, _| methods_iir(p, FilterKind::Bandpass, &format!("{}–{} Hz", show(p, "low_hz"), show(p, "high_hz"))),
        },
        BlockDef {
            id: "filter.bandstop",
            name: "Band-stop filter",
            category: Category::Filter,
            citation: "Oppenheim & Schafer, Discrete-Time Signal Processing",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::num("low_hz", 48.0, &[], 0.0001, 100000.0),
                ParamDef::num("high_hz", 52.0, &[], 0.001, 100000.0),
                ParamDef::int("order", 2, &[4], 1, 16),
                ParamDef::choice("design", "butterworth", &[], DESIGNS).advanced(),
                ParamDef::num("ripple_db", 1.0, &[], 0.01, 10.0).advanced(),
                ParamDef::num("stop_db", 40.0, &[], 10.0, 120.0).advanced(),
                ParamDef::boolean("zero_phase", true, &[]).advanced(),
            ],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-003", "GEN-004", "GEN-005", "GEN-006", "GEN-007"],
            guarantees: |f, p| guarantee_iir(f, p, FilterKind::Bandstop, &[p.f64_or("low_hz", 48.0), p.f64_or("high_hz", 52.0)]),
            run: |i, p| apply_iir(i, p, FilterKind::Bandstop, &[p.f64_or("low_hz", 48.0), p.f64_or("high_hz", 52.0)]),
            python: |p, i, o| python_iir(p, FilterKind::Bandstop, &format!("[{}, {}]", py(p, "low_hz"), py(p, "high_hz")), i, o),
            methods: |p, _| methods_iir(p, FilterKind::Bandstop, &format!("{}–{} Hz", show(p, "low_hz"), show(p, "high_hz"))),
        },
        BlockDef {
            id: "filter.notch",
            name: "Notch filter",
            category: Category::Filter,
            citation: "Sophocles Orfanidis, Introduction to Signal Processing (notch design 11.3)",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![ParamDef::num("mains_hz", 50.0, &[60.0], 1.0, 1000.0), ParamDef::num("q", 30.0, &[20.0, 50.0], 1.0, 500.0)],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-010", "EMG-004"],
            guarantees: |f, p| {
                let mut g = f.clone();
                g.notch_hz.push(p.f64_or("mains_hz", 50.0));
                g
            },
            run: |i, p| {
                let ch = i.value.as_signal().ok_or("the notch needs a sampled signal")?;
                let sos = iirnotch(p.f64_or("mains_hz", 50.0), p.f64_or("q", 30.0), ch.fs).map_err(|e| e.to_string())?;
                let mut out = ch.clone();
                out.data = sosfiltfilt(&sos, &ch.data).map_err(|e| e.to_string())?;
                let mut facts = i.facts.clone();
                facts.notch_hz.push(p.f64_or("mains_hz", 50.0));
                let design = FilterDesign {
                    name: format!("notch {} Hz, Q {}", show(p, "mains_hz"), show(p, "q")),
                    fs: ch.fs,
                    sos: Some(sos),
                    b: Vec::new(),
                    a: Vec::new(),
                    order: 2,
                    zero_phase: true,
                    description: "second-order notch, applied forwards and backwards".into(),
                };
                Ok(StepOutput::signal(out, facts).with_extra(Value::Filter(design)))
            },
            python: |p, i, o| format!("b, a = signal.iirnotch({}, {}, fs=fs)\n{o} = signal.filtfilt(b, a, {i})", py(p, "mains_hz"), py(p, "q")),
            methods: |p, _| {
                format!("Mains interference was removed with a zero-phase notch filter at {} Hz (Q = {}).", show(p, "mains_hz"), show(p, "q"))
            },
        },
        BlockDef {
            id: "filter.fir",
            name: "FIR filter",
            category: Category::Filter,
            citation: "SciPy firwin (window method)",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::choice("kind", "bandpass", &[], &["lowpass", "highpass", "bandpass", "bandstop"]),
                ParamDef::num("low_hz", 0.5, &[], 0.0001, 100000.0),
                ParamDef::num("high_hz", 40.0, &[], 0.001, 100000.0),
                ParamDef::int("numtaps", 101, &[201], 3, 10001),
                ParamDef::choice("window", "hamming", &[], &["hamming", "hann", "blackman", "kaiser"]).advanced(),
            ],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-007"],
            guarantees: |f, p| {
                let kind = FilterKind::parse(p.str_or("kind", "bandpass")).unwrap_or(FilterKind::Bandpass);
                let cut = fir_cutoffs(p, kind);
                let mut g = guarantee_iir(f, p, kind, &cut);
                g.zero_phase = true;
                g
            },
            run: |i, p| {
                let ch = i.value.as_signal().ok_or("the FIR filter needs a sampled signal")?;
                let kind = FilterKind::parse(p.str_or("kind", "bandpass")).unwrap_or(FilterKind::Bandpass);
                let cut = fir_cutoffs(p, kind);
                let mut numtaps = p.usize_or("numtaps", 101);
                if numtaps % 2 == 0 {
                    numtaps += 1;
                }
                let window = Window::parse(p.str_or("window", "hamming")).unwrap_or(Window::Hamming);
                let h = firwin(numtaps, kind, &cut, window, ch.fs).map_err(|e| e.to_string())?;
                let mut out = ch.clone();
                out.data = filter_zero_phase_fir(&h, &ch.data).map_err(|e| e.to_string())?;
                let mut facts = guarantee_iir(i.facts, p, kind, &cut);
                facts.zero_phase = true;
                let design = FilterDesign {
                    name: format!("FIR {} {} taps ({} window)", kind.as_str(), numtaps, show(p, "window")),
                    fs: ch.fs,
                    sos: None,
                    b: h,
                    a: vec![1.0],
                    order: numtaps - 1,
                    zero_phase: true,
                    description: "window-method FIR with delay compensation".into(),
                };
                Ok(StepOutput::signal(out, facts).with_extra(Value::Filter(design)))
            },
            python: |p, i, o| {
                let kind = FilterKind::parse(p.str_or("kind", "bandpass")).unwrap_or(FilterKind::Bandpass);
                let cut = fir_cutoffs(p, kind);
                let cut_expr = if cut.len() == 1 { format!("{:?}", cut[0]) } else { format!("[{:?}, {:?}]", cut[0], cut[1]) };
                let pass_zero = matches!(kind, FilterKind::Lowpass | FilterKind::Bandstop);
                format!(
                    "h = signal.firwin({} | 1, {cut_expr}, window={}, pass_zero={}, fs=fs)\n{o} = signal.filtfilt(h, [1.0], {i})  # close to Fiduwave's delay-compensated FIR",
                    py(p, "numtaps"),
                    py(p, "window"),
                    if pass_zero { "True" } else { "False" }
                )
            },
            methods: |p, _| {
                format!(
                    "A {}-tap {} FIR {} filter (window method) was applied with delay compensation.",
                    show(p, "numtaps"),
                    show(p, "window"),
                    show(p, "kind")
                )
            },
        },
    ]
}

fn fir_cutoffs(p: &Params, kind: FilterKind) -> Vec<f64> {
    match kind {
        FilterKind::Lowpass => vec![p.f64_or("high_hz", 40.0)],
        FilterKind::Highpass => vec![p.f64_or("low_hz", 0.5)],
        _ => vec![p.f64_or("low_hz", 0.5), p.f64_or("high_hz", 40.0)],
    }
}

/// Live-value variables for the help templates of filter blocks (L3).
pub fn help_vars(block_id: &str, params: &Params, facts: &SignalFacts) -> Vec<(String, String)> {
    let mut v = vec![("fs".to_string(), fmt(facts.fs)), ("nyquist".to_string(), fmt(facts.fs / 2.0))];
    for (k, val) in params {
        v.push((k.clone(), val.display()));
    }
    let order = params.usize_or("order", 4);
    let zp = params.bool_or("zero_phase", true);
    let kind = match block_id {
        "filter.lowpass" => Some(FilterKind::Lowpass),
        "filter.highpass" => Some(FilterKind::Highpass),
        "filter.bandpass" => Some(FilterKind::Bandpass),
        "filter.bandstop" => Some(FilterKind::Bandstop),
        _ => None,
    };
    if let Some(k) = kind {
        v.push(("true_order".into(), true_order(k, order, zp).to_string()));
        v.push(("true_order_single".into(), true_order(k, order, false).to_string()));
    }
    if block_id == "filter.notch" {
        let q = params.f64_or("q", 30.0);
        let f0 = params.f64_or("mains_hz", 50.0);
        v.push(("bandwidth_hz".into(), fmt(f0 / q)));
        v.push((
            "mains_estimate".into(),
            facts
                .mains_estimate_hz
                .map(|m| if m > 0.0 { format!("{} Hz", fmt(m)) } else { "no clear peak".into() })
                .unwrap_or_else(|| "not estimated yet".into()),
        ));
    }
    v
}
