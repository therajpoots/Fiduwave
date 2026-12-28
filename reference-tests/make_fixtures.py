"""Generate SciPy/NumPy reference fixtures for the Rust engine.

Development only. The app never needs Python. Run:

    python reference-tests/make_fixtures.py

Outputs JSON files into reference-tests/fixtures/. Each fixture stores the input, the
parameters and the expected output so the Rust tests are self-describing.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import scipy
from scipy import signal
from scipy.interpolate import PchipInterpolator

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "fixtures")
os.makedirs(OUT, exist_ok=True)


def dump(name: str, obj: dict) -> None:
    obj["_generator"] = {"numpy": np.__version__, "scipy": scipy.__version__, "python": sys.version.split()[0]}
    with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1)
    print("wrote", name)


def test_signal(n=2000, fs=360.0, seed=1):
    """ECG-like: 1.2 Hz beat train with harmonics + 0.2 Hz wander + 50 Hz hum + noise."""
    rng = np.random.default_rng(seed)
    t = np.arange(n) / fs
    x = np.zeros(n)
    for k in range(1, 12):
        x += (1.0 / k) * np.cos(2 * np.pi * 1.2 * k * t)
    x += 0.8 * np.sin(2 * np.pi * 0.2 * t) + 0.1 * np.sin(2 * np.pi * 50.0 * t) + 0.05 * rng.standard_normal(n)
    return t, x


# ---------------------------------------------------------------- IIR designs
designs = [
    dict(id="lp4_40_360", kind="lowpass", design="butterworth", order=4, cutoffs=[40.0], fs=360.0),
    dict(id="hp2_0p5_360", kind="highpass", design="butterworth", order=2, cutoffs=[0.5], fs=360.0),
    dict(id="bp4_0p5_40_360", kind="bandpass", design="butterworth", order=4, cutoffs=[0.5, 40.0], fs=360.0),
    dict(id="bp3_5_15_360", kind="bandpass", design="butterworth", order=3, cutoffs=[5.0, 15.0], fs=360.0),
    dict(id="bs2_48_52_500", kind="bandstop", design="butterworth", order=2, cutoffs=[48.0, 52.0], fs=500.0),
    dict(id="lp5_cheby1_30_250", kind="lowpass", design="chebyshev1", order=5, cutoffs=[30.0], fs=250.0, ripple_db=1.0),
    dict(id="hp4_cheby2_1_250", kind="highpass", design="chebyshev2", order=4, cutoffs=[1.0], fs=250.0, stop_db=40.0),
    dict(id="lp1_20_100", kind="lowpass", design="butterworth", order=1, cutoffs=[20.0], fs=100.0),
    dict(id="hp3_0p67_1000", kind="highpass", design="butterworth", order=3, cutoffs=[0.67], fs=1000.0),
]
sos_fix = []
for d in designs:
    ftype = {"butterworth": "butter", "chebyshev1": "cheby1", "chebyshev2": "cheby2"}[d["design"]]
    kwargs = dict(N=d["order"], Wn=d["cutoffs"] if len(d["cutoffs"]) > 1 else d["cutoffs"][0], btype=d["kind"],
                  ftype=ftype, fs=d["fs"], output="sos")
    if ftype == "cheby1":
        kwargs["rp"] = d["ripple_db"]
    if ftype == "cheby2":
        kwargs["rs"] = d["stop_db"]
    sos = signal.iirfilter(**kwargs)
    sos_fix.append({**d, "sos": sos.tolist()})
dump("iir_designs.json", {"designs": sos_fix})

# ---------------------------------------------------------------- filtering
t, x = test_signal()
filt_cases = []
for d in sos_fix[:5]:
    sos = np.array(d["sos"])
    filt_cases.append({
        "design_id": d["id"],
        "sosfilt": signal.sosfilt(sos, x).tolist(),
        "sosfiltfilt": signal.sosfiltfilt(sos, x).tolist(),
    })
dump("sosfilt.json", {"fs": 360.0, "x": x.tolist(), "cases": filt_cases})

# ---------------------------------------------------------------- notch
notch = []
for w0, q, fs in [(50.0, 30.0, 500.0), (60.0, 35.0, 360.0), (50.0, 10.0, 250.0)]:
    b, a = signal.iirnotch(w0, q, fs=fs)
    notch.append({"w0": w0, "q": q, "fs": fs, "b": b.tolist(), "a": a.tolist()})
dump("iirnotch.json", {"cases": notch})

# ---------------------------------------------------------------- FIR
fir = []
for numtaps, kind, cutoffs, window, fs in [
    (31, "lowpass", [20.0], "hamming", 200.0),
    (51, "highpass", [1.0], "hann", 250.0),
    (64, "bandpass", [5.0, 15.0], "blackman", 360.0),
    (101, "bandstop", [48.0, 52.0], ("kaiser", 5.0), 500.0),
    (41, "lowpass", [30.0], ("kaiser", 8.6), 360.0),
]:
    pass_zero = kind in ("lowpass", "bandstop")
    h = signal.firwin(numtaps, cutoffs, window=window, pass_zero=pass_zero, fs=fs)
    w = window if isinstance(window, str) else {"name": window[0], "beta": window[1]}
    fir.append({"numtaps": numtaps, "kind": kind, "cutoffs": cutoffs, "window": w, "fs": fs, "h": h.tolist()})
dump("firwin.json", {"cases": fir})

# ---------------------------------------------------------------- spectra
fs_w = 4.0
rng = np.random.default_rng(7)
tw = np.arange(1200) / fs_w
xw = 30 * np.sin(2 * np.pi * 0.1 * tw) + 20 * np.sin(2 * np.pi * 0.25 * tw) + 5 * rng.standard_normal(tw.size)
f1, p1 = signal.welch(xw, fs=fs_w, window="hann", nperseg=256, noverlap=None, nfft=None, detrend="constant", scaling="density")
f2, p2 = signal.welch(xw, fs=fs_w, window="hann", nperseg=480, noverlap=240, nfft=1024, detrend="linear", scaling="density")
f3, p3 = signal.periodogram(xw, fs=fs_w, detrend="constant", scaling="density")
f4, p4 = signal.welch(xw, fs=fs_w, window="hann", nperseg=256, scaling="spectrum")
dump("spectra.json", {
    "fs": fs_w, "x": xw.tolist(),
    "welch_256": {"f": f1.tolist(), "p": p1.tolist()},
    "welch_480_240_1024_linear": {"f": f2.tolist(), "p": p2.tolist()},
    "periodogram": {"f": f3.tolist(), "p": p3.tolist()},
    "welch_256_spectrum": {"f": f4.tolist(), "p": p4.tolist()},
})

# ---------------------------------------------------------------- smoothing
xs = x[:400]
dump("smoothing.json", {
    "x": xs.tolist(),
    "savgol_11_2": signal.savgol_filter(xs, 11, 2).tolist(),
    "savgol_21_3": signal.savgol_filter(xs, 21, 3).tolist(),
    "medfilt_5": signal.medfilt(xs, 5).tolist(),
    "medfilt_9": signal.medfilt(xs, 9).tolist(),
    "gaussian_2p5": __import__("scipy.ndimage", fromlist=["gaussian_filter1d"]).gaussian_filter1d(xs, 2.5).tolist(),
})

# ---------------------------------------------------------------- resampling
xr = x[:1000]
dump("resample.json", {
    "x": xr.tolist(),
    "poly_25_36": signal.resample_poly(xr, 25, 36).tolist(),
    "poly_2_1": signal.resample_poly(xr, 2, 1).tolist(),
    "poly_1_3": signal.resample_poly(xr, 1, 3).tolist(),
})

# ---------------------------------------------------------------- peaks
xp = x[:1500]
peaks_plain, _ = signal.find_peaks(xp)
peaks_dist, _ = signal.find_peaks(xp, distance=100)
peaks_prom, props = signal.find_peaks(xp, prominence=1.0)
peaks_hd, _ = signal.find_peaks(xp, height=1.0, distance=50)
dump("peaks.json", {
    "x": xp.tolist(),
    "plain": peaks_plain.tolist(),
    "distance_100": peaks_dist.tolist(),
    "prominence_1": peaks_prom.tolist(),
    "prominences_of_prom_1": props["prominences"].tolist(),
    "height_1_distance_50": peaks_hd.tolist(),
})

# ---------------------------------------------------------------- interpolation
rng = np.random.default_rng(3)
knots_t = np.cumsum(0.8 + 0.2 * rng.random(60))
knots_y = 800 + 60 * np.sin(2 * np.pi * 0.1 * knots_t) + 10 * rng.standard_normal(60)
grid = np.arange(knots_t[0], knots_t[-1], 0.25)
pch = PchipInterpolator(knots_t, knots_y)(grid)
lin = np.interp(grid, knots_t, knots_y)
dump("interp.json", {"t": knots_t.tolist(), "y": knots_y.tolist(), "grid": grid.tolist(), "pchip": pch.tolist(), "linear": lin.tolist()})

# ---------------------------------------------------------------- HRV definitions
rng = np.random.default_rng(11)
n_beats = 320
rr = 850 + 40 * np.sin(2 * np.pi * 0.25 * np.arange(n_beats) * 0.85) + 25 * np.sin(2 * np.pi * 0.08 * np.arange(n_beats) * 0.85) + 12 * rng.standard_normal(n_beats)
rr = np.round(rr, 3)
t_beats = np.cumsum(rr) / 1000.0
diff = np.diff(rr)
time_domain = {
    "mean_rr": float(np.mean(rr)),
    "sdnn": float(np.std(rr, ddof=1)),
    "rmssd": float(np.sqrt(np.mean(diff ** 2))),
    "pnn50": float(100.0 * np.sum(np.abs(diff) > 50) / diff.size),
    "mean_hr": float(np.mean(60000.0 / rr)),
    "sdsd": float(np.std(diff, ddof=1)),
    "cvnn": float(np.std(rr, ddof=1) / np.mean(rr)),
}
# Poincaré (NeuroKit2 definitions: SD1 = sqrt(var(diff)/2) with ddof=1, SD2 = sqrt(2*SDNN^2 - SD1^2))
sd1 = float(np.sqrt(np.var(diff, ddof=1) / 2))
sd2 = float(np.sqrt(2 * np.var(rr, ddof=1) - np.var(diff, ddof=1) / 2))
# Sample entropy m=2, r=0.2*std (population std as NeuroKit2's default tolerance uses np.std ddof=0?)
def sampen(sig, m=2, r=None):
    sig = np.asarray(sig, dtype=float)
    if r is None:
        r = 0.2 * np.std(sig, ddof=1)
    N = sig.size
    def count(mm):
        templates = np.array([sig[i:i + mm] for i in range(N - m)])
        c = 0
        for i in range(len(templates)):
            d = np.max(np.abs(templates - templates[i]), axis=1)
            c += np.sum(d <= r) - 1
        return c
    B = count(m)
    A = count(m + 1)
    return float(-np.log(A / B))
se = sampen(rr)
# Frequency domain: PCHIP at 4 Hz, mean removed, Welch Hann nperseg = 120 s, 50 % overlap
fs_i = 4.0
grid = np.arange(t_beats[0], t_beats[-1], 1.0 / fs_i)
rri = PchipInterpolator(t_beats, rr)(grid)
rri = rri - rri.mean()
nperseg = int(120 * fs_i)
f, p = signal.welch(rri, fs=fs_i, window="hann", nperseg=nperseg, noverlap=nperseg // 2, detrend="constant", scaling="density")
def band(lo, hi):
    m = (f >= lo) & (f < hi)
    return float(np.trapezoid(p[m], f[m])) if m.sum() > 1 else 0.0
vlf, lf, hf = band(0.0033, 0.04), band(0.04, 0.15), band(0.15, 0.4)
freq_domain = {
    "interpolation_hz": fs_i, "welch_window_s": 120.0,
    "vlf": vlf, "lf": lf, "hf": hf, "lf_hf": lf / hf, "lf_nu": 100 * lf / (lf + hf), "hf_nu": 100 * hf / (lf + hf),
    "total_power": vlf + lf + hf,
    "lf_peak_hz": float(f[(f >= 0.04) & (f < 0.15)][np.argmax(p[(f >= 0.04) & (f < 0.15)])]),
    "hf_peak_hz": float(f[(f >= 0.15) & (f < 0.4)][np.argmax(p[(f >= 0.15) & (f < 0.4)])]),
}
dump("hrv.json", {"rr_ms": rr.tolist(), "time_domain": time_domain, "nonlinear": {"sd1": sd1, "sd2": sd2, "sampen_m2_r0p2sd": se},
                  "frequency_domain": freq_domain})

print("done")
