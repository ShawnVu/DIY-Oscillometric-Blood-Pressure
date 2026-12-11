"""
Oscillometric Blood Pressure Detrending & Systolic/Diastolic Extraction Pipeline
================================================================================
Extracts arterial pressure oscillations from cuff deflation recordings acquired
with the Omron 2SMPP-02 + INA826/TLV274 + Raspberry Pi Pico 2 prototype (~60 Hz).

Pipeline:
1. Load raw cuff deflation pressure (mmHg) from data/*.csv or a user-supplied file.
2. Zero-phase 4th-order Butterworth bandpass filter (0.5 - 5.0 Hz) to isolate
   arterial pulsations without the curved residual baseline left by a cubic fit.
3. Beat-by-beat peak-to-peak amplitude extraction (upper peak minus flanking
   troughs) and Gaussian-smoothed oscillometric waveform envelope (OMWE).
4. Characteristic-ratio BP estimation (Maximum Amplitude Algorithm):
   - MAP: cuff pressure at peak oscillation amplitude (A_max)
   - Systolic (SBP): cuff pressure where envelope crosses 0.5 * A_max before MAP
   - Diastolic (DBP): cuff pressure where envelope crosses 0.8 * A_max after MAP

Usage:
    python analysis/oscillometric_bp.py                  # Run on all 6 trials in data/
    python analysis/oscillometric_bp.py --plots          # Regenerate assets/*.png plots
    python analysis/oscillometric_bp.py path/to/run.csv  # Run on a single recording
"""

from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import butter, find_peaks, sosfiltfilt


FS_HZ = 60.0  # Effective Pico 2 sampling rate (~60 samples/sec after 1000x averaging)


@dataclass
class BPResult:
    name: str
    n_samples: int
    duration_s: float
    systolic: float
    map_bp: float
    diastolic: float
    hr_bpm: float
    max_osc_pp: float
    sbp_clipped: bool
    dbp_clipped: bool
    t: np.ndarray
    raw_mmhg: np.ndarray
    baseline_mmhg: np.ndarray
    osc_mmhg: np.ndarray
    beat_t: np.ndarray
    beat_p: np.ndarray
    beat_amp: np.ndarray
    env_p: np.ndarray
    env_amp: np.ndarray
    idx_map: int
    idx_sys: int
    idx_dia: int


def load_pressure_file(path: str) -> np.ndarray:
    """Load a 1-column pressure recording (mmHg), skipping optional header row."""
    vals: List[float] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            tok = line.strip().split(",")[0].strip()
            if not tok:
                continue
            try:
                vals.append(float(tok))
            except ValueError:
                continue
    return np.asarray(vals, dtype=float)


def extract_oscillometric_bp(
    raw_mmhg: np.ndarray,
    name: str = "Trial",
    fs: float = FS_HZ,
    sys_ratio: float = 0.50,
    dia_ratio: float = 0.80,
    bandpass_hz: Tuple[float, float] = (0.5, 5.0),
) -> BPResult:
    """Detrend cuff deflation curve and compute SBP, MAP, and DBP."""
    raw = np.asarray(raw_mmhg, dtype=float)
    n = len(raw)
    t = np.arange(n) / fs

    # 1. Zero-phase bandpass filter for arterial oscillations (0.5 - 5.0 Hz)
    sos_bp = butter(4, bandpass_hz, btype="bandpass", fs=fs, output="sos")
    osc = sosfiltfilt(sos_bp, raw)

    # Smooth cuff-pressure baseline (low-pass < 0.35 Hz) for clean pressure lookup
    sos_lp = butter(3, 0.35, btype="lowpass", fs=fs, output="sos")
    baseline = sosfiltfilt(sos_lp, raw)

    # Trim edge filter transients (first/last 1.0 s) when searching for peaks
    edge = int(round(1.0 * fs))
    valid_start = min(edge, n // 10)
    valid_end = max(n - edge, n - n // 10)

    # 2. Beat-by-beat peak-to-peak amplitude extraction
    min_dist = int(round(0.45 * fs))  # <= ~133 bpm
    prom = max(0.15, 0.12 * np.std(osc[valid_start:valid_end]))
    peaks, _ = find_peaks(osc, distance=min_dist, prominence=prom)
    troughs, _ = find_peaks(-osc, distance=min_dist, prominence=prom)
    peaks = peaks[(peaks >= valid_start) & (peaks <= valid_end)]

    beat_indices: List[int] = []
    beat_amps: List[float] = []
    for pk in peaks:
        nearby = troughs[np.abs(troughs - pk) <= int(round(0.8 * fs))]
        if len(nearby) == 0:
            continue
        left = nearby[nearby < pk]
        right = nearby[nearby > pk]
        if len(left) > 0 and len(right) > 0:
            trough_val = 0.5 * (osc[left[-1]] + osc[right[0]])
        else:
            nearest = nearby[np.argmin(np.abs(nearby - pk))]
            trough_val = osc[nearest]
        amp = osc[pk] - trough_val
        if amp > 0:
            beat_indices.append(int(pk))
            beat_amps.append(float(amp))

    beat_idx_arr = np.asarray(beat_indices, dtype=int)
    beat_t = t[beat_idx_arr]
    beat_p = baseline[beat_idx_arr]
    beat_amp = np.asarray(beat_amps, dtype=float)

    hr_bpm = float(60.0 / np.median(np.diff(beat_t))) if len(beat_t) >= 2 else float("nan")

    # 3. Smooth oscillometric envelope across beats
    env_amp = gaussian_filter1d(beat_amp, sigma=1.5, mode="nearest")
    env_p = beat_p

    # 4. Find MAP (peak of envelope within physiological range) and characteristic ratios
    map_mask = (env_p >= 60.0) & (env_p <= 125.0)
    if np.any(map_mask):
        cand_indices = np.where(map_mask)[0]
        map_b = int(cand_indices[np.argmax(env_amp[cand_indices])])
    else:
        map_b = int(np.argmax(env_amp))

    a_max = float(env_amp[map_b])
    map_bp = float(env_p[map_b])
    idx_map = int(beat_idx_arr[map_b])

    # Systolic: walk backward (higher cuff pressure) from MAP until envelope <= sys_ratio * A_max
    sys_thresh = sys_ratio * a_max
    systolic = float(env_p[0])
    idx_sys = int(beat_idx_arr[0])
    sbp_clipped = True
    for i in range(map_b, 0, -1):
        if env_amp[i - 1] <= sys_thresh <= env_amp[i]:
            frac = (sys_thresh - env_amp[i - 1]) / max(env_amp[i] - env_amp[i - 1], 1e-9)
            systolic = float(env_p[i - 1] + frac * (env_p[i] - env_p[i - 1]))
            idx_sys = int(round(beat_idx_arr[i - 1] + frac * (beat_idx_arr[i] - beat_idx_arr[i - 1])))
            sbp_clipped = False
            break

    # Diastolic: walk forward (lower cuff pressure) from MAP until envelope <= dia_ratio * A_max
    dia_thresh = dia_ratio * a_max
    diastolic = float(env_p[-1])
    idx_dia = int(beat_idx_arr[-1])
    dbp_clipped = True
    for i in range(map_b, len(env_amp) - 1):
        if env_amp[i + 1] <= dia_thresh <= env_amp[i]:
            frac = (env_amp[i] - dia_thresh) / max(env_amp[i] - env_amp[i + 1], 1e-9)
            diastolic = float(env_p[i] + frac * (env_p[i + 1] - env_p[i]))
            idx_dia = int(round(beat_idx_arr[i] + frac * (beat_idx_arr[i + 1] - beat_idx_arr[i])))
            dbp_clipped = False
            break

    return BPResult(
        name=name,
        n_samples=n,
        duration_s=n / fs,
        systolic=systolic,
        map_bp=map_bp,
        diastolic=diastolic,
        hr_bpm=hr_bpm,
        max_osc_pp=a_max,
        sbp_clipped=sbp_clipped,
        dbp_clipped=dbp_clipped,
        t=t,
        raw_mmhg=raw,
        baseline_mmhg=baseline,
        osc_mmhg=osc,
        beat_t=beat_t,
        beat_p=beat_p,
        beat_amp=beat_amp,
        env_p=env_p,
        env_amp=env_amp,
        idx_map=idx_map,
        idx_sys=idx_sys,
        idx_dia=idx_dia,
    )


def generate_figures(results: Dict[str, BPResult], out_dir: str) -> None:
    """Generate clean, publication-style PNG plots."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "axes.edgecolor": "#c8c6bc",
        "axes.linewidth": 0.9,
        "axes.labelcolor": "#141619",
        "xtick.color": "#5f6672",
        "ytick.color": "#5f6672",
        "text.color": "#141619",
        "figure.facecolor": "#ffffff",
        "axes.facecolor": "#ffffff",
    })

    os.makedirs(out_dir, exist_ok=True)

    # Figure 1: Raw cuff deflation curves
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.2), sharey=True, constrained_layout=True)
    palette = ["#0f766e", "#2563eb", "#b45309"]
    for ax, keys, title in [
        (ax1, ["SV1", "SV2", "SV3"], "Subject 1 (Shawn) — 3 Deflation Trials"),
        (ax2, ["JP1", "JP2", "JP3"], "Subject 2 (Partner) — 3 Deflation Trials"),
    ]:
        for k, col in zip(keys, palette):
            r = results[k]
            ax.plot(r.t, r.raw_mmhg, color=col, lw=1.4, label=f"{k} ({r.systolic:.0f}/{r.diastolic:.0f} mmHg)")
        ax.set_title(title, fontsize=11.5, fontweight="bold", pad=10)
        ax.set_xlabel("Time (s)", fontsize=10)
        ax.grid(True, color="#e2e1da", linewidth=0.7)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(frameon=True, facecolor="#f7f7f4", edgecolor="#e2e1da", fontsize=9)
    ax1.set_ylabel("Cuff Pressure (mmHg)", fontsize=10)
    ax1.set_ylim(42, 150)
    fig.savefig(os.path.join(out_dir, "deflation.png"), dpi=200)
    plt.close(fig)

    # Figure 2: Bandpass detrending & oscillometric envelope (SV1 & JP3)
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 6.4), sharex="col", constrained_layout=True)
    for col_idx, (key, label) in enumerate([
        ("SV1", "Subject 1 (Trial SV1)"),
        ("JP3", "Subject 2 (Trial JP3)"),
    ]):
        r = results[key]
        ax_top, ax_bot = axes[0, col_idx], axes[1, col_idx]
        ax_top.plot(r.t, r.raw_mmhg, color="#2563eb", lw=1.1, alpha=0.85, label="Raw cuff pressure")
        ax_top.plot(r.t, r.baseline_mmhg, color="#141619", lw=1.0, ls="--", alpha=0.55, label="Low-pass baseline")
        ax_top.axvline(r.t[r.idx_sys], color="#dc2626", ls="--", lw=1.3, label=f"SBP: {r.systolic:.1f} mmHg")
        ax_top.axvline(r.t[r.idx_map], color="#0f766e", ls="-", lw=1.4, label=f"MAP: {r.map_bp:.1f} mmHg")
        ax_top.axvline(r.t[r.idx_dia], color="#b45309", ls="--", lw=1.3, label=f"DBP: {r.diastolic:.1f} mmHg")
        ax_top.scatter(
            [r.t[r.idx_sys], r.t[r.idx_map], r.t[r.idx_dia]],
            [r.systolic, r.map_bp, r.diastolic],
            color=["#dc2626", "#0f766e", "#b45309"],
            zorder=5,
            s=36,
        )
        ax_top.set_title(
            f"{label}  —  {r.systolic:.1f} / {r.diastolic:.1f} mmHg  (HR {r.hr_bpm:.0f} bpm)",
            fontsize=11,
            fontweight="bold",
            pad=8,
        )
        ax_top.grid(True, color="#e2e1da", linewidth=0.7)
        ax_top.spines["top"].set_visible(False)
        ax_top.spines["right"].set_visible(False)
        ax_top.legend(frameon=True, facecolor="#f7f7f4", edgecolor="#e2e1da", fontsize=8.5, loc="upper right")

        ax_bot.plot(r.t, r.osc_mmhg, color="#94a3b8", lw=0.85, alpha=0.75, label="Bandpass (0.5–5 Hz)")
        ax_bot.plot(r.beat_t, r.beat_amp, "o", color="#64748b", ms=3.2, alpha=0.65, label="Beat p-p amplitude")
        ax_bot.plot(r.beat_t, r.env_amp, color="#0f766e", lw=2.2, label="Smoothed envelope")
        ax_bot.axhline(0.5 * r.max_osc_pp, color="#dc2626", ls=":", lw=1.2, label="0.5× max (SBP)")
        ax_bot.axhline(0.8 * r.max_osc_pp, color="#b45309", ls=":", lw=1.2, label="0.8× max (DBP)")
        ax_bot.axvline(r.t[r.idx_sys], color="#dc2626", ls="--", lw=1.1, alpha=0.85)
        ax_bot.axvline(r.t[r.idx_map], color="#0f766e", ls="-", lw=1.2, alpha=0.85)
        ax_bot.axvline(r.t[r.idx_dia], color="#b45309", ls="--", lw=1.1, alpha=0.85)
        ax_bot.set_xlabel("Time (s)", fontsize=10)
        ax_bot.grid(True, color="#e2e1da", linewidth=0.7)
        ax_bot.spines["top"].set_visible(False)
        ax_bot.spines["right"].set_visible(False)
        ax_bot.legend(frameon=True, facecolor="#f7f7f4", edgecolor="#e2e1da", fontsize=8.2, loc="lower right", ncol=2)

    axes[0, 0].set_ylabel("Cuff Pressure (mmHg)", fontsize=10)
    axes[1, 0].set_ylabel("Oscillation / Envelope (mmHg)", fontsize=10)
    fig.savefig(os.path.join(out_dir, "oscillations.png"), dpi=200)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description="Oscillometric BP detrending & extraction.")
    parser.add_argument("input_file", nargs="?", help="Optional 1-column .csv/.txt pressure file (mmHg)")
    parser.add_argument("--fs", type=float, default=FS_HZ, help="Sampling rate in Hz (default: 60)")
    parser.add_argument("--sys-ratio", type=float, default=0.50, help="Systolic ratio of A_max (default: 0.50)")
    parser.add_argument("--dia-ratio", type=float, default=0.80, help="Diastolic ratio of A_max (default: 0.80)")
    parser.add_argument("--plots", action="store_true", help="Regenerate PNG plots in assets/")
    args = parser.parse_args()

    if args.input_file:
        raw = load_pressure_file(args.input_file)
        res = extract_oscillometric_bp(
            raw,
            name=os.path.basename(args.input_file),
            fs=args.fs,
            sys_ratio=args.sys_ratio,
            dia_ratio=args.dia_ratio,
        )
        flag = " (SBP clipped at start)" if res.sbp_clipped else ""
        print(
            f"{res.name}: {res.systolic:.1f} / {res.diastolic:.1f} mmHg  "
            f"(MAP {res.map_bp:.1f}, HR {res.hr_bpm:.1f} bpm){flag}"
        )
        return

    repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    data_dir = os.path.join(repo_root, "data")

    print(f"{'Trial':<6} {'Dur(s)':>6} {'SBP':>8} {'MAP':>8} {'DBP':>8} {'HR(bpm)':>8} {'Notes'}")
    print("-" * 66)
    all_results: Dict[str, BPResult] = {}
    for name in ["SV1", "SV2", "SV3", "JP1", "JP2", "JP3"]:
        csv_path = os.path.join(data_dir, f"{name.lower()}_deflation.csv")
        raw = load_pressure_file(csv_path)
        res = extract_oscillometric_bp(
            raw,
            name=name,
            fs=args.fs,
            sys_ratio=args.sys_ratio,
            dia_ratio=args.dia_ratio,
        )
        all_results[name] = res
        note = "start ~113 mmHg (SBP lower bound)" if res.sbp_clipped else ""
        print(
            f"{res.name:<6} {res.duration_s:6.1f} {res.systolic:8.1f} "
            f"{res.map_bp:8.1f} {res.diastolic:8.1f} {res.hr_bpm:8.1f}  {note}"
        )

    for subj, keys in [("SV", ["SV1", "SV2", "SV3"]), ("JP", ["JP1", "JP2", "JP3"])]:
        sbp = np.mean([all_results[k].systolic for k in keys])
        sbp_sd = np.std([all_results[k].systolic for k in keys], ddof=1)
        mbp = np.mean([all_results[k].map_bp for k in keys])
        dbp = np.mean([all_results[k].diastolic for k in keys])
        dbp_sd = np.std([all_results[k].diastolic for k in keys], ddof=1)
        print(f"  {subj} (N=3): {sbp:.1f} +/- {sbp_sd:.1f} / {dbp:.1f} +/- {dbp_sd:.1f} mmHg (MAP {mbp:.1f})")

    if args.plots:
        assets_dir = os.path.join(repo_root, "assets")
        generate_figures(all_results, assets_dir)
        print(f"\nSaved plots to {assets_dir}")


if __name__ == "__main__":
    main()
