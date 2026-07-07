import os
import warnings
import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import butter, filtfilt
import pandas as pd
from datetime import datetime

# config
PATH = r"C:\Users\r.a.sumida\Desktop\Ephys Data\PID for Odors\4.13.2026 Recording"
FILE = "clock_odor_text_gain1x_20260413_223625.csv"
ODOR_LOGS = [
    "PID_odorlog_20260413_223639.csv",   # hex  (22:36)
    "PID_odorlog_20260413_224221.csv",   # bza  (22:42)
    "PID_odorlog_20260413_224653.csv",   # 2nd bza attempt  (22:46)
    "PID_odorlog_20260413_225052.csv",   # lool (22:50)
    "PID_odorlog_20260413_225518.csv",   # ger  (22:55)
    "PID_odorlog_20260413_230006.csv",   # cit  (23:00)
]
ODOR_NAMES = ["1% hexonal", "1% bza", "1% benzaldehyde", "1% linalool", "1% geraniol", "1% citral"]

IN_PATH = os.path.join(PATH, FILE)

WINDOW_SEC = 50.0
LOWPASS_HZ = 2.0
FILTER_ORDER = 4

PRE_S  = 5.0
POST_S = 30.0

# per-odor override of the post-offset window shown (defaults to POST_S normallu)
POST_OVERRIDES = {
    "1% geraniol": 15.0,
}


def load_time_value(path: str):
    df = pd.read_csv(path)
    df.columns = df.columns.str.strip().str.lower()
    t = df["time_s"].values.astype(float)
    y = df["voltage_v"].values.astype(float)
    if len(t) == 0:
        raise ValueError("No data found in file.")
    return t, y


def moving_median_baseline(t, y, window_sec):
    dt = np.median(np.diff(t))
    if dt <= 0:
        raise ValueError("Time vector is not strictly increasing.")
    window_pts = int(round(window_sec / dt))
    if window_pts < 3:
        window_pts = 3
    if window_pts % 2 == 0:
        window_pts += 1

    half = window_pts // 2
    ypad = np.pad(y, (half, half), mode="edge")

    baseline = np.empty_like(y)
    for i in range(len(y)):
        baseline[i] = np.median(ypad[i:i + window_pts])

    return baseline, window_pts


def lowpass_filter(t, y, cutoff_hz, order=4):
    dt = np.median(np.diff(t))
    fs = 1.0 / dt
    nyq = 0.5 * fs
    if cutoff_hz >= nyq:
        raise ValueError(f"Cutoff frequency must be < Nyquist frequency ({nyq:.3f} Hz)")
    wn = cutoff_hz / nyq
    b, a = butter(order, wn, btype="low")
    return filtfilt(b, a, y), fs


def parse_wall_to_sec(s):
    s = str(s).strip()
    for fmt in ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S", "%H:%M:%S.%f", "%H:%M:%S"):
        try:
            dt = datetime.strptime(s, fmt)
            return dt.hour * 3600 + dt.minute * 60 + dt.second + dt.microsecond / 1e6
        except ValueError:
            continue
    raise ValueError(f"Cannot parse timestamp: {s}")


def load_odor_spans(odor_path, t0_wall_sec):
    df = pd.read_csv(odor_path)
    df.columns = df.columns.str.strip().str.lower()
    df["t_sec"] = df["wall_time"].apply(parse_wall_to_sec) - t0_wall_sec
    on_times  = df[df["event"].str.strip().str.upper() == "ON" ]["t_sec"].values
    off_times = df[df["event"].str.strip().str.upper() == "OFF"]["t_sec"].values
    return list(zip(on_times, off_times))


def extract_trials_on_grid(t, y_sig, spans, t_grid):
    """Align each trial to its odor onset and interpolate onto a shared grid.

    Returns an (n_trials x n_gridpoints) matrix. Grid points that fall outside
    a given trial's available data are set to NaN so they are ignored in the
    mean/SEM (np.interp left/right = NaN).
    """
    M = np.full((len(spans), len(t_grid)), np.nan)
    for i, (t_on, t_off) in enumerate(spans):
        t_rel = t - t_on
        mask = (t_rel >= t_grid[0] - 1.0) & (t_rel <= t_grid[-1] + 1.0)
        if mask.sum() < 2:
            continue
        M[i, :] = np.interp(t_grid, t_rel[mask], y_sig[mask], left=np.nan, right=np.nan)
    return M


def mean_sem(M):
    """Mean and SEM across trials (rows), ignoring NaNs, computed per column."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        mean = np.nanmean(M, axis=0)
        sd = np.nanstd(M, axis=0, ddof=1)
    n = np.sum(~np.isnan(M), axis=0)
    sem = np.where(n > 1, sd / np.sqrt(n), np.nan)
    return mean, sem, n


def plot_odor_lp(odor_name, t_grid, M_lp, dur_median):
    lp_mean, lp_sem, _ = mean_sem(M_lp)
    n_trials = M_lp.shape[0]

    fig, ax = plt.subplots(figsize=(7, 4))

    ax.plot(t_grid, lp_mean, color="steelblue", linewidth=1.5, label="mean")
    ax.fill_between(t_grid, lp_mean - lp_sem, lp_mean + lp_sem,
                    color="steelblue", alpha=0.3, label="\u00b1 SEM")
    ax.axvspan(0, dur_median, color="pink", alpha=0.4, label="odor ON")
    ax.axvline(0, color="red", linewidth=0.8, linestyle="--")
    ax.axvline(dur_median, color="red", linewidth=0.8, linestyle="--")

    ax.set_xlabel("Time relative to odor onset (s)", fontsize=14)
    ax.set_ylabel("Voltage (V)", fontsize=14)
    # title is the bolded odor + trial count
    ax.set_title(f"{odor_name}   (n = {n_trials} trials)", fontsize=16, fontweight="bold")
    ax.legend(fontsize=12, loc="upper right")
    ax.tick_params(axis="both", labelsize=14)

    # clip x-axis tight to the trace (no margin past either end)
    finite = np.isfinite(lp_mean)
    if finite.any():
        ax.set_xlim(t_grid[finite][0], t_grid[finite][-1])
    else:
        ax.set_xlim(t_grid[0], t_grid[-1])

    # no bounding box and no gridlines
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    return fig


# load & process
t_raw, y = load_time_value(IN_PATH)

df_clock = pd.read_csv(IN_PATH)
t0_wall_sec = parse_wall_to_sec(df_clock["wall_time"].iloc[0])
t = t_raw - t_raw[0]

order = np.argsort(t)
t = t[order]
y = y[order]
mask = np.concatenate(([True], np.diff(t) > 0))
t = t[mask]
y = y[mask]

baseline, window_pts = moving_median_baseline(t, y, WINDOW_SEC)
y_corr = y - baseline
y_lp, fs = lowpass_filter(t, y_corr, LOWPASS_HZ, FILTER_ORDER)

dt = np.median(np.diff(t))

print(f"Sampling rate: {fs:.3f} Hz")
print(f"t0 wall clock: {t0_wall_sec:.3f} s since midnight")

# plot (low-pass filtered mean +/- SEM across trials, per odor)
for log, odor_name in zip(ODOR_LOGS, ODOR_NAMES):
    odor_path = os.path.join(PATH, log)
    if not os.path.exists(odor_path):
        print(f"Warning: not found, skipping: {log}")
        continue

    spans = load_odor_spans(odor_path, t0_wall_sec)
    if not spans:
        print(f"Warning: no spans parsed from {log}")
        continue

    durations = np.array([t_off - t_on for t_on, t_off in spans], dtype=float)
    dur_median = float(np.median(durations))
    post_s = POST_OVERRIDES.get(odor_name, POST_S)

    # shared onset-aligned grid: PRE_S before onset to median odor offset + post window
    t_grid = np.arange(-PRE_S, dur_median + post_s, dt)

    M_lp = extract_trials_on_grid(t, y_lp, spans, t_grid)

    print(f"{odor_name}: {len(spans)} trials, median odor duration {dur_median:.2f} s")

    plot_odor_lp(odor_name, t_grid, M_lp, dur_median)

plt.show()