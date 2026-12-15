# Heart rate and breathing rate from one ECG + PPG + respiration-belt recording:
# how well does the PPG agree with the ECG, and can breathing be read from the ECG alone?
import numpy as np, neurokit2 as nk, matplotlib.pyplot as plt
from scipy.signal import butter, filtfilt, welch
from scipy.interpolate import interp1d

plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False, "font.size": 10})
BLUE, RED, GREY = "#2f6fd6", "#d1495b", "#8a8a8a"

df = nk.data("bio_resting_5min_100hz")          # one person, 5 min at rest, 100 Hz
fs = 100
ecg, ppg, rsp = df["ECG"].values, df["PPG"].values, df["RSP"].values
t = np.arange(len(ecg)) / fs

# 1) beats: R peaks in the ECG, systolic peaks in the PPG
r_raw = nk.ecg_peaks(nk.ecg_clean(ecg, sampling_rate=fs), sampling_rate=fs)[1]["ECG_R_Peaks"]
p = nk.ppg_findpeaks(nk.ppg_clean(ppg, sampling_rate=fs), sampling_rate=fs)["PPG_Peaks"]

# drop extra R peaks (an interval shorter than 60% of the median beat is not physiological here)
med_rr = np.median(np.diff(r_raw))
r = [r_raw[0]]
for x in r_raw[1:]:
    if x - r[-1] > 0.6 * med_rr: r.append(x)
r = np.array(r)

# 2) pair each R peak with the first PPG peak 100-600 ms later (pulse arrival time)
ri_idx, pi_idx = [], []
for i, x in enumerate(r):
    j = np.where((p > x + 0.1 * fs) & (p < x + 0.6 * fs))[0]
    if len(j) and (not pi_idx or j[0] != pi_idx[-1]): ri_idx.append(i); pi_idx.append(j[0])
ri_idx, pi_idx = np.array(ri_idx), np.array(pi_idx)
pat = (p[pi_idx] - r[ri_idx]) / fs * 1000                         # ms

# beat-to-beat heart rate, only where both the R peaks and the pulses are consecutive
ok = (np.diff(ri_idx) == 1) & (np.diff(pi_idx) == 1)
hr_ecg = (60 / (np.diff(r[ri_idx]) / fs))[ok]
hr_ppg = (60 / (np.diff(p[pi_idx]) / fs))[ok]
bt = r[ri_idx][1:][ok] / fs / 60
diff = hr_ppg - hr_ecg
bad = np.abs(diff) > 10                                           # beats where the two disagree by >10 bpm
print(f"{len(r_raw)} R peaks found, {len(r_raw) - len(r)} removed as extra; {len(p)} PPG peaks; {len(ri_idx)} beats paired")
print(f"pulse arrival time: {pat.mean():.0f} ± {pat.std():.0f} ms")
print(f"beat intervals compared: {len(diff)}, disagreeing by more than 10 bpm: {bad.sum()}")
print(f"PPG - ECG heart rate: bias {diff.mean():+.2f} bpm, 95% limits of agreement {diff.mean()-1.96*diff.std():+.1f} to {diff.mean()+1.96*diff.std():+.1f} bpm")
hr30e = [60 / np.mean(np.diff(r[(r >= s) & (r < s + 30 * fs)]) / fs) for s in range(0, len(ecg) - 30 * fs + 1, 30 * fs)]
hr30p = [60 / np.mean(np.diff(p[(p >= s) & (p < s + 30 * fs)]) / fs) for s in range(0, len(ecg) - 30 * fs + 1, 30 * fs)]
print(f"30 s average heart rate: largest PPG-ECG difference {np.max(np.abs(np.subtract(hr30p, hr30e))):.2f} bpm")

# 3) breathing: belt reference vs two ECG-derived signals (R-peak amplitude and RR intervals)
grid = np.arange(r[1] / fs, r[-2] / fs, 0.25)                    # 4 Hz
def resample(times, values): return interp1d(times, values, kind="cubic")(grid)
bb, ab = butter(2, [0.1, 0.5], btype="band", fs=4)
amp = filtfilt(bb, ab, resample(r / fs, ecg[r]))                  # amplitude modulation
rr_s = np.diff(r) / fs; keep = rr_s < 1.4 * med_rr / fs            # skip intervals that span a missed beat
rsa = filtfilt(bb, ab, resample(r[1:][keep] / fs, rr_s[keep]))    # respiratory sinus arrhythmia
belt = filtfilt(bb, ab, interp1d(t, rsp)(grid))

def rate(x, win=60, step=10):                                     # breaths/min in sliding windows
    out = []
    for s in np.arange(0, len(x) - win * 4, step * 4):
        f, pw = welch(x[s:s + win * 4], fs=4, nperseg=win * 4, nfft=4096)
        k = (f >= 0.1) & (f <= 0.5); out.append(60 * f[k][np.argmax(pw[k])])
    return np.array(out)
rb, ra, rr_ = rate(belt), rate(amp), rate(rsa)
for name, x in [("R-peak amplitude", ra), ("RR intervals", rr_)]:
    e = np.abs(x - rb)
    print(f"breathing rate from {name:16s}: mean abs error {e.mean():.2f} breaths/min, within 2 breaths/min in {np.mean(e <= 2):.0%} of windows")
print(f"belt breathing rate: {rb.mean():.1f} breaths/min (range {rb.min():.1f}-{rb.max():.1f})")

# ---- figures
fig, ax = plt.subplots(3, 1, figsize=(10, 6), sharex=True)
w = (t >= 60) & (t < 70)
ax[0].plot(t[w], ecg[w], color=BLUE, lw=1); ax[0].plot(r[(r >= 6000) & (r < 7000)] / fs, ecg[r[(r >= 6000) & (r < 7000)]], "o", color=RED, ms=4)
ax[0].set_ylabel("ECG (mV)")
ax[1].plot(t[w], ppg[w], color=BLUE, lw=1); ax[1].plot(p[(p >= 6000) & (p < 7000)] / fs, ppg[p[(p >= 6000) & (p < 7000)]], "o", color=RED, ms=4)
ax[1].set_ylabel("PPG (a.u.)")
ax[2].plot(t[w], rsp[w], color=BLUE, lw=1); ax[2].set_ylabel("Respiration belt"); ax[2].set_xlabel("Time (s)")
fig.suptitle(f"10 seconds of the recording: R peaks and pulse peaks (pulse arrival time {pat.mean():.0f} ms on average)", fontsize=11)
fig.tight_layout(); fig.savefig("figures/vitals_1_signals.png"); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(bt, hr_ecg, color=GREY, lw=1.6, label="ECG"); ax[0].plot(bt, hr_ppg, color=BLUE, lw=1, label="PPG")
ax[0].set_xlabel("Time (min)"); ax[0].set_ylabel("Heart rate (bpm)"); ax[0].legend(frameon=False); ax[0].set_title("Beat-to-beat heart rate")
m = (hr_ppg + hr_ecg) / 2
ax[1].scatter(m[~bad], diff[~bad], s=8, color=BLUE, alpha=.6); ax[1].scatter(m[bad], diff[bad], s=16, color=RED, marker="x")
for y, ls in [(diff.mean(), "-"), (diff.mean() + 1.96 * diff.std(), "--"), (diff.mean() - 1.96 * diff.std(), "--")]: ax[1].axhline(y, color=GREY, ls=ls, lw=1)
ax[1].set_xlabel("Mean of PPG and ECG (bpm)"); ax[1].set_ylabel("PPG − ECG (bpm)"); ax[1].set_title("Bland–Altman (dashed: 95% limits of agreement)")
fig.tight_layout(); fig.savefig("figures/vitals_2_heart_rate_agreement.png"); plt.close(fig)

fig, ax = plt.subplots(2, 1, figsize=(10, 5.5))
z = lambda x: (x - x.mean()) / x.std()
k = (grid >= 60) & (grid < 120)
ax[0].plot(grid[k], z(belt)[k], color=GREY, lw=2, label="Respiration belt")
ax[0].plot(grid[k], z(amp)[k], color=BLUE, lw=1.2, label="From R-peak amplitude")
ax[0].plot(grid[k], z(rsa)[k], color=RED, lw=1.2, label="From RR intervals")
ax[0].set_xlabel("Time (s)"); ax[0].set_ylabel("Standardised"); ax[0].legend(frameon=False, ncol=3, loc="upper right"); ax[0].set_title("Breathing read from the ECG (one minute)")
wt = np.arange(len(rb)) * 10 / 60 + 0.5
ax[1].plot(wt, rb, color=GREY, lw=2, label="Belt"); ax[1].plot(wt, ra, color=BLUE, label="R-peak amplitude"); ax[1].plot(wt, rr_, color=RED, label="RR intervals")
ax[1].set_xlabel("Window centre (min)"); ax[1].set_ylabel("Breaths/min"); ax[1].legend(frameon=False, ncol=3); ax[1].set_title("Breathing rate in 60 s windows")
fig.tight_layout(); fig.savefig("figures/vitals_3_breathing.png"); plt.close(fig)
