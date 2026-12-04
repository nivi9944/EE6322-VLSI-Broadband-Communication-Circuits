import sys, numpy as np, matplotlib.pyplot as plt

Kpd, Kvco = 1.68e-6, 2 * np.pi * 24e9      # A/rad, rad/s/V (measured)
R, C = 48, 75e-9                           # loop filter
pwl_file = sys.argv[1] if len(sys.argv) > 1 else "vrx_pwl_20us.txt"
tie_file = sys.argv[2] if len(sys.argv) > 2 else "tie.csv"
f_max = 20e6

def fit_tie(t, T):
    n = np.r_[0, np.cumsum(np.round(np.diff(t) / T))]
    return t - np.polyval(np.polyfit(n, t, 1), n)

# input jitter (Vrx edges from PWL) and output jitter (clock edges)
tp, vp = np.loadtxt(pwl_file, unpack=True)
ch = np.where(np.diff(vp) != 0)[0]
t_in = (tp[ch] + tp[ch + 1]) / 2
t_clk = np.loadtxt(tie_file, delimiter=",", usecols=0)
T = np.median(np.diff(t_clk))
sel = (t_in >= t_clk[0]) & (t_in <= t_clk[-1])
x = np.interp(t_clk, t_in[sel], fit_tie(t_in[sel], T))
y = fit_tie(t_clk, T)

# Welch: 50 % overlapping Hann segments
L = len(x) // 4
w = np.hanning(L)
starts = range(0, len(x) - L + 1, L // 2)
Pxx = Pyy = Pxy = 0
for s in starts:
    X = np.fft.rfft(w * (x[s:s+L] - x[s:s+L].mean()))
    Y = np.fft.rfft(w * (y[s:s+L] - y[s:s+L].mean()))
    Pxx, Pyy, Pxy = Pxx + abs(X)**2, Pyy + abs(Y)**2, Pxy + np.conj(X) * Y
f = np.fft.rfftfreq(L, T)
norm = len(starts) * (w**2).sum() / T / 2

# log-spaced bins: ratio of summed spectra
edges = np.logspace(np.log10(f[1]), np.log10(f_max), 18)
fb, Hb, Cb = [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (f >= lo) & (f < hi)
    if m.any():
        fb.append(np.sqrt(lo * hi))
        Hb.append(abs(Pxy[m].sum()) / Pxx[m].sum())
        Cb.append(abs(Pxy[m].sum())**2 / (Pxx[m].sum() * Pyy[m].sum()))
fb, Hb, Cb = map(np.array, (fb, Hb, Cb))

# model
fm = np.logspace(4, 8, 4000)
sm = 2j * np.pi * fm
G = Kpd * (R + 1 / (sm * C)) * Kvco / sm
Hm = 20 * np.log10(abs(G / (1 + G)))
bw = fm[np.argmax(Hm < -3)]

# fit H(s) = wu(s + 1/RC) / (s^2 + wu s + wu/RC) to the measured points
def H_db(f, wu, rc):
    s = 2j * np.pi * f
    return 20 * np.log10(abs(wu * (s + 1 / rc) / (s**2 + wu * s + wu / rc)))

wus = 2 * np.pi * np.logspace(np.log10(0.5e6), np.log10(8e6), 300)
rcs = np.logspace(-7, -4, 200)
err = [[np.sum(Cb * (H_db(fb, a, b) - 20 * np.log10(Hb))**2) for b in rcs] for a in wus]
i, j = np.unravel_index(np.argmin(err), (len(wus), len(rcs)))
Hf = H_db(fm, wus[i], rcs[j])
bw_fit = fm[np.argmax(Hf < -3)]

fig, ax = plt.subplots(2, 1, figsize=(9, 8), sharex=True)
band = (f > 0) & (f <= f_max)
ax[0].loglog(f[band], np.sqrt(Pxx[band] / norm) * 1e12, lw=1, label="input jitter (Vrx)")
ax[0].loglog(f[band], np.sqrt(Pyy[band] / norm) * 1e12, lw=1, label="output jitter (recovered clock)")
ax[0].axvline(bw, ls=":", c="gray")
ax[0].set(ylabel="jitter density (ps/√Hz)", title="Input vs output jitter spectrum")
ax[0].legend(); ax[0].grid(alpha=0.3, which="both")

ax[1].semilogx(fm, Hm, "k--", lw=1.5, label=f"model: BW {bw/1e6:.2f} MHz, peaking {Hm.max():.3f} dB")
ax[1].semilogx(fb, 20 * np.log10(Hb), "o", c="tab:red", ms=6, label="measured from transient")
ax[1].semilogx(fm, Hf, c="tab:red", lw=2, label=f"fit to measured: BW {bw_fit/1e6:.2f} MHz")
ax[1].axhline(-3, ls=":", c="gray"); ax[1].axvline(bw, ls=":", c="gray")
ax[1].set(xlim=(1e5, 1e8), ylim=(-25, 3), xlabel="jitter frequency (Hz)", ylabel="|JTRAN| (dB)",
          title="Jitter transfer function")
ax[1].legend(loc="lower left"); ax[1].grid(alpha=0.3, which="both")
plt.tight_layout(); plt.savefig("jtran.png", dpi=150); plt.show()

print(f"fit  : -3 dB BW = {bw_fit/1e6:.2f} MHz")
print(f"model: -3 dB BW = {bw/1e6:.2f} MHz, peaking = {Hm.max():.3f} dB at {fm[Hm.argmax()]/1e3:.0f} kHz")
for a, b, c in zip(fb, Hb, Cb):
    print(f"{a/1e6:7.2f} MHz  {20*np.log10(b):6.2f} dB  coherence {c:.2f}")
