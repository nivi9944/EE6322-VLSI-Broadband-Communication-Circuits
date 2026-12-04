import sys, numpy as np, matplotlib.pyplot as plt

t, tie = np.loadtxt(sys.argv[1] if len(sys.argv) > 1 else "tie.csv", delimiter=",", unpack=True)
T = np.median(np.diff(t))
f_lo, f_hi = 100e3, 20e6

X = np.fft.rfft(tie - tie.mean())
f = np.fft.rfftfreq(len(tie), T)
P = 2 * abs(X) ** 2 / len(tie) ** 2
band = (f >= f_lo) & (f <= f_hi)
rms_band = np.sqrt(P[band].sum())
rms_all = tie.std()

fig, ax = plt.subplots(3, 1, figsize=(10, 10))

ax[0].plot(t * 1e6, tie * 1e12, lw=0.4)
ax[0].set(xlabel="time (µs)", ylabel="TIE (ps)",
          title=f"Recovered clock time-interval error  (rms {rms_all*1e15:.0f} fs = {rms_all/T:.4f} UI)")
ax[0].grid(alpha=0.3)

ax[1].hist(tie * 1e12, bins=100)
ax[1].set(xlabel="TIE (ps)", ylabel="count", title="Jitter histogram")
ax[1].grid(alpha=0.3)

ax[2].loglog(f[1:], np.sqrt(P[1:]) * 1e12, lw=0.5)
ax[2].axvspan(f_lo, f_hi, color="orange", alpha=0.2,
              label=f"100 kHz–20 MHz: {rms_band*1e15:.0f} fs = {rms_band/T:.4f} UI")
ax[2].set(xlabel="frequency (Hz)", ylabel="TIE spectrum (ps)", title="Jitter spectrum")
ax[2].legend()
ax[2].grid(alpha=0.3, which="both")

plt.tight_layout()
plt.savefig("jitter_plots.png", dpi=150)
plt.show()
