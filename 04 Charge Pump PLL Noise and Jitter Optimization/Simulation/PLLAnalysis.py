"""
EE6322 - Charge-pump PLL: full analysis, all figures + numbers.
Run:  python3 PLLAnalysis.py      (needs PLLModel.py in the same folder)
"""
import json
import itertools
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PLLModel import *

plt.rcParams.update({
    "font.family": "serif", "font.size": 10, "axes.grid": True,
    "grid.alpha": 0.35, "grid.linestyle": ":", "axes.spines.top": False,
    "axes.spines.right": False, "figure.dpi": 150, "savefig.bbox": "tight",
    "legend.frameon": False,
})
COL = dict(ref="#2b6cb0", cp="#c05621", R="#2f855a", vco="#805ad5", total="#1a202c")
LAB = dict(ref="Reference", cp="Charge pump", R="Loop-filter R", vco="VCO", total="Total")
FIG = "figs/"

ICP = 1e-3                       # chosen from the Icp trade-off sweep (fig a_icp)
PM_OPT = 68.0                    # >60 deg even at the worst +/-20 % corner
F3_MAX = f_ref / 10              # continuous-time validity / stability limit
res = {"Icp": ICP}

# ================================================================= (a) sweep
# f3dB/fc ratio depends only on PM -> sweep fc, record the real f3dB
def sweep(pm, fcs):
    rows = []
    for fc in fcs:
        d = design(fc, ICP, pm)
        m = loop_metrics(**d)
        j = jitter(output_psd(FGRID, **d))
        rows.append((m["f3dB"], j, d, m))
    return rows

fcs = np.logspace(np.log10(30e3), np.log10(20e6), 160)

# refine the bandwidth so f3dB sits exactly on the limit
rows = sweep(PM_OPT, fcs)
ratio = rows[0][0] / fcs[0]
fc_opt = F3_MAX / ratio
d_opt = design(fc_opt, ICP, PM_OPT)
m_opt = loop_metrics(**d_opt)
j_opt = jitter(output_psd(FGRID, **d_opt))

# unconstrained minimum (for discussion)
jt = np.array([r[1]["total"] for r in rows])
i_un = int(np.argmin(jt))

res.update(PM=PM_OPT, fc=fc_opt, design=d_opt, metrics=m_opt,
           jitter={k: v for k, v in j_opt.items()},
           unconstrained=dict(f3dB=rows[i_un][0], jitter=jt[i_un]))
LG_dc_const = ICP * Kv / (2 * np.pi * N * (d_opt["C1"] + d_opt["C2"]))  # K in K/s^2
res["K_loop"] = LG_dc_const

# ---- Fig 1: jitter vs f3dB
f3 = np.array([r[0] for r in rows])
plt.figure(figsize=(6.4, 3.8))
for k in ["ref", "cp", "R", "vco"]:
    plt.loglog(f3 / 1e6, [r[1][k] * 1e15 for r in rows], color=COL[k], lw=1.2, ls="--", label=LAB[k])
plt.loglog(f3 / 1e6, jt * 1e15, color=COL["total"], lw=2.2, label=LAB["total"])
plt.axvspan(F3_MAX / 1e6, f3.max() / 1e6, color="0.85", alpha=0.6, lw=0)
plt.text(F3_MAX / 1e6 * 1.15, 15, r"$f_{-3dB} > f_{ref}/10$" + "\n(not allowed)", fontsize=8, color="0.3")
plt.plot(m_opt["f3dB"] / 1e6, j_opt["total"] * 1e15, "o", ms=7, mfc="w", mec="crimson", mew=2, zorder=5)
plt.annotate(f"chosen design\n{m_opt['f3dB']/1e6:.2f} MHz, {j_opt['total']*1e15:.0f} fs",
             (m_opt["f3dB"] / 1e6, j_opt["total"] * 1e15), xytext=(0.15, 150),
             fontsize=8, arrowprops=dict(arrowstyle="->", color="crimson"), color="crimson")
L_in = 10 * np.log10(sum(output_psd(np.array([1e5]), **d_opt).values())[0] / 2)
f_x = 1e5 * 10 ** ((-70 - L_in) / 20)          # in-band floor meets free-running VCO
res["f_cross"] = f_x
plt.axvline(f_x / 1e6, color="0.35", ls="-.", lw=1)
plt.text(f_x / 1e6 * 1.08, 1500, "noise\ncrossover\n%.1f MHz" % (f_x / 1e6), fontsize=7.5, color="0.3")
plt.xlabel(r"Closed-loop $-3$ dB bandwidth $f_{-3dB}$ (MHz)")
plt.ylabel("Integrated rms jitter (fs)")
plt.title(f"Output jitter vs. PLL bandwidth  (PM = {PM_OPT:.0f}°, $I_{{cp}}$ = 1 mA)", fontsize=10)
plt.ylim(10, 1e4)
plt.legend(ncol=3, fontsize=8, loc="upper right")
plt.savefig(FIG + "a_jitter_vs_bw.png")
plt.close()

# ---- Fig 2: jitter and C2 vs PM at the chosen bandwidth
pms = np.arange(55, 85.5, 0.5)
jp, c2s = [], []
for pm in pms:
    r_ = sweep(pm, [1e6])[0][0] / 1e6
    d = design(F3_MAX / r_, ICP, pm)
    jp.append(jitter(output_psd(FGRID, **d))["total"])
    c2s.append(d["C2"])
fig, a = plt.subplots(figsize=(5.8, 3.0))
a.plot(pms, np.array(jp) * 1e15, color=COL["total"], lw=2, label="jitter")
a.set_xlabel("Phase margin (deg)")
a.set_ylabel("rms jitter (fs)")
a2 = a.twinx()
a2.plot(pms, np.array(c2s) * 1e12, color=COL["R"], lw=1.6, ls="--", label="$C_2$")
a2.set_ylabel("$C_2$ (pF)", color=COL["R"])
a2.spines["right"].set_visible(True)
a2.grid(False)
a.axvspan(55, 60, color="0.85", alpha=0.6, lw=0)
a.axvline(PM_OPT, color="crimson", ls=":", lw=1.2)
a.text(PM_OPT + 0.5, max(jp) * 1e15 * 0.99, f"chosen {PM_OPT:.0f}°", color="crimson", fontsize=8)
a.set_title(r"Phase-margin trade-off at $f_{-3dB}$ = 4 MHz", fontsize=10)
h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
a.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=8)
plt.savefig(FIG + "a_jitter_vs_pm.png")
plt.close()
res["pm_scan"] = dict(pm=list(pms), jit=jp, C2=c2s)

# ---- Fig 3: Icp trade-off at f3dB = 4 MHz, PM_OPT
icps = np.logspace(np.log10(20e-6), np.log10(5e-3), 40)
r_ = sweep(PM_OPT, [1e6])[0][0] / 1e6
ji = {k: [] for k in ["ref", "cp", "R", "vco", "total"]}
Rs, C1s = [], []
for I in icps:
    d = design(F3_MAX / r_, I, PM_OPT)
    j = jitter(output_psd(FGRID, **d))
    for k in ji:
        ji[k].append(j[k])
    Rs.append(d["R"]); C1s.append(d["C1"])
fig, a = plt.subplots(figsize=(6.0, 3.2))
for k in ["ref", "cp", "R", "vco"]:
    a.loglog(icps * 1e3, np.array(ji[k]) * 1e15, color=COL[k], ls="--", lw=1.2, label=LAB[k])
a.loglog(icps * 1e3, np.array(ji["total"]) * 1e15, color=COL["total"], lw=2.2, label="Total")
a.axvline(ICP * 1e3, color="crimson", ls=":", lw=1.2)
a.set_xlabel("Charge-pump current $I_{cp}$ (mA)")
a.set_ylabel("rms jitter (fs)")
a.set_title(r"Effect of $I_{cp}$ ($f_{-3dB}$ = 4 MHz, PM = 68°)", fontsize=10)
a.legend(fontsize=8, ncol=2, loc="lower left")
plt.savefig(FIG + "a_jitter_vs_icp.png")
plt.close()

# ================================================================= (b) NTFs
f = np.logspace(3, 8.3, 3000)
t = tfs(f, **d_opt)
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.0), sharex=True)
items = [("ntf_ref", "ref", r"$|\Phi_{out}/\Phi_{ref}|$ (dB)"),
         ("ntf_cp", "cp", r"$|\Phi_{out}/I_{n,cp}|$ (dB rad/A)"),
         ("ntf_R", "R", r"$|\Phi_{out}/V_{n,R}|$ (dB rad/V)"),
         ("ntf_vco", "vco", r"$|\Phi_{out}/\Phi_{vco}|$ (dB)")]
for a, (key, c, yl) in zip(ax.flat, items):
    a.semilogx(f, 20 * np.log10(np.abs(t[key])), color=COL[c], lw=1.8)
    a.axvline(m_opt["f3dB"], color="0.4", ls=":", lw=1)
    a.set_title(LAB[c] + " noise", fontsize=9.5)
    a.set_ylabel(yl, fontsize=8.5)
for a in ax[1]:
    a.set_xlabel("Frequency (Hz)")
fig.suptitle("Noise transfer functions to the PLL output (dotted line: $f_{-3dB}$)", fontsize=10)
fig.tight_layout()
plt.savefig(FIG + "b_ntfs.png")
plt.close()

# key NTF numbers
res["ntf_points"] = {
    "ref_inband_dB": float(20 * np.log10(np.abs(t["ntf_ref"][0]))),
    "ref_peak_dB": float(20 * np.log10(np.abs(t["ntf_ref"]).max())),
    "cp_inband_dB": float(20 * np.log10(np.abs(t["ntf_cp"][0]))),
    "R_peak_dB": float(20 * np.log10(np.abs(t["ntf_R"]).max())),
    "R_peak_f": float(f[np.argmax(np.abs(t["ntf_R"]))]),
    "vco_peak_dB": float(20 * np.log10(np.abs(t["ntf_vco"]).max())),
}

# ================================================================= (c) PSD
psd = output_psd(f, **d_opt)
tot = sum(psd.values())
plt.figure(figsize=(6.6, 3.9))
plt.semilogx(f, L_vco_dBc(f), color=COL["vco"], lw=1, ls=":", label="Free-running VCO")
for k in ["ref", "cp", "R", "vco"]:
    plt.semilogx(f, 10 * np.log10(psd[k] / 2 + 1e-300), color=COL[k], lw=1.4, label=LAB[k])
plt.semilogx(f, 10 * np.log10(tot / 2), color=COL["total"], lw=2.2, label="Total output")
plt.axvline(m_opt["f3dB"], color="0.4", ls="--", lw=0.8)
plt.ylim(-170, -40)
plt.xlabel("Offset frequency (Hz)")
plt.ylabel(r"$\mathcal{L}(f)$ (dBc/Hz)")
plt.title("Output phase-noise contributions at the optimum design", fontsize=10)
plt.legend(fontsize=8, ncol=2, loc="lower left")
plt.savefig(FIG + "c_psd.png")
plt.close()

# cumulative jitter
cum = np.sqrt(np.concatenate([[0], np.cumsum(np.diff(f) * 0.5 * (tot[1:] + tot[:-1]))])) / (2 * np.pi * f_out)
plt.figure(figsize=(5.6, 2.8))
plt.semilogx(f, cum * 1e15, color=COL["total"], lw=2)
plt.axvline(m_opt["f3dB"], color="0.4", ls="--", lw=0.8)
plt.xlabel("Upper integration limit (Hz)")
plt.ylabel("Accumulated jitter (fs)")
plt.title("Cumulative rms jitter (lower limit 1 kHz)", fontsize=10)
plt.savefig(FIG + "c_cumjitter.png")
plt.close()
res["L_inband_dBc"] = float(10 * np.log10(tot[np.searchsorted(f, 1e5)] / 2))

# ================================================================= (d) open loop
f2 = np.logspace(3, 9, 4000)
LG = tfs(f2, **d_opt)["LG"]
mag = 20 * np.log10(np.abs(LG))
ph = np.degrees(np.unwrap(np.angle(LG)))
fz = 1 / (2 * np.pi * d_opt["R"] * d_opt["C1"])
Cs = d_opt["C1"] * d_opt["C2"] / (d_opt["C1"] + d_opt["C2"])
fp = 1 / (2 * np.pi * d_opt["R"] * Cs)
res.update(fz=fz, fp=fp)
fig, ax = plt.subplots(2, 1, figsize=(6.4, 4.8), sharex=True)
ax[0].semilogx(f2, mag, color=COL["ref"], lw=2)
ax[0].axhline(0, color="0.5", lw=0.8)
ax[0].set_ylabel("|LG| (dB)")
ax[1].semilogx(f2, ph, color=COL["cp"], lw=2)
ax[1].axhline(-180, color="0.5", lw=0.8)
ax[1].set_ylabel("∠LG (deg)")
ax[1].set_xlabel("Frequency (Hz)")
for a in ax:
    a.axvline(m_opt["fu"], color="crimson", ls="--", lw=0.9)
    a.axvline(fz, color="0.55", ls=":", lw=0.9)
    a.axvline(fp, color="0.55", ls=":", lw=0.9)
ax[0].text(fz * 1.1, 60, r"$f_z$", fontsize=8)
ax[0].text(fp * 1.1, 60, r"$f_p$", fontsize=8)
ax[0].text(m_opt["fu"] * 1.1, 15, rf"$f_c$ = {m_opt['fu']/1e6:.2f} MHz", fontsize=8, color="crimson")
iu = np.argmin(np.abs(mag))
ax[1].annotate("", (m_opt["fu"], -180), (m_opt["fu"], ph[iu]),
               arrowprops=dict(arrowstyle="<->", color="crimson"))
ax[1].text(m_opt["fu"] * 1.15, -160, f"PM = {m_opt['pm']:.1f}°", color="crimson", fontsize=8)
ax[1].set_ylim(-185, -95)
fig.suptitle(r"Open-loop gain $LG(s)=\Phi_{div}/\Phi_{e}$ of the optimised PLL", fontsize=10)
fig.tight_layout()
plt.savefig(FIG + "d_openloop.png")
plt.close()

# closed loop for reference
H = np.abs(tfs(f2, **d_opt)["H"]) / N
res["peaking_dB"] = float(20 * np.log10(H.max()))

# ================================================================= (e) +/-20 %
corners = []
for sR, s1, s2 in itertools.product([0.8, 1.0, 1.2], repeat=3):
    d = dict(R=d_opt["R"] * sR, C1=d_opt["C1"] * s1, C2=d_opt["C2"] * s2, Icp=ICP)
    m = loop_metrics(**d)
    j = jitter(output_psd(FGRID, **d))["total"]
    corners.append(dict(R=sR, C1=s1, C2=s2, f3dB=m["f3dB"], pm=m["pm"], fu=m["fu"], jit=j))
res["corners"] = corners

single = [c for c in corners if sorted([c["R"], c["C1"], c["C2"]]).count(1.0) == 2 or
          (c["R"] == c["C1"] == c["C2"] == 1.0)]
extreme = [c for c in corners if 1.0 not in (c["R"], c["C1"], c["C2"])]

fig, ax = plt.subplots(1, 3, figsize=(9.0, 3.4))
xs = np.arange(len(extreme))
lbl = [f"{'+' if c['R']>1 else '−'}{'+' if c['C1']>1 else '−'}{'+' if c['C2']>1 else '−'}" for c in extreme]
for a, key, sc, yl, col in [(ax[0], "f3dB", 1e-6, "$f_{-3dB}$ (MHz)", COL["ref"]),
                            (ax[1], "pm", 1, "PM (deg)", COL["cp"]),
                            (ax[2], "jit", 1e15, "jitter (fs)", COL["vco"])]:
    v = [c[key] * sc for c in extreme]
    a.bar(xs, v, color=col, alpha=0.8, width=0.6)
    nom = [c for c in corners if c["R"] == c["C1"] == c["C2"] == 1.0][0][key] * sc
    a.axhline(nom, color="k", ls="--", lw=1)
    a.set_xticks(xs)
    a.set_xticklabels(lbl, fontsize=10, rotation=90, family="monospace")
    a.set_title(yl, fontsize=9.5)
    lo, hi = min(v + [nom]), max(v + [nom])
    a.set_ylim(lo - 0.15 * (hi - lo) - 1e-9, hi + 0.15 * (hi - lo))
ax[1].axhline(60, color="crimson", lw=0.9, ls=":")
fig.suptitle("±20 % corners (signs = R, C1, C2); dashed = nominal", fontsize=10)
fig.tight_layout()
plt.savefig(FIG + "e_corners.png")
plt.close()

# closed-loop response at the corners
plt.figure(figsize=(6.0, 3.3))
for c in extreme:
    d = dict(R=d_opt["R"] * c["R"], C1=d_opt["C1"] * c["C1"], C2=d_opt["C2"] * c["C2"], Icp=ICP)
    plt.semilogx(f2, 20 * np.log10(np.abs(tfs(f2, **d)["H"]) / N), lw=0.9, alpha=0.8)
plt.semilogx(f2, 20 * np.log10(H), color="k", lw=2.2, label="nominal")
plt.axhline(-3, color="0.4", ls=":", lw=0.8)
plt.xlim(1e5, 1e8)
plt.ylim(-25, 4)
plt.xlabel("Frequency (Hz)")
plt.ylabel(r"$|\Phi_{out}/(N\Phi_{ref})|$ (dB)")
plt.title("Closed-loop response: nominal vs. the 8 extreme ±20 % corners", fontsize=10)
plt.legend()
plt.savefig(FIG + "e_closedloop.png")
plt.close()

json.dump(res, open("results.json", "w"), indent=1, default=float)
print(json.dumps({k: v for k, v in res.items() if k != "corners"}, indent=1, default=float))
print("\nCORNERS  R   C1  C2   f3dB(MHz)  PM   jitter(fs)")
for c in corners:
    print(f"        {c['R']:.1f} {c['C1']:.1f} {c['C2']:.1f}  {c['f3dB']/1e6:7.3f}  {c['pm']:5.1f}  {c['jit']*1e15:7.1f}")
