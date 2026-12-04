"""
EE6322 - Charge-Pump PLL noise / jitter optimisation
Linear phase-domain model of a type-II, 3rd-order CP-PLL
(PFD + CP + series R-C1 || C2 loop filter + VCO + /N).

All phase-noise PSDs are SINGLE-SIDED, in rad^2/Hz  (S_phi = 2 * L(f)).
"""
import numpy as np

# ------------------------------------------------------------------ constants
k_B, T = 1.380649e-23, 300.0
kT4 = 4 * k_B * T
gamma = 2.0 / 3.0               # long-channel MOSFET thermal-noise factor

# ------------------------------------------------------------------ given specs
f_ref  = 40e6                   # reference frequency
sig_ref = 300e-15               # reference rms jitter
N      = 128                    # divider ratio
f_out  = N * f_ref              # 5.12 GHz
K_vco  = 100e6                  # Hz/V
Kv     = 2 * np.pi * K_vco      # rad/s/V
t_on   = 400e-12                # PFD UP/DN overlap (reset) time
gm_cp  = 1e-3                   # CP current-source transconductance

# ------------------------------------------------------------------ noise sources
# Reference: total rms phase jitter spread uniformly over 0 .. f_ref/2
phi_ref_rms2 = (2 * np.pi * f_ref * sig_ref) ** 2
S_ref = phi_ref_rms2 / (f_ref / 2)                    # rad^2/Hz (white)

# Charge pump: UP and DN sources both ON only for t_on every T_ref
S_icp = 2 * kT4 * gamma * gm_cp * (t_on * f_ref)      # A^2/Hz (white)


def L_vco_dBc(f):
    """Free-running VCO phase noise (dBc/Hz) from the given asymptotic plot:
    -70 dBc/Hz @ 100 kHz, -20 dB/dec above 100 kHz, -30 dB/dec between
    10 kHz and 100 kHz, flat below 10 kHz."""
    f = np.asarray(f, float)
    L = np.where(f >= 1e5, -70 - 20 * np.log10(f / 1e5),
                 -70 - 30 * np.log10(np.maximum(f, 1e4) / 1e5))
    return L


def S_vco(f):
    return 2 * 10 ** (L_vco_dBc(f) / 10)              # rad^2/Hz


# ------------------------------------------------------------------ design equations
def pm_to_b(pm_deg):
    """b = wp/wz = 1 + C1/C2 that gives max phase margin pm at wc = sqrt(wz*wp)."""
    t = np.tan(np.radians(pm_deg))
    sb = t + np.sqrt(t * t + 1)                        # sqrt(b): (b-1)/(2 sqrt b) = tan(pm)
    return sb ** 2


def design(fc, Icp, pm_deg):
    """Return loop-filter components that place the unity-gain frequency at fc
    with the peak of the phase curve (= pm_deg) exactly at fc."""
    wc = 2 * np.pi * fc
    b = pm_to_b(pm_deg)
    # |Z(jwc)| = sqrt(b)/(wc*Ct) because |1+j sqrt(b)| / |1+j/sqrt(b)| = sqrt(b)
    Ct = Icp * Kv * np.sqrt(b) / (2 * np.pi * N * wc ** 2)   # |LG(jwc)| = 1
    C2 = Ct / b
    C1 = Ct - C2
    wz = wc / np.sqrt(b)
    R = 1 / (wz * C1)
    return dict(R=R, C1=C1, C2=C2, Icp=Icp)


# ------------------------------------------------------------------ transfer functions
def tfs(f, R, C1, C2, Icp):
    s = 2j * np.pi * np.asarray(f, float)
    Cs = C1 * C2 / (C1 + C2)
    Z = (1 + s * R * C1) / (s * (C1 + C2) * (1 + s * R * Cs))
    G = (Icp / (2 * np.pi)) * Z * Kv / s               # forward gain  phi_out/phi_e
    LG = G / N                                         # open-loop gain
    H = G / (1 + LG)                                   # closed loop phi_out/phi_ref
    return dict(
        LG=LG,
        H=H,
        ntf_ref=H,                                     # rad/rad
        ntf_cp=(2 * np.pi / Icp) * H,                  # rad/A
        ntf_R=(Kv / s) * (C1 / ((C1 + C2) * (1 + s * R * Cs))) / (1 + LG),  # rad/V
        ntf_vco=1 / (1 + LG),                          # rad/rad
    )


def output_psd(f, R, C1, C2, Icp):
    t = tfs(f, R, C1, C2, Icp)
    S_R = kT4 * R                                      # V^2/Hz
    return dict(
        ref=np.abs(t["ntf_ref"]) ** 2 * S_ref * (np.asarray(f) <= f_ref / 2),
        cp=np.abs(t["ntf_cp"]) ** 2 * S_icp,
        R=np.abs(t["ntf_R"]) ** 2 * S_R,
        vco=np.abs(t["ntf_vco"]) ** 2 * S_vco(f),
    )


F_LO, F_HI = 1e3, 100e6
FGRID = np.logspace(np.log10(F_LO), np.log10(F_HI), 6000)


def jitter(psd_dict, f=FGRID):
    """rms jitter (s) of each source and total, integrated F_LO..F_HI."""
    out = {}
    tot = 0
    for k, S in psd_dict.items():
        p = np.trapezoid(S, f)
        out[k] = np.sqrt(p) / (2 * np.pi * f_out)
        tot += p
    out["total"] = np.sqrt(tot) / (2 * np.pi * f_out)
    return out


def loop_metrics(R, C1, C2, Icp):
    """Unity-gain freq, phase margin and closed-loop -3 dB bandwidth (numeric)."""
    f = np.logspace(2, 9, 40000)
    t = tfs(f, R, C1, C2, Icp)
    mag = np.abs(t["LG"])
    i = np.argmin(np.abs(mag - 1))
    fu = f[i]
    pm = 180 + np.degrees(np.angle(t["LG"][i]))
    Hn = np.abs(t["H"]) / N
    j = np.where(Hn < 1 / np.sqrt(2))[0]
    j = j[j > np.argmax(Hn)][0]
    f3 = f[j]
    peak = 20 * np.log10(Hn.max())
    return dict(fu=fu, pm=pm, f3dB=f3, peaking_dB=peak)
