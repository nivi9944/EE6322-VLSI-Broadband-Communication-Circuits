#!/usr/bin/env python3
"""Vrx PWL for the EE6322 linear-PD CDR (roll EE23B051): PRBS7 NRZ CMOS, 0/1.2 V, 10 ps edges, 20 us.
Bit period T = 100 ps + 0.2 ps * 51 = 110.2 -> 110 ps (9.0909 Gb/s).
Edge jitter = output phase noise of my charge-pump PLL (5.12 GHz, R=23.38k, C1=12.52p,
C2=0.492p, Icp=1 mA), converted to time and synthesised by inverse FFT.  Pure stdlib."""
import math, cmath, random, sys

T, TR, VH, TSTOP = 110e-12, 10e-12, 1.2, 20e-6
OUT = sys.argv[1] if len(sys.argv) > 1 else "vrx_pwl_20us.txt"

# ---------------- Charge-pump PLL model (same equations as PLLModel.py)
kT4 = 4 * 1.380649e-23 * 300.0
f_ref, sig_ref, N, Kv = 40e6, 300e-15, 128, 2 * math.pi * 100e6
f_out = N * f_ref
S_ref = (2 * math.pi * f_ref * sig_ref) ** 2 / (f_ref / 2)
S_icp = 2 * kT4 * (2 / 3) * 1e-3 * (400e-12 * f_ref)
R, C1, C2, Icp = 23.38e3, 12.52e-12, 0.492e-12, 1e-3

def L_vco(f):
    return -70 - 20 * math.log10(f / 1e5) if f >= 1e5 else -70 - 30 * math.log10(max(f, 1e4) / 1e5)

def S_phi(f):                      # single-sided output phase PSD, rad^2/Hz
    s = 2j * math.pi * f
    Cs = C1 * C2 / (C1 + C2)
    Z = (1 + s * R * C1) / (s * (C1 + C2) * (1 + s * R * Cs))
    G = Icp / (2 * math.pi) * Z * Kv / s
    LG = G / N
    H = G / (1 + LG)
    ntf_R = (Kv / s) * (C1 / ((C1 + C2) * (1 + s * R * Cs))) / (1 + LG)
    p = abs(H) ** 2 * S_ref * (f <= f_ref / 2)
    p += abs(2 * math.pi / Icp * H) ** 2 * S_icp
    p += abs(ntf_R) ** 2 * kT4 * R
    p += abs(1 / (1 + LG)) ** 2 * 2 * 10 ** (L_vco(f) / 10)
    return p

def S_t(f):                        # time-jitter PSD, s^2/Hz
    return S_phi(f) / (2 * math.pi * f_out) ** 2

F_LO, F_HI = 1e3, 100e6
# analytic rms over 1 kHz - 100 MHz (log grid, trapezoid) -> should match the CP-PLL (~1164 fs)
fg = [F_LO * (F_HI / F_LO) ** (i / 5999) for i in range(6000)]
var = sum((S_t(a) + S_t(b)) / 2 * (b - a) for a, b in zip(fg, fg[1:]))
sig_band = math.sqrt(var)

# ---------------- synthesise TIE on the bit grid (inverse FFT, 2^18 points)
def fft(a):
    n = len(a); j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit; bit >>= 1
        j |= bit
        if i < j: a[i], a[j] = a[j], a[i]
    m = 2
    while m <= n:
        w = cmath.exp(-2j * math.pi / m)
        for k in range(0, n, m):
            wk = 1
            for t in range(m // 2):
                u = a[k + t]; v = a[k + t + m // 2] * wk
                a[k + t] = u + v; a[k + t + m // 2] = u - v
                wk *= w
        m <<= 1
    return a

NF = 1 << 18
df = 1 / (NF * T)
rng = random.Random(23051)
Y = [0j] * NF
for k in range(1, NF // 2):
    f = k * df
    if F_LO <= f <= F_HI:
        a = math.sqrt(S_t(f) * df / 2)
        Y[k] = complex(rng.gauss(0, a), -rng.gauss(0, a))     # conj for inverse via forward FFT
X = fft(Y)
tie = [2 * z.real for z in X]
rms = math.sqrt(sum(x * x for x in tie) / NF)
mean = sum(tie) / NF
tie = [(x - mean) * sig_band / rms for x in tie]            # scale realisation to CP-PLL band rms

# ---------------- PRBS7 (x^7 + x^6 + 1), seed all ones -> starts 1111111 0000001 ...
nb = int(math.ceil(TSTOP / T)) + 1
reg, bits = 0x7F, []
for _ in range(nb):
    b = ((reg >> 6) ^ (reg >> 5)) & 1
    bits.append((reg >> 6) & 1)
    reg = ((reg << 1) | b) & 0x7F

lines = ["0 %.1f" % (VH * bits[0])]
lev = bits[0]; edges = 0
for n in range(1, nb):
    if bits[n] != lev:
        te = n * T + tie[n]
        if te + TR / 2 >= TSTOP: break
        lines.append("%.12e %.1f" % (te - TR / 2, VH * lev))
        lines.append("%.12e %.1f" % (te + TR / 2, VH * bits[n]))
        lev = bits[n]; edges += 1
lines.append("%.12e %.1f" % (TSTOP, VH * lev))
open(OUT, "w").write("\n".join(lines) + "\n")
print("T=%.1f ps  bits=%d  edges=%d  lines=%d" % (T * 1e12, nb, edges, len(lines)))
print("CP-PLL jitter 1k-100M (analytic) = %.1f fs = %.4f UI ; first bits %s" %
      (sig_band * 1e15, sig_band / T, "".join(map(str, bits[:21]))))
