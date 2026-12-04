import sys, math, cmath, statistics

thr = 0.6
t0, t1 = 10e-6, 20e-6
f_lo, f_hi = 100e3, 20e6

tc, prev = [], None
with open(sys.argv[1]) as fh:
    next(fh)
    for line in fh:
        parts = line.replace(",", " ").split()
        if len(parts) < 2:
            continue
        t, v = float(parts[0]), float(parts[1])
        if prev and prev[1] < thr <= v and t0 <= t <= t1:
            tp, vp = prev
            tc.append(tp + (thr - vp) * (t - tp) / (v - vp))
        prev = (t, v)

T = statistics.median(b - a for a, b in zip(tc, tc[1:]))
n = [0]
for a, b in zip(tc, tc[1:]):
    n.append(n[-1] + round((b - a) / T))
if any(b - a != 1 for a, b in zip(n, n[1:])):
    print("warning: missing or extra edges")

N = len(tc)
mn, mt = sum(n) / N, sum(tc) / N
slope = sum((x - mn) * (y - mt) for x, y in zip(n, tc)) / sum((x - mn) ** 2 for x in n)
T = slope
tie = [y - (mt + slope * (x - mn)) for x, y in zip(n, tc)]
rms_all = math.sqrt(sum(e * e for e in tie) / N)

df = 1 / (N * T)
var = 0.0
for k in range(max(1, math.ceil(f_lo / df)), int(f_hi / df) + 1):
    w, z, acc = cmath.exp(-2j * math.pi * k / N), 1 + 0j, 0j
    for e in tie:
        acc += e * z
        z *= w
    var += 2 * abs(acc) ** 2 / N ** 2
rms_band = math.sqrt(var)

print(f"edges: {N}  window: {(tc[-1] - tc[0]) * 1e6:.2f} us  period: {T * 1e12:.4f} ps")
print(f"rms jitter (all):             {rms_all * 1e15:.0f} fs = {rms_all / T:.4f} UI")
print(f"rms jitter ({f_lo/1e3:.0f} kHz-{f_hi/1e6:.0f} MHz): {rms_band * 1e15:.0f} fs = {rms_band / T:.4f} UI")
with open("tie.csv", "w") as fo:
    fo.writelines(f"{t:.12e},{e:.6e}\n" for t, e in zip(tc, tie))
