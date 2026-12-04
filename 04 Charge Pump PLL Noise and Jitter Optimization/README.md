# Charge Pump PLL Noise and Jitter Optimization

A linear phase-domain model of a type-II, third-order charge-pump PLL: PFD, charge pump, loop filter (R in series with C1, C2 across both), VCO and a divide-by-N. The loop is tuned for the lowest integrated output jitter.

Specs: f_ref = 40 MHz with 300 fs rms jitter, N = 128 for a 5.12 GHz output, K_VCO = 100 MHz/V, 400 ps PFD overlap and a charge-pump g_m of 1 mA/V.

The model covers reference, charge-pump, loop-filter resistor and VCO noise. Each source passes through its own noise transfer function to the output before the total is integrated into rms jitter. The scripts sweep bandwidth, phase margin and Icp, then check the chosen design with R, C1 and C2 each moved by ±20 %.

## Jitter vs loop bandwidth

![](images/jitter%20vs%20loop%20bandwidth.png)

The VCO is noisy enough that the jitter minimum, around 12 MHz, is above the f_ref/10 stability limit, so the loop sits at that limit with f−3dB = 4 MHz.

| Output phase-noise contributions | Open-loop gain of the final loop |
|---|---|
| ![](images/output%20phase%20noise%20contributions.png) | ![](images/open%20loop%20gain.png) |

## Results

| Parameter | Value |
|---|---|
| Closed-loop bandwidth | 4 MHz (crossover 2.80 MHz) |
| Phase margin | 68° |
| Icp | 1 mA |
| Loop filter | R = 23.4 kΩ, C1 = 12.5 pF, C2 = 0.49 pF |
| Integrated jitter | 1164 fs rms, 98 % of it from the VCO |
| ±20 % corners | 1067 to 1296 fs, phase margin never below 61.2° |

## Files

| File | Purpose |
|---|---|
| `Simulation/PLLModel.py` | Specs, noise PSDs, loop-filter equations, NTFs and jitter integration |
| `Simulation/PLLAnalysis.py` | All sweeps and plots; writes `figs/` and `results.json` |
| `Simulation/MakeTable.py` | LaTeX rows for the ±20 % corner table |
| `Simulation/README.txt` | How to run |
| `Report.pdf` | Write-up |
