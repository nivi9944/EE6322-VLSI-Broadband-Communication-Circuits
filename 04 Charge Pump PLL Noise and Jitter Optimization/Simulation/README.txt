EE6322 - Charge-pump PLL noise / jitter optimisation

Requirements: Python 3, numpy, scipy, matplotlib
Run (inside this folder):
    mkdir figs
    python3 PLLAnalysis.py      # all plots -> figs/, all numbers -> results.json + console
    python3 MakeTable.py        # optional: LaTeX rows for the +/-20% table (needs a report/ folder)

PLLModel.py    : specs, noise-source PSDs, loop-filter design equations,
                  transfer functions / NTFs, jitter integration, loop metrics
PLLAnalysis.py : parts (a)-(e): bandwidth / PM / Icp sweeps, NTFs, output PSD,
                  open-loop Bode, +/-20% corner analysis
