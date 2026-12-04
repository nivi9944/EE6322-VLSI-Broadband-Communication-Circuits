# Clock Recovery with Linear Phase Detector

A transistor-level clock recovery unit in TSMC 65 nm for 9.09 Gb/s PRBS-7 data. The input edges carry the phase noise of the [charge-pump PLL](../04%20Charge%20Pump%20PLL%20Noise%20and%20Jitter%20Optimization).

The loop is a full-rate Hogge linear phase detector (two TSPC flip-flops, with the XORs merged into the charge pump), a series R-C filter of 47 Ω and 80 nF, and a differential ring VCO supplied by an LDO. A clock buffer drives CLK and CLKB back to the phase detector.

The targets were a 2 MHz JTRAN bandwidth, under 0.2 dB of peaking and under 0.01 UI (1.1 ps) of rms jitter on the recovered clock.

## Schematics

Three-stage differential ring VCO with cross-coupled latches. Its LDO takes Vc as the reference, so Vc sets the ring supply and the frequency.

![](images/ring%20vco%20schematic.png)

Closed-loop testbench: VRX, linear PD with charge pump, R-C filter, VCO.

![](images/cdr%20closed%20loop%20testbench.png)

## Results

| Jitter transfer, model and transient | Recovered-clock eye |
|---|---|
| ![](images/jitter%20transfer%20function.png) | ![](images/recovered%20clock%20eye.png) |

Vc, Icp and clock frequency error while the loop locks:

![](images/loop%20locking%20vc%20icp.png)

| Spec | Target | Achieved |
|---|---|---|
| JTRAN bandwidth | 2 MHz | 2.22 MHz |
| JTRAN peaking | < 0.2 dB | 0.141 dB |
| RMS jitter, 100 kHz to 20 MHz | 0.01 UI | 0.0069 UI (755 fs) |
| Lock | 9.09 GHz | 9.090909 GHz, phase settled in 0.2 µs |

## Files

`Simulation/LinearPDCDR/` is the Cadence library.

| Cell | Purpose |
|---|---|
| `ring_vco`, `vco_ldo`, `inv` | Ring VCO, its LDO and the unit inverter |
| `dff`, `linpd_cp`, `cp_ota` | TSPC flip-flop, linear PD with merged XOR charge pump, mirror OTA |
| `tb_pd_cp`, `tb_moschar` | PD and charge-pump gain, and device characterization |
| `tb_cdr` | Closed-loop testbench |

`tb_cdr` also has the helper scripts. `GenVrxPWL.py` builds the PRBS-7 input with the PLL phase noise on its edges, `ClkJitter.py`, `PlotJitter.py` and `PlotJtran.py` process the results, and `AdeSaved.ocn` and `CdrAuto.ocn` are OCEAN scripts. The write-up is in `Report.pdf`.
