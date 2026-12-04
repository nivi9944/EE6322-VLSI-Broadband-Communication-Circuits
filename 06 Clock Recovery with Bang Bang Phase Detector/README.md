# Clock Recovery with Bang Bang Phase Detector

A transistor-level bang-bang (Alexander) CDR in TSMC 65 nm for 9.09 Gb/s PRBS-7 data, with a 0.5 MHz JTRAN bandwidth target.

The loop runs from Vrx through an Alexander phase detector built from four TSPC flip-flops, then an XOR charge pump, a series R-C filter and a varactor-tuned ring VCO. CLK and CLKB go back to the phase detector.

The ring VCO from the [linear-PD CDR](../05%20Clock%20Recovery%20with%20Linear%20Phase%20Detector) had K_VCO ≈ 24 GHz/V, far too high for a 0.5 MHz bang-bang loop. Here the LDO reference is fixed and only sets the coarse frequency. Vc drives a small NMOS varactor on each ring node, which brings K_VCO down to about −79 MHz/V, roughly 300 times lower.

## Schematics

Ring VCO with a fixed-reference LDO and an NMOS varactor on every ring node:

![](images/varactor%20ring%20vco%20schematic.png)

| Alexander phase detector | XOR charge pump |
|---|---|
| ![](images/bang%20bang%20pd%20schematic.png) | ![](images/xor%20charge%20pump%20schematic.png) |

Closed-loop CDR:

![](images/cdr%20closed%20loop%20testbench.png)

## Results

| Recovered-clock eye | Clock TIE, jitter histogram and spectrum |
|---|---|
| ![](images/recovered%20clock%20eye.png) | ![](images/recovered%20clock%20jitter.png) |

| Spec | Target | Achieved |
|---|---|---|
| JTRAN bandwidth | 0.5 MHz | 0.51 MHz in the model, 0.63 MHz fitted from the transient |
| JTRAN peaking | < 0.2 dB | 0.179 dB in the model |
| Recovered-clock rms jitter | 0.01 UI | 0.0252 UI over 100 kHz to 20 MHz. Not met, because the loop did not fully lock in this run. |

## Files

`Simulation/BangBangCDR/` is the Cadence library.

| Cell | Purpose |
|---|---|
| `vco`, `Ldo`, `ota_lvt`, `inv` | Varactor ring VCO, the LDO and its OTA, unit inverter |
| `bb_pd` | Alexander phase detector |
| `XOR_CP` | XOR charge pump |
| `BB_CDR` | Closed-loop testbench |

The write-up is in `Report.pdf`.
