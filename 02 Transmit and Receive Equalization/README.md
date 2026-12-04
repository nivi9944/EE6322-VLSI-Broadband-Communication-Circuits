# Transmit and Receive Equalization

Three equalizers for the measured lossy channel (`Channel Models/Differential Channel S-parameters.s2p`) at 9.09 Gb/s, each checked against a receiver mask of ±50 mV and ±0.25 UI.

The TX FIR has 5 taps (2 pre, 1 main, 2 post). Its weights come from a zero-forcing solve on the 5×5 cursor matrix built from h−4 to h+4. They are then scaled so Σ|w| = 1, because the transmitter's swing is fixed.

The RX FFE uses the same zero-forcing solve but normalises to w0 = 1, since active taps at the receiver can add gain.

The CTLE has two poles and one zero: A_DC = −6 dB, f_z = 1.82 GHz, f_p1 = 4.55 GHz (Nyquist) and f_p2 = 12 GHz.

## Unequalized channel

![](images/unequalized%20pulse%20response.png)

The T-spaced cursors marked here, h−4 to h+4, are the inputs to the zero-forcing solve.

## Equalized eyes

| TX FIR | RX FFE |
|---|---|
| ![](images/tx%20fir%20eye.png) | ![](images/rx%20ffe%20eye.png) |

| CTLE frequency response | CTLE eye |
|---|---|
| ![](images/ctle%20frequency%20response.png) | ![](images/ctle%20eye.png) |

## Results (PRBS-7)

| Equalizer | Vertical opening | Horizontal opening | Mask |
|---|---|---|---|
| TX FIR, 5 taps | 183.3 mV | 0.818 UI | Pass |
| RX FFE, 5 taps | 298.4 mV | 0.818 UI | Pass |
| CTLE, 2 poles and 1 zero | 117.8 mV | 0.724 UI | Pass |

The RX FFE opens the eye most because the transmitter swing does not limit its taps. The CTLE leaves a long, small ISI tail but still passes.

## Files

| File | Purpose |
|---|---|
| `Simulation/Q1TXFIREqualizer.m` | TX FIR |
| `Simulation/Q2RXFFEEqualizer.m` | RX FFE |
| `Simulation/Q3CTLEEqualizer.m` | CTLE |
| `Report.pdf`, `Problem Statement.pdf` | Write-up and problem |
