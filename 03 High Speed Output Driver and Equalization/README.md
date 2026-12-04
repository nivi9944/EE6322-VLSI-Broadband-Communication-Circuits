# High Speed Output Driver and Equalization

Voltage-mode transmitter drivers in TSMC 65 nm (VDD = 1.2 V, 9.09 Gb/s). Each one has a matched 50 Ω output into a 125 fF load. The last design adds equalization by splitting the output stage into segments.

The single-ended P-over-N driver gives a VDD/2 eye at the receiver. The N-over-N version gives VDD/4, because its source-follower pull-up stops near VDD − Vth. Transistor widths come from DC sweeps, choosing the width where V_out hits the matched-divider target.

The differential drivers have a 100 Ω differential output: ±VDD/2 swing for P-over-N and ±VDD/4 for N-over-N.

Driven into the lossy channel, the receiver eye is closed. To reopen it, the output stage is split into 16 unit arms of 800 Ω each, which gives taps in steps of 1/16. Eleven arms drive d[n] and five drive the inverted, delayed d[n−1]. That cancels the first post-cursor and keeps the output at 50 Ω.

## Schematics

| P-over-N single-ended driver | Differential driver testbench |
|---|---|
| ![](images/p%20over%20n%20driver%20schematic.png) | ![](images/differential%20driver%20testbench.png) |

Segmented driver, 11 main arms and 5 post-cursor arms:

![](images/segmented%2016arm%20driver%20schematic.png)

## Receiver eye through the channel

| Without equalization | With the 16-arm 2-tap FIR driver |
|---|---|
| ![](images/rx%20eye%20without%20equalization.png) | ![](images/rx%20eye%20with%20equalization.png) |

## Results

| Driver | Vertical eye | Horizontal eye |
|---|---|---|
| Single-ended P-over-N | 600.0 mV (VDD/2) | 110.1 ps |
| Single-ended N-over-N | 300.0 mV (VDD/4) | 110.0 ps |
| Differential P-over-N | 1167.6 mV (±600 mV) | 110.2 ps |

## Files

`Simulation/HSOutputDriver/` is the Cadence library. Each cell has a schematic and a Maestro setup.

| Cell | Design |
|---|---|
| `q1a`, `q1b` | Single-ended P-over-N and N-over-N |
| `q2a`, `q2b` | Differential P-over-N and N-over-N |
| `q3a_uneq`, `q3b_uneq` | Drivers into the lossy channel without equalization |
| `q3a_eq`, `q3b_eq` | 16-arm segmented drivers with 2-tap FIR |

`Report.pdf` and `Problem Statement.pdf` hold the write-up and the problem.
