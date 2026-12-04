# Channel Pulse Response and ISI Analysis

A 110 ps bit sent through a channel with memory spreads into the bits around it. This project measures how much that inter-symbol interference (ISI) closes the eye on three channels:

| Channel | Description |
|---|---|
| 1.a | RC channel, C = 1.25 pF |
| 1.b | RC channel, C = 12.5 pF (τ ≈ 316 ps, close to 3 UI) |
| 1.c | Measured differential channel, `Channel Models/Differential Channel S-parameters.s2p` |

For each channel the scripts compute the pulse response, the main cursor h0 and every pre- and post-cursor above 1 %. From those they build the worst-case bit patterns and the worst-case eye, and then compare it with a PRBS-7 eye.

## Pulse responses

| Channel 1.a (1.25 pF) | Channel 1.c (S-parameter) |
|---|---|
| ![](images/rc%20channel%20low%20c%20pulse%20response.png) | ![](images/sparam%20channel%20pulse%20response.png) |

Channel 1.a settles within one UI. Channel 1.c has a 12.35 ns flight time and a post-cursor tail that lasts 13 bits.

## Eye diagrams

| Channel 1.a, PRBS-7 with worst-case overlay | Channel 1.c, PRBS-7 |
|---|---|
| ![](images/prbs7%20eye%20rc%20channel%20low%20c.png) | ![](images/prbs7%20eye%20sparam%20channel.png) |

## Results

| Channel | h0 | Total ISI | Worst-case eye | Mask |
|---|---|---|---|---|
| 1.a (1.25 pF) | 479.9 mV | 14.7 mV | +930.4 mV | Pass |
| 1.b (12.5 pF) | 145.7 mV | 345.6 mV | −399.8 mV | Fail |
| 1.c (S-parameter) | 208.9 mV | 243.9 mV | −70.0 mV | Fail |

On channels 1.b and 1.c the ISI is larger than the main cursor, so the eye is fully closed. [Transmit and Receive Equalization](../02%20Transmit%20and%20Receive%20Equalization) picks up from here with channel 1.c.

## Files

| File | Purpose |
|---|---|
| `Simulation/Q1a…`, `Q1b…`, `Q1c…` | Pulse response, cursors and worst-case eye for each channel |
| `Simulation/Q2a…`, `Q2b…`, `Q2c…` | PRBS-7 eye compared with the worst case |
| `Report.pdf`, `Problem Statement.pdf` | Write-up and problem |

The scripts find the channel file through a path relative to their own location, so they run from any working folder.
