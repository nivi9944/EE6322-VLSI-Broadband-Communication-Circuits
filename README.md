# EE6322: VLSI Broadband Communication Circuits

Course projects on high-speed wireline links, all at 9.09 Gb/s (UI = 110 ps). The first two are MATLAB models of the channel and equalizers. The PLL is a Python noise model. The drivers and both clock recovery loops are transistor-level Cadence designs in TSMC 65 nm.

| # | Project | Scope | Tools |
|---|---------|-------|-------|
| 01 | [Channel Pulse Response and ISI Analysis](01%20Channel%20Pulse%20Response%20and%20ISI%20Analysis) | Pulse response, worst-case eye and PRBS-7 eye for two RC channels and a measured S-parameter channel | MATLAB |
| 02 | [Transmit and Receive Equalization](02%20Transmit%20and%20Receive%20Equalization) | 5-tap TX FIR, 5-tap RX FFE and a 2-pole, 1-zero CTLE on the lossy channel | MATLAB |
| 03 | [High Speed Output Driver and Equalization](03%20High%20Speed%20Output%20Driver%20and%20Equalization) | 50 Ω voltage-mode drivers (P-over-N and N-over-N, single-ended and differential) and a 16-arm segmented driver with 2-tap FIR | Cadence |
| 04 | [Charge Pump PLL Noise and Jitter Optimization](04%20Charge%20Pump%20PLL%20Noise%20and%20Jitter%20Optimization) | Phase-noise model of a type-II CP-PLL, with bandwidth, phase margin and Icp picked for minimum jitter | Python |
| 05 | [Clock Recovery with Linear Phase Detector](05%20Clock%20Recovery%20with%20Linear%20Phase%20Detector) | Hogge linear-PD CDR with an LDO-supplied ring VCO: 2.22 MHz JTRAN, 0.0069 UI rms jitter | Cadence, Python |
| 06 | [Clock Recovery with Bang Bang Phase Detector](06%20Clock%20Recovery%20with%20Bang%20Bang%20Phase%20Detector) | Alexander bang-bang CDR with a varactor-tuned ring VCO and a 0.5 MHz JTRAN target | Cadence |

## Layout

```
<project>/
├── README.md               overview with the main schematics and plots
├── Problem Statement.pdf   original problem (01 to 03 only)
├── Report.pdf              full write-up
├── images/                 figures used in the README
└── Simulation/             MATLAB or Python scripts, or the Cadence library
Channel Models/             channel S-parameter files (.s4p, .s2p) shared by 01 and 02
```

The Cadence libraries hold schematics, symbols and Maestro (ADE Assembler) setups. Simulation results are not included; re-running the Maestro setups regenerates them.
