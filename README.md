# Digital VLSI Architecture for OTFS-MIMO Transceiver

Simulation and fixed-point modeling of a **16-bit Q4.12 Symplectic Finite Fourier Transform (SFFT) processor** for next-generation **Orthogonal Time Frequency Space (OTFS-MIMO)** physical-layer transceivers in 5G/6G wireless systems.

## Key Simulation Parameters
* **Arithmetic Format:** 16-bit Q4.12 fixed-point datapath (24-bit and 32-bit internal accumulators)
* **Simulated Clock Rate:** 100 MHz
* **Simulated Frame Processing Time:** 81.995 µs
* **Target Domain:** 5G/6G Physical Layer, High-Mobility Wireless Communications

## Project Phases
1. **Phase 1 — MATLAB System & Fixed-Point Model (`otfsvlsi.m`)**
   * OTFS-MIMO system modeling and 16-bit Q4.12 fixed-point SFFT reference generation.
2. **Phase 2 — Verilog RTL Simulation**
   * Behavioral/RTL Verilog simulation models and testbenches for the 16-bit Q4.12 SFFT processor core.
3. **Phase 3 — MATLAB Verification & Performance Analysis**
   * Comparison of fixed-point RTL simulation outputs against reference models and overall system performance evaluation.

## Tools & Environment
* **System Modeling & Verification:** MATLAB
* **RTL Simulation:** Verilog / SystemVerilog

## Note on Publication
*The full research manuscript is withheld from this public repository while under IEEE conference/journal review to avoid self-plagiarism flags. Simulation scripts and RTL models are provided for reference.*
