# Mini Coherent Detection

> **Coherent optical receiver DSP library** — implementing the complete digital signal processing chain for modern coherent fiber-optic communication systems.

## Module Status: COMPLETE ✅

| Level | Rating | Score |
|-------|--------|-------|
| L1 Definitions | Complete | 2 |
| L2 Core Concepts | Complete | 2 |
| L3 Mathematical Structures | Complete | 2 |
| L4 Fundamental Laws | Complete | 2 |
| L5 Algorithms/Methods | Complete | 2 |
| L6 Canonical Problems | Complete | 2 |
| L7 Applications | Complete (4 apps) | 2 |
| L8 Advanced Topics | Complete (4 topics) | 2 |
| L9 Research Frontiers | Partial (3 documented) | 1 |
| **Total** | | **17/18** |

```
include/ + src/ total lines: 5584 (threshold: 3000 ✅)
```

## Quick Start

```bash
make all        # Build library + tests + examples
make test       # Run all tests
./build/example_coherent_qpsk   # QPSK BER simulation
./build/example_16qam_coherent  # 16-QAM performance analysis
./build/example_dsp_chain       # Full DSP pipeline demo
```

## Core Definitions (L1)

| Term | Symbol/Formula | Definition |
|------|---------------|------------|
| Coherent detection | — | Optical detection using LO mixing to preserve phase |
| Homodyne | f_LO = f_s | LO phase-locked to signal carrier |
| Intradyne | \|Δf\| < R_s | Free-running LO within signal bandwidth |
| Heterodyne | \|Δf\| > 2R_s | LO far from carrier |
| Jones vector | J = [Ex; Ey] | 2D complex polarization state |
| Stokes vector | S = [S0, S1, S2, S3] | 4D real polarization descriptor |
| OSNR | OSNR = P_sig / P_noise(B_ref) | Optical SNR over 0.1 nm bandwidth |
| Laser linewidth | Δν (Lorentzian FWHM) | Phase noise bandwidth |
| IQ imbalance | g, θ | Gain and phase mismatch in 90° hybrid |
| DGD | Δτ (ps) | Differential Group Delay from PMD |
| EVM | EVM(%) = 100·\|error\|/\|ideal\| | Error Vector Magnitude |

## Core Theorems (L4)

### 1. Shot Noise Limited SNR
```
SNR = 2R²·P_sig·P_LO / (2q·R·P_LO·B_e + 4kT·NF·B_e)
```
Where R = ηqλ/(hc) is photodiode responsivity (~1 A/W at 1550nm).

### 2. Coherent QPSK BER
```
BER = ½·erfc(√(E_b/N_0))
```
3 dB better than DQPSK (differentially-encoded). Each symbol carries 2 bits.

### 3. M-QAM BER (Square, Gray Coded)
```
BER ≈ (4/k)·(1 - 1/√M)·Q(√(3·E_s/((M-1)·N_0)))
```
where k = log₂(M).

### 4. Phase Estimation CRLB
```
var(φ̂) ≥ 1/(2·N·SNR)
```
Achievable variance for unbiased phase estimator with N samples.

### 5. Frequency Estimation CRLB
```
var(Δf̂·T_s) ≥ 6/(π²·M²·N·(N²-1)·SNR_eff)
```

### 6. Shannon Capacity Limit for M-QAM
```
SNR_min = M - 1  (linear)
```

### 7. PMD Outage Probability
```
P_out = exp(-4·Δτ_max²/(π·⟨Δτ⟩²))
```
Maxwellian DGD distribution gives outage probability.

## Core Algorithms (L5)

| Algorithm | Complexity | Application |
|-----------|-----------|-------------|
| **Viterbi-Viterbi** | O(N) sliding window | QPSK carrier phase recovery |
| **Blind Phase Search (BPS)** | O(B·N·M) per block | Universal QAM phase recovery |
| **Decision-Directed PLL** | O(1) per symbol | Low-complexity phase tracking |
| **Data-Aided ML** | O(N) | Pilot-based phase estimation |
| **Gram-Schmidt Orthogonalization** | O(N) estimation, O(1) apply | IQ imbalance correction |
| **CMA MIMO Equalizer** | O(N_taps) per sample | Blind polarization demultiplexing |
| **FFT Frequency Estimation** | O(N log N) | Coarse frequency offset estimation |
| **Differential M-th Power** | O(N) | Frequency estimation for M-PSK |
| **Mengali-Morelli (DA)** | O(N·D) | Optimal frequency estimation |
| **Luise-Reggiannini (NDA)** | O(N·D) | NDA frequency estimation for QAM |

## Classic Problems (L6)

1. **Coherent QPSK Demodulation** — `coherent_qpsk_demod()`
   Gray-coded decision boundaries for QPSK constellation.

2. **Coherent 16-QAM Demodulation** — `coherent_16qam_demod()`
   Multi-level decision with d_min = 2/√10.

3. **Blind Polarization Demultiplexing** — `polarization_demux_blind()`
   CMA-based 2×2 MIMO equalizer for separating X and Y polarizations.

4. **Blind IQ Imbalance Estimation** — `estimate_iq_imbalance_blind()`
   Uses properness (circularity) condition E{x²}=0 to estimate g and θ.

5. **Combined Frequency + Phase Recovery** — `combined_freq_phase_recovery()`
   Two-stage: coarse freq offset (differential M-th power) → fine phase (V&V).

6. **End-to-End QAM Coherent Simulation** — `simulate_qam_coherent()`
   Full impairment model: phase noise + freq offset + IQ imbalance + AWGN.

## Nine-School Curriculum Mapping

| School | Key Course | Coverage |
|--------|-----------|----------|
| **MIT** | 6.450 Digital Comm, 6.630 EM Waves | Jones calculus, BER analysis |
| **Stanford** | EE247 Optical Comm, EE359 Wireless | Coherent DSP, MIMO |
| **Berkeley** | EE290F Optical Comm, EE123 DSP | CMA, adaptive filtering |
| **Illinois** | ECE 459 Comm, ECE 451 EM | Modulation theory |
| **Michigan** | EECS 455 Comm, EECS 351 DSP | Estimation theory |
| **Georgia Tech** | ECE 6601 Comm, ECE 6350 EM | Advanced modulation |
| **TU Munich** | Signal Processing, Comm | DSP chain architecture |
| **ETH Zurich** | 227-0436 Comm, 227-0427 SP | Estimation/detection theory |
| **Tsinghua** | Communication Principles, DSP | QAM, SNR, adaptive filters |

## DSP Chain Architecture

```
Optical Front-End          Digital Signal Processing (ASIC/FPGA)
─────────────────         ─────────────────────────────────────
                        ┌─────────────────────────────────────┐
90° Hybrid  ──ADC──→   │ 1. IQ Imbalance Correction (GSO)    │
                        │ 2. Chromatic Dispersion Comp. (FIR) │
                        │ 3. Clock Recovery (Gardner)         │
                        │ 4. Adaptive EQ (CMA MIMO)           │
                        │ 5. Frequency Offset Recovery        │
                        │ 6. Carrier Phase Recovery           │
Balanced PD ──ADC──→   │ 7. Symbol Decision + FEC Decode     │
                        └─────────────────────────────────────┘
```

## References

1. Kikuchi, K. (2016). *Fundamentals of Coherent Optical Fiber Communications*. Academic Press.
2. Agrawal, G.P. (2021). *Fiber-Optic Communication Systems*, 6th ed. Wiley.
3. Savory, S.J. (2008). "Digital filters for coherent optical receivers," *Optics Express*, 16(2).
4. Viterbi, A.J. & Viterbi, A.M. (1983). "Nonlinear estimation of PSK-modulated carrier phase," *IEEE Trans. Inf. Theory*, 29(4).
5. Pfau, T. et al. (2009). "Hardware-efficient coherent digital receiver concept," *J. Lightwave Technol.*, 27(8).
6. Godard, D. (1980). "Self-recovering equalization and carrier tracking," *IEEE Trans. Comm.*, 28(11).
7. Winzer, P.J. (2014). "High-spectral-efficiency optical modulation formats," *J. Lightwave Technol.*, 32(16).
8. Mengali, U. & Morelli, M. (1997). "Data-aided frequency estimation," *IEEE Trans. Comm.*, 45(1).
9. Fatadin, I. et al. (2008). "Compensation of quadrature imbalance," *IEEE Photon. Technol. Lett.*, 20(20).
10. Johnson, R. et al. (1998). "Blind equalization using the constant modulus criterion: A review," *Proc. IEEE*, 86(10).

## File Structure

```
mini-coherent-detection/
├── Makefile                          # Build system (make test)
├── README.md                         # This file
├── include/
│   ├── coherent_detection.h          # Core detection definitions (250+ lines)
│   ├── phase_estimation.h            # Phase estimation API (220+ lines)
│   ├── iq_imbalance.h                # IQ imbalance API (210+ lines)
│   ├── polarization_tracking.h       # Polarization tracking API (220+ lines)
│   ├── frequency_recovery.h          # Frequency recovery API (200+ lines)
│   └── coherent_constellation.h      # Constellation API (230+ lines)
├── src/
│   ├── coherent_detection.c          # Core implementations (360+ lines)
│   ├── phase_estimation.c            # Phase estimation algorithms (440+ lines)
│   ├── iq_imbalance.c                # IQ correction algorithms (380+ lines)
│   ├── polarization_tracking.c       # CMA + PMD + tracking (400+ lines)
│   ├── frequency_recovery.c          # Frequency estimators (400+ lines)
│   ├── coherent_constellation.c      # Constellation + simulation (600+ lines)
├── tests/
│   └── test_main.c                   # 25 test functions, assert-based
├── examples/
│   ├── example_coherent_qpsk.c       # QPSK BER sweep
│   ├── example_16qam_coherent.c      # 16-QAM phase est comparison
│   └── example_dsp_chain.c           # Complete DSP pipeline
├── benches/
│   └── bench_coherent.c              # 5 performance benchmarks
└── docs/
    ├── knowledge-graph.md            # Nine-level knowledge coverage
    ├── coverage-report.md            # Coverage assessment
    ├── gap-report.md                 # Gap analysis
    ├── course-alignment.md           # Nine-school mapping
    └── course-tree.md                # Prerequisite dependency tree
```
