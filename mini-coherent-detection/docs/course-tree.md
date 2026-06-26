# Course Tree — Mini Coherent Detection

## Prerequisite Dependencies

```
mini-coherent-detection/
│
├── Prerequisites from mini-signal-system-theory/
│   ├── Fourier transform (FFT-based frequency estimation)
│   ├── Complex signal representation
│   ├── Autocorrelation and power spectral density
│   └── SNR and BER fundamentals
│
├── Prerequisites from mini-digital-signal-process/
│   ├── FIR/IIR filter design (CMA equalizer taps)
│   ├── Adaptive filtering theory (LMS algorithm)
│   └── Clock recovery concepts
│
├── Prerequisites from mini-communication-principle/
│   ├── QPSK/QAM modulation theory
│   ├── Gray coding
│   ├── Maximum likelihood detection
│   └── Channel capacity (Shannon limit)
│
├── Prerequisites from mini-optical-fiber-comm/ (parent)
│   ├── Optical fiber propagation
│   ├── Chromatic dispersion
│   ├── Polarization mode dispersion
│   ├── Optical amplifiers (EDFA, Raman)
│   └── Direct detection fundamentals
│
└── Prerequisites from mini-electromagnetic-wave/
    ├── Jones calculus
    ├── Stokes parameters
    └── Polarization optics
```

## Module Internal Dependency Tree

```
Level 1 (Definitions):
  coherent_detection.h ──→ All other headers
  phase_estimation.h   ──→ phase_estimation.c
  iq_imbalance.h        ──→ iq_imbalance.c
  polarization_tracking.h → polarization_tracking.c
  frequency_recovery.h  ──→ frequency_recovery.c
  coherent_constellation.h → coherent_constellation.c
  │
Level 2 (Core Concepts):
  detection mode classification
  Jones/Stokes conversions
  Phase noise generation (Wiener process)
  IQ imbalance model (α, β coefficients)
  │
Level 3 (Math Structures):
  Jones matrix algebra (multiply, inverse, det)
  Stokes vector algebra (DOP, Poincaré rotation)
  FFT (radix-2 Cooley-Tukey)
  Autocorrelation estimation
  Max-log LLR approximation
  Box-Muller transform
  │
Level 4 (Fundamental Laws):
  Shot noise SNR ← requires: photodiode physics
  BER formulas   ← requires: erfc(), SNR
  CRLB (phase)   ← requires: N, SNR
  CRLB (freq)    ← requires: N, SNR, M-PSK order
  PMD outage     ← requires: Maxwellian distribution
  Shannon limit  ← requires: M-QAM order
  │
Level 5 (Algorithms):
  ├── Phase estimation
  │   ├── Viterbi-Viterbi ← requires: M-th power, sliding window
  │   ├── Blind Phase Search ← requires: constellation, distance metric
  │   ├── DD-PLL ← requires: PI loop filter, hard decision
  │   └── DA-ML ← requires: pilot symbols, complex correlation
  │
  ├── IQ imbalance correction
  │   ├── GSO ← requires: accumulated statistics, Cholesky
  │   ├── LMS adaptive ← requires: step size, decorrelation
  │   └── Direct inverse ← requires: known g and θ
  │
  ├── Polarization tracking
  │   ├── CMA MIMO ← requires: butterfly FIR, stochastic gradient
  │   ├── PMD emulation ← requires: PSP projection, delay
  │   └── Poincaré→Jones ← requires: Pauli matrices
  │
  ├── Frequency recovery
  │   ├── FFT-based ← requires: periodogram, peak detection
  │   ├── Differential M-power ← requires: correlation at lag D
  │   ├── Mengali-Morelli ← requires: pilot symbols, auto-correlation
  │   └── L&R ← requires: autocorrelation, phase averaging
  │
  └── Constellation
      ├── Hard decision ← requires: minimum distance
      ├── Soft demapping ← requires: max-log LLR
      ├── MI / GMI ← requires: Monte Carlo integration
      └── End-to-end simulation ← requires: all impairments
  │
Level 6 (Canonical Problems):
  QPSK demodulation ← requires: constellation, decision boundaries
  16-QAM demodulation ← requires: multi-level decision
  Combined freq+phase recovery ← requires: diff-Mth + VV
  Blind polarization demux ← requires: CMA, convergence check
  Blind IQ estimation ← requires: properness condition
  │
Level 7 (Applications):
  100G DP-QPSK ← requires: dual-pol simulation, BER counting
  400G DP-16QAM ← requires: 16-QAM constellation, SNR sweeps
  Submarine OSNR analysis ← requires: OSNR→SNR conversion
  400ZR DCI ← requires: 16-QAM at 60 GBaud
  │
Level 8 (Advanced Topics):
  Probabilistic shaping ← requires: GMI framework
  Nonlinear compensation ← requires: phase rotation model
  Pilot-aided DSP ← requires: DA-ML + Mengali-Morelli
  Stokes-space modulation ← requires: Stokes vector ops
  │
Level 9 (Research Frontiers):
  Quantum-enhanced detection ← documented only
  Kramers-Kronig receiver ← documented only
  Space division multiplexing ← documented only
```

## Learning Path

### Week 1-2: Foundations
- Coherent detection principles (homodyne/intradyne/heterodyne)
- Jones and Stokes calculus
- Balanced photodetection and shot noise

### Week 3-4: Core DSP
- IQ imbalance modeling and correction
- Frequency offset estimation (FFT, differential)
- Phase estimation (VV, BPS, DD-PLL)

### Week 5-6: Advanced DSP
- CMA polarization demultiplexing
- PMD emulation and outage analysis
- Soft-decision FEC and LLR computation

### Week 7-8: System Design
- End-to-end link budget
- BER vs OSNR characterization
- Modulation format selection (QPSK vs 16-QAM vs 64-QAM)
