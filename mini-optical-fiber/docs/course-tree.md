# Course Tree — mini-optical-fiber

## Prerequisite Dependency Tree

```
Electromagnetic Theory (Maxwell's Equations)
  └── Wave Equation in Cylindrical Coordinates
       └── Optical Fiber Modes (LP modes, V-number)
            ├── Single-Mode Fiber Properties
            │    ├── Attenuation (Rayleigh, IR, OH-)
            │    ├── Chromatic Dispersion (Material + Waveguide)
            │    ├── Polarization Mode Dispersion (PMD)
            │    └── Nonlinear Effects
            │         ├── SPM (Self-Phase Modulation)
            │         ├── XPM (Cross-Phase Modulation)
            │         ├── FWM (Four-Wave Mixing)
            │         ├── SRS (Stimulated Raman Scattering)
            │         ├── SBS (Stimulated Brillouin Scattering)
            │         └── Modulation Instability
            ├── Optical Components
            │    ├── Laser Diodes (Rate Equations)
            │    ├── Modulators (MZM, EAM)
            │    ├── Photodetectors (PIN, APD)
            │    ├── Optical Amplifiers (EDFA, Raman)
            │    └── Passive Components (Couplers, AWG, FBG)
            └── System Design
                 ├── Link Budget (Power + Rise-Time)
                 ├── BER / Q-factor / OSNR
                 ├── WDM Architecture (ITU Grid)
                 ├── Forward Error Correction (FEC)
                 └── Coherent Detection
                      ├── IQ Modulation (QPSK, M-QAM)
                      ├── Pulse Shaping (RRC)
                      ├── Carrier Recovery (VV, BPS)
                      └── Adaptive Equalization (DD-LMS)

Signal Processing
  └── Fourier Analysis
       └── Split-Step Fourier Method (SSFM)
            └── NLSE Simulation

Information Theory
  └── Shannon-Hartley Theorem
       └── Optical Channel Capacity
            └── Spectral Efficiency vs OSNR

Solid-State Physics
  └── Semiconductor Lasers
  └── Photodetection (p-n, p-i-n, APD)
  └── Erbium Energy Levels (EDFA)
```

## Research Frontiers (L9)

### 1. Hollow-Core Photonic Bandgap Fiber
- Ultra-low latency (light in air: ~1.5 μs/km less than solid core)
- Potential for >100× lower nonlinearity
- Challenge: fabrication complexity, higher loss than solid-core (improving rapidly)
- Reference: Poletti et al., Nature Photonics 2013

### 2. Quantum Key Distribution (QKD) over Fiber
- BB84 and decoy-state protocols over deployed fiber
- Coexistence with classical WDM channels
- Reference: Gisin et al., Reviews of Modern Physics 2002

### 3. AI-Based Nonlinearity Compensation
- Neural network equalizers for fiber nonlinearity
- Learned digital back-propagation (LDBP)
- End-to-end learning of constellation shaping
- Reference: Karanov et al., Nature Communications 2023

### 4. 6G Fiber-Wireless Convergence
- Sub-THz over fiber (radio-over-fiber)
- Integrated sensing and communication (ISAC)
- Reference: ITU-T IMT-2030 framework

### 5. Integrated Silicon Photonics
- CMOS-compatible photonic integrated circuits
- Co-packaged optics for datacenter
- Reference: Soref, IEEE JSTQE 2006

## L8 Advanced Topics (Documented)

### Probabilistic Constellation Shaping (PCS)
- Shaping gain: up to 1.53 dB (ultimate shaping gap)
- Practical: ~0.8-1.2 dB in commercial 800G systems
- Reference: Böcherer et al., IEEE TCOM 2015

### Space-Division Multiplexing (SDM)
- Multi-core fiber (MCF): 7-19 cores in single cladding
- Few-mode fiber (FMF): 3-15 spatial modes
- Combined: 100+ spatial channels in single fiber
- Reference: Richardson et al., Nature Photonics 2013
