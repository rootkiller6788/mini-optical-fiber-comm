# Course Tree — mini-photonic-integration

## Prerequisites (Dependencies on Other mini-xxx Modules)

```
mini-photonic-integration
├── [REQUIRED] mini-electromagnetic-wave (7)
│   ├── Maxwell's equations
│   ├── Wave equation, Helmholtz equation
│   ├── Plane waves, boundary conditions
│   └── Fresnel equations
│
├── [REQUIRED] mini-optical-fiber-comm (12 - parent module)
│   ├── Optical fiber modes (LP modes)
│   ├── Dispersion (chromatic, PMD)
│   ├── Nonlinear effects (Kerr, SPM, XPM, FWM)
│   ├── EDFA, Raman amplifiers
│   └── Transmission system design
│
├── [RECOMMENDED] mini-communication-principle (5)
│   ├── Modulation formats (OOK, QPSK, QAM)
│   ├── BER vs SNR relationships
│   └── Channel capacity (Shannon)
│
├── [RECOMMENDED] mini-signal-system-theory (0)
│   ├── Fourier transforms
│   ├── Linear systems
│   └── Transfer functions
│
└── [OPTIONAL] mini-analog-electronics (2)
    ├── S-parameters (microwave background)
    └── Noise analysis (shot, thermal, flicker)
```

## Internal Dependency Tree (Within This Module)

```
L1: Definitions (photonic_defs.h)
│
├── L2: Core Concepts (photonic_defs.h inline functions)
│   └── V-parameter, NA, TIR, group velocity, dispersion
│
├── L3: Mathematical Structures
│   ├── photonic_transfer.h → S-matrix, T-matrix, Fresnel, N-port
│   ├── photonic_coupled_mode.h → CMT systems, supermodes
│   └── photonic_modeling.h → Modal decomposition, EME, dispersion
│
├── L4: Fundamental Laws (use L3 structures)
│   ├── Fresnel equations (→ photonic_transfer.c)
│   ├── Coupled mode equations (→ photonic_coupled_mode.c)
│   ├── Bragg condition (→ photonic_transfer.c, photonic_coupled_mode.c)
│   ├── Kramers-Kronig (→ photonic_transfer.c)
│   ├── S-matrix unitarity (→ photonic_transfer.c)
│   └── Lean 4 proofs (→ photonic_formal.lean)
│
├── L5: Algorithms (use L3+L4)
│   ├── photonic_design.c → Design synthesis algorithms
│   ├── photonic_modeling.c → EIM, FD, BPM numerical methods
│   └── photonic_coupled_mode.c → CMT propagation algorithms
│
├── L6: Canonical Problems (use L5)
│   ├── photonic_design.c → Coupler, MZI, ring, AWG, edge coupler, bend
│   └── examples/ → End-to-end problem solutions
│
├── L7: Applications (use L5+L6)
│   └── photonic_application.c → CWDM4, coherent RX, OPA LiDAR, WDM
│
├── L8: Advanced Topics (use L5+L7)
│   └── Bayesian yield, PT-symmetric CMT (in respective .c files)
│
└── L9: Research Frontiers
    └── Documented only (knowledge-graph.md)
```

## Skill Tree for Photonic Integration Engineer

```
Beginner:
  ✓ Understand waveguide modes, effective index
  ✓ Calculate V-parameter, single-mode condition
  ✓ Design simple directional couplers
  ✓ Read S-parameter data

Intermediate:
  ✓ Design MZI modulators for target specs
  ✓ Design ring resonator filters
  ✓ Compute coupling coefficients from geometry
  ✓ Use TMM for multilayer stacks
  ✓ Understand Bragg gratings

Advanced:
  ✓ Design complete AWG routers
  ✓ Analyze PIC optical link budgets
  ✓ Use BPM for device simulation
  ✓ Understand coherent receiver architectures
  ✓ Monte Carlo yield analysis

Expert:
  ✓ Inverse design / topology optimization
  ✓ Nonlinear photonics (solitons, frequency combs)
  ✓ Heterogeneous integration design rules
  ✓ Quantum photonic circuit design
  ✓ Foundry PDK development
```
