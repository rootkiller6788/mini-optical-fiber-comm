# Course Tree: Optical Fiber Amplifier

## Prerequisites
```
mini-optical-amplifier
├── 5. mini-communication-principle
│   └── OSNR, BER, modulation formats
├── 0. mini-signal-system-theory
│   └── ODEs, Fourier analysis, transfer functions
├── 7. mini-electromagnetic-wave
│   └── Waveguide modes, overlap integrals, confinement
└── 2. mini-analog-electronics
    └── Noise figure, small-signal analysis
```

## Internal Dependencies
```
optical_amplifier.h (core types)
├── edfa.h / edfa.c
│   └── Giles model, RK4, shooting method
├── raman_amplifier.h / raman_amplifier.c
│   └── Coupled ODEs, gain matrix, DRS
├── soa.h / soa.c
│   └── Carrier dynamics, rate equations
├── ase_noise.h / ase_noise.c
│   └── ASE PSD, beat noise, OSNR
└── amplifier_chain.h / amplifier_chain.c
    └── Span design, OSNR cascade
```

## Knowledge Prerequisites by Level
- **L1-L2**: Basic physics (energy levels, cross-sections)
- **L3**: Calculus, ODEs, linear algebra
- **L4**: Quantum mechanics basics, Einstein relations
- **L5**: Numerical methods (RK4, shooting, iterative solvers)
- **L6**: System engineering, signal processing
- **L7**: DWDM standards (ITU-T G.692, G.694.1)
- **L8-L9**: Advanced topics in nonlinear optics, device physics
