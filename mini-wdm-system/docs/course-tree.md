# Prerequisite Dependency Tree — mini-wdm-system

## Immediate Prerequisites

```
mini-wdm-system
├── mini-optical-fiber (fiber attenuation, dispersion, nonlinearity)
├── mini-optical-source-detector (laser, photodetector parameters)
├── mini-optical-amplifier (EDFA gain, noise figure, ASE)
├── mini-coherent-detection (modulation formats, BER, Q-factor)
└── mini-optical-network (topology, routing concepts)
```

## Internal Dependency Graph

```
WDM Types (L1)
  ├── WDM Mux/Demux (L2, L5)
  │   ├── Passband models
  │   ├── Crosstalk matrix
  │   ├── Channel equalization
  │   └── Interleaver
  │
  ├── AWG (L3, L4, L6)
  │   ├── Grating equation (needs: WDM Types)
  │   ├── FSR computation (needs: WDM Types)
  │   ├── AWG design (needs: Grating equation)
  │   └── Spectral response (needs: AWG design)
  │
  ├── FBG (L3, L4, L6)
  │   ├── Bragg condition (needs: WDM Types)
  │   ├── Coupled-mode theory
  │   ├── TMM analysis
  │   ├── Apodization profiles
  │   └── Chirped FBG analysis
  │
  ├── RWA (L5, L6, L7)
  │   ├── Wavelength continuity (needs: WDM Types)
  │   ├── Assignment heuristics
  │   └── Static RWA solver
  │
  └── Link Budget (L3, L4, L6)
      ├── Power budget (needs: WDM Types)
      ├── OSNR computation (needs: amplifier model)
      ├── BER/Q-factor (needs: erfc approximation)
      ├── Nonlinear penalties (needs: fiber model)
      └── Maximum reach
```

## Knowledge Dependencies Outside Module

| External Dependency | Used For |
|--------------------|----------|
| `math.h` (cos, sin, exp, log, tanh, sqrt, pow) | All spectral and physical models |
| `complex.h` (Lean only: `double complex`) | TMM transfer matrices in FBG |
| `assert.h` | Test suite |
| `stdio.h`, `stdlib.h` | I/O and memory allocation |

## L9 Research Frontier Dependencies

| Frontier | Prerequisites | Current Status |
|----------|--------------|---------------|
| Ultra-wideband WDM | Multi-band amplifier model, inter-band SRS | Documented only |
| Quantum WDM | Quantum optics, BB84 protocol | Documented only |
| AI-RWA | ML framework, training data pipeline | Documented only |

