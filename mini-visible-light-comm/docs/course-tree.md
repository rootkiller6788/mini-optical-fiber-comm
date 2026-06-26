# Course Tree — Visible Light Communication (VLC)

Prerequisite dependency tree for VLC knowledge.

## Root Dependencies

```
Visible Light Communication
│
├── Electromagnetics / Optics (L2-L3)
│   ├── Geometric optics (ray tracing)
│   ├── Lambert's cosine law
│   ├── Radiometry / Photometry
│   │   ├── Radiant flux (W) vs Luminous flux (lm)
│   │   ├── Solid angle (steradian)
│   │   └── CIE 1931 color matching functions
│   └── Fresnel reflection / transmission
│
├── Semiconductor Physics (L1-L2)
│   ├── p-n junction diode
│   ├── LED: spontaneous emission, recombination
│   │   ├── Internal/external quantum efficiency
│   │   ├── Phosphor conversion (blue → white)
│   │   └── Carrier lifetime τ_c → f_3dB
│   ├── Photodetector: PIN / APD / SPAD
│   │   ├── Responsivity R = ηq/(hν)
│   │   ├── Dark current I_dark
│   │   └── Avalanche multiplication M
│   └── Noise: shot noise, thermal noise, 1/f
│
├── Signal Processing (L3-L5)
│   ├── Fourier series → Fourier transform
│   │   ├── IFFT / FFT (Cooley-Tukey)
│   │   ├── Cyclic prefix
│   │   └── Hermitian symmetry → real output
│   ├── Modulation theory
│   │   ├── OOK, PAM, PPM → VPPM
│   │   ├── OFDM → DCO-OFDM, ACO-OFDM
│   │   └── QAM constellation design
│   └── Line coding
│       ├── Manchester (DC balance)
│       ├── 4B6B (RLL constraint)
│       └── 8B10B (running disparity)
│
├── Digital Communications (L4-L6)
│   ├── Shannon-Hartley theorem
│   │   └── Optical IM/DD variant
│   ├── BER analysis
│   │   ├── Q-function, erfc
│   │   ├── OOK BER = Q(√(SNR/2))
│   │   └── M-PAM BER formula
│   ├── MIMO theory
│   │   ├── Channel matrix H
│   │   ├── SVD: H = U·Σ·V^H
│   │   ├── Capacity: C = Σ log₂(1+ρσ_i²/r)
│   │   ├── MMSE equalizer
│   │   └── Water-filling power allocation
│   └── Equalization
│       ├── Zero-forcing (ZF)
│       └── Minimum mean-square error (MMSE)
│
├── Digital Predistortion (L5-L8)
│   ├── Power amplifier nonlinearity → LED analogy
│   ├── Memory polynomial model
│   │   └── Volterra series
│   ├── Indirect learning architecture (ILA)
│   └── Gradient descent training
│
└── Color Science (L8)
    ├── CIE 1931 Standard Observer
    ├── RGB → XYZ → xy chromaticity
    ├── Color gamut of RGB LEDs
    └── CSK constellation design
```

## Module-internal Dependencies

```
vlc_common.h ──────────────────────────────────────┐
    │ (types, constants, inline math)              │
    ├── vlc_channel.h/c ───────────────────────────┤
    │   (LOS/NLOS gain, room model, CIR)           │
    ├── vlc_led.h/c ───────────────────────────────┤
    │   (LED MTF, P-I curve, PD noise, DPD)        │
    ├── vlc_modulation.h/c ────────────────────────┤
    │   (OOK, PAM, VPPM, line codes, PRBS)         │
    ├── vlc_ofdm.h/c ──────────────────────────────┤
    │   (DCO-OFDM, ACO-OFDM, QAM, IFFT/FFT)        │
    ├── vlc_mimo.h/c ──────────────────────────────┤
    │   (MIMO matrix, SVD, MMSE, CSK, OSM)         │
    └── vlc_link.h/c ──────────────────────────────┘
        (link budget, BER sim, LiFi, vehicular, UW)

vlc_theorems.lean (formal verification, L4)
```

## External Dependencies

| Dependency | Covered In | Used By |
|-----------|-----------|---------|
| Complex arithmetic (`complex.h`) | C99 standard | `vlc_ofdm.c`, `vlc_common.h` |
| Matrix algebra | This module (SVD, inversion) | `vlc_mimo.c` |
| Error function (`erfc`) | `math.h` (C99) | `vlc_common.h`, `vlc_modulation.c` |
| PRBS generation | `vlc_modulation.c` | All BER tests |

## Learning Path

1. Start with `vlc_common.h` — understand types and inline utilities
2. Read `vlc_channel.h/c` — simplest model (LOS DC gain)
3. Read `vlc_led.h/c` — TX/RX physical models
4. Read `vlc_modulation.h/c` — modulation schemes
5. Read `vlc_ofdm.h/c` — OFDM for VLC
6. Read `vlc_mimo.h/c` — advanced spatial techniques
7. Read `vlc_link.c` — end-to-end system integration
8. Run `tests/test_vlc.c` — verify understanding
9. Run `examples/` — see real scenarios

