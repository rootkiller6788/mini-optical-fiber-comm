# Mini Optical Fiber Communication

A collection of **from-scratch, zero-dependency C implementations** of optical fiber communication theory and system design. Each module maps to university-level courses and industry standards (ITU-T, IEEE), translating physical-layer models — from the Nonlinear Schrödinger Equation to coherent detection algorithms — into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-optical-fiber](mini-optical-fiber/) | NLSE / Split-Step Fourier Method, dispersion, nonlinearity (SPM/XPM/FWM), modulation formats (OOK/QPSK/QAM), link budget, BER estimation | Stanford EE 247, Agrawal |
| [mini-coherent-detection](mini-coherent-detection/) | Constellation mapping / demapping, IQ imbalance compensation, carrier phase estimation, polarization tracking, frequency recovery | Stanford EE 247, Kikuchi (JLT 2016) |
| [mini-optical-amplifier](mini-optical-amplifier/) | EDFA (Giles model), Raman amplifier, SOA, ASE noise modeling, cascaded amplifier chains for DWDM | Stanford EE 247, Desurvire |
| [mini-wdm-system](mini-wdm-system/) | ITU-T G.694.1 DWDM / G.694.2 CWDM grids, AWG design, FBG filters, mux/demux spectral models, OSNR / Q-factor, RWA algorithms | Stanford EE 247, ITU-T G.694.1 |
| [mini-optical-network](mini-optical-network/) | PON (GPON/EPON/XGS-PON), routing & wavelength assignment (RWA), network protection (APS/UPSR/BLSR), OADM/ROADM, link budget | Stanford EE 347, Ramaswami |
| [mini-optical-source-detector](mini-optical-source-detector/) | Laser diode rate equations, LED / SLED, PIN / APD photodetectors, modulation formats, bias control | Stanford EE 247, Coldren |
| [mini-photonic-integration](mini-photonic-integration/) | Coupled Mode Theory, transfer matrix method (TMM), S-parameters, PIC design & synthesis, numerical modeling | UCSB ECE 228A, Okamoto |
| [mini-visible-light-comm](mini-visible-light-comm/) | VLC LOS/NLOS channel, OOK / PPM / VPPM modulation, DCO-OFDM / ACO-OFDM, LED / PD models, MIMO-VLC, Color Shift Keying | IEEE 802.15.7, Haas (Edinburgh) |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Physics-to-code mapping** — every module directly implements textbook equations (Agrawal, Keiser, Ramaswami) with traceable references
- **Practical demos** — link budget calculators, BER waterfall curves, constellation visualizers, WDM grid planners, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-optical-fiber
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-optical-fiber-comm/
├── mini-optical-fiber/              # Fiber propagation, modulation, components, system design
├── mini-coherent-detection/         # Coherent receiver DSP chain
├── mini-optical-amplifier/          # EDFA, Raman, SOA amplifier models
├── mini-wdm-system/                 # WDM grids, AWG, FBG, mux/demux, link budget
├── mini-optical-network/            # PON access, RWA, protection, ROADM
├── mini-optical-source-detector/    # Laser diode, LED, PIN, APD models
├── mini-photonic-integration/       # Coupled Mode Theory, TMM, PIC design
└── mini-visible-light-comm/         # VLC channel, OFDM, MIMO-VLC, CSK
```

## License

MIT
