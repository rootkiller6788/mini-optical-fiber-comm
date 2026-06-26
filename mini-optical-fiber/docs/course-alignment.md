# Course Alignment — mini-optical-fiber

## Nine-School Curriculum Mapping

### MIT
- 6.003 Signal Processing → Fourier analysis in fiber dispersion
- 6.450 Digital Communications → Coherent detection, modulation formats
- 6.630 EM Waves → Wave equation in cylindrical fiber → LP modes
- Mapping: `fiber_propagation.c` (FFT, SSFM), `fiber_modulation.c` (QPSK, QAM), `fiber_modes.c` (Bessel, LP modes)

### Stanford
- EE102A Signal Processing → Pulse shaping, RRC filters
- EE359 Wireless Communications → Digital coherent receiver algorithms
- EE247 Optical Communication → Full fiber system design
- Mapping: `fiber_modulation.c` (RRC, VV, BPS), `fiber_system.c` (WDM, BER, OSNR)

### Berkeley
- EE16A/B Circuits → Photodetector, laser diode circuits
- EE105 Analog → Transimpedance amplifier (TIA) for receivers
- EE117 EM → Fiber waveguide theory
- EE123 DSP → Coherent DSP algorithms
- Mapping: `fiber_components.c` (PIN, APD, laser), `fiber_modes.c` (modes)

### Illinois (UIUC)
- ECE 310 DSP → Digital signal processing for coherent receivers
- ECE 459 Communications → Optical modulation and coding
- ECE 451 EM → Optical waveguide electromagnetics
- Mapping: Full coverage across all source files

### Michigan
- EECS 351 DSP → Pulse shaping and matched filtering
- EECS 455 Communications → Digital coherent communications
- EECS 411 Microwave → Fiber as dielectric waveguide at optical frequencies
- Mapping: `fiber_modulation.c`, `fiber_modes.c`

### Georgia Tech
- ECE 4270 DSP → Adaptive equalization (DD-LMS)
- ECE 6601 Communications → Advanced modulation, FEC
- ECE 6350 EM → Fiber mode analysis
- Mapping: `fiber_modulation.c` (DD-LMS), `fiber_system.c` (FEC)

### TU Munich
- Signal Processing → SSFM for nonlinear fiber propagation
- Communications → Coherent optical systems engineering
- High-Frequency Engineering → Fiber as optical waveguide
- Mapping: `fiber_propagation.c` (SSFM), `fiber_system.c` (link budget)

### ETH Zurich
- 227-0427 Signal Processing → Digital coherent receiver DSP
- 227-0436 Communications → Optical fiber channel modeling
- 227-0455 EM → Maxwell equations in optical waveguides
- Mapping: `fiber_propagation.c`, `fiber_modulation.c`, `fiber_modes.c`

### Tsinghua (清华)
- 信号与系统 → Fourier analysis for dispersion
- 通信原理 → Optical modulation and detection
- 电磁场 → Fiber waveguide electromagnetics
- 数字信号处理 → DSP algorithms for coherent detection
- Mapping: Comprehensive coverage across all modules

## Key Textbook Alignment

| Textbook | Author(s) | Chapter Coverage |
|----------|-----------|-----------------|
| Fiber-Optic Communication Systems (5th Ed) | Agrawal | Ch. 2-9 |
| Nonlinear Fiber Optics (6th Ed) | Agrawal | Ch. 2-9 |
| Optical Waveguide Theory | Snyder & Love | Ch. 12-15 |
| Optical Networks (3rd Ed) | Ramaswami et al. | Ch. 3-8 |
| Digital Coherent Optical Receivers | Savory | JSTQE 2010 |
| Erbium-Doped Fiber Amplifiers | Desurvire | Ch. 1-4 |
| Diode Lasers and Photonic ICs | Coldren & Corzine | Ch. 2-5 |
