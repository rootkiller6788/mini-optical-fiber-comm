# Knowledge Graph: Optical Fiber Amplifier

## L1: Definitions ✓ Complete
- Gain (G = P_out / P_in), Gain coefficient (g), Gain in dB
- Noise Figure (NF, NF_dB), Quantum limit NF_min = 3.01 dB
- Amplified Spontaneous Emission (ASE), ASE PSD
- Saturation power (P_sat), Small-signal gain (G0)
- Population inversion (n2 = N2/Nt)
- Absorption/emission cross-sections (sigma_abs, sigma_ems)
- EDFA, Raman Amplifier, SOA definitions
- Optical SNR (OSNR), Reference bandwidth (0.1 nm)
- Pump efficiency, Power Conversion Efficiency (PCE)
- Amplifier types: EDFA, Raman, SOA, PDFA, TDFA, BDFA, Hybrid, Parametric

## L2: Core Concepts ✓ Complete
- Stimulated emission and absorption in rare-earth ions
- Population inversion in three-level and two-level systems
- Rate equations for Er3+ (980 nm vs 1480 nm pumping)
- Amplifier saturation: homogeneous broadening model
- ASE noise generation mechanism
- Gain flatness and gain spectrum
- Multi-wavelength (WDM) amplification
- Transient gain dynamics (channel add/drop)
- Pumping schemes: forward, backward, bidirectional
- Amplifier chain architecture: booster, inline, preamp
- Distributed vs. lumped amplification

## L3: Mathematical Structures ✓ Complete
- Giles model: coupled first-order nonlinear ODEs
- Rate equation: dN2/dt = R_pump - R_signal - R_spontaneous
- Beer-Lambert law for gain/loss
- Coupled Raman equations: dPs/dz, dPp/dz
- Runge-Kutta 4th order integration scheme
- Two-point boundary value problem (shooting method)
- Carrier rate equation for SOA: dN/dt = I/qV - R(N) - g*S
- Lorentzian lineshape for homogeneous broadening
- McCumber relation: sigma_ems = f(sigma_abs, T)
- Cross-section spectrum representation (wavelength-dependent)

## L4: Fundamental Laws ✓ Complete
- Einstein A and B coefficients: A_21 = 1/tau_rad
- McCumber theory: relates emission and absorption spectra
- Giles propagation equations (1991)
- Quantum limit of noise figure: NF_min = 2 (3.01 dB)
- Caves theorem: phase-insensitive amplifier NF >= 2
- Conservation of photon number in stimulated processes
- Nonlinear Schrodinger equation (Raman interaction)
- Judd-Ofelt theory (radiative transition probabilities)

## L5: Algorithms/Methods ✓ Complete
- Runge-Kutta 4th order ODE solver
- Shooting method for two-point boundary value problems
- Steady-state inversion solver (linear + upconversion)
- Gain spectrum calculation via wavelength scanning
- Saturation curve computation G(P_in)
- ASE noise figure measurement (optical + electrical methods)
- OSNR cascade formula for amplifier chains
- BER estimation from OSNR (Gaussian approximation)
- Fiber length optimization (grid search)
- Multi-pump Raman gain matrix construction
- SOA carrier dynamics iterative solver
- Cross-section spectrum interpolation (linear)

## L6: Canonical Problems ✓ Complete
- EDFA gain vs. pump power (Giles model simulation)
- ASE noise accumulation in cascaded amplifiers
- Gain saturation for multi-channel DWDM
- Raman amplifier design: on-off gain, pump depletion
- SOA carrier dynamics and gain saturation
- Transient response to channel add/drop
- Gain flattening filter design
- OSNR evolution in multi-span links
- Double Rayleigh scattering in Raman amplifiers
- Saturation output power (3-dB point)

## L7: Applications ✓ Partial+
- DWDM system amplifier chain design (80 channels, C-band) ✓
- Submarine cable EDFA chain (>6000 km) ✓
- Metro network SOA application ✓
- FTTx PON amplifier (reach extension) △
- Satellite optical communication amplifier △

## L8: Advanced Topics △ Partial
- Cooperative upconversion in high-concentration EDFA ✓
- Transient gain control in ROADM networks ✓
- Hybrid Raman/EDFA systems △
- Gain-clamped amplifiers △
- Ultra-wideband (C+L+S band) amplification △
- Multi-stage amplifier design ✓
- Polarization-dependent gain (PDG) ✓

## L9: Research Frontiers △ Partial
- Bismuth-doped fiber amplifiers (O-band) △
- Few-mode / multi-core fiber amplifiers (SDM) △
- Quantum-limited phase-sensitive amplifiers △
- Hollow-core fiber amplifiers △
- AI-optimized amplifier design △

Legend: ✓ = Implemented, △ = Documented only
