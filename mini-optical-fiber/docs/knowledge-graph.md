# Knowledge Graph — mini-optical-fiber

## L1: Definitions (Complete ✅)

| Entry | C Type / Definition | File |
|-------|---------------------|------|
| Fiber attenuation α [dB/km] | `FiberAttenuation` struct | `include/fiber_types.h` |
| Chromatic dispersion D [ps/(nm·km)] | `FiberDispersion` struct | `include/fiber_types.h` |
| Nonlinear coefficient γ [1/(W·km)] | `FiberNonlinear` struct | `include/fiber_types.h` |
| V-parameter (normalized frequency) | `double V_number` | `include/fiber_types.h` |
| Numerical Aperture (NA) | `double NA` | `include/fiber_types.h` |
| Optical signal (complex envelope) | `OpticalSignal` struct | `include/fiber_types.h` |
| Optical spectrum | `OpticalSpectrum` struct | `include/fiber_types.h` |
| Modulation format | `ModulationFormat` enum | `include/fiber_types.h` |
| Constellation point (IQ plane) | `ConstellationPoint` struct | `include/fiber_types.h` |
| OSNR, BER, Q-factor | `ErrorMetrics` struct | `include/fiber_types.h` |
| WDM channel grid | `WDMGrid` struct | `include/fiber_types.h` |
| Jones vector (polarization) | `JonesVector` struct | `include/fiber_types.h` |
| Stokes parameters | `StokesVector` struct | `include/fiber_types.h` |
| PMD vector | `PMDVector` struct | `include/fiber_types.h` |
| Propagation constant β(ω) | `PropagationConstant` struct | `include/fiber_types.h` |
| LP mode | `LPMode` struct | `include/fiber_types.h` |
| NLSE simulation context | `NLSEContext` struct | `include/fiber_types.h` |
| Link budget | `LinkBudget` struct | `include/fiber_types.h` |
| Laser diode specs | `LaserDiode` struct | `include/fiber_types.h` |
| Mach-Zehnder modulator | `MachZehnderModulator` struct | `include/fiber_types.h` |
| Photodetector (PIN/APD) | `PhotoDetector` struct | `include/fiber_types.h` |
| EDFA amplifier | `EDFA` struct | `include/fiber_types.h` |
| Optical filter | `OpticalFilter` struct | `include/fiber_types.h` |

## L2: Core Concepts (Complete ✅)

| Concept | Implementation |
|---------|---------------|
| Total internal reflection | `fiber_modes.c`: V-number, NA computation |
| Single-mode vs multi-mode | `fiber_modes.c`: cutoff wavelength, mode count |
| Chromatic dispersion (material + waveguide) | `fiber_modes.c`: Sellmeier, waveguide dispersion |
| Polarization mode dispersion | `fiber_types.h`: PMDVector, DGD |
| Self-phase modulation (SPM) | `fiber_nonlinear.c`: phase shift, chirp, broadening |
| Cross-phase modulation (XPM) | `fiber_nonlinear.c`: walk-off, frequency shift |
| Four-wave mixing (FWM) | `fiber_nonlinear.c`: phase matching, efficiency |
| Stimulated Raman scattering (SRS) | `fiber_nonlinear.c`: gain spectrum, power transfer |
| Stimulated Brillouin scattering (SBS) | `fiber_nonlinear.c`: threshold, linewidth dependence |
| Modulation instability (MI) | `fiber_nonlinear.c`: gain spectrum, cutoff |
| IQ modulation (coherent) | `fiber_modulation.c`: constellation, pulse shaping |
| Direct detection (IM-DD) | `fiber_modulation.c`: OOK-NRZ, OOK-RZ |
| WDM architecture | `fiber_system.c`: ITU grid, channel allocation |
| Optical amplification (EDFA) | `fiber_components.c`: Giles model, gain saturation |
| BER, Q-factor, OSNR | `fiber_system.c`: formulas, required OSNR |
| Laser rate equations | `fiber_components.c`: steady-state, threshold, RIN |
| Fiber nonlinearity management | `fiber_nonlinear.c`: combined penalty, optimum power |

## L3: Mathematical Structures (Complete ✅)

| Structure | Implementation |
|-----------|---------------|
| Nonlinear Schrödinger Equation (NLSE) | `fiber_propagation.c`: `nlse_propagate()` |
| Split-step Fourier Method (SSFM) | `fiber_propagation.c`: symmetric split-step |
| Fourier transforms (FFT) | `fiber_propagation.c`: radix-2 Cooley-Tukey |
| Bessel functions (J, K, I) | `fiber_modes.c`: polynomial approximations |
| Characteristic equation (LP modes) | `fiber_modes.c`: `characteristic_eq_LP0m()` |
| Coupled amplitude equations (SRS) | `fiber_nonlinear.c`: `srs_power_transfer()` |
| Gaussian Noise (GN) model | `fiber_nonlinear.c`: `wdm_nli_power()` |
| Constellation geometry | `fiber_modulation.c`: QPSK, 16QAM, 64QAM |
| Eye diagram moments | `fiber_system.c`: opening, jitter, closure |

## L4: Fundamental Laws / Theorems (Complete ✅)

| Theorem | C Verification | Lean Formalization |
|---------|---------------|-------------------|
| Single-mode condition: V < 2.405 | `tests/fiber_test.c`: `test_V_number()` | `src/fiber_formal.lean`: `single_mode_decidable` |
| Soliton condition: γ·P₀·T₀²/|β₂| = 1 | `tests/fiber_test.c`: `test_soliton_order()` | `src/fiber_formal.lean`: `soliton_shape_preserving` |
| Shannon-Hartley capacity | `tests/fiber_test.c`: `test_shannon_limit()` | `src/fiber_formal.lean`: `capacity_monotonic_in_snr` |
| Beer-Lambert attenuation | `tests/fiber_test.c`: math assertion #2 | `src/fiber_formal.lean`: `attenuation_additive` |
| Kramers-Kronig causality | — | `src/fiber_formal.lean`: `kramers_kronig_trivial_imag` |
| SPM phase accumulation | `tests/fiber_test.c`: math assertion #3 | `src/fiber_formal.lean`: `spm_phase_shift_saturates` |
| FWM phase-matching | — | `src/fiber_formal.lean`: `fwm_phase_matching_decidable` |
| SBS threshold | `tests/fiber_test.c`: `test_sbs_threshold()` | `src/fiber_formal.lean`: `sbs_threshold_finite` |
| MI requires anomalous dispersion | `tests/fiber_test.c`: math assertion #4 | — |
| Dispersion pulse broadening | `tests/fiber_test.c`: `test_nlse_propagate()` | `src/fiber_formal.lean`: `dispersion_length_finite` |
| Link budget monotonicity | — | `src/fiber_formal.lean`: `link_budget_monotonic` |
| OSNR N-span degradation | `tests/fiber_test.c`: indirectly via `ex2` | `src/fiber_formal.lean`: `osnr_doubling_penalty` |

## L5: Algorithms / Methods (Complete ✅)

| Algorithm | Implementation |
|-----------|---------------|
| Symmetric Split-Step Fourier Method (SSFM) | `fiber_propagation.c`: `nlse_propagate()` |
| Adaptive step-size SSFM | `fiber_propagation.c`: `nlse_propagate_adaptive()` |
| Radix-2 Cooley-Tukey FFT | `fiber_propagation.c`: `fft_radix2()` |
| Root-Raised-Cosine pulse shaping | `fiber_modulation.c`: `rrc_filter_taps()` |
| Viterbi-Viterbi phase estimation | `fiber_modulation.c`: `viterbi_viterbi_phase_estimate()` |
| Blind Phase Search (BPS) | `fiber_modulation.c`: `blind_phase_search()` |
| DD-LMS adaptive equalization | `fiber_modulation.c`: `ddlms_process()` |
| Bisection for LP mode eigenvalue | `fiber_modes.c`: `solve_LP0m_mode()` |
| EDFA gain saturation (Newton-Raphson) | `fiber_components.c`: `edfa_gain_saturated()` |
| GN model NLI power estimation | `fiber_nonlinear.c`: `wdm_nli_power()` |
| erfc approximation for BER | `fiber_system.c`: `erfc_approx()` |
| Laser steady-state rate eq. solver | `fiber_components.c`: `laser_steady_state()` |

## L6: Canonical Problems (Complete ✅)

| Problem | Implementation |
|---------|---------------|
| Fundamental soliton (N=1) propagation | `examples/ex1_soliton_propagation.c` |
| Higher-order soliton (N=3) periodic evolution | `examples/ex1_soliton_propagation.c` |
| WDM link budget with OSNR analysis | `examples/ex2_wdm_link_budget.c` |
| Coherent QPSK end-to-end transmission | `examples/ex3_coherent_qpsk.c` |
| SPM spectral broadening | `fiber_nonlinear.c`: `spm_spectral_broadening()` |
| FWM crosstalk in WDM systems | `fiber_nonlinear.c`: `fwm_product_count()` |
| EDFA ASE noise accumulation | `fiber_components.c`: `osnr_after_N_amplifiers()` |
| Dispersion map design (SMF + DCF) | `fiber_propagation.c`: `dcf_length_for_compensation()` |
| MZM IQ modulator transfer function | `fiber_components.c`: `iq_modulator_output()` |

## L7: Applications (Complete ✅)

| Application | Details |
|-------------|---------|
| Metro WDM link (80 km spans) | `include/fiber_system.h`: `MetroLinkSpec` |
| Long-haul WDM link (800-3000 km) | `include/fiber_system.h`: `LongHaulLinkSpec` |
| Submarine cable system (>3000 km) | `include/fiber_system.h`: `SubmarineLinkSpec` |
| C-band DWDM capacity analysis | `examples/ex2_wdm_link_budget.c` |
| GPS-based timing in fiber networks | via Shannon capacity analysis |
| Data center interconnect (DCI) | via coherent QPSK demo |
| FTTx power budget template | via link budget analysis functions |

## L8: Advanced Topics (Partial ✅)

| Topic | Status |
|-------|--------|
| Coherent detection with DSP | Implemented: `fiber_modulation.c` |
| Probabilistic constellation shaping | Documented in `docs/course-tree.md` |
| Space-division multiplexing (SDM) | Documented |
| Digital back-propagation (DBP) | SSFM framework supports DBP extension |
| Nyquist-WDM / superchannel | RRC pulse shaping in `fiber_modulation.c` |

## L9: Research Frontiers (Documented Only)

| Topic | Reference |
|-------|-----------|
| Hollow-core photonic bandgap fiber | `docs/course-tree.md` |
| Quantum key distribution over fiber | `docs/course-tree.md` |
| AI-based nonlinearity compensation | `docs/course-tree.md` |
| 6G fiber-wireless convergence | `docs/course-tree.md` |
| Integrated photonics (silicon photonics) | `docs/course-tree.md` |
