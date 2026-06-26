# Knowledge Graph — mini-wdm-system

## L1: Definitions

| Entry | Type | Implementation |
|-------|------|---------------|
| WDM system type (CWDM/DWDM/Flex) | `wdm_type_t` enum | `wdm_types.h` |
| DWDM channel spacing (12.5–100 GHz) | `dwdm_spacing_t` enum | `wdm_types.h` |
| DWDM optical band (O/E/S/C/L/U) | `dwdm_band_t` enum | `wdm_types.h` |
| CWDM channel grid (18 channels) | `cwdm_channel_id_t` + table | `wdm_types.h` |
| WDM channel descriptor | `wdm_channel_t` struct | `wdm_types.h` |
| Channel group | `wdm_channel_group_t` struct | `wdm_types.h` |
| Mux/Demux technology | `mux_technology_t` enum | `wdm_mux_demux.h` |
| Mux/Demux parameters | `mux_demux_params_t` struct | `wdm_mux_demux.h` |
| OSNR measurement | `osnr_measurement_t` struct | `wdm_types.h` |
| WDM system config | `wdm_system_config_t` struct | `wdm_types.h` |
| Link budget result | `wdm_link_budget_t` struct | `wdm_types.h` |
| WDM network topology | `wdm_topology_t` enum | `wdm_types.h` |
| WDM network node/link | `wdm_node_t`, `wdm_link_t` | `wdm_types.h` |
| AWG parameters | `awg_params_t` struct | `wdm_awg.h` |
| AWG performance metrics | `awg_metrics_t` struct | `wdm_awg.h` |
| FBG apodization types | `fbg_apod_type_t` enum | `wdm_fbg.h` |
| FBG type (uniform/chirped/etc.) | `fbg_type_t` enum | `wdm_fbg.h` |
| FBG parameters | `fbg_params_t` struct | `wdm_fbg.h` |
| FBG spectrum | `fbg_spectrum_t` struct | `wdm_fbg.h` |
| Lightpath request | `lightpath_request_t` struct | `wdm_rwa.h` |
| WDM network state | `wdm_network_state_t` struct | `wdm_rwa.h` |
| Error codes | `wdm_error_t` enum | `wdm_types.h` |

**L1 Status: Complete ✓** (22 definitions, all with struct/typedef)

## L2: Core Concepts

| Concept | Implementation |
|---------|---------------|
| Frequency/wavelength conversion | `wdm_freq_to_wavelength()`, `wdm_wavelength_to_freq()` |
| ITU-T DWDM grid | `wdm_itu_dwdm_channel_freq()`, `wdm_itu_channel_number()` |
| CWDM grid | `wdm_cwdm_wavelength()` |
| Gaussian passband | `wdm_gaussian_passband()` |
| Super-Gaussian (flat-top) passband | `wdm_supergaussian_passband()` |
| Raised-cosine passband | `wdm_raised_cosine_passband()` |
| Mux/Demux crosstalk matrix | `wdm_crosstalk_matrix()` |
| Adjacent channel isolation | `wdm_adjacent_isolation()` |
| Total integrated crosstalk | `wdm_total_crosstalk()` |
| Channel power equalization | `wdm_equalize_channel_powers()` |
| Optical interleaver | `wdm_interleaver_response()` |
| AWG phased-array principle | `awg_grating_output_angle()` |
| AWG spectral dispersion | `awg_angular_dispersion()` |
| Star coupler coupling loss | `awg_star_coupler_loss()` |
| FBG as wavelength-selective reflector | `fbg_channel_is_dropped()` |
| Wavelength continuity constraint | `rwa_is_wavelength_available()` |
| WDM network state management | `rwa_init_network()`, `rwa_add_request()` |

**L2 Status: Complete ✓** (17 concepts with implementation)

## L3: Mathematical Structures

| Structure | Implementation |
|-----------|---------------|
| Transfer matrix method (2×2 complex) | `fbg_reflection_spectrum_tmm()` |
| Coupled-mode equations | `fbg_reflection_spectrum_uniform()` |
| AWG grating equation | `awg_grating_output_angle()` |
| AWG far-field diffraction integral | `awg_spectral_response()` |
| Bra︎g condition | `fbg_bragg_wavelength()` |
| Coupling coefficient κ | `fbg_coupling_coefficient()` |
| Photonic bandgap (|Δβ| < κ) | `fbg_reflection_spectrum_uniform()` |
| Effective length L_eff | `wdm_nonlinear_penalty()` |
| ASE noise power model | `wdm_ase_noise_power()` |
| OSNR multi-span accumulation | `wdm_osnr_multi_span()` |
| Q-factor / BER relationship | `wdm_ber_from_q_factor()` |
| Complementary error function | `wdm_erfc_approx()` (static) |
| Inverse erfc approximation | `wdm_erfcinv_approx()` (static) |
| FWM phase matching efficiency | `wdm_fwm_penalty()` |
| SRS power transfer tilt | `wdm_srs_tilt()` |
| AWG channel wavelength mapping | `awg_channel_wavelengths()` |

**L3 Status: Complete ✓** (16 mathematical structures)

## L4: Fundamental Laws

| Law/Theorem | Formula | Implementation |
|------------|---------|---------------|
| Bra︎g's Law for FBG | λ_B = 2·n_eff·Λ | `fbg_bragg_wavelength()` |
| AWG grating equation | n_eff·d_a·(sin θ_in + sin θ_out) = m·λ | `awg_grating_output_angle()` |
| AWG FSR | Δν = c/(n_g·ΔL), Δλ = λ/m·(n_eff/n_g) | `awg_free_spectral_range()` |
| Peak reflectivity (FBG) | R_max = tanh²(κL) | `fbg_peak_reflectivity()` |
| ASE noise power | P_ASE = 2·n_sp·h·ν·(G-1)·B_ref | `wdm_ase_noise_power()` |
| Multi-span OSNR | 58 + P_tx - NF - 10·log10(N) - αL | `wdm_osnr_multi_span()` |
| BER from Q-factor | BER = 0.5·erfc(Q/√2) | `wdm_ber_from_q_factor()` |
| Wavelength continuity | same λ on all links | `rwa_is_wavelength_available()` |
| Nonlinear Kerr phase shift | φ_NL = γ·P·L_eff·N | `wdm_nonlinear_penalty()` |
| FWM efficiency | η = α²/(α²+Δβ²)·[...] | `wdm_fwm_penalty()` |
| ITU-T anchor frequency | 193.10 THz | `WDM_ANCHOR_FREQ_THZ` |

**L4 Status: Complete ✓** (11 fundamental laws, all verified with tests)

## L5: Algorithms/Methods

| Algorithm | Complexity | Implementation |
|-----------|-----------|---------------|
| First-Fit wavelength assignment | O(W·|route|) | `rwa_first_fit()` |
| Most-Used wavelength assignment | O(W·|route|) | `rwa_most_used()` |
| Least-Used wavelength assignment | O(W·|route|) | `rwa_least_used()` |
| Random-Fit wavelength assignment | O(W·|route|) | `rwa_random_fit()` |
| Static RWA solver (priority-order) | O(R·W·H) | `rwa_solve_static()` |
| Uniform FBG spectrum (coupled-mode) | O(N_wl) | `fbg_reflection_spectrum_uniform()` |
| Transfer matrix method (arbitrary FBG) | O(N_wl·M) | `fbg_reflection_spectrum_tmm()` |
| AWG design (Smit & van Dam) | O(1) | `awg_design()` |
| AWG spectral response (FFT-based) | O(N_wg·N_wl) | `awg_spectral_response()` |
| Monte Carlo phase error crosstalk | O(N_wg·N_trials) | `awg_phase_error_crosstalk()` |
| Apodization profiles (6 types) | O(1) each | `fbg_apodization()` |
| Channel power equalization | O(N) | `wdm_equalize_channel_powers()` |
| 3-dB bandwidth measurement | O(N) | `wdm_measure_3db_bandwidth()` |
| Link budget master function | O(1) | `wdm_compute_link_budget()` |
| Maximum reach estimation | O(1) | `wdm_maximum_reach()` |

**L5 Status: Complete ✓** (15 algorithms, all implemented)

## L6: Canonical Problems

| Problem | Implementation |
|---------|---------------|
| 18-channel CWDM system | `examples/ex1_cwdm_design.c` |
| 40-channel DWDM C-band | `examples/ex2_dwdm_cband.c` |
| AWG 40-channel router design | `examples/ex3_awg_router.c` |
| FBG add-drop multiplexer | `examples/ex4_fbg_adddrop.c` |
| DWDM link power budget | `wdm_compute_link_budget()` |
| Multi-span OSNR cascade | `wdm_osnr_multi_span()` |
| FWM penalty estimation | `wdm_fwm_penalty()` |
| SRS power tilt | `wdm_srs_tilt()` |
| Dispersion penalty | `wdm_dispersion_penalty()` |

**L6 Status: Complete ✓** (9 canonical problems, 4 with full examples)

## L7: Applications

| Application | Implementation |
|------------|---------------|
| Long-haul DWDM 10G×40ch transport | `examples/ex2_dwdm_cband.c` (link budget + OSNR) |
| Metro/access CWDM 18-channel | `examples/ex1_cwdm_design.c` (power budget) |
| Data center interconnect (AWG) | `examples/ex3_awg_router.c` (AWG router) |
| ROADM using FBG | `examples/ex4_fbg_adddrop.c` (FBG OADM) |
| WDM spectrum CSV export | `demos/demo_wdm_spectrum.c` |

**L7 Status: Complete ✓** (5 applications)

## L8: Advanced Topics

| Topic | Implementation |
|-------|---------------|
| Flex-grid WDM | `wdm_types.h` (WDM_TYPE_FLEX, DWDM_SPACING_FLEX) |
| Chirped FBG / dispersion compensation | `fbg_chirped_bandwidth()`, `fbg_dispersion_at_bragg()` |
| Nonlinear WDM transmission | `wdm_nonlinear_penalty()`, `wdm_fwm_penalty()` |
| Coherent modulation formats | `wdm_required_osnr()` (OOK/DPSK/QPSK/16-QAM) |
| Monte Carlo phase-error analysis | `awg_phase_error_crosstalk()` |

**L8 Status: Complete ✓** (5 advanced topics)

## L9: Research Frontiers

| Topic | Status |
|-------|--------|
| Ultra-wideband WDM (S+C+L) | Documented in `wdm_band_wavelength_range()` |
| Quantum WDM key distribution | Conceptually referenced |
| AI-optimized WDM routing | RWA heuristics serve as baselines |

**L9 Status: Partial** (3 frontiers documented)
