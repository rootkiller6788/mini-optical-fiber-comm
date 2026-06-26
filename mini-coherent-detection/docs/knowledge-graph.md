# Knowledge Graph — Mini Coherent Detection

## L1: Definitions

| # | Definition | C Implementation | Location |
|---|-----------|-----------------|----------|
| 1 | Coherent detection (homodyne/intradyne/heterodyne) | `detection_mode_t` enum + `classify_detection()` | `include/coherent_detection.h`, `src/coherent_detection.c` |
| 2 | Complex baseband representation | `complex_double` typedef | `include/coherent_detection.h` |
| 3 | Polarization-diversity Jones vector | `pol_field_t` struct | `include/coherent_detection.h` |
| 4 | Jones matrix (2×2 complex) | `jones_matrix_t` struct + operations | `include/coherent_detection.h`, `src/coherent_detection.c` |
| 5 | Stokes vector | `stokes_vector_t` struct + `jones_to_stokes()` | `include/coherent_detection.h`, `src/coherent_detection.c` |
| 6 | Degree of Polarization (DOP) | `degree_of_polarization()` | `src/coherent_detection.c` |
| 7 | OSNR, SNR, BER, Q-factor, EVM | `signal_quality_t` struct | `include/coherent_detection.h` |
| 8 | Laser phase noise (Wiener process) | `phase_noise_process_t` struct | `include/phase_estimation.h`, `src/phase_estimation.c` |
| 9 | IQ imbalance (gain + phase) | `iq_imbalance_t` struct | `include/iq_imbalance.h`, `src/iq_imbalance.c` |
| 10 | PMD / DGD | `pmd_params_t` struct | `include/polarization_tracking.h` |
| 11 | Frequency offset | `freq_estimate_t` struct | `include/frequency_recovery.h` |
| 12 | Modulation format descriptors | `modulation_format_t` enum, `constellation_t` | `include/coherent_constellation.h` |

## L2: Core Concepts

| # | Concept | Implementation | Location |
|---|---------|---------------|----------|
| 1 | Balanced photodetection | `shot_noise_snr()` computes balanced detector SNR | `src/coherent_detection.c` |
| 2 | Phase diversity (90° hybrid) | IQ channel model in `iq_imbalance_t` | `include/iq_imbalance.h` |
| 3 | Polarization diversity | `pol_field_t`, dual-pol DSP chain | `include/coherent_detection.h` |
| 4 | Image Rejection Ratio | `iq_imbalance_irr()` | `src/iq_imbalance.c` |
| 5 | SOP tracking on Poincaré sphere | `sop_tracker_t` + `sop_tracker_update()` | `include/polarization_tracking.h`, `src/polarization_tracking.c` |
| 6 | CMA blind equalization | `mimo_equalizer_t` + `mimo_equalizer_process()` | `include/polarization_tracking.h`, `src/polarization_tracking.c` |
| 7 | Viterbi-Viterbi phase estimation | `vv_estimator_t` + `vv_estimator_update()` | `include/phase_estimation.h`, `src/phase_estimation.c` |
| 8 | Blind Phase Search | `bps_estimator_t` + `bps_estimate_block()` | `include/phase_estimation.h`, `src/phase_estimation.c` |
| 9 | Decision-Directed PLL | `dd_pll_t` + `dd_pll_update()` | `include/phase_estimation.h`, `src/phase_estimation.c` |
| 10 | FFT-based frequency estimation | `freq_est_fft_t` + `freq_est_fft_run()` | `include/frequency_recovery.h`, `src/frequency_recovery.c` |
| 11 | Gram-Schmidt Orthogonalization | `gso_corrector_t` + `gso_corrector_estimate()` | `include/iq_imbalance.h`, `src/iq_imbalance.c` |
| 12 | Hard & soft demapping | `constellation_decide()`, `constellation_soft_demap()` | `include/coherent_constellation.h`, `src/coherent_constellation.c` |

## L3: Mathematical Structures

| # | Structure | Implementation | Location |
|---|-----------|---------------|----------|
| 1 | Jones calculus (unitary 2×2) | `jones_matrix_t` + multiply/inverse/rotation/retarder | `src/coherent_detection.c` |
| 2 | Stokes calculus (4-vector) | `stokes_vector_t` + Poincaré rotation | `src/coherent_detection.c` |
| 3 | Wiener process (phase noise) | `phase_noise_process_t` | `src/phase_estimation.c` |
| 4 | Complex baseband signal processing | `complex_double` operations | Throughout |
| 5 | Cholesky decomposition (GSO) | Implicit in `gso_corrector_estimate()` | `src/iq_imbalance.c` |
| 6 | FFT (radix-2 Cooley-Tukey) | `fft_radix2()` | `src/frequency_recovery.c` |
| 7 | Autocorrelation estimation | `freq_estimate_lr()`, `freq_estimate_diff_mth()` | `src/frequency_recovery.c` |
| 8 | Max-log LLR approximation | `constellation_soft_demap()` | `src/coherent_constellation.c` |
| 9 | Mutual Information / GMI | `constellation_mutual_information()`, `constellation_gmi()` | `src/coherent_constellation.c` |
| 10 | Box-Muller transform | `box_muller()` | `src/phase_estimation.c` |

## L4: Fundamental Laws

| # | Law/Theorem | Implementation | Location |
|---|------------|---------------|----------|
| 1 | Shot noise limit | `shot_noise_snr()` | `src/coherent_detection.c` |
| 2 | BER for coherent QPSK | `ber_qpsk_coherent()` | `src/coherent_detection.c` |
| 3 | BER for M-QAM (square) | `ber_mqam_coherent()` | `src/coherent_detection.c` |
| 4 | OSNR to SNR conversion | `osnr_to_snr()` | `src/coherent_detection.c` |
| 5 | CRLB for phase estimation | `phase_estimation_crlb()` | `src/phase_estimation.c` |
| 6 | CRLB for frequency estimation | `freq_estimation_crlb()` | `src/frequency_recovery.c` |
| 7 | SNR penalty from IQ imbalance | `iq_imbalance_snr_penalty()` | `src/iq_imbalance.c` |
| 8 | PMD outage probability (Maxwellian) | `pmd_outage_probability()` | `src/polarization_tracking.c` |
| 9 | Shannon limit for M-QAM | `shannon_limit_snr_qam()` | `src/coherent_constellation.c` |
| 10 | VV phase variance formula | `vv_phase_variance()` | `src/phase_estimation.c` |

## L5: Algorithms/Methods

| # | Algorithm | Implementation | Location |
|---|-----------|---------------|----------|
| 1 | Viterbi-Viterbi phase estimation | `vv_estimator_t`, `vv_estimator_update()` | `src/phase_estimation.c` |
| 2 | Blind Phase Search (BPS) | `bps_estimator_t`, `bps_estimate_block()` | `src/phase_estimation.c` |
| 3 | Decision-Directed PLL | `dd_pll_t`, `dd_pll_update()` | `src/phase_estimation.c` |
| 4 | Data-Aided ML estimation | `da_ml_estimator_t`, `da_ml_estimate_phase()` | `src/phase_estimation.c` |
| 5 | GSO IQ correction | `gso_corrector_t`, `gso_corrector_estimate()` | `src/iq_imbalance.c` |
| 6 | LMS adaptive IQ correction | `lms_iq_corrector_t`, `lms_iq_corrector_adapt()` | `src/iq_imbalance.c` |
| 7 | Direct IQ correction | `iq_direct_correct()`, `iq_direct_correct_block()` | `src/iq_imbalance.c` |
| 8 | CMA MIMO equalizer | `mimo_equalizer_t`, `mimo_equalizer_process()` | `src/polarization_tracking.c` |
| 9 | FFT frequency estimation | `freq_est_fft_t`, `freq_est_fft_run()` | `src/frequency_recovery.c` |
| 10 | Differential M-th power freq est | `freq_estimate_diff_mth()` | `src/frequency_recovery.c` |
| 11 | Mengali-Morelli frequency est | `freq_estimate_da_mengali()` | `src/frequency_recovery.c` |
| 12 | Luise-Reggiannini frequency est | `freq_estimate_lr()` | `src/frequency_recovery.c` |
| 13 | End-to-end QAM simulation | `simulate_qam_coherent()` | `src/coherent_constellation.c` |
| 14 | OSNR-based simulation | `simulate_qam_osnr()` | `src/coherent_constellation.c` |
| 15 | Mutual information estimation | `constellation_mutual_information()` | `src/coherent_constellation.c` |
| 16 | GMI estimation | `constellation_gmi()` | `src/coherent_constellation.c` |

## L6: Canonical Problems

| # | Problem | Implementation | Location |
|---|---------|---------------|----------|
| 1 | End-to-end QPSK coherent detection | `example_coherent_qpsk.c` | `examples/` |
| 2 | 16-QAM with phase estimation comparison | `example_16qam_coherent.c` | `examples/` |
| 3 | Complete DSP chain (IQ→CMA→Freq→Phase) | `example_dsp_chain.c` | `examples/` |
| 4 | QPSK symbol decoding | `coherent_qpsk_demod()` | `src/coherent_detection.c` |
| 5 | 16-QAM symbol decoding | `coherent_16qam_demod()` | `src/coherent_detection.c` |
| 6 | Combined frequency + phase recovery | `combined_freq_phase_recovery()` | `src/frequency_recovery.c` |
| 7 | Blind polarization demux | `polarization_demux_blind()` | `src/polarization_tracking.c` |
| 8 | Blind IQ imbalance estimation | `estimate_iq_imbalance_blind()` | `src/iq_imbalance.c` |

## L7: Applications

| # | Application | Status | Location |
|---|------------|--------|----------|
| 1 | 100G DP-QPSK coherent transceivers | **Complete** — simulated in `example_dsp_chain.c` | `examples/` |
| 2 | 400G DP-16QAM systems | **Complete** — BER sweeps in `example_16qam_coherent.c` | `examples/` |
| 3 | Submarine cable systems (OSNR-based) | **Partial** — `simulate_qam_osnr()` supports OSNR analysis | `src/coherent_constellation.c` |
| 4 | Data center interconnect (400ZR) | Documented — 16-QAM at 60 GBaud | `docs/` |

## L8: Advanced Topics

| # | Topic | Status | Location |
|---|-------|--------|----------|
| 1 | Probabilistic constellation shaping | **Documented** — GMI framework supports PAS analysis | `src/coherent_constellation.c` |
| 2 | Nonlinear fiber compensation (DBP) | **Documented** — architecture supports nonlinear phase rotation | `docs/course-tree.md` |
| 3 | Pilot-aided DSP | **Complete** — `da_ml_estimator_t`, `freq_estimate_da_mengali()` | `src/phase_estimation.c`, `src/frequency_recovery.c` |
| 4 | Stokes-space modulation | **Documented** — Stokes vector operations in place | `src/coherent_detection.c` |

## L9: Research Frontiers

| # | Topic | Status | Location |
|---|-------|--------|----------|
| 1 | Quantum-enhanced coherent detection | **Documented** — shot noise limit sets quantum bound | `docs/course-tree.md` |
| 2 | Kramers-Kronig coherent receivers | **Documented** — single-photodiode coherent detection | `docs/course-tree.md` |
| 3 | Space division multiplexing (SDM) | **Documented** — MIMO framework extensible to multi-core | `docs/course-tree.md` |
