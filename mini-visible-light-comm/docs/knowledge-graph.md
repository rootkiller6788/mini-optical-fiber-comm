# Knowledge Graph — Visible Light Communication (VLC)

## L1: Definitions
- [x] Lambertian order m
- [x] Radiant flux (W) vs luminous flux (lm)
- [x] LED transmitter parameters (P_t, Φ_1/2, f_3dB, τ_c)
- [x] Photodetector parameters (R, A_rx, C_j, I_dark, NEP, FOV)
- [x] Channel DC gain H(0) and path loss
- [x] Modulation schemes: OOK, VPPM, PAM, DCO-OFDM, ACO-OFDM, CSK
- [x] SNR definitions: electrical SNR, optical SNR
- [x] BER, EVM, Q-factor
- [x] Optical concentrator gain g(ψ)
- [x] CIE 1931 xy chromaticity coordinates

## L2: Core Concepts
- [x] IM/DD (Intensity Modulation / Direct Detection)
- [x] LOS vs NLOS VLC channel
- [x] LED bandwidth limitation (phosphor decay)
- [x] Hermitian symmetry for real OFDM output
- [x] DCO bias and clipping
- [x] ACO zero-clipping with odd-subcarrier data
- [x] Dimming support (VPPM, PWM)
- [x] Flicker mitigation (line codes: Manchester, 4B6B, 8B10B)
- [x] Spatial multiplexing (MIMO-VLC)
- [x] Color Shift Keying for multi-color VLC

## L3: Mathematical Structures
- [x] Lambertian radiation pattern: R(φ) = [(m+1)/(2π)]·cos^m(φ)
- [x] LOS channel DC gain formula
- [x] Reflection path gain (two-stage Lambertian)
- [x] Ceiling bounce impulse response h(t)
- [x] IFFT/FFT with complex arithmetic
- [x] MIMO channel matrix (column-major storage)
- [x] SVD (power iteration)
- [x] Polynomial LED P-I curve (3rd order)
- [x] Memory polynomial (Volterra series)
- [x] CIE XYZ color space and RGB ↔ xy conversion

## L4: Fundamental Laws / Theorems
- [x] Optical Friis equation (LOS Lambertian)
- [x] Lambert's cosine law
- [x] Beer-Lambert law (underwater attenuation)
- [x] Shot noise theorem: σ² = 2qIB
- [x] Johnson-Nyquist thermal noise: σ² = 4k_BTB/R_L
- [x] Shannon-Hartley (optical IM/DD form)
- [x] MIMO capacity: C = Σ log₂(1 + (ρ/r)·σ_i²)
- [x] APD excess noise: F(M) = k_A·M + (1-k_A)·(2-1/M)
- [x] Photocurrent monotonicity: P₁ ≤ P₂ ⇒ I_ph(P₁) ≤ I_ph(P₂)
- [x] SNR quadratic scaling in received power

## L5: Algorithms / Methods
- [x] OOK modulation/demodulation (threshold detection)
- [x] M-PAM modulation/demodulation (minimum distance)
- [x] VPPM modulation with dimming (IEEE 802.15.7 PHY I)
- [x] PWM-OOK simultaneous dimming + data
- [x] Manchester/4B6B/8B10B encode/decode
- [x] DCO-OFDM full transceiver (modulate + demodulate)
- [x] ACO-OFDM full transceiver (odd-subcarrier mapping)
- [x] Gray-coded square M-QAM mapping (4/16/64-QAM)
- [x] SVD precoding via power iteration
- [x] MMSE equalizer (Gauss-Jordan matrix inversion)
- [x] LED DPD training (stochastic gradient descent)
- [x] PRBS-7 generator (ITU-T O.150)
- [x] Room-scale NLOS gain integration

## L6: Canonical Problems
- [x] OOK VLC link: BER vs SNR (clean AWGN)
- [x] OOK VLC link: BER vs distance (with path loss)
- [x] Complete OOK link simulation with LED nonlinearity
- [x] DCO-OFDM vs ACO-OFDM BER comparison
- [x] VLC link budget analysis (margin calculation)
- [x] Room coverage map (multiple LEDs)
- [x] VLC with LED nonlinearity and predistortion

## L7: Applications
- [x] **LiFi** (Light Fidelity): indoor coverage + rate map
- [x] **Vehicular VLC**: V2V/V2I with ambient light rejection
- [x] **Underwater VLC**: blue-green laser with Beer-Lambert
- [ ] Indoor VLC positioning (triangulation)
- [ ] VLC for aviation cabin networks

## L8: Advanced Topics
- [x] **CSK** (Color Shift Keying) with CIE 1931 xy
- [x] **OSM** (Optical Spatial Modulation)
- [x] **LED DPD** (Digital Predistortion) memory polynomial
- [ ] ADO-OFDM (Asymmetrically clipped DC-biased Optical OFDM)
- [ ] Flip-OFDM (polarity-inverted ACO)
- [ ] PAM-DMT (Pulse Amplitude Modulated Discrete Multitone)
- [ ] Nonlinear Volterra equalization
- [ ] MIMO with water-filling power allocation

## L9: Research Frontiers
- [x] Micro-LED arrays (>10 Gbps VLC)
- [x] Quantum dot LEDs (narrow FWHM, tunable wavelength)
- [ ] 6G RIS-aided VLC (Reconfigurable Intelligent Surfaces)
- [ ] Underwater VLC mesh networks
- [ ] Terahertz VLC bridge (0.1-10 THz)
- [ ] AI/ML-based VLC channel estimation
- [ ] Orbital Angular Momentum (OAM) for VLC
- [ ] Quantum VLC (entangled photon pairs)

