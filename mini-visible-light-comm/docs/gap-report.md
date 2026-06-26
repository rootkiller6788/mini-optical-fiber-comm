# Gap Report — Visible Light Communication (VLC)

## Missing Knowledge Points

### Priority 1 (High — Should be added)

1. **Indoor VLC Positioning** (L7)
   - Triangulation using RSS from multiple LEDs
   - Angle of Arrival (AoA) estimation
   - Fingerprinting with machine learning
   - References: Kuo et al., "Luxapose: Indoor Positioning with VLC", ACM MobiCom 2014

2. **Advanced OFDM Variants** (L8)
   - ADO-OFDM: combines DCO and ACO layers for spectral efficiency
   - Flip-OFDM: polarity-inverted copies for zero-clipping
   - PAM-DMT: PAM on imaginary part of subcarriers
   - Reference: Dissanayake & Armstrong, JLT 2013

3. **Nonlinear LED Compensation** (L8)
   - Full Volterra series equalizer (beyond memory polynomial)
   - Look-up table (LUT) predistortion
   - Adaptive LMS/RLS-based DPD
   - Reference: Neokosmidis et al., JLT 2009

### Priority 2 (Medium — Nice to have)

4. **MIMO Water-Filling** (L8)
   - Optimal power allocation across spatial streams
   - Adaptive modulation per stream based on singular values

5. **VLC MAC Layer** (L7)
   - CSMA/CA for multi-user VLC
   - Handover between VLC cells
   - IEEE 802.15.7 MAC specification

6. **Camera-based VLC (OCC)** (L7)
   - Rolling shutter effect exploitation
   - Image sensor communication
   - Reference: Danakis et al., IEEE GLOBECOM 2012

### Priority 3 (Low — Research)

7. **6G RIS-aided VLC** (L9)
   - Reconfigurable intelligent surfaces for NLOS VLC
   - Phase optimization algorithms
   - Reference: Aboagye et al., IEEE COMST 2023

8. **OAM-VLC** (L9)
   - Orbital angular momentum multiplexing
   - Laguerre-Gaussian beam generation
   - Spatial light modulators

9. **AI/ML Channel Estimation** (L9)
   - Deep learning for VLC channel estimation
   - Reinforcement learning for adaptive modulation
   - Neural network-based LED nonlinearity compensation

## Implementation Roadmap

1. Add ADO-OFDM and Flip-OFDM → L8 becomes Complete
2. Add indoor VLC positioning example → L7 applications: 4
3. Add Volterra equalizer → L8 advanced algorithms: 3/5
4. Document remaining L9 topics in detail

