# Knowledge Graph: mini-optical-source-detector

## L1: Definitions (Complete)
- osd_source_type_t: LED/LD types (SLED, ELED, SLD, FP, DFB, DBR, VCSEL, ECL, QDOT, QCL, RSOA, Mode-locked)
- osd_detector_type_t: Detector types (PIN-Si/Ge/InGaAs, APD-Si/Ge/InGaAs/SAGCM, MSM, Waveguide)
- osd_material_t: Semiconductor materials (GaAs, AlGaAs, InP, InGaAs, InGaAsP, GaInNAs, GaN, InGaN, Si, Ge)
- osd_modulation_format_t: Modulation (OOK-NRZ/RZ, PAM4/8, QPSK, DP-QPSK, 16QAM, 64QAM, DMT)
- osd_laser_diode_t: 40-field laser physics struct
- osd_led_t: 15-field LED parameters struct
- osd_pin_detector_t: 22-field PIN photodiode struct
- osd_apd_t: 30-field APD struct
- osd_noise_model_t: 24-field receiver noise model
- osd_link_budget_t: 30-field link power budget
- osd_modulation_t: 21-field eye diagram struct
- osd_transceiver_t: 25-field transceiver configuration
- Responsivity R = eta*q*lambda/(h*c)
- Quantum efficiency eta = I_ph/(q*P_opt/(h*nu))
- NEP, D*, SNR, BER, Q-factor definitions
- Extinction ratio ER = P1/P0

## L2: Core Concepts (Complete)
- Stimulated emission (Einstein B coefficient)
- Spontaneous emission (Einstein A coefficient)
- Population inversion (Bernard-Duraffourg condition)
- Laser threshold condition: Gamma*g_th = alpha_i + alpha_m
- Photoelectric effect in semiconductor photodiodes
- Avalanche multiplication (impact ionization)
- Shot noise from Poisson statistics
- Thermal (Johnson-Nyquist) noise
- Optical modulation and direct detection
- Fiber attenuation and dispersion
- Carrier lifetime and recombination mechanisms

## L3: Mathematical Structures (Complete)
- Single-mode laser rate equations
- Carrier density rate equation: dN/dt
- Photon density rate equation: dNp/dt
- Logarithmic gain model: g(N) = g0*ln(N/N_tr)
- Linear gain model: g(N) = g0*(N-N_tr)
- Gain compression: g_eff = g/(1+epsilon*Np)
- Miller APD gain formula: M = 1/[1-(V/V_br)^n]
- McIntyre excess noise: F(M) = k*M+(1-k)*(2-1/M)
- Fiber dispersion parameter beta2, D
- Nonlinear coefficient gamma
- GN model for nonlinear interference
- Kramers-Kronig relations

## L4: Fundamental Laws (Complete)
- Planck-Einstein relation: E = h*c/lambda
- Laser threshold condition
- Schawlow-Townes linewidth (modified): delta_nu ~ (1+alpha_H^2)/P_out
- Henry linewidth enhancement factor alpha_H
- APD excess noise factor (McIntyre 1966)
- Einstein A and B coefficients
- Responsivity formula: R = eta*q*lambda/(h*c)
- Johnson-Nyquist thermal noise: sigma^2 = 4kT*BW/R
- Shot noise: sigma^2 = 2q*I*BW
- Stefan-Boltzmann law
- Wien displacement law

## L5: Algorithms/Methods (Complete)
- L-I curve computation
- Threshold current calculation
- Slope efficiency computation
- RIN modeling with resonance
- Relaxation oscillation frequency
- Modulation transfer function
- Turn-on delay calculation
- K-factor and maximum modulation bandwidth
- APD optimal gain search (iterative)
- PIN receiver sensitivity calculation
- APD receiver sensitivity calculation
- APC loop: PI control feedback
- TEC temperature control
- TIA gain and bandwidth design
- CDR loop bandwidth selection
- Laser driver bias-tee design
- Moving average and EMA filters
- Early-late gate timing recovery
- Gardner timing error detector
- AGC loop update
- DFE/FFE tap update (LMS)
- Runge-Kutta (RK4) rate equation integration
- Optical spectrum analyzer OSNR measurement
- OTDR distance and attenuation extraction
- Laser threshold extraction from L-I data

## L6: Canonical Problems (Complete)
- Laser characterization (L-I-V curves)
- Optical link power budget
- Rise-time budget analysis
- Dispersion penalty calculation
- Extinction ratio power penalty
- ISI power penalty from eye closure
- BER vs Q-factor analysis
- Eye diagram metrics (height, width, jitter)
- Optimal decision threshold for OOK
- Receiver sensitivity at BER target
- WDM channel planning
- DWDM frequency/wavelength assignment
- Fiber nonlinearity penalty (GN model)
- Modal noise penalty
- RIN power penalty
- PMD outage probability
- Fiber fuse propagation
- OTDR dynamic range

## L7: Applications (Partial+)
- IEEE 802.3 10GBASE-LR sensitivity
- IEEE 802.3 25GBASE-LR sensitivity
- IEEE 802.3 400GBASE-DR4/FR4/LR8
- 400GAUI-8 and 100GAUI-1 lane rates
- SFF-8472 DDM/DOM monitoring
- GPON/XGS-PON/25G-PON/NG-PON2
- EPON MPCP protocol
- CPRI/eCPRI fronthaul
- SFP+/QSFP28/QSFP-DD/OSFP/CFP2 form factors
- DWDM ITU-T G.694.1 grid
- ROADM and CDC-ROADM
- OpenROADM modulation format selection
- Data center SR/DR/FR/LR distances
- Fiber-to-the-home split ratio
- Laser safety IEC 60825-1
- Blue light hazard IEC 62471
- RS-FEC coding gain

## L8: Advanced Topics (Partial+)
- Coherent receiver shot-noise limit
- DP-QPSK OSNR requirement
- Kramers-Kronig receiver for direct detection
- Probabilistic constellation shaping (PCS)
- Geometric constellation shaping
- OFC FEC threshold
- OIF 400ZR implementation agreement
- Nonlinear Shannon limit
- EDFA Giles model and ASE
- Raman amplifier gain
- SOA gain saturation
- Nyquist-WDM subcarrier spacing
- Super-channel bandwidth
- Digital subcarrier multiplexing
- CD compensation FIR length
- MIMO equalization for SDM
- Few-mode fiber DMGD
- Hollow-core fiber latency
- Co-packaged optics (CPO)
- Silicon photonics modulator V_pi*L
- Micro-ring resonator Q factor

## L9: Research Frontiers (Partial - documented)
- Quantum dot laser linewidth
- Quantum key distribution (BB84)
- Visible light communication (VLC)
- Thin-film lithium niobate (TFLN) modulators
- Plasmonic modulators
- Integrated photonic tensor cores
- Space-division multiplexing capacity
- Neural network nonlinearity compensation
