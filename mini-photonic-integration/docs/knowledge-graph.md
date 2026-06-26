# Knowledge Graph — mini-photonic-integration

## L1: Definitions
- Waveguide types: strip, ridge, slot, diffused, buried, photonic crystal
- Optical mode: n_eff, n_g, beta, confinement factor Gamma, A_eff, loss
- Directional coupler: coupling coefficient kappa, coupling length L_c
- MMI: self-imaging principle, general interference length
- MZI modulator: Vpi*L, extinction ratio, electro-optic bandwidth
- Ring resonator: FSR, Q-factor, finesse, critical coupling
- Photodetector: responsivity, quantum efficiency, dark current, NEP, D*
- Laser: threshold current, slope efficiency, SMSR, linewidth, RIN
- AWG: channel spacing, FSR, grating order, Rowland circle, Delta_L
- Grating coupler: Bragg condition for vertical coupling, fill factor
- Thermo-optic shifter: P_pi, response time, thermal crosstalk
- VOA: attenuation range, PDL
- PIC netlist: component types, hierarchical connectivity
- Physical constants: c0, h, q, kB, epsilon0, mu0
- Sellmeier equation: SiO2, Si, SiN, InP, LiNbO3 material parameters

## L2: Core Concepts
- V-parameter and single-mode condition (V < pi/2 slab, V < 2.405 fiber)
- Numerical aperture NA = sqrt(n_core^2 - n_clad^2)
- Total internal reflection, critical angle
- Group velocity v_g = c0/n_g, group delay
- Chromatic dispersion: GVD beta2, dispersion parameter D
- Beer-Lambert attenuation law
- Optical link budget (Friis formula for optics)
- dBm/Watts conversion
- Effective index concept
- Evanescent field coupling
- Plasma dispersion effect (Soref-Bennett)
- Thermo-optic effect

## L3: Mathematical Structures
- Jones vectors and Stokes parameters
- 2x2 S-matrix (scattering parameters)
- Redheffer star product (S-matrix cascade)
- Thin-film transfer matrix (characteristic matrix)
- Fresnel reflection/transmission coefficients (TE and TM)
- Bragg grating transfer matrix
- Kramers-Kronig integral relations
- N-port S-matrix (unitarity, reciprocity)
- Coupled mode equations (ODE system)
- Supermode analysis (even/odd eigenstates)
- Eigenmode expansion (EME) overlap matrices
- Modal decomposition via overlap integrals
- Discrete sine transform for waveguide arrays
- Chromatic dispersion via numerical differentiation

## L4: Fundamental Laws
- Snell's law and total internal reflection
- Fresnel equations for planar dielectric interfaces
- Coupled mode equations (Haus, 1984)
- Bragg condition: lambda_B = 2 * n_eff * Lambda
- Kramers-Kronig causality relations
- S-matrix unitarity (energy conservation for lossless networks)
- Power conservation in coupled mode theory
- Schawlow-Townes-Henry laser linewidth
- Ring resonator resonance condition: m*lambda = n_eff*L_rt
- AWG grating equation: n_c*Delta_L = m*lambda
- Self-imaging principle in MMIs
- Brewster angle (zero TM reflection)

## L5: Algorithms/Methods
- Effective Index Method (EIM) — 2D → 2x 1D slab solves
- Finite Difference Mode Solver (1D: tridiagonal, 2D: pentadiagonal)
- Beam Propagation Method (BPM) — Crank-Nicolson with Thomas algorithm
- Transfer Matrix Method (TMM) for multilayer stacks
- S-matrix cascade (Redheffer star product)
- Coupling coefficient from overlap integral (Gaussian mode approx)
- Coupling coefficient from supermode splitting (exact)
- N-waveguide array propagation via DST diagonalization
- Contra-directional CMT analytic solution
- PT-symmetric CMT with complex eigenvalues
- Bragg grating spectral response (analytic + TMM)
- Monte Carlo yield analysis
- Bayesian yield estimation (beta-binomial conjugate)
- Chromatic dispersion via finite difference
- Optical link budget with penalties (ER, crosstalk, dispersion)

## L6: Canonical Problems
- Single-mode waveguide design (SOI strip)
- Directional coupler design for target splitting ratio
- 3dB coupler design
- MMI splitter/combiner design (2x2, 1xN)
- MZI modulator design (Vpi, BW optimization)
- Ring resonator filter design (FSR, Q, extinction)
- Bragg grating filter design (lambda_B, R)
- AWG demultiplexer design (N channels, channel spacing)
- Edge coupler design (inverse taper, adiabatic condition)
- Y-junction power splitter
- Euler S-bend with minimum radiation loss
- Optical link budget for PIC transceiver

## L7: Applications
- 100G CWDM4 transceiver PIC (4-lane, 25G/lane, 2km SMF)
- Coherent DP-QPSK receiver (shot-noise limited SNR, BER)
- Optical Phased Array (OPA) for LiDAR beam steering
- WDM system crosstalk penalty analysis
- OSNR requirement for QPSK/16-QAM/64-QAM

## L8: Advanced Topics
- Bayesian yield estimation with fabrication priors
- PT-symmetric coupled mode theory (non-Hermitian photonics)
- Monte Carlo yield analysis with Gaussian variations
- Contra-directional coupling for DFB lasers
- Apodized Bragg gratings (Gaussian profile)

## L9: Research Frontiers (Documented Only)
- Programmable photonic circuits (mesh of MZIs for matrix multiplication)
- Quantum photonic integration (heralded single-photon sources, linear optics)
- Neuromorphic photonics (spiking photonic neurons, WDM weighting)
- Heterogeneous III-V/Si integration (laser + Si photonics)
- Inverse design / adjoint optimization for nanophotonic structures
- Lithium niobate on insulator (LNOI) electro-optic modulators
