# Knowledge Graph — mini-optical-network

## L1: Definitions (Complete)
- OSNR (Optical Signal-to-Noise Ratio)
- BER (Bit Error Rate)
- Q-factor
- DWDM frequency grid (ITU-T G.694.1)
- Optical bands (O, E, S, C, L, U)
- Network topology types (ring, mesh, star, tree)
- Protection types (1+1, 1:1, UPSR, BLSR)
- SRLG (Shared Risk Link Group)
- Lightpath / Optical Channel (OCh)
- ODUk hierarchy (ODU0-ODU4, ODUFlex)
- PON standards (GPON, EPON, XG-PON, NG-PON2)
- Fiber types (G.652-G.657)
- Modulation formats (OOK, DPSK, QPSK, QAM)
- FEC types (RS, LDPC, SD-FEC)
- EDFA / Raman amplifier parameters
- ROADM / OADM / OXC node types
- Wavelength switching technologies

## L2: Core Concepts (Complete)
- Wavelength Division Multiplexing
- Optical amplification (EDFA, Raman, hybrid)
- Network survivability and protection
- Routing and Wavelength Assignment (RWA)
- Wavelength continuity constraint
- Optical power budget
- Dispersion management
- Nonlinearity management
- Power equalization across WDM channels
- ASE noise accumulation
- Network topology classification
- Graph connectivity (2-connected, components)
- Automatic Protection Switching (APS)

## L3: Mathematical Structures (Complete)
- OSNR formula: OSNR = P_sig / (N_ASE · B_ref)
- Q-factor to BER: BER = 0.5·erfc(Q/√2)
- Link budget: P_rx = P_tx - αL - IL - margin
- ASE noise: P_ASE = 2·n_sp·h·ν·(G-1)·Δν
- Raman gain: G_R = exp(g_R·P·L_eff/A_eff)
- Nonlinear phase shift: φ_NL = γ·P·L_eff
- FWM efficiency: η = α²/(α²+Δβ²)
- Erlang-B formula: B(N,A) = (A^N/N!)/∑A^k/k!
- SPM spectral broadening
- Effective length: L_eff = (1-e^{-αL})/α
- Dispersion penalty
- PMD penalty
- Shannon capacity for optical channel

## L4: Fundamental Laws (Complete)
- Shannon-Hartley theorem for optical channels
- Friis-like link budget for fiber
- Nonlinear signal-noise interaction laws (verified)
- OSNR accumulation law (10·log₁₀(N) penalty)
- Wavelength continuity constraint (graph coloring)
- Rayleigh scattering limit (~0.16 dB/km at 1550 nm)

## L5: Algorithms/Methods (Complete)
- Dijkstra's shortest path (array O(N²) + heap O((N+L)logN))
- Floyd-Warshall all-pairs shortest paths O(N³)
- Yen's K-Shortest Paths algorithm
- First-Fit wavelength assignment
- Random wavelength assignment
- Most-Used wavelength assignment
- Least-Used wavelength assignment
- Tarjan's articulation point detection
- BFS for connected components
- Erlang-B blocking probability
- DBA fixed allocation
- DBA status reporting

## L6: Canonical Problems (Complete)
- DWDM C-band grid design (96 channels @ 50 GHz)
- Ring topology detection and protection (UPSR/BLSR)
- GPON power budget analysis (Class B+/C+)
- OSNR-limited maximum reach computation
- SRLG-disjoint protection path computation
- Network 2-connectivity verification
- WDM channel plan with nonlinear constraints

## L7: Applications (Complete)
- GPON access network (ITU-T G.984)
- XG-PON 10G access
- ITU-T G.694.1 C-band DWDM deployment
- OTN ODUk hierarchy (G.709)
- 5G fronthaul optical transport
- Metro ring network design

## L8: Advanced Topics (Partial)
- Flex-grid / Elastic Optical Networks (EON)
- Space Division Multiplexing (SDM)
- Multilayer protection (optical + IP/MPLS)
- Nonlinear impairment-aware routing
- Hybrid EDFA+Raman amplification
- Coherent detection with advanced modulation

## L9: Research Frontiers (Partial - documented)
- AI/ML for optical network optimization
- Quantum key distribution over optical networks
- 6G optical-wireless convergence
- Hollow-core fiber (low latency)
- Intelligent ROADM with ML-based control plane
