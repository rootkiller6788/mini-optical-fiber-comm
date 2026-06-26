# Course Alignment — mini-photonic-integration

## MIT 6.630 — Electromagnetic Waves
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| Ch.7 | Waveguides and resonators | photonic_waveguide_t, photonic_mode_t |
| Ch.8 | S-parameters and networks | photonic_smatrix_2x2_t, photonic_smatrix_n_t |
| Ch.9 | Coupled mode theory | photonic_coupled_mode.h, photonic_cmt_state_t |
| Ch.10 | Periodic structures (Bragg) | photonic_bragg_grating_t |

## Stanford EE247 — Optical Communications & Photonics
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| Lec 5-7 | Waveguide modes, SOI platform | photonic_design_strip_waveguide() |
| Lec 8-10 | MZI modulators, plasma dispersion | photonic_design_mzi_modulator() |
| Lec 11-13 | Ring resonators, WDM filters | photonic_design_ring_filter() |
| Lec 14-16 | Photodetectors, receivers | photonic_pd_t, photonic_pd_snr() |
| Lec 17-20 | Laser sources (DFB, DBR) | photonic_laser_t, threshold calculation |

## Berkeley EE117 — Electromagnetic Fields and Waves
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| Ch.8 | Plane waves at interfaces | photonic_fresnel_coefficients() |
| Ch.9 | Waveguides (metallic, dielectric) | photonic_waveguide_t, V-parameter |
| Ch.10 | Dielectric slab waveguide | photonic_slab_mode_solve() |

## ETH 227-0455 — Electromagnetic Waves & Optics
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| Optik I | Transfer matrix for thin films | photonic_tmatrix_2x2_t |
| Optik II | Multilayer dielectric mirrors | photonic_tmatrix_spectrum() |
| Integrierte | Integrated optics, BPM | photonic_bpm_2d() |

## TU Munich — Optical Communications
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| Komponenten | AWG design, WDM components | photonic_design_awg() |
| Systeme | Link budget, OSNR, system penalties | photonic_design_link_budget() |
| Kohaerente | Coherent receivers, DP-QPSK | photonic_coherent_rx_t |

## Cambridge — Photonic Systems
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| Part II | PIC design methodology | photonic_pic_t, photonic_component_t |
| Part III | Foundry PDK and process design kit | photonic_component_type_t |

## Caltech — Applied Optics
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| APH 150 | Coupled mode theory | photonic_cmt_propagate() |
| | Supermode analysis | photonic_cmt_supermode_analysis() |
| | PT-symmetric photonics | photonic_cmt_propagate_lossy() |

## Michigan — EECS 411/551 Microwave & Photonics
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| | Directional couplers | photonic_design_directional_coupler() |
| | Multimode interference (MMI) | photonic_design_mmi() |

## Tsinghua — Photonic Integration (清华·光子集成)
| Chapter | Topic | Code Mapping |
|---------|-------|-------------|
| 绪论 | SOI platform overview | photonic_waveguide_t (SOI specific) |
| 波导 | Waveguide theory, EIM, mode solving | photonic_eim_neff() |
| 无源器件 | Passive devices, AWG, couplers | photonic_directional_coupler_t, photonic_awg_t |
| 有源器件 | Active devices, modulators, PDs | photonic_mzi_t, photonic_pd_t, photonic_laser_t |
