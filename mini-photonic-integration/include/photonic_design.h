/**
 * @file photonic_design.h
 * @brief Design algorithms and synthesis for photonic integrated circuits (L5, L6)
 *
 * Provides design algorithms for building blocks: directional couplers,
 * MZI switches, ring filters, AWG routers, and edge couplers.
 *
 * Reference: "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 *            "Diode Lasers and Photonic Integrated Circuits" - Coldren & Corzine (2012)
 *
 * Course Alignment: Stanford EE247, MIT 6.630, ETH 227-0455, TU Munich
 */

#ifndef PHOTONIC_DESIGN_H
#define PHOTONIC_DESIGN_H

#include <stdint.h>
#include <math.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_coupled_mode.h"
#include "photonic_transfer.h"

/* ==========================================================================
 * L5: Strip Waveguide Design (Single-Mode Condition)
 * ========================================================================== */

/**
 * @brief Design single-mode strip waveguide for SOI.
 * Single-mode condition (SOI 220nm): width < 0.5*lambda/sqrt(n_core^2 - n_clad^2)
 * For 1550nm SOI: width < ~500nm for single-mode TE0.
 */
photonic_waveguide_t photonic_design_strip_waveguide(
    double target_wavelength, int single_mode,
    double n_core, double n_clad, double height);

/* ==========================================================================
 * L5: Directional Coupler Design
 * ========================================================================== */

/**
 * @brief Design directional coupler for target power splitting ratio eta (0..1).
 * L = arcsin(sqrt(eta))/kappa(gap). Coupling coefficient decays exponentially with gap.
 */
photonic_directional_coupler_t photonic_design_directional_coupler(
    double target_ratio, photonic_waveguide_t *wg_template,
    double gap, double lambda);

/** Design 3dB (50:50) splitter: eta=0.5, L=pi/(4*kappa)=L_c/2 */
photonic_directional_coupler_t photonic_design_3db_coupler(
    photonic_waveguide_t *wg_template, double gap, double lambda);

/* ==========================================================================
 * L5: MMI Design
 * ========================================================================== */

/**
 * @brief Design NxM MMI splitter/combiner.
 * Self-imaging length: L_MMI = M/N * n_core*W_MMI^2/lambda
 */
photonic_mmi_t photonic_design_mmi(int n_inputs, int n_outputs,
                                    double lambda, double core_index,
                                    double clad_index, double wg_width);

/* ==========================================================================
 * L5: MZI Modulator Design
 * ========================================================================== */

/**
 * @brief Design MZI modulator for target Vpi and bandwidth.
 * Uses plasma dispersion (Soref-Bennett 1987) for Si carrier-depletion modulators.
 * Vpi*L = lambda*g/(n^2*Delta_n_eff). BW: f_3dB = 1/(2*pi*R*C)
 */
photonic_mzi_t photonic_design_mzi_modulator(
    double target_vpi_L, double target_bw_ghz,
    double lambda, photonic_waveguide_t *wg_template);

/* ==========================================================================
 * L5: Ring Resonator Filter Design
 * ========================================================================== */

/**
 * @brief Design add-drop ring resonator filter.
 * R = lambda^2/(2*pi*n_g*FSR). Critical coupling: kappa^2 = 1 - a^2
 * Q = pi*n_g*L_rt*sqrt(a*t)/(lambda*(1-a*t))
 */
photonic_ring_resonator_t photonic_design_ring_filter(
    double target_fsr_hz, double target_q, double target_extinction_db,
    double lambda, photonic_waveguide_t *wg_template);

/* ==========================================================================
 * L5: Bragg Grating Filter Design
 * ========================================================================== */

/**
 * @brief Design Bragg grating: Lambda = lambda_B/(2*n_eff).
 * N = atanh(sqrt(R))/(kappa*Lambda). kappa = pi*Delta_n*eta/lambda_B
 */
photonic_bragg_grating_t photonic_design_bragg_grating(
    double lambda_B, double target_R, double n_eff,
    double index_modulation, double eta_overlap);

/* ==========================================================================
 * L5: AWG Router Design
 * ========================================================================== */

/**
 * @brief Design AWG for WDM.
 * Delta_L = m*lambda_c/n_c. FSR = lambda_c*n_c/(m*n_g).
 * Delta_lambda = n_s*d_a*d_o/(m*f_R*n_g). N >= 2*m*(lambda_max-lambda_min)/lambda_c
 */
photonic_awg_t photonic_design_awg(
    uint32_t n_channels, double channel_spacing_nm, double center_wl_nm,
    double n_slab, double n_array, double n_g);

/* ==========================================================================
 * L6: Edge Coupler Design (Fiber-to-Chip)
 * ========================================================================== */

/**
 * @brief Design inverse taper edge coupler.
 * Adiabaticity: taper angle < (lambda/2W)*(n1-n2)/n1
 * Tip width ~180nm for SOI 220nm.
 */
int photonic_design_edge_coupler(double wg_width, double tip_width,
                                  double n_core, double n_clad,
                                  double lambda, double target_loss_db,
                                  double *taper_length);

/* ==========================================================================
 * L5: Y-Junction Design
 * ========================================================================== */

/**
 * @brief Design symmetric Y-junction (broadband splitter).
 * Uses raised-cosine or Euler S-bend. Excess loss <0.2dB achievable.
 */
double photonic_design_y_junction(photonic_waveguide_t *wg_template,
                                   double lambda, double min_bend_radius,
                                   double *s_bend_length);

/* ==========================================================================
 * L6: Optical Link Budget Design
 * ========================================================================== */

/**
 * @brief Complete optical link budget for PIC transceiver.
 * P_rx = P_tx - IL_mod - IL_mux - IL_wg - IL_demux - IL_rx + G_rx
 * Includes extinction ratio penalty, crosstalk, dispersion.
 */
int photonic_design_link_budget(double p_tx_dbm,
                                 double *component_losses, int n_components,
                                 double extinction_db, double crosstalk_db,
                                 double sensitivity_dbm, double *margin_db);

/* ==========================================================================
 * L5: S-Bend / Waveguide Bend Design
 * ========================================================================== */

/**
 * @brief Design Euler spiral waveguide bend.
 * Curvature varies linearly with path length: k(s)=s/(R*L)
 * Minimizes transition loss. alpha_bend = C1*exp(-C2*R) dB/90deg
 */
double photonic_design_euler_bend(photonic_waveguide_t *wg_template,
                                   double lambda, double angle_deg,
                                   double bend_radius_min, double *bend_length);

#endif /* PHOTONIC_DESIGN_H */
