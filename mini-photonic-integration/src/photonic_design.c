/**
 * @file photonic_design.c
 * @brief Design algorithms and synthesis for PIC building blocks (L5, L6)
 *
 * Implements design procedures for: SOI strip waveguides,
 * directional couplers, MMIs, MZI modulators, ring resonator filters,
 * Bragg gratings, AWG routers, edge couplers, Y-junctions,
 * Euler S-bends, and optical link budgets.
 *
 * Each function translates target performance metrics into
 * physical dimensions and device parameters.
 *
 * Reference: "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 *            "Diode Lasers and Photonic Integrated Circuits" - Coldren & Corzine (2012)
 *            "Integrated Photonics: Fundamentals" - Lifante (2003)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "photonic_defs.h"
#include "photonic_coupled_mode.h"
#include "photonic_design.h"

/* ==========================================================================
 * Strip Waveguide Design
 * ========================================================================== */

photonic_waveguide_t photonic_design_strip_waveguide(
    double target_wavelength, int single_mode,
    double n_core, double n_clad, double height) {
    photonic_waveguide_t wg;
    memset(&wg, 0, sizeof(wg));
    wg.type = PHOTONIC_WG_STRIP;
    wg.height = height;
    wg.core_index = n_core;
    wg.clad_index = n_clad;
    wg.box_index = n_clad;
    wg.substrate_index = n_core;
    wg.length = 0.0;
    wg.bend_radius = INFINITY;
    wg.sidewall_angle_deg = 85.0;
    wg.sidewall_rms_nm = 3.0;
    if (single_mode) {
        /* Single-mode condition for SOI strip:
         * width < 0.5*lambda/sqrt(n_core^2 - n_clad^2) */
        double na = sqrt(n_core*n_core - n_clad*n_clad);
        double max_width = 0.5 * target_wavelength / na;
        wg.width = max_width * 0.85;
    } else {
        wg.width = 450e-9;
    }
    double k0 = 2.0 * PHOTONIC_PI / target_wavelength;
    double V = k0 * wg.width / 2.0 * sqrt(n_core*n_core - n_clad*n_clad);
    wg.n_modes = (V < PHOTONIC_PI / 2.0) ? 1 : (int)(2.0 * V / PHOTONIC_PI);
    /* Estimate effective index using Marcatili's method (approximate) */
    double b = (V < 2.4) ? 0.5 * (1.0 - cos(PHOTONIC_PI*V/2.4)) : 0.9;
    double n_eff_sq = n_clad*n_clad + b * (n_core*n_core - n_clad*n_clad);
    double n_eff = sqrt(n_eff_sq);
    wg.te_mode.n_eff = n_eff;
    wg.te_mode.beta = photonic_beta_from_neff(n_eff, target_wavelength);
    wg.te_mode.confinement = (n_eff - n_clad) / (n_core - n_clad) * 0.9;
    wg.te_mode.loss_db_cm = 2.5;
    wg.te_mode.pol = PHOTONIC_POL_TE;
    double n2 = n_clad + b * (n_core*n_core - n_clad*n_clad) * 0.3;
    wg.tm_mode.n_eff = sqrt(n2);
    wg.tm_mode.beta = photonic_beta_from_neff(wg.tm_mode.n_eff, target_wavelength);
    wg.tm_mode.confinement = 0.5;
    wg.tm_mode.loss_db_cm = 4.0;
    wg.tm_mode.pol = PHOTONIC_POL_TM;
    return wg;
}

/* ==========================================================================
 * Directional Coupler Design
 * ========================================================================== */

photonic_directional_coupler_t photonic_design_directional_coupler(
    double target_ratio, photonic_waveguide_t *wg_template,
    double gap, double lambda) {
    photonic_directional_coupler_t dc;
    memset(&dc, 0, sizeof(dc));
    if (!wg_template) return dc;
    dc.gap = gap;
    dc.wg1 = wg_template;
    dc.wg2 = wg_template;
    double n_core = wg_template->core_index;
    double n_clad = wg_template->clad_index;
    double n_eff = wg_template->te_mode.n_eff;
    double w = wg_template->width;
    dc.kappa = photonic_cmt_coupling_coefficient(gap, n_core, n_clad, n_eff, w, lambda);
    if (dc.kappa < 1e-15) {
        dc.L_c = INFINITY;
        dc.coupling_length = INFINITY;
        return dc;
    }
    dc.L_c = PHOTONIC_PI / (2.0 * dc.kappa);
    if (target_ratio < 0.0) target_ratio = 0.0;
    if (target_ratio > 1.0) target_ratio = 1.0;
    dc.coupling_length = asin(sqrt(target_ratio)) / dc.kappa;
    double n_even, n_odd, kappa_check;
    photonic_cmt_supermode_analysis(wg_template, gap, lambda, &n_even, &n_odd, &kappa_check);
    dc.n_even = n_even;
    dc.n_odd = n_odd;
    dc.excess_loss_db = 0.2;
    dc.directivity_db = 20.0;
    dc.pol = PHOTONIC_POL_TE;
    return dc;
}

photonic_directional_coupler_t photonic_design_3db_coupler(
    photonic_waveguide_t *wg_template, double gap, double lambda) {
    return photonic_design_directional_coupler(0.5, wg_template, gap, lambda);
}

/* ==========================================================================
 * MMI Design
 * ========================================================================== */

photonic_mmi_t photonic_design_mmi(int n_inputs, int n_outputs,
                                    double lambda, double core_index,
                                    double clad_index, double wg_width) {
    photonic_mmi_t mmi;
    memset(&mmi, 0, sizeof(mmi));
    mmi.n_inputs = n_inputs;
    mmi.n_outputs = n_outputs;
    if (n_inputs < 1 || n_outputs < 1) return mmi;
    mmi.wg_width = wg_width;
    mmi.core_index = core_index;
    /* MMI width must support many modes: choose W = 2*N*wg_width */
    mmi.width = (n_inputs > n_outputs ? n_inputs : n_outputs) * 2.5 * wg_width;
    double max_dim = (n_inputs > n_outputs) ? n_inputs : n_outputs;
    mmi.length = (max_dim) * core_index * mmi.width * mmi.width / (n_inputs * lambda);
    mmi.excess_loss_db = 0.3;
    mmi.imbalance_db = 0.5;
    mmi.phase_error_deg = 2.0;
    return mmi;
}

/* ==========================================================================
 * MZI Modulator Design
 * ========================================================================== */

photonic_mzi_t photonic_design_mzi_modulator(
    double target_vpi_L, double target_bw_ghz,
    double lambda, photonic_waveguide_t *wg_template) {
    photonic_mzi_t mzi;
    memset(&mzi, 0, sizeof(mzi));
    if (!wg_template) return mzi;
    mzi.wg_arm1 = wg_template;
    mzi.wg_arm2 = wg_template;
    /* Vpi*L product determines arm length for given voltage swing
     * Assume Vswing = 2.0V (typical CMOS driver)
     * L_arm = Vpi*L / Vswing */
    double v_swing = 2.0;
    mzi.arm_length = target_vpi_L * 0.01 / v_swing;
    if (mzi.arm_length < 100e-6) mzi.arm_length = 100e-6;
    if (mzi.arm_length > 1e-2) mzi.arm_length = 1e-2;
    mzi.vpi_L = target_vpi_L;
    mzi.arm_delta_L = 0.0;
    /* Bandwidth estimation: f_3dB ~ 1/(2*pi*R*C)
     * C ~ C_junction * L_arm, R ~ 50 Ohm
     * C_junction ~ 0.3 fF/um for typical Si depletion modulator */
    double c_per_m = 0.3e-15 / 1e-6;
    double R = 50.0;
    double C = c_per_m * mzi.arm_length;
    mzi.bandwidth_ghz = 0.35 / (R * C) * 1e-9;
    if (target_bw_ghz > 0.0 && mzi.bandwidth_ghz > target_bw_ghz) {
        mzi.bandwidth_ghz = target_bw_ghz;
    }
    mzi.insertion_loss_db = 3.0;
    mzi.extinction_ratio_db = 20.0;
    mzi.phase_error_deg = 5.0;
    mzi.electrode_gap_m = 1.5e-6;
    mzi.r_coeff_pm_V = 15.0;
    double delta_n_eff = lambda * mzi.electrode_gap_m / (PHOTONIC_PI * pow(wg_template->core_index, 3) * v_swing * mzi.arm_length);
    mzi.fsk_modulation_ghz = PHOTONIC_C0 / (wg_template->te_mode.n_g * mzi.arm_length) * 1e-9;
    return mzi;
}

/* ==========================================================================
 * Ring Resonator Filter Design
 * ========================================================================== */

photonic_ring_resonator_t photonic_design_ring_filter(
    double target_fsr_hz, double target_q, double target_extinction_db,
    double lambda, photonic_waveguide_t *wg_template) {
    photonic_ring_resonator_t ring;
    memset(&ring, 0, sizeof(ring));
    if (!wg_template || target_fsr_hz <= 0.0) return ring;
    ring.ring_wg = wg_template;
    ring.bus_wg = wg_template;
    double n_g = wg_template->te_mode.n_g;
    /* R = c0/(2*pi*n_g*FSR)  [FSR in Hz]
     * L_rt = c0/(n_g*FSR_freq), R = L_rt/(2*pi) */
    ring.radius = PHOTONIC_C0 / (2.0 * PHOTONIC_PI * n_g * target_fsr_hz);
    ring.fsr_hz = target_fsr_hz;
    ring.fsr_nm = target_fsr_hz * lambda * lambda / PHOTONIC_C0 * 1e9;
    ring.group_index = n_g;
    /* Quality factor determines coupling condition
     * Q = pi*n_g*L_rt*sqrt(a*t)/(lambda*(1-a*t))
     * For critical coupling (maximum extinction): t = a */
    double L_rt = 2.0 * PHOTONIC_PI * ring.radius;
    double a = 1.0 - ring.roundtrip_loss_db / 4.34;
    if (a > 1.0) a = 1.0;
    if (a < 0.0) a = 0.0;
    /* For target Q and extinction, solve for t */
    double R_linear = pow(10.0, -target_extinction_db / 10.0);
    double t_target = sqrt(a * a + R_linear * (1.0 - a*a));
    if (t_target >= 1.0) t_target = 0.99;
    if (t_target <= 0.5) t_target = 0.5;
    ring.self_coupling = t_target;
    ring.cross_coupling = sqrt(1.0 - t_target*t_target);
    double t_sq = t_target*t_target;
    ring.q_factor = PHOTONIC_PI * n_g * L_rt * sqrt(a*t_target) / (lambda*(1.0 - a*t_target));
    ring.resonance_wl = lambda;
    ring.fwhm_nm = lambda / ring.q_factor * 1e9;
    ring.finesse = ring.fsr_nm / ring.fwhm_nm;
    ring.extinction_db = -10.0 * log10(R_linear);
    ring.azimuthal_order = (uint32_t)(n_g * L_rt / lambda);
    return ring;
}

/* ==========================================================================
 * Bragg Grating Design
 * ========================================================================== */

photonic_bragg_grating_t photonic_design_bragg_grating(
    double lambda_B, double target_R, double n_eff,
    double index_modulation, double eta_overlap) {
    photonic_bragg_grating_t grating;
    memset(&grating, 0, sizeof(grating));
    grating.bragg_wavelength_nm = lambda_B * 1e9;
    grating.n_eff = n_eff;
    grating.n_g = n_eff * 1.1;
    grating.period_nm = lambda_B * 1e9 / (2.0 * n_eff);
    grating.order = 1;
    grating.index_modulation = index_modulation;
    /* kappa = pi*Delta_n*eta/lambda_B */
    grating.kappa_per_cm = (PHOTONIC_PI * index_modulation * eta_overlap / lambda_B) * 0.01;
    if (target_R <= 0.0) target_R = 0.5;
    if (target_R >= 1.0) target_R = 0.999;
    double kappa = grating.kappa_per_cm * 100.0;
    double N_periods = atanh(sqrt(target_R)) / (kappa * grating.period_nm * 1e-9);
    if (N_periods < 10) N_periods = 10;
    grating.n_periods = (int)N_periods;
    grating.length_um = grating.n_periods * grating.period_nm * 1e-3;
    return grating;
}

/* ==========================================================================
 * AWG Design
 * ========================================================================== */

photonic_awg_t photonic_design_awg(
    uint32_t n_channels, double channel_spacing_nm, double center_wl_nm,
    double n_slab, double n_array, double n_g) {
    photonic_awg_t awg;
    memset(&awg, 0, sizeof(awg));
    awg.n_channels = n_channels;
    awg.channel_spacing_nm = channel_spacing_nm;
    awg.center_wavelength_nm = center_wl_nm;
    awg.slab_index = n_slab;
    awg.array_index = n_array;
    double lambda_c = center_wl_nm * 1e-9;
    double dlambda = channel_spacing_nm * 1e-9;
    /* Grating order: m = n_c*lambda_c/(FSR*n_g), pick FSR = N*dlambda*2 */
    double fsr = n_channels * dlambda * 1.5;
    awg.fsr_nm = fsr * 1e9;
    awg.grating_order = (uint32_t)(n_array * lambda_c / (fsr * n_g));
    if (awg.grating_order < 10) awg.grating_order = 10;
    /* Delta_L = m*lambda_c/n_c */
    awg.delta_L_um = awg.grating_order * lambda_c / n_array * 1e6;
    /* Number of array waveguides: N >= 2*m*(lambda_max-lambda_min)/lambda_c */
    double lambda_range = n_channels * dlambda;
    awg.n_array_wgs = 2 * awg.grating_order * (uint32_t)(lambda_range / lambda_c) + 10;
    if (awg.n_array_wgs < 20) awg.n_array_wgs = 20;
    if (awg.n_array_wgs > 500) awg.n_array_wgs = 500;
    /* Output waveguide pitch */
    awg.array_pitch_um = 1.5;
    awg.output_pitch_um = 2.0;
    /* Rowland radius: f_R = n_s*d_a^2*N/(m*dlambda*n_g) */
    double da = awg.array_pitch_um * 1e-6;
    awg.roland_radius_um = n_slab * da * da * awg.n_array_wgs
                           / (awg.grating_order * dlambda * n_g) * 1e6;
    awg.insertion_loss_db = 4.0;
    awg.crosstalk_db = -25.0;
    awg.non_uniformity_db = 1.5;
    awg.passband_3db_nm = channel_spacing_nm * 0.4;
    awg.polarization_shift_nm = 0.5;
    awg.temp_sensitivity_nm_K = 0.011;
    return awg;
}

/* ==========================================================================
 * Edge Coupler Design
 * ========================================================================== */

int photonic_design_edge_coupler(double wg_width, double tip_width,
                                  double n_core, double n_clad,
                                  double lambda, double target_loss_db,
                                  double *taper_length) {
    if (!taper_length) return 0;
    /* Adiabatic condition: taper_angle < lambda/(2*W)*(n1-n2)/n1 */
    double adiabatic_angle = lambda / (2.0 * wg_width) * (n_core - n_clad) / n_core;
    double width_diff = wg_width - tip_width;
    *taper_length = width_diff / tan(adiabatic_angle);
    /* Add margin for non-adiabaticity */
    *taper_length *= 3.0;
    if (*taper_length < 10e-6) *taper_length = 10e-6;
    if (*taper_length > 1000e-6) *taper_length = 1000e-6;
    /* Feasibility check based on length budget */
    return (*taper_length < 500e-6 && target_loss_db > -8.0) ? 1 : 0;
}

/* ==========================================================================
 * Y-Junction Design
 * ========================================================================== */

double photonic_design_y_junction(photonic_waveguide_t *wg_template,
                                   double lambda, double min_bend_radius,
                                   double *s_bend_length) {
    if (!wg_template || !s_bend_length) return -1.0;
    double wg_width = wg_template->width;
    /* Lateral offset for Y-junction: half the output waveguide separation */
    double separation = 2.0 * wg_width;
    double lateral_offset = separation / 2.0;
    /* Euler S-bend length estimate */
    *s_bend_length = sqrt(2.0 * lateral_offset * min_bend_radius);
    if (*s_bend_length < 5e-6) *s_bend_length = 5e-6;
    /* Excess loss estimate */
    double loss_per_bend = 0.05;
    return 0.15 + 2.0 * loss_per_bend;
}

/* ==========================================================================
 * Optical Link Budget
 * ========================================================================== */

int photonic_design_link_budget(double p_tx_dbm,
                                 double *component_losses, int n_components,
                                 double extinction_db, double crosstalk_db,
                                 double sensitivity_dbm, double *margin_db) {
    if (!margin_db) return 0;
    double total_loss = 0.0;
    for (int i = 0; i < n_components; i++) {
        total_loss += component_losses[i];
    }
    double ext_penalty = -10.0 * log10(1.0 - pow(10.0, -extinction_db / 10.0));
    if (ext_penalty < 0.0) ext_penalty = 0.0;
    double xtalk_penalty = -10.0 * log10(1.0 - pow(10.0, crosstalk_db / 10.0));
    if (xtalk_penalty < 0.0) xtalk_penalty = 0.0;
    double p_rx_dbm = photonic_link_budget(p_tx_dbm, 0.0, total_loss, 0.0);
    p_rx_dbm -= ext_penalty;
    p_rx_dbm -= xtalk_penalty;
    *margin_db = p_rx_dbm - sensitivity_dbm;
    return (*margin_db >= 3.0);
}

/* ==========================================================================
 * Euler S-Bend Design
 * ========================================================================== */

double photonic_design_euler_bend(photonic_waveguide_t *wg_template,
                                   double lambda, double angle_deg,
                                   double bend_radius_min, double *bend_length) {
    if (!wg_template || !bend_length) return -1.0;
    double angle_rad = angle_deg * PHOTONIC_PI / 180.0;
    /* Euler spiral: curvature varies linearly, minimum radius at midpoint */
    *bend_length = angle_rad * bend_radius_min * 2.0;
    if (*bend_length < 2e-6) *bend_length = 2e-6;
    double n_eff = wg_template->te_mode.n_eff;
    double n_clad = wg_template->clad_index;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double gamma = k0 * sqrt(n_eff*n_eff - n_clad*n_clad);
    if (gamma <= 0.0) return 0.0;
    double C1 = 0.3;
    double loss_per_90deg = C1 * exp(-2.0 * gamma * bend_radius_min);
    return loss_per_90deg * (angle_deg / 90.0);
}
