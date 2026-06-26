/**
 * @file photonic_defs.c
 * @brief Core definition utility function implementations (L1-L2)
 *
 * Reference: "Photonics" - Yariv & Yeh (2007)
 *            "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "photonic_defs.h"
#include "photonic_transfer.h"

/* Jones vector normalization */
photonic_jones_vector_t photonic_jones_normalize(photonic_jones_vector_t jv) {
    double intensity = photonic_jones_intensity(jv);
    if (intensity < 1e-30) {
        photonic_jones_vector_t zero = {0.0, 0.0};
        return zero;
    }
    double scale = 1.0 / sqrt(intensity);
    photonic_jones_vector_t out;
    out.Ex = jv.Ex * scale;
    out.Ey = jv.Ey * scale;
    return out;
}

/* Jones vector to Stokes parameters conversion
 * S0 = |Ex|^2 + |Ey|^2  (total intensity)
 * S1 = |Ex|^2 - |Ey|^2  (horizontal vs vertical)
 * S2 = 2*Re(Ex*Ey*)     (diagonal vs anti-diagonal)
 * S3 = 2*Im(Ex*Ey*)     (right vs left circular)
 */
void photonic_jones_to_stokes(photonic_jones_vector_t jv,
                               double *S0, double *S1, double *S2, double *S3) {
    double Ix = creal(jv.Ex * conj(jv.Ex));
    double Iy = creal(jv.Ey * conj(jv.Ey));
    double complex ExEy = jv.Ex * conj(jv.Ey);
    *S0 = Ix + Iy;
    *S1 = Ix - Iy;
    *S2 = 2.0 * creal(ExEy);
    *S3 = 2.0 * cimag(ExEy);
}

/* Degree of polarization: DOP = sqrt(S1^2+S2^2+S3^2)/S0 */
double photonic_degree_of_polarization(double S0, double S1, double S2, double S3) {
    if (S0 < 1e-30) return 0.0;
    double p = sqrt(S1*S1 + S2*S2 + S3*S3) / S0;
    return (p > 1.0) ? 1.0 : p;
}

/* Initialize material with Sellmeier coefficients for fused silica (SiO2)
 * Malitson (1965): A1=0.6961663, A2=0.4079426, A3=0.8974794
 *                  B1=0.0684043, B2=0.1162414, B3=9.896161 (um^2)
 */
photonic_material_t photonic_material_fused_silica(void) {
    photonic_material_t mat;
    mat.A1 = 0.6961663; mat.A2 = 0.4079426; mat.A3 = 0.8974794;
    mat.B1 = 0.0684043; mat.B2 = 0.1162414; mat.B3 = 9.896161;
    mat.thermo_optic = 1.0e-5;
    return mat;
}

/* Compute refractive index using Sellmeier equation at wavelength lambda_um
 * n^2(lambda) = 1 + Sum_i A_i*lambda^2/(lambda^2 - B_i^2)
 */
double photonic_sellmeier_index(photonic_material_t *mat, double lambda_um) {
    double l2 = lambda_um * lambda_um;
    double term1 = mat->A1 * l2 / (l2 - mat->B1);
    double term2 = mat->A2 * l2 / (l2 - mat->B2);
    double term3 = mat->A3 * l2 / (l2 - mat->B3);
    return sqrt(1.0 + term1 + term2 + term3);
}

/* Compute material group index from Sellmeier: n_g = n - lambda*dn/dlambda */
double photonic_sellmeier_group_index(photonic_material_t *mat, double lambda_um) {
    double n = photonic_sellmeier_index(mat, lambda_um);
    double l2 = lambda_um * lambda_um;
    /* dn/dlambda via derivative of Sellmeier equation */
    double dterm1 = mat->A1 * mat->B1 * 2.0 * lambda_um / ((l2 - mat->B1)*(l2 - mat->B1));
    double dterm2 = mat->A2 * mat->B2 * 2.0 * lambda_um / ((l2 - mat->B2)*(l2 - mat->B2));
    double dterm3 = mat->A3 * mat->B3 * 2.0 * lambda_um / ((l2 - mat->B3)*(l2 - mat->B3));
    double dndl = -(dterm1 + dterm2 + dterm3) / n;
    return n - lambda_um * dndl;
}

/* Initialize a standard SOI strip waveguide
 * Default: 500nm width, 220nm height, Si core, SiO2 clad
 * Target: single-mode TE0 operation at 1550nm
 */
void photonic_waveguide_init_soi(photonic_waveguide_t *wg, double width_nm,
                                  double height_nm, double length_m) {
    memset(wg, 0, sizeof(*wg));
    wg->type = PHOTONIC_WG_STRIP;
    wg->width = width_nm * 1e-9;
    wg->height = height_nm * 1e-9;
    wg->slab_height = 0.0;
    wg->length = length_m;
    wg->bend_radius = INFINITY;
    wg->sidewall_angle_deg = 85.0;
    wg->sidewall_rms_nm = 3.0;
    wg->core_index = PHOTONIC_SI_N_1550NM;
    wg->clad_index = PHOTONIC_SIO2_N_1550NM;
    wg->box_index = PHOTONIC_SIO2_N_1550NM;
    wg->substrate_index = PHOTONIC_SI_N_1550NM;
    wg->n_modes = 1;
    /* Set estimated TE mode properties at 1550nm (will be refined by EIM solver) */
    wg->te_mode.n_eff = 2.45;
    wg->te_mode.n_g = 4.2;
    wg->te_mode.beta = photonic_beta_from_neff(2.45, 1550e-9);
    wg->te_mode.confinement = 0.85;
    wg->te_mode.loss_db_cm = 2.0;
    wg->te_mode.pol = PHOTONIC_POL_TE;
    wg->tm_mode.n_eff = 1.85;
    wg->tm_mode.n_g = 3.5;
    wg->tm_mode.beta = photonic_beta_from_neff(1.85, 1550e-9);
    wg->tm_mode.confinement = 0.65;
    wg->tm_mode.loss_db_cm = 3.0;
    wg->tm_mode.pol = PHOTONIC_POL_TM;
}

/* Estimate propagation loss from sidewall roughness (Payne-Lacey model, 1994)
 * alpha_scatter ~ (sigma^2/(sqrt(2)*w^4*n_core)) * g(V) * f(x,gamma)
 * Returns loss in dB/cm
 */
double photonic_sidewall_scatter_loss(double width, double n_core, double n_clad,
                                       double sigma_rms_nm, double lambda) {
    double sigma = sigma_rms_nm * 1e-9;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    (void)k0; /* reserved for full Payne-Lacey model */
    double n_avg = (n_core + n_clad) / 2.0;
    double cos_theta = n_avg / n_core;
    double g = (4.0 * PHOTONIC_PI * n_core * cos_theta / lambda);
    double scatter_factor = sigma * sigma / (sqrt(2.0) * pow(width, 4) * n_core);
    double loss_per_m = scatter_factor * g;
    return photonic_loss_linear_to_db_cm(loss_per_m);
}

/* Estimate minimum bend radius for given acceptable loss
 * Uses Marcatili's bend loss formula:
 * alpha_bend = C * exp(-2*gamma*R) where gamma = k0*sqrt(neff^2-nclad^2)
 */
double photonic_min_bend_radius_for_loss(double neff, double n_clad, double lambda,
                                          double max_loss_db_per_90deg) {
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double gamma = k0 * sqrt(neff*neff - n_clad*n_clad);
    if (gamma <= 0.0) return INFINITY;
    /* C ~ 0.5 for typical SOI strip waveguide */
    double C = 0.5;
    /* max_loss_db_per_90deg = 10*log10(exp(alpha_linear))
     * alpha_linear = C * exp(-2*gamma*R)
     * R = -ln(alpha_linear/C) / (2*gamma) */
    double alpha_linear = 1.0 - pow(10.0, -max_loss_db_per_90deg / 10.0);
    if (alpha_linear >= C || alpha_linear <= 0.0) return 5e-6;
    return -log(alpha_linear / C) / (2.0 * gamma);
}

/* Initialize photodetector parameters for typical waveguide Ge PD on SOI */
void photonic_pd_init_wg_ge(photonic_pd_t *pd) {
    memset(pd, 0, sizeof(*pd));
    pd->type = PHOTONIC_PD_WG_GE;
    pd->responsivity_a_w = 1.0;
    pd->quantum_efficiency = 0.90;
    pd->dark_current_na = 50.0;
    pd->bandwidth_ghz = 50.0;
    pd->capacitance_ff = 20.0;
    pd->bias_voltage_v = -2.0;
    pd->wavelength_min_nm = 1200.0;
    pd->wavelength_max_nm = 1600.0;
    pd->active_area_um2 = 20.0;
    pd->apd_gain = 1.0;
    pd->apd_excess_noise = 1.0;
    /* NEP = sqrt(2*q*Idark)/R for shot-noise limited */
    double idark = pd->dark_current_na * 1e-9;
    pd->nef = sqrt(2.0 * PHOTONIC_Q * idark) / pd->responsivity_a_w;
}

/* Initialize DFB laser parameters at 1550nm for telecom */
void photonic_laser_init_dfb_1550(photonic_laser_t *laser) {
    memset(laser, 0, sizeof(*laser));
    laser->type = PHOTONIC_LASER_DFB;
    laser->wavelength_nm = 1550.0;
    laser->output_power_dbm = 10.0;
    laser->threshold_current_ma = 8.0;
    laser->slope_efficiency_w_a = 0.25;
    laser->smsr_db = 45.0;
    laser->linewidth_khz = 300.0;
    laser->rin_db_hz = -145.0;
    laser->henry_factor = 3.5;
    laser->cavity_length_um = 300.0;
    laser->grating_kappa_cm = 80.0;
    laser->mirror_loss_cm = 30.0;
    laser->internal_loss_cm = 15.0;
    laser->confinement_factor = 0.1;
    laser->group_index = 3.8;
    laser->temperature_tuning_nm_K = 0.1;
    laser->current_tuning_nm_ma = 0.008;
}

/* Estimate laser threshold carrier density from cold-cavity parameters
 * N_th = N_tr + 1/(Gamma*v_g*a_0*tau_p)
 * For InGaAsP/InP MQW active region v_g*a_0 ~ 1500e-10 cm^3/s
 * tau_p = 1/(v_g*(alpha_i + alpha_m))
 */
double photonic_laser_threshold_carrier_density(photonic_laser_t *laser) {
    double v_g = PHOTONIC_C0 / laser->group_index;
    double alpha_total = (laser->internal_loss_cm + laser->mirror_loss_cm) * 100.0;
    double tau_p = 1.0 / (v_g * alpha_total);
    double a0 = 1500e-10 / 100.0;
    double N_tr = 1.0e24;
    return N_tr + 1.0 / (laser->confinement_factor * v_g * a0 * tau_p);
}

/* Estimate photodetector shot noise current for given optical power
 * i_shot_rms = sqrt(2*q*(I_photo + I_dark)*BW) [A_rms]
 */
double photonic_pd_shot_noise(photonic_pd_t *pd, double optical_power_w,
                               double bandwidth_hz) {
    double i_photo = pd->responsivity_a_w * optical_power_w;
    double i_dark = pd->dark_current_na * 1e-9;
    double i_total = i_photo + i_dark;
    if (i_total < 0.0) i_total = 0.0;
    return sqrt(2.0 * PHOTONIC_Q * i_total * bandwidth_hz);
}

/* Estimate photodetector thermal (Johnson) noise current
 * i_thermal_rms = sqrt(4*kB*T*BW/R_load) [A_rms]
 */
double photonic_pd_thermal_noise(double temperature_k, double bandwidth_hz,
                                  double load_resistance_ohm) {
    return sqrt(4.0 * PHOTONIC_KB * temperature_k * bandwidth_hz / load_resistance_ohm);
}

/* Compute Signal-to-Noise Ratio (SNR) for a photodetector
 * SNR = I_photo^2 / (i_shot^2 + i_thermal^2 + i_RIN^2)
 * where i_RIN^2 = RIN * I_photo^2 * BW
 */
double photonic_pd_snr(photonic_pd_t *pd, double optical_power_w,
                        double bandwidth_hz, double temperature_k,
                        double load_resistance_ohm, double rin_db_hz) {
    double i_photo = pd->responsivity_a_w * optical_power_w;
    double i_shot2 = 2.0 * PHOTONIC_Q * (i_photo + pd->dark_current_na*1e-9) * bandwidth_hz;
    double i_thermal2 = 4.0 * PHOTONIC_KB * temperature_k * bandwidth_hz / load_resistance_ohm;
    double rin_linear = pow(10.0, rin_db_hz / 10.0);
    double i_rin2 = rin_linear * i_photo * i_photo * bandwidth_hz;
    double total_noise2 = i_shot2 + i_thermal2 + i_rin2;
    if (total_noise2 < 1e-30) return INFINITY;
    return (i_photo * i_photo) / total_noise2;
}

/* Convert optical power from dBm to Watts */
double photonic_dbm_to_watts(double dbm) {
    return 1e-3 * pow(10.0, dbm / 10.0);
}

/* Convert optical power from Watts to dBm */
double photonic_watts_to_dbm(double watts) {
    if (watts <= 0.0) return -INFINITY;
    return 10.0 * log10(watts / 1e-3);
}
