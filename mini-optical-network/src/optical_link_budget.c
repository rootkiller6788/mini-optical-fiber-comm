#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "optical_link_budget.h"
#include "wdm_system.h"
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define SPEED_OF_LIGHT_VACUUM 299792458.0
#define PLANCK_CONSTANT 6.62607015e-34


double compute_osnr_per_channel_dbm(double launch_dbm, double span_loss_db, double amp_nf_db, uint32_t num_spans, double bw_nm)
{
    double lambda_m = 1550e-9;
    double nu_hz = SPEED_OF_LIGHT_VACUUM / lambda_m;
    double delta_nu = SPEED_OF_LIGHT_VACUUM * (bw_nm * 1e-9) / (lambda_m * lambda_m);
    double noise_floor_dbm = 10.0*log10(PLANCK_CONSTANT * nu_hz * delta_nu * 1000.0);
    double single_span_osnr = launch_dbm - span_loss_db - amp_nf_db - noise_floor_dbm;
    if (num_spans == 0) return single_span_osnr;
    return single_span_osnr - 10.0 * log10((double)num_spans);
}

double q_factor_to_ber(double q_linear)
{
    if (q_linear <= 0) return 0.5;
    if (q_linear > 15.0) return 0.0;
    return 0.5 * erfc(q_linear / sqrt(2.0));
}

double ber_to_q_factor(double ber)
{
    if (ber <= 0) return 20.0;
    if (ber >= 0.5) return 0.0;
    if (ber <= 1e-15) return 8.0;
    double log_term = -log(ber * sqrt(2.0*M_PI));
    return sqrt(2.0 * log_term);
}

double compute_thermal_noise_dbm(double bw_hz, double temp_k)
{
    return 10.0 * log10(BOLTZMANN_CONSTANT * temp_k * bw_hz * 1000.0);
}

double compute_dispersion_penalty_db(double residual_disp_ps_nm, double bitrate_gbps, double wl_nm)
{
    (void)wl_nm;
    if (residual_disp_ps_nm <= 0) return 0.0;
    double T_bit_ps = 1000.0 / bitrate_gbps;
    double ratio = fabs(residual_disp_ps_nm * 0.1) / T_bit_ps;
    return 5.0 * log10(1.0 + 2.0 * ratio * ratio);
}

double compute_max_reach_km(double launch_dbm, double rx_sens_dbm, double alpha_db_km, double splice_loss_db, uint32_t nsplices, double margin_db)
{
    if (alpha_db_km <= 0) return 0.0;
    double budget_db = launch_dbm - rx_sens_dbm - margin_db - splice_loss_db * (double)nsplices;
    return (budget_db > 0) ? (budget_db / alpha_db_km) : 0.0;
}

void modulation_scheme_init(modulation_scheme_t *s, modulation_format_t f)
{
    if (!s) return; memset(s, 0, sizeof(*s)); s->format = f;
    switch(f) {
        case MODULATION_OOK: s->bits_per_symbol=1; s->required_osnr_db=12.5; s->spectral_efficiency_bps_per_hz=0.8; break;
        case MODULATION_QPSK: s->bits_per_symbol=2; s->required_osnr_db=12.8; s->spectral_efficiency_bps_per_hz=1.6; break;
        case MODULATION_16QAM: s->bits_per_symbol=4; s->required_osnr_db=18.0; s->spectral_efficiency_bps_per_hz=3.2; break;
        case MODULATION_64QAM: s->bits_per_symbol=6; s->required_osnr_db=23.5; s->spectral_efficiency_bps_per_hz=4.8; break;
        default: break;
    }
}

double compute_nonlinear_phase_shift(double gamma, double pwr_w, double leff_km)
{
    return gamma * pwr_w * leff_km;
}

double compute_fwm_efficiency(double ch_sp_ghz, double disp_ps_nm_km, double wl_nm, double alpha_db_km)
{
    if (ch_sp_ghz <= 0) return 1.0;
    double alpha_lin = alpha_db_km * log(10.0) / 10.0;
    if (alpha_lin <= 0) alpha_lin = 0.046;
    double lambda_cm = wl_nm * 1e-7;
    double delta_f_hz = ch_sp_ghz * 1e9;
    double delta_beta = 2.0 * M_PI * SPEED_OF_LIGHT_VACUUM * 100.0 * fabs(disp_ps_nm_km * 1e-27) * lambda_cm * lambda_cm * delta_f_hz * delta_f_hz;
    if (fabs(delta_beta) < 1e-30) delta_beta = 1e-30;
    return (alpha_lin*alpha_lin)/(alpha_lin*alpha_lin + delta_beta*delta_beta);
}

double compute_stimulated_brillouin_threshold_w(double aeff_um2, double len_km, double gb, double lw_mhz)
{
    if (len_km <= 0 || aeff_um2 <= 0) return 0.0;
    double L_eff = (1.0 - exp(-0.046 * len_km * 1000.0)) / 0.046;
    if (L_eff <= 0) return 0.0;
    double A_eff_m2 = aeff_um2 * 1e-12;
    double gB = (gb > 0) ? gb : 5e-11;
    double linewidth_factor = (lw_mhz > 0) ? (1.0 + 20.0 / lw_mhz) : 1.0;
    return 21.0 * A_eff_m2 / (gB * L_eff) * linewidth_factor;
}

/* ===== Extended Link Budget Functions ===== */

double compute_osnr_accumulated_db(double per_span_osnr_db, uint32_t num_spans)
{
    if (num_spans == 0) return 999.0;
    if (num_spans == 1) return per_span_osnr_db;
    return per_span_osnr_db - 10.0 * log10((double)num_spans);
}

double osnr_to_q_factor_linear(double osnr_linear, double bw_nm, double bitrate_gbps, modulation_format_t mod)
{
    (void)mod;
    double lambda_m = 1550e-9;
    double B_ref = SPEED_OF_LIGHT_VACUUM * (bw_nm * 1e-9) / (lambda_m * lambda_m);
    double B_sig = bitrate_gbps * 1e9;
    return sqrt(osnr_linear * B_ref / B_sig);
}

double osnr_from_ber(double ber, modulation_format_t mod)
{
    (void)mod;
    /* Inverse mapping: BER -> Q -> OSNR */
    double q = ber_to_q_factor(ber);
    double B_ref = 12.48e9;
    double B_sig = 10e9;
    double osnr_lin = q*q * B_sig / B_ref;
    return 10.0 * log10(osnr_lin);
}

double compute_shot_noise_dbm(double photocurrent_a, double bw_hz)
{
    if (photocurrent_a <= 0 || bw_hz <= 0) return -200.0;
    double noise_w = 2.0 * ELECTRON_CHARGE * photocurrent_a * bw_hz * 50.0;
    return 10.0 * log10(noise_w * 1000.0);
}

double compute_ase_noise_dbm(double n_sp, double gain_lin, double bw_hz, double freq_hz)
{
    if (n_sp <= 0 || gain_lin <= 1.0) return -100.0;
    double p_ase = 2.0 * n_sp * PLANCK_CONSTANT * freq_hz * (gain_lin - 1.0) * bw_hz;
    return 10.0 * log10(p_ase * 1000.0);
}

double compute_pmd_penalty_db(double dgd_ps, double bit_period_ps)
{
    if (dgd_ps <= 0 || bit_period_ps <= 0) return 0.0;
    double ratio = dgd_ps / bit_period_ps;
    if (ratio < 0.1) return 0.0;
    return 25.0 * ratio * ratio;
}

double compute_nonlinear_penalty_db(double launch_dbm, double gamma, double leff_km, uint32_t nch)
{
    double P_w = pow(10.0, launch_dbm/10.0) * 0.001;
    double phi_nl = gamma * P_w * leff_km;
    double penalty = phi_nl * phi_nl;
    if (nch > 1) penalty *= (1.0 + 2.0 * (double)nch);
    return (penalty > 0) ? 10.0 * log10(1.0 + penalty) : 0.0;
}

void link_budget_compute(link_budget_t *b, double launch_dbm, double len_km, double alpha, const span_config_t *spans, modulation_format_t mod, double bitrate)
{
    if (!b) return;
    memset(b, 0, sizeof(*b));
    b->launch_power_dbm = launch_dbm;
    b->total_attenuation_db = alpha * len_km;
    b->received_power_dbm = launch_dbm - b->total_attenuation_db;
    b->total_margin_db = b->dispersion_penalty_db + b->pmd_penalty_db + b->nonlinear_penalty_db + b->aging_margin_db + b->repair_margin_db;
    b->system_margin_db = b->total_margin_db + 3.0;
    b->link_budget_ok = (b->received_power_dbm > -25.0) ? 1 : 0;
    b->max_reach_km = len_km;
}

void link_budget_print(const link_budget_t *b)
{
    if (!b) return;
    printf("Link Budget Report:");
    printf("  Launch: %.1f dBm  Rx: %.1f dBm  Loss: %.1f dB", b->launch_power_dbm, b->received_power_dbm, b->total_attenuation_db);
    printf("  Disp penalty: %.1f dB  PMD penalty: %.1f dB  NL penalty: %.1f dB", b->dispersion_penalty_db, b->pmd_penalty_db, b->nonlinear_penalty_db);
    printf("  Margin: %.1f dB  Max reach: %.1f km  Status: %s", b->system_margin_db, b->max_reach_km, b->link_budget_ok ? "OK" : "FAIL");
}

void modulation_scheme_print(const modulation_scheme_t *s)
{
    if (!s) return;
    const char *names[] = {"OOK","DPSK","DQPSK","QPSK","8QAM","16QAM","64QAM","256QAM"};
    printf("Modulation: %s  bits/sym: %u  SE: %.1f bps/Hz  OSNR req: %.1f dB", names[s->format], s->bits_per_symbol, s->spectral_efficiency_bps_per_hz, s->required_osnr_db);
}

double compute_receiver_sensitivity_dbm(double bitrate_gbps, double wavelength_nm, double photodiode_responsivity_a_w)
{
    /* Rx sensitivity for OOK: P_min = Q * sqrt(N_total) / R
       Approximate: sensitivity = -20 dBm at 10 Gbps */
    if (bitrate_gbps <= 0) return 0;
    double B_hz = bitrate_gbps * 1e9;
    double R = photodiode_responsivity_a_w;
    if (R <= 0) R = 1.0;
    double noise_floor = BOLTZMANN_CONSTANT * 300.0 * B_hz;
    double P_min_W = 7.0 * sqrt(noise_floor) / R;
    return 10.0 * log10(P_min_W * 1000.0);
}

double compute_chromatic_dispersion_ps_nm(const optical_link_t *link)
{
    if (!link) return 0;
    return link->chromatic_dispersion_ps_nm_km * link->length_km;
}

double compute_pmd_dgd_ps(const optical_link_t *link)
{
    if (!link) return 0;
    return link->pmd_coeff_ps_sqrt_km * sqrt(link->length_km);
}

double compute_effective_length_km(double alpha_db_per_km, double length_km)
{
    if (alpha_db_per_km <= 0) return length_km;
    double alpha_lin_per_km = alpha_db_per_km / (10.0 * log10(exp(1.0)));
    return (1.0 - exp(-alpha_lin_per_km * length_km)) / alpha_lin_per_km;
}

double compute_signal_power_after_distance(double launch_dbm, double alpha_db_km, double dist_km)
{
    return launch_dbm - alpha_db_km * dist_km;
}

double compute_received_osnr_dbm(double launch_dbm, double total_loss_db, double amp_nf_db, double bw_nm, double freq_thz)
{
    if (freq_thz <= 0) freq_thz = 193.1;
    double lambda_nm = frequency_to_wavelength_nm(freq_thz);
    return compute_osnr_per_channel_dbm(launch_dbm, total_loss_db, amp_nf_db, 1, bw_nm);
}

double compute_osnr_margin_db(double actual_osnr_db, double required_osnr_db)
{
    return actual_osnr_db - required_osnr_db;
}

double compute_num_spans_for_osnr(double launch_dbm, double span_loss_db, double amp_nf_db, double target_osnr_db, double bw_nm)
{
    double single_osnr = compute_osnr_per_channel_dbm(launch_dbm, span_loss_db, amp_nf_db, 1, bw_nm);
    if (single_osnr <= target_osnr_db) return 1.0;
    return pow(10.0, (single_osnr - target_osnr_db) / 10.0);
}

double compute_max_bitrate_gbps(double osnr_db, modulation_format_t mod, double bw_nm)
{
    double osnr_lin = pow(10.0, osnr_db / 10.0);
    double lambda_m = 1550e-9;
    double B_ref = SPEED_OF_LIGHT_VACUUM * (bw_nm * 1e-9) / (lambda_m * lambda_m);
    double q_min = 3.09;
    if (mod == MODULATION_QPSK) q_min = 4.0;
    else if (mod == MODULATION_16QAM) q_min = 6.5;
    else if (mod == MODULATION_64QAM) q_min = 9.0;
    double B_max = osnr_lin * B_ref / (q_min * q_min);
    return B_max / 1e9;
}

double compute_osmosis_penalty_db(double distance_km, double pump_power_mw)
{
    /* Approximate penalty from pump-signal interaction */
    if (pump_power_mw <= 0 || distance_km <= 0) return 0.0;
    return 0.5 * log10(1.0 + pump_power_mw * distance_km / 100.0);
}

double compute_self_phase_modulation_broadening_ghz(double gamma, double pwr_w, double leff_km, double bitrate_gbps)
{
    double phi_nl = gamma * pwr_w * leff_km;
    return phi_nl * bitrate_gbps / (2.0 * M_PI);
}

double compute_cross_phase_modulation_shift_rad(double gamma, double pwr_w_ch1, double pwr_w_ch2, double leff_km)
{
    return 2.0 * gamma * pwr_w_ch2 * leff_km;
}

double compute_eye_opening_from_osnr(double osnr_db)
{ double osnr_lin=pow(10.0,osnr_db/10.0); return 100.0*(1.0-exp(-osnr_lin/2.0)); }

double compute_required_osnr_for_modulation(modulation_format_t mod, double target_ber)
{ double q=ber_to_q_factor(target_ber); return 10.0*log10(q*q*10e9/12.48e9); }

double compute_osnr_from_power(double signal_dbm, double noise_dbm)
{ return (noise_dbm > -200.0) ? signal_dbm-noise_dbm : 99.0; }

/* ===== Optical Performance Monitoring ===== */
void opm_init(optical_performance_monitor_t *opm)
{
    if (!opm) return;
    memset(opm, 0, sizeof(*opm));
    opm->input_power_dbm = -30.0;
    opm->output_power_dbm = -30.0;
}

int opm_evaluate(const optical_performance_monitor_t *opm, double degrade_th_db, double fail_th_db)
{
    if (!opm) return -1;
    if (opm->signal_failed) return 2;
    if (opm->osnr_db < fail_th_db) return 2;
    if (opm->osnr_db < degrade_th_db) return 1;
    return 0;
}

void g826_metrics_reset(g826_metrics_t *m)
{
    if (!m) return;
    memset(m, 0, sizeof(*m));
}

void g826_metrics_accumulate(g826_metrics_t *m, double ber, double interval_s)
{
    if (!m || interval_s <= 0) return;
    if (ber > 1e-6) m->errored_seconds_ratio += interval_s / 86400.0;
    if (ber > 1e-3) m->severely_errored_seconds_ratio += interval_s / 86400.0;
    m->background_block_error_ratio = ber;
}

void g826_metrics_print(const g826_metrics_t *m)
{
    if (!m) return;
    printf("G.826 Metrics: ES=%.6f SES=%.6f UAS=%.6f BBE=%.2e\n",
           m->errored_seconds_ratio, m->severely_errored_seconds_ratio,
           m->unavailable_seconds_ratio, m->background_block_error_ratio);
}
