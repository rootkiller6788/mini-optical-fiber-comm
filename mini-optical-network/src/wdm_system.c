#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "wdm_system.h"
#include "optical_link_budget.h"

double frequency_to_wavelength_nm(double freq_thz)
{
    /* c = f * lambda => lambda_nm = c / (f * 1e12) * 1e9 = c / (f * 1e3) */
    if (freq_thz <= 0) return -1.0;
    return SPEED_OF_LIGHT_VACUUM / (freq_thz * 1000.0);
}

double wavelength_to_frequency_thz(double wl_nm)
{
    if (wl_nm <= 0) return -1.0;
    return SPEED_OF_LIGHT_VACUUM / (wl_nm * 1000.0);
}

wavelength_grid_t* wdm_grid_create(dwdm_grid_spacing_t spacing, uint32_t start_ch, size_t num_ch)
{
    if (num_ch == 0 || num_ch > 1000) return NULL;
    wavelength_grid_t *g = (wavelength_grid_t*)calloc(1, sizeof(wavelength_grid_t));
    if (!g) return NULL;
    g->channels = (wavelength_channel_t*)calloc(num_ch, sizeof(wavelength_channel_t));
    if (!g->channels) { free(g); return NULL; }
    g->num_channels = num_ch;
    g->spacing = spacing;
    g->band = BAND_C;
    double spacing_thz = (double)spacing / 1000.0;
    for (size_t i = 0; i < num_ch; i++) {
        g->channels[i].channel_id = start_ch + (uint32_t)i;
        g->channels[i].center_frequency_thz = ITU_ANCHOR_FREQUENCY_THZ + (double)i * spacing_thz;
        g->channels[i].center_wavelength_nm = frequency_to_wavelength_nm(g->channels[i].center_frequency_thz);
        g->channels[i].channel_spacing_ghz = (double)spacing;
        g->channels[i].bandwidth_ghz = (double)spacing * 0.8;
        g->channels[i].band = BAND_C;
    }
    g->start_frequency_thz = g->channels[0].center_frequency_thz;
    g->end_frequency_thz = g->channels[num_ch-1].center_frequency_thz;
    return g;
}

void wdm_grid_destroy(wavelength_grid_t *g)
{
    if (!g) return;
    free(g->channels);
    free(g);
}

uint32_t wdm_get_channel_id(double freq_thz, dwdm_grid_spacing_t spacing)
{
    if (freq_thz <= 0) return 0;
    double spacing_thz = (double)spacing / 1000.0;
    double offset = freq_thz - ITU_ANCHOR_FREQUENCY_THZ;
    int ch = (int)round(offset / spacing_thz);
    if (ch < 0) return 0;
    return (uint32_t)ch;
}

int wdm_is_on_grid(double freq_thz, dwdm_grid_spacing_t sp, double tol_ghz)
{
    if (freq_thz <= 0) return 0;
    double spacing_thz = (double)sp / 1000.0;
    double offset = freq_thz - ITU_ANCHOR_FREQUENCY_THZ;
    double nearest_gridpoint = round(offset / spacing_thz) * spacing_thz;
    double deviation = fabs(offset - nearest_gridpoint) * 1000.0;
    return (deviation <= tol_ghz) ? 1 : 0;
}

void oadm_config_init(oadm_config_t *cfg, uint32_t node_id)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(oadm_config_t));
    cfg->node_id = node_id;
    cfg->add_loss_db = 3.0;
    cfg->drop_loss_db = 3.0;
    cfg->express_loss_db = 1.0;
}

int oadm_add_wavelength(oadm_config_t *cfg, uint32_t ch)
{
    if (!cfg) return -1;
    uint32_t *a = (uint32_t*)realloc(cfg->add_wavelength_ids, (cfg->num_add+1)*sizeof(uint32_t));
    if (!a) return -1;
    cfg->add_wavelength_ids = a;
    cfg->add_wavelength_ids[cfg->num_add++] = ch;
    return 0;
}
int oadm_drop_wavelength(oadm_config_t *cfg, uint32_t ch)
{
    if (!cfg) return -1;
    uint32_t *d = (uint32_t*)realloc(cfg->drop_wavelength_ids, (cfg->num_drop+1)*sizeof(uint32_t));
    if (!d) return -1;
    cfg->drop_wavelength_ids = d;
    cfg->drop_wavelength_ids[cfg->num_drop++] = ch;
    return 0;
}

void roadm_wss_config_init(roadm_wss_config_t *cfg, uint32_t nid, uint32_t np, uint32_t nw)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(roadm_wss_config_t));
    cfg->node_id = nid;
    cfg->num_ports = np;
    cfg->num_wavelengths = nw;
    cfg->wavelength_output_port = (uint32_t*)calloc(nw, sizeof(uint32_t));
    cfg->wss_insertion_loss_db = 7.5;
    cfg->port_isolation_db = 35.0;
    cfg->switching_granularity_ghz = 50;
}
int roadm_wss_set_route(roadm_wss_config_t *cfg, uint32_t widx, uint32_t oport)
{
    if (!cfg || widx >= cfg->num_wavelengths || oport >= cfg->num_ports) return -1;
    cfg->wavelength_output_port[widx] = oport;
    return 0;
}
void roadm_wss_config_destroy(roadm_wss_config_t *cfg)
{
    if (!cfg) return;
    free(cfg->wavelength_output_port);
    cfg->wavelength_output_port = NULL;
}
void edfa_params_init(edfa_params_t *amp, double gain_db, double nf_db)
{
    if (!amp) return;
    memset(amp, 0, sizeof(edfa_params_t));
    amp->type = AMP_EDFA;
    amp->gain_db = gain_db;
    amp->noise_figure_db = nf_db;
    amp->saturated_output_power_dbm = 20.0;
    amp->spontaneous_emission_factor = pow(10.0, nf_db / 10.0) / 2.0;
    amp->operating_wavelength_min_nm = 1530.0;
    amp->operating_wavelength_max_nm = 1565.0;
    amp->gain_flatness_db = 1.0;
    amp->pump_wavelength_nm = 980.0;
    amp->pump_power_mw = 250.0;
}

double edfa_ase_noise_power_dbm(const edfa_params_t *amp, double pin_dbm, double bw_nm)
{
    /* P_ASE = 2*n_sp*h*nu*(G-1)*delta_nu
       Convert to dBm; bw_nm -> delta_nu = c*dlambda/lambda^2 */
    if (!amp || amp->gain_db <= 0) return -100.0;
    double G_lin = pow(10.0, amp->gain_db / 10.0);
    double n_sp = amp->spontaneous_emission_factor;
    if (n_sp <= 0) n_sp = 1.0;
    double lambda_m = 1550e-9;
    double nu_hz = SPEED_OF_LIGHT_VACUUM / lambda_m;
    double delta_nu = SPEED_OF_LIGHT_VACUUM * (bw_nm * 1e-9) / (lambda_m * lambda_m);
    double P_ase_w = 2.0 * n_sp * PLANCK_CONSTANT * nu_hz * (G_lin - 1.0) * delta_nu;
    double P_ase_dbm = 10.0 * log10(P_ase_w * 1000.0);
    return P_ase_dbm;
}

double edfa_saturated_gain_db(const edfa_params_t *amp, double pin_dbm)
{
    /* Simple saturation model: G_sat = G_ss / (1 + Pin/Psat) */
    if (!amp) return 0;
    double pin_lin = pow(10.0, pin_dbm / 10.0);
    double psat_lin = pow(10.0, amp->saturated_output_power_dbm / 10.0);
    double G_lin = pow(10.0, amp->gain_db / 10.0);
    double G_sat_lin = G_lin / (1.0 + pin_lin * G_lin / (psat_lin + 0.001));
    return 10.0 * log10(G_sat_lin);
}

double raman_on_off_gain_db(const raman_params_t *rp, double len_km, double alpha, double aeff)
{
    /* Raman gain: G_R = exp(g_R * P_pump * L_eff / A_eff)
       L_eff = (1-exp(-alpha*L))/alpha  where alpha in 1/km */
    if (!rp || len_km <= 0 || aeff <= 0) return 0;
    double alpha_lin = alpha * log(10.0) / 10.0;
    if (alpha_lin <= 0) alpha_lin = 0.046;
    double L_eff = (1.0 - exp(-alpha_lin * len_km)) / alpha_lin;
    double total_pump_mw = 0;
    for (uint32_t i = 0; i < rp->num_pumps && i < 10; i++) total_pump_mw += rp->pump_powers_mw[i];
    double gR = rp->raman_gain_coefficient_per_W_km;
    if (gR <= 0) gR = 0.7e-3;
    double G_lin = exp(gR * (total_pump_mw * 1e-3) * L_eff * 1e3 / (aeff * 1e-12));
    return 10.0 * log10(G_lin);
}

void wdm_mux_config_init(wdm_mux_config_t *cfg, uint32_t nch, double spacing_ghz)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(wdm_mux_config_t));
    cfg->num_channels = nch;
    cfg->channel_spacing_ghz = spacing_ghz;
    cfg->insertion_loss_db = 5.0;
    cfg->channel_isolation_db = 25.0;
    cfg->passband_ripple_db = 0.5;
    cfg->center_freq_offset_ghz = 2.5;
    cfg->channel_ids = (uint32_t*)calloc(nch, sizeof(uint32_t));
}

int wdm_mux_validate(const wdm_mux_config_t *cfg)
{
    if (!cfg) return -1;
    if (cfg->num_channels == 0 || cfg->num_channels > 160) return 1;
    if (cfg->channel_spacing_ghz != 100 && cfg->channel_spacing_ghz != 50 && cfg->channel_spacing_ghz != 25 && cfg->channel_spacing_ghz != 12) return 2;
    if (cfg->insertion_loss_db < 0 || cfg->insertion_loss_db > 20) return 3;
    return 0;
}

void wdm_mux_config_destroy(wdm_mux_config_t *cfg)
{
    if (!cfg) return;
    free(cfg->channel_ids);
    cfg->channel_ids = NULL;
}

double wdm_mux_total_loss_db(const wdm_mux_config_t *mux, const wdm_mux_config_t *demux)
{
    if (!mux || !demux) return 999.0;
    return mux->insertion_loss_db + demux->insertion_loss_db;
}

/* ===== Extended WDM Operations ===== */

wavelength_grid_t* wdm_grid_create_cband(dwdm_grid_spacing_t spacing, uint32_t num_channels)
{
    /* Create a C-band grid (191.35 THz to 196.10 THz per ITU-T G.694.1) */
    if (num_channels == 0 || num_channels > 96) return NULL;
    wavelength_grid_t *g = (wavelength_grid_t*)calloc(1, sizeof(wavelength_grid_t));
    if (!g) return NULL;
    g->channels = (wavelength_channel_t*)calloc(num_channels, sizeof(wavelength_channel_t));
    if (!g->channels) { free(g); return NULL; }
    g->num_channels = num_channels;
    g->spacing = spacing;
    g->band = BAND_C;
    double start_freq = 191.35;
    double spacing_thz = (double)spacing / 1000.0;
    for (size_t i = 0; i < num_channels; i++) {
        double freq = start_freq + (double)i * spacing_thz;
        g->channels[i].channel_id = (uint32_t)(i+1);
        g->channels[i].center_frequency_thz = freq;
        g->channels[i].center_wavelength_nm = frequency_to_wavelength_nm(freq);
        g->channels[i].channel_spacing_ghz = (double)spacing;
        g->channels[i].bandwidth_ghz = (double)spacing * 0.8;
        g->channels[i].band = BAND_C;
    }
    g->start_frequency_thz = start_freq;
    g->end_frequency_thz = g->channels[num_channels-1].center_frequency_thz;
    return g;
}

void wdm_grid_print(const wavelength_grid_t *g)
{
    if (!g) return;
    printf("WDM Grid: %zu channels, %.0f GHz spacing ", g->num_channels, (double)g->spacing);
    for (size_t i = 0; i < g->num_channels; i++) {
        printf("  CH %u: %.4f THz (%.4f nm) ", g->channels[i].channel_id, g->channels[i].center_frequency_thz, g->channels[i].center_wavelength_nm);
    }
}

double compute_nf_from_nsp(double n_sp)
{
    /* NF(dB) = 10*log10(2*n_sp) for high-gain EDFA */
    if (n_sp <= 0) return 0.0;
    return 10.0 * log10(2.0 * n_sp);
}

double compute_nsp_from_nf(double nf_db)
{
    /* n_sp = 10^(NF/10)/2 */
    return pow(10.0, nf_db / 10.0) / 2.0;
}

double compute_osnr_from_ase_power(double signal_power_dbm, double ase_power_dbm)
{
    /* OSNR = P_signal / P_ASE (linear), return in dB */
    if (ase_power_dbm <= -200.0) return 99.0;
    return signal_power_dbm - ase_power_dbm;
}

int wdm_count_channels_in_band(const wavelength_grid_t *g, optical_band_t band)
{
    if (!g) return 0;
    int count = 0;
    for (size_t i = 0; i < g->num_channels; i++) { if (g->channels[i].band == band) count++; }
    return count;
}

double wdm_total_capacity_thz(const wavelength_grid_t *g)
{
    if (!g || g->num_channels == 0) return 0.0;
    return (g->end_frequency_thz - g->start_frequency_thz) + (double)g->spacing / 1000.0;
}

/* Dispersion-related computations */
double compute_cumulative_dispersion_ps_nm(double D_ps_nm_km, double length_km)
{
    return D_ps_nm_km * length_km;
}

double compute_dispersion_limit_km(double D_ps_nm_km, double bitrate_gbps, double pulse_width_ps)
{
    /* L = pulse_width / (D * delta_lambda)
       delta_lambda ~ 0.1 nm for 10G, 0.04 nm for 40G */
    if (D_ps_nm_km <= 0) return 1e6;
    double delta_lambda = 0.1 * (10.0/bitrate_gbps);
    return pulse_width_ps / (D_ps_nm_km * delta_lambda);
}

double compute_pmd_limit_km(double pmd_coeff, double bitrate_gbps)
{
    /* PMD limit: DGD_max = 0.1 * T_bit, DGD = pmd_coeff * sqrt(L) */
    if (pmd_coeff <= 0) return 1e6;
    double T_bit_ps = 1000.0 / bitrate_gbps;
    double dgd_max = 0.1 * T_bit_ps;
    double L = (dgd_max / pmd_coeff) * (dgd_max / pmd_coeff);
    return L;
}

double wavelength_to_optical_frequency_hz(double wavelength_nm)
{
    if (wavelength_nm <= 0) return 0;
    return SPEED_OF_LIGHT_VACUUM / (wavelength_nm * 1e-9);
}

void optical_amplifier_init(optical_amplifier_t *amp, amplifier_type_t type)
{
    if (!amp) return;
    memset(amp, 0, sizeof(*amp));
    amp->type = type;
    amp->operating_wavelength_min_nm = 1530.0;
    amp->operating_wavelength_max_nm = 1565.0;
    if (type == AMP_EDFA) { amp->gain_db = 20.0; amp->noise_figure_db = 5.0; amp->max_output_power_dbm = 20.0; }
    else if (type == AMP_RAMAN_FWD) { amp->gain_db = 15.0; amp->noise_figure_db = 0.0; }
}

/* Calculate optimal span length for a given OSNR target */
double optimal_span_length_km(double alpha_db_km, double target_osnr_db, double launch_pwr_dbm, double amp_nf_db)
{
    if (alpha_db_km <= 0) return 80.0;
    double noise_floor = -58.0;
    double max_span_loss = launch_pwr_dbm - target_osnr_db - amp_nf_db - noise_floor;
    if (max_span_loss <= 0) return 0;
    return max_span_loss / alpha_db_km;
}

/* Power equalization across WDM channels */
double wdm_power_per_channel_dbm(double total_power_dbm, uint32_t num_channels)
{
    if (num_channels == 0) return 0;
    return total_power_dbm - 10.0 * log10((double)num_channels);
}

double wdm_total_power_dbm(double per_channel_dbm, uint32_t num_channels)
{
    if (num_channels == 0) return 0;
    return per_channel_dbm + 10.0 * log10((double)num_channels);
}

double edfa_max_channels_for_flatness(double gain_flatness_db, double max_ripple_db)
{
    /* Approximate: more channels = more gain ripple */
    if (max_ripple_db <= 0) return 0;
    double channels = max_ripple_db / (gain_flatness_db + 0.01);
    return channels;
}

double raman_effective_noise_figure_db(const raman_params_t *ramp, double span_loss_db)
{
    /* Equivalent NF for distributed Raman: NF_eff = NF_Raman - loss/2 */
    if (!ramp) return 10.0;
    double nf_raman = ramp->noise_figure_effective_db;
    return nf_raman;
}

double hybrid_amplifier_nf_db(const edfa_params_t *edfa, const raman_params_t *raman)
{
    /* Hybrid EDFA+Raman: NF_total = NF_Raman + (NF_EDFA-1)/G_Raman */
    if (!edfa || !raman) return 10.0;
    double nf_raman_lin = pow(10.0, raman->noise_figure_effective_db / 10.0);
    double nf_edfa_lin = pow(10.0, edfa->noise_figure_db / 10.0);
    double g_raman_lin = pow(10.0, raman->on_off_gain_db / 10.0);
    if (g_raman_lin <= 1.0) return edfa->noise_figure_db;
    double nf_total_lin = nf_raman_lin + (nf_edfa_lin - 1.0) / g_raman_lin;
    return 10.0 * log10(nf_total_lin);
}

/* Optical power monitoring */
double wdm_required_edfa_gain_db(double span_loss_db, double margin_db)
{
    return span_loss_db + margin_db;
}

double wdm_max_channels_for_power_budget(double total_power_dbm, double per_ch_min_dbm, double amp_max_pwr_dbm)
{
    if (per_ch_min_dbm >= 0) return 0;
    double max_total_lin = pow(10.0, amp_max_pwr_dbm / 10.0);
    double min_ch_lin = pow(10.0, per_ch_min_dbm / 10.0);
    return floor(max_total_lin / min_ch_lin);
}

double wdm_spectral_slice_ghz_to_nm(double slice_ghz, double center_wavelength_nm)
{
    double center_freq = wavelength_to_frequency_thz(center_wavelength_nm);
    return center_wavelength_nm * center_wavelength_nm * (slice_ghz / 1000.0) / SPEED_OF_LIGHT_VACUUM * 1e6;
}

double wdm_min_channel_spacing_for_bitrate(double bitrate_gbps, modulation_format_t mod)
{
    double se;
    switch(mod) { case MODULATION_OOK: se=0.8;break; case MODULATION_QPSK: se=1.6;break; case MODULATION_16QAM: se=3.2;break; case MODULATION_64QAM: se=4.8;break; default: se=1.0; }
    double min_sp = bitrate_gbps/se;
    if (min_sp <= 12.5) return 12.5;
    if (min_sp <= 25.0) return 25.0;
    if (min_sp <= 50.0) return 50.0;
    if (min_sp <= 100.0) return 100.0;
    return 200.0;
}

double wdm_spectral_efficiency_total(double capacity_gbps, double spectrum_thz)
{ return (spectrum_thz>0) ? capacity_gbps/(spectrum_thz*1000.0) : 0.0; }

double wdm_nonlinear_threshold_power_dbm(double gamma, double leff_km, double n2)
{ return (gamma>0&&leff_km>0) ? 10.0*log10(1000.0/(gamma*leff_km)) : 30.0; }

double wdm_fiber_capacity_limit_shannon(double bw_thz, double osnr_db)
{ double osnr_lin=pow(10.0,osnr_db/10.0); return bw_thz*1000.0*log2(1.0+osnr_lin); }

void flex_grid_channel_init(flex_grid_channel_t *ch, uint32_t ncf, uint32_t sw)
{ if (!ch) return; memset(ch,0,sizeof(*ch)); ch->nominal_central_frequency_n=ncf; ch->slot_width_n=sw; }

double flex_grid_center_frequency_thz(const flex_grid_channel_t *ch)
{ return (ch) ? (193.1 + ch->nominal_central_frequency_n * 0.00625) : 0.0; }

double flex_grid_bandwidth_thz(const flex_grid_channel_t *ch)
{ return (ch) ? (ch->slot_width_n * 0.0125) : 0.0; }
