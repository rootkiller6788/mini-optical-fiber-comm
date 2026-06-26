/**
 * @file amplifier_chain.c
 * @brief Cascaded amplifier chain modeling for DWDM systems
 * Ref: Agrawal Ch.7; Zyskind et al., OFT IV-A, 2002; ITU-T G.692
 * Knowledge: L2(span design), L6(chain optimization), L7(DWDM chains),
 *   L8(nonlinearity management, transient control)
 */

#include "amplifier_chain.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

void oa_chain_init_uniform(OAChain* chain,
    int num_spans, double span_length_km,
    double fiber_loss_db_per_km) {
    int i;
    if (!chain || num_spans < 1 || num_spans > OA_CHAIN_MAX_SPANS) return;
    memset(chain, 0, sizeof(OAChain));
    chain->num_spans = num_spans;
    chain->num_nodes = num_spans + 1;
    for (i = 0; i < num_spans; i++) {
        chain->spans[i].fiber_length_km = span_length_km;
        chain->spans[i].fiber_loss_db_per_km = fiber_loss_db_per_km;
        chain->spans[i].fiber_loss_total_db = span_length_km * fiber_loss_db_per_km;
        chain->spans[i].fiber_dispersion_ps_nm_km = 17.0;
        chain->spans[i].fiber_dispersion_total_ps_nm =
            span_length_km * 17.0;
        chain->spans[i].fiber_nonlinear_coeff = 1.3;
        chain->spans[i].fiber_a_eff_um2 = 80.0;
        chain->spans[i].connector_loss_db = 0.3;
        chain->spans[i].splice_loss_db = 0.1;
        chain->spans[i].margin_db = 3.0;
        chain->total_length_km += span_length_km;
        chain->total_loss_db += chain->spans[i].fiber_loss_total_db
            + chain->spans[i].connector_loss_db
            + chain->spans[i].splice_loss_db;
    }
    chain->num_channels = 80;
    chain->channel_power_launch_dbm = 0.0;
    chain->wavelength_start_nm = 1529.0;
    chain->wavelength_end_nm = 1561.0;
    chain->channel_spacing_ghz = 50.0;
    chain->bit_rate_gbps = 100.0;
    chain->modulation_format_factor = 1.0;
}

void oa_chain_init_custom(OAChain* chain,
    int num_spans, const double* span_lengths_km,
    double fiber_loss_db_per_km) {
    int i;
    if (!chain || !span_lengths_km || num_spans < 1
        || num_spans > OA_CHAIN_MAX_SPANS) return;
    memset(chain, 0, sizeof(OAChain));
    chain->num_spans = num_spans;
    chain->num_nodes = num_spans + 1;
    for (i = 0; i < num_spans; i++) {
        chain->spans[i].fiber_length_km = span_lengths_km[i];
        chain->spans[i].fiber_loss_db_per_km = fiber_loss_db_per_km;
        chain->spans[i].fiber_loss_total_db =
            span_lengths_km[i] * fiber_loss_db_per_km;
        chain->spans[i].fiber_dispersion_ps_nm_km = 17.0;
        chain->spans[i].fiber_dispersion_total_ps_nm =
            span_lengths_km[i] * 17.0;
        chain->spans[i].fiber_nonlinear_coeff = 1.3;
        chain->spans[i].fiber_a_eff_um2 = 80.0;
        chain->spans[i].connector_loss_db = 0.3;
        chain->spans[i].splice_loss_db = 0.1;
        chain->spans[i].margin_db = 3.0;
        chain->total_length_km += span_lengths_km[i];
        chain->total_loss_db += chain->spans[i].fiber_loss_total_db
            + 0.4;
    }
    chain->num_channels = 80;
    chain->channel_power_launch_dbm = 0.0;
    chain->wavelength_start_nm = 1529.0;
    chain->wavelength_end_nm = 1561.0;
    chain->channel_spacing_ghz = 50.0;
    chain->bit_rate_gbps = 100.0;
    chain->modulation_format_factor = 1.0;
}

void oa_chain_set_amplifiers(OAChain* chain,
    OAAmplifierType amp_type, double gain_db,
    int gain_mode) {
    int i;
    if (!chain || chain->num_nodes <= 0) return;
    for (i = 0; i < chain->num_nodes; i++) {
        chain->nodes[i].amp_type = amp_type;
        chain->nodes[i].role = (i == 0) ? OA_NODE_BOOSTER
            : (i == chain->num_nodes - 1) ? OA_NODE_PREAMP
            : OA_NODE_INLINE;
        chain->nodes[i].set_gain_db = gain_db;
        chain->nodes[i].actual_gain_db = gain_db;
        chain->nodes[i].noise_model.noise_figure_db = 5.0;
        chain->nodes[i].noise_model.noise_figure_linear =
            pow(10.0, 5.0 / 10.0);
        chain->nodes[i].noise_model.n_sp = 1.6;
        chain->nodes[i].has_dcm = 0;
        chain->nodes[i].dcm_loss_db = 0.0;
        (void)gain_mode;
    }
}

void oa_chain_set_amplifiers_per_node(OAChain* chain,
    OAAmplifierType amp_type,
    const double* gains_db, int num_nodes) {
    int i;
    if (!chain || !gains_db || num_nodes <= 0) return;
    for (i = 0; i < num_nodes && i < chain->num_nodes; i++) {
        chain->nodes[i].amp_type = amp_type;
        chain->nodes[i].set_gain_db = gains_db[i];
        chain->nodes[i].actual_gain_db = gains_db[i];
        chain->nodes[i].noise_model.noise_figure_db = 5.0;
        chain->nodes[i].noise_model.noise_figure_linear =
            pow(10.0, 5.0 / 10.0);
        chain->nodes[i].noise_model.n_sp = 1.6;
    }
}

int oa_chain_power_evolution(const OAChain* chain,
    double launch_power_dbm, double* power_trace_dbm) {
    int i;
    double p;
    if (!chain || !power_trace_dbm) return -1;
    p = launch_power_dbm;
    power_trace_dbm[0] = p;
    for (i = 0; i < chain->num_spans; i++) {
        p -= chain->spans[i].fiber_loss_total_db
            + chain->spans[i].connector_loss_db
            + chain->spans[i].splice_loss_db;
        p += chain->nodes[i + 1].actual_gain_db;
        power_trace_dbm[i + 1] = p;
    }
    return 0;
}

double oa_chain_osnr_cascade(const OAChain* chain,
    double launch_power_dbm_per_channel) {
    int i;
    double h_nu, delta_nu, p_launch_w, osnr_inv;
    if (!chain || chain->num_spans <= 0) return 0.0;
    h_nu = OA_H_PLANCK * OA_FREQ_1550NM;
    delta_nu = OA_OSNR_REF_BW_HZ;
    p_launch_w = pow(10.0, (launch_power_dbm_per_channel - 30.0) / 10.0);
    osnr_inv = 0.0;
    for (i = 0; i < chain->num_nodes; i++) {
        double t_span = (i == 0) ? 1.0
            : pow(10.0, -(chain->spans[i - 1].fiber_loss_total_db
                + chain->spans[i - 1].connector_loss_db
                + chain->spans[i - 1].splice_loss_db) / 10.0);
        double NF_lin = chain->nodes[i].noise_model.noise_figure_linear;
        double ase_psd = NF_lin * h_nu / 2.0
            * (chain->nodes[i].gain_model.small_signal_gain_linear - 1.0);
        double p_sig_at_amp = p_launch_w * t_span;
        if (p_sig_at_amp > 0.0 && chain->nodes[i].gain_model.small_signal_gain_linear > 1.0)
            osnr_inv += (ase_psd * delta_nu)
                / (p_sig_at_amp * chain->nodes[i].gain_model.small_signal_gain_linear);
    }
    return (osnr_inv > 0.0) ? 10.0 * log10(1.0 / osnr_inv) : 50.0;
}

double oa_chain_optimal_launch_power(const OAChain* chain,
    double nonlinear_coeff_per_km_per_w,
    double* optimal_osnr_db) {
    double p_low, p_high, p_mid, osnr_low, osnr_high, osnr_mid;
    double nl_penalty_low, nl_penalty_high, nl_penalty_mid;
    int iter;
    if (!chain) return 0.0;
    p_low = -10.0; p_high = 10.0;
    for (iter = 0; iter < 30; iter++) {
        p_mid = (p_low + p_high) / 2.0;
        osnr_low = oa_chain_osnr_cascade(chain, p_low);
        osnr_high = oa_chain_osnr_cascade(chain, p_high);
        nl_penalty_low = nonlinear_coeff_per_km_per_w * pow(10.0, p_low / 10.0)
            * chain->num_spans;
        nl_penalty_high = nonlinear_coeff_per_km_per_w * pow(10.0, p_high / 10.0)
            * chain->num_spans;
        if ((osnr_high - nl_penalty_high) > (osnr_low - nl_penalty_low))
            p_low = p_mid;
        else
            p_high = p_mid;
    }
    osnr_mid = oa_chain_osnr_cascade(chain, p_mid);
    nl_penalty_mid = nonlinear_coeff_per_km_per_w * pow(10.0, p_mid / 10.0)
        * chain->num_spans;
    if (optimal_osnr_db) *optimal_osnr_db = osnr_mid - nl_penalty_mid;
    return p_mid;
}

double oa_chain_maximum_reach(const OAChain* chain,
    double target_osnr_db, double launch_power_dbm) {
    double osnr_current;
    if (!chain) return 0.0;
    osnr_current = oa_chain_osnr_cascade(chain, launch_power_dbm);
    if (osnr_current >= target_osnr_db) return chain->total_length_km;
    return chain->total_length_km * target_osnr_db
        / fmax(osnr_current, 1e-6);
}

double oa_chain_system_margin(const OAChain* chain,
    double launch_power_dbm, double required_osnr_db) {
    double osnr_recv;
    if (!chain) return 0.0;
    osnr_recv = oa_chain_osnr_cascade(chain, launch_power_dbm);
    return osnr_recv - required_osnr_db;
}

double oa_chain_gain_ripple_accumulation(
    double per_amp_ripple_db, int num_amplifiers) {
    return per_amp_ripple_db * (double)num_amplifiers;
}

double oa_chain_transient_excursion_db(
    int num_channels_before, int num_channels_after,
    double saturation_depth_db, double tau_edfa_ms,
    double* chain_response_time_ms) {
    double fraction_remaining, power_excursion;
    if (num_channels_before <= 0) return 0.0;
    fraction_remaining = (double)num_channels_after
        / (double)num_channels_before;
    power_excursion = saturation_depth_db
        * (1.0 - fraction_remaining);
    if (chain_response_time_ms)
        *chain_response_time_ms = tau_edfa_ms * 3.0;
    return power_excursion;
}

int oa_chain_optimum_num_spans(double total_distance_km,
    double max_span_length_km, double min_span_length_km,
    double cost_per_amp, double cost_per_fiber_km) {
    int n_min, n_max, n_best, n;
    double cost_best, cost;
    if (total_distance_km <= 0.0 || max_span_length_km <= 0.0
        || min_span_length_km <= 0.0) return 1;
    n_min = (int)ceil(total_distance_km / max_span_length_km);
    n_max = (int)floor(total_distance_km / min_span_length_km);
    if (n_min < 1) n_min = 1;
    if (n_max < n_min) n_max = n_min;
    n_best = n_min;
    cost_best = 1e100;
    for (n = n_min; n <= n_max && n <= 100; n++) {
        cost = (n + 1) * cost_per_amp + total_distance_km * cost_per_fiber_km;
        if (cost < cost_best) { cost_best = cost; n_best = n; }
    }
    return n_best;
}

void oa_chain_print_summary(const OAChain* chain) {
    if (!chain) return;
    printf("=== Amplifier Chain Summary ===\n");
    printf("Spans: %d, Total length: %.1f km, Total loss: %.1f dB\n",
        chain->num_spans, chain->total_length_km, chain->total_loss_db);
    printf("Channels: %d, Launch power: %.1f dBm/ch\n",
        chain->num_channels, chain->channel_power_launch_dbm);
    printf("Wavelength range: %.1f - %.1f nm, Spacing: %.1f GHz\n",
        chain->wavelength_start_nm, chain->wavelength_end_nm,
        chain->channel_spacing_ghz);
    printf("Bit rate: %.1f Gbps\n", chain->bit_rate_gbps);
}

int oa_chain_validate(const OAChain* chain) {
    int i;
    if (!chain) return 0;
    if (chain->num_spans < 1 || chain->num_spans > OA_CHAIN_MAX_SPANS)
        return 0;
    if (chain->num_nodes != chain->num_spans + 1) return 0;
    for (i = 0; i < chain->num_spans; i++) {
        if (chain->spans[i].fiber_length_km <= 0.0) return 0;
        if (chain->spans[i].fiber_loss_db_per_km <= 0.0) return 0;
    }
    return 1;
}
