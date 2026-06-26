#ifndef OPTICAL_LINK_BUDGET_H
#define OPTICAL_LINK_BUDGET_H
#include "optical_network_types.h"
#define REFERENCE_BANDWIDTH_NM 0.1
#define BOLTZMANN_CONSTANT 1.380649e-23
#define ELECTRON_CHARGE 1.602176634e-19
typedef enum { MODULATION_OOK = 0, MODULATION_DPSK = 1, MODULATION_DQPSK = 2, MODULATION_QPSK = 3, MODULATION_8QAM = 4, MODULATION_16QAM = 5, MODULATION_64QAM = 6, MODULATION_256QAM = 7 } modulation_format_t;
typedef struct { modulation_format_t format; double spectral_efficiency_bps_per_hz; double required_osnr_db; double required_osnr_db_1e_2; double required_osnr_db_1e_15; double net_coding_gain_db; uint32_t bits_per_symbol; double sensitivity_at_ber_1e_3_dbm; } modulation_scheme_t;
typedef struct { double launch_power_dbm; double received_power_dbm; double total_attenuation_db; double dispersion_penalty_db; double pmd_penalty_db; double nonlinear_penalty_db; double aging_margin_db; double repair_margin_db; double total_margin_db; double system_margin_db; double max_reach_km; int link_budget_ok; } link_budget_t;
typedef struct { double span_length_km; double span_attenuation_db; double amplifier_gain_db; double amplifier_noise_figure_db; uint32_t num_spans; } span_config_t;
double compute_osnr_per_channel_dbm(double launch_dbm, double span_loss_db, double amp_nf_db, uint32_t num_spans, double bw_nm);
double compute_osnr_accumulated_db(double per_span_osnr_db, uint32_t num_spans);
double osnr_to_q_factor_linear(double osnr_linear, double bw_nm, double bitrate_gbps, modulation_format_t mod);
double q_factor_to_ber(double q_linear);
double ber_to_q_factor(double ber);
double osnr_from_ber(double ber, modulation_format_t mod);
double compute_thermal_noise_dbm(double bw_hz, double temp_k);
double compute_shot_noise_dbm(double photocurrent_a, double bw_hz);
double compute_ase_noise_dbm(double n_sp, double gain_lin, double bw_hz, double freq_hz);
double compute_dispersion_penalty_db(double residual_disp_ps_nm, double bitrate_gbps, double wl_nm);
double compute_pmd_penalty_db(double dgd_ps, double bit_period_ps);
double compute_nonlinear_penalty_db(double launch_dbm, double gamma, double leff_km, uint32_t nch);
double compute_max_reach_km(double launch_dbm, double rx_sens_dbm, double alpha_db_km, double splice_loss_db, uint32_t nsplices, double margin_db);
void link_budget_compute(link_budget_t *b, double launch_dbm, double len_km, double alpha, const span_config_t *spans, modulation_format_t mod, double bitrate);
void link_budget_print(const link_budget_t *b);
void modulation_scheme_init(modulation_scheme_t *s, modulation_format_t f);
void modulation_scheme_print(const modulation_scheme_t *s);
double compute_nonlinear_phase_shift(double gamma, double pwr_w, double leff_km);
double compute_fwm_efficiency(double ch_sp_ghz, double disp_ps_nm_km, double wl_nm, double alpha_db_km);
double compute_stimulated_brillouin_threshold_w(double aeff_um2, double len_km, double gb, double lw_mhz);
#endif
/* Additional link budget APIs */
double compute_receiver_sensitivity_dbm(double br, double wl, double resp);
double compute_chromatic_dispersion_ps_nm(const optical_link_t *l);
double compute_pmd_dgd_ps(const optical_link_t *l);
double compute_effective_length_km(double alpha, double L);
double compute_signal_power_after_distance(double pwr, double alpha, double d);
double compute_received_osnr_dbm(double pwr, double loss, double nf, double bw, double freq);

/* Extended optical performance monitoring */
typedef struct {
    double pre_fec_ber;
    double post_fec_ber;
    double q_factor_db;
    double osnr_db;
    double chromatic_dispersion_ps_nm;
    double dgd_ps;
    double input_power_dbm;
    double output_power_dbm;
    int signal_degraded;
    int signal_failed;
} optical_performance_monitor_t;

typedef struct {
    double loss_event_rate_per_hour;
    double errored_seconds_ratio;
    double severely_errored_seconds_ratio;
    double unavailable_seconds_ratio;
    double background_block_error_ratio;
} g826_metrics_t;

void opm_init(optical_performance_monitor_t *opm);
int opm_evaluate(const optical_performance_monitor_t *opm, double degrade_threshold_db, double fail_threshold_db);
void g826_metrics_reset(g826_metrics_t *m);
void g826_metrics_accumulate(g826_metrics_t *m, double ber, double measurement_interval_s);
void g826_metrics_print(const g826_metrics_t *m);
