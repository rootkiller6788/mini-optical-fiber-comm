#ifndef WDM_SYSTEM_H
#define WDM_SYSTEM_H

#include "optical_network_types.h"

#define SPEED_OF_LIGHT_VACUUM 299792458.0
#define PLANCK_CONSTANT 6.62607015e-34
#define ITU_ANCHOR_FREQUENCY_THZ 193.10

typedef enum { OADM_DIR_EAST = 0, OADM_DIR_WEST = 1, OADM_DIR_NORTH = 2, OADM_DIR_SOUTH = 3 } oadm_direction_t;
typedef enum { OADM_PORT_LINE_IN = 0, OADM_PORT_LINE_OUT = 1, OADM_PORT_ADD = 2, OADM_PORT_DROP = 3, OADM_PORT_EXPRESS = 4 } oadm_port_type_t;

typedef struct { uint32_t node_id; oadm_direction_t direction; uint32_t *add_wavelength_ids; size_t num_add; uint32_t *drop_wavelength_ids; size_t num_drop; uint32_t *express_wavelength_ids; size_t num_express; double add_loss_db; double drop_loss_db; double express_loss_db; } oadm_config_t;

typedef struct { uint32_t node_id; uint32_t *wavelength_output_port; size_t num_wavelengths; uint32_t num_ports; double wss_insertion_loss_db; double port_isolation_db; uint32_t switching_granularity_ghz; } roadm_wss_config_t;

typedef enum { AMP_EDFA = 0, AMP_EDFA_L = 1, AMP_RAMAN_FWD = 2, AMP_RAMAN_BWD = 3, AMP_SOA = 4, AMP_HYBRID = 5 } amplifier_type_t;

typedef struct { amplifier_type_t type; double gain_db; double saturated_output_power_dbm; double noise_figure_db; double spontaneous_emission_factor; double operating_wavelength_min_nm; double operating_wavelength_max_nm; double gain_flatness_db; double gain_tilt_db_per_thz; double pump_power_mw; double pump_wavelength_nm; } edfa_params_t;

typedef struct { amplifier_type_t type; double on_off_gain_db; double noise_figure_effective_db; uint32_t num_pumps; double *pump_wavelengths_nm; double *pump_powers_mw; double raman_gain_coefficient_per_W_km; } raman_params_t;

typedef struct { amplifier_type_t type; double gain_db; double noise_figure_db; double max_output_power_dbm; double operating_wavelength_min_nm; double operating_wavelength_max_nm; edfa_params_t edfa; raman_params_t raman; } optical_amplifier_t;

typedef struct { uint32_t num_channels; uint32_t *channel_ids; double channel_spacing_ghz; double insertion_loss_db; double channel_isolation_db; double passband_ripple_db; double center_freq_offset_ghz; } wdm_mux_config_t;

typedef struct { wdm_mux_config_t mux; wdm_mux_config_t demux; optical_amplifier_t *booster_amp; optical_amplifier_t *preamp; optical_amplifier_t **inline_amps; size_t num_inline_amps; double span_length_km; } wdm_terminal_config_t;

/* API */
double frequency_to_wavelength_nm(double freq_thz);
double wavelength_to_frequency_thz(double wl_nm);
wavelength_grid_t* wdm_grid_create(dwdm_grid_spacing_t sp, uint32_t start_ch, size_t nch);
void wdm_grid_destroy(wavelength_grid_t *g);
uint32_t wdm_get_channel_id(double freq_thz, dwdm_grid_spacing_t sp);
int wdm_is_on_grid(double freq_thz, dwdm_grid_spacing_t sp, double tol_ghz);
void oadm_config_init(oadm_config_t *c, uint32_t nid);
int oadm_add_wavelength(oadm_config_t *c, uint32_t ch);
int oadm_drop_wavelength(oadm_config_t *c, uint32_t ch);
void roadm_wss_config_init(roadm_wss_config_t *c, uint32_t nid, uint32_t np, uint32_t nw);
int roadm_wss_set_route(roadm_wss_config_t *c, uint32_t widx, uint32_t oport);
void roadm_wss_config_destroy(roadm_wss_config_t *c);
void edfa_params_init(edfa_params_t *a, double g_db, double nf_db);
double edfa_ase_noise_power_dbm(const edfa_params_t *a, double pin_dbm, double bw_nm);
double edfa_saturated_gain_db(const edfa_params_t *a, double pin_dbm);
double raman_on_off_gain_db(const raman_params_t *rp, double len_km, double alpha, double aeff);
void wdm_mux_config_init(wdm_mux_config_t *c, uint32_t nch, double sp_ghz);
int wdm_mux_validate(const wdm_mux_config_t *c);
void wdm_mux_config_destroy(wdm_mux_config_t *c);
double wdm_mux_total_loss_db(const wdm_mux_config_t *mux, const wdm_mux_config_t *demux);

#endif
/* Additional WDM APIs */
wavelength_grid_t* wdm_grid_create_cband(dwdm_grid_spacing_t sp, uint32_t nch);
void wdm_grid_print(const wavelength_grid_t *g);
double compute_nf_from_nsp(double n_sp);
double compute_nsp_from_nf(double nf_db);
double compute_osnr_from_ase_power(double sig_dbm, double ase_dbm);
int wdm_count_channels_in_band(const wavelength_grid_t *g, optical_band_t band);
double wdm_total_capacity_thz(const wavelength_grid_t *g);
double compute_cumulative_dispersion_ps_nm(double D, double L);
double compute_dispersion_limit_km(double D, double br, double pw);
double compute_pmd_limit_km(double pmd, double br);
double wavelength_to_optical_frequency_hz(double wl);
void optical_amplifier_init(optical_amplifier_t *a, amplifier_type_t t);
double optimal_span_length_km(double alpha, double osnr, double pwr, double nf_db);

/* Flex-grid channel definition (ITU-T G.694.1 Edition 2) */
typedef struct {
    uint32_t nominal_central_frequency_n;
    uint32_t slot_width_n;
    uint32_t channel_id;
} flex_grid_channel_t;

void flex_grid_channel_init(flex_grid_channel_t *ch, uint32_t ncf, uint32_t sw);
double flex_grid_center_frequency_thz(const flex_grid_channel_t *ch);
double flex_grid_bandwidth_thz(const flex_grid_channel_t *ch);
