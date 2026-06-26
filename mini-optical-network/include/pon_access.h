#ifndef PON_ACCESS_H
#define PON_ACCESS_H
#include "optical_network_types.h"
typedef enum { PON_GPON = 0, PON_EPON = 1, PON_XGPON = 2, PON_XGSPON = 3, PON_NGPON2 = 4, PON_25GPON = 5, PON_50GPON = 6 } pon_standard_t;
typedef enum { ONU_INITIAL = 0, ONU_DISCOVERED = 1, ONU_RANGING = 2, ONU_OPERATION = 3, ONU_POPUP = 4, ONU_EMERGENCY = 5 } onu_state_t;
typedef enum { TCONT_TYPE_1 = 0, TCONT_TYPE_2 = 1, TCONT_TYPE_3 = 2, TCONT_TYPE_4 = 3, TCONT_TYPE_5 = 4 } tcont_type_t;
typedef struct { uint32_t alloc_id; tcont_type_t type; double fixed_bandwidth_bps; double assured_bandwidth_bps; double maximum_bandwidth_bps; double allocated_bytes_per_frame; uint32_t service_interval_frames; } tcont_t;
typedef struct { uint32_t onu_id; onu_state_t state; double round_trip_delay_us; double equalization_delay_us; double optical_power_dbm; double distance_km; tcont_t *tconts; size_t num_tconts; double upstream_bitrate_gbps; double downstream_bitrate_gbps; uint32_t serial_number[4]; } onu_t;
typedef struct { uint32_t node_id; double launch_power_dbm; double receiver_sensitivity_dbm; double overload_power_dbm; pon_standard_t standard; double downstream_bitrate_gbps; double upstream_bitrate_gbps; double downstream_wavelength_nm; double upstream_wavelength_nm; } olt_t;
typedef struct { double split_ratio; double insertion_loss_db; double uniformity_db; uint32_t num_ports; } optical_splitter_t;
typedef struct { olt_t olt; onu_t *onus; size_t num_onus; optical_splitter_t splitter; double feeder_fiber_km; double distribution_fiber_km; double drop_fiber_max_km; double total_fiber_km; pon_standard_t standard; } pon_network_t;
typedef struct { uint32_t onu_id; double start_time_us; double duration_us; double granted_bytes; uint32_t tcont_id; } upstream_burst_t;
typedef struct { uint32_t frame_number; double frame_duration_us; upstream_burst_t *bursts; size_t num_bursts; double total_allocated_bytes; double guard_time_us; double preamble_time_us; } upstream_frame_map_t;
void pon_network_init(pon_network_t *pon, pon_standard_t std);
void pon_network_destroy(pon_network_t *pon);
int pon_add_onu(pon_network_t *pon, const onu_t *onu);
int pon_remove_onu(pon_network_t *pon, uint32_t onu_id);
double pon_power_budget_db(const pon_network_t *pon);
int pon_power_budget_ok(const pon_network_t *pon, double margin_db);
double pon_max_reach_km(const pon_network_t *pon, double margin_db);
double pon_max_split_ratio(const pon_network_t *pon, double margin_db);
double onu_distance_from_rtt(double rtt_us);
double onu_rtt_from_distance(double dist_km);
int dba_allocate_fixed(pon_network_t *pon, upstream_frame_map_t *map, double frame_dur_us);
int dba_allocate_status_reporting(pon_network_t *pon, upstream_frame_map_t *map, const double *queue_bytes, size_t n_onus, double frame_dur_us);
void upstream_frame_map_init(upstream_frame_map_t *map, uint32_t frame_num, double frame_dur_us);
void upstream_frame_map_destroy(upstream_frame_map_t *map);
double dba_unallocated_bandwidth_bps(const upstream_frame_map_t *map);
double dba_bandwidth_utilization(const upstream_frame_map_t *map, double total_cap_bps);
void olt_init(olt_t *olt, pon_standard_t std);
void onu_init(onu_t *onu, uint32_t onu_id, double dist_km, pon_standard_t std);
void tcont_init(tcont_t *tcont, tcont_type_t type, double assured_bps, double max_bps);
#endif
/* Additional PON APIs */
int onu_state_transition(onu_t *onu, onu_state_t ns);
const char* onu_state_string(onu_state_t s);
double onu_downstream_arrival_us(double tx_us, double dist_km);
double onu_equalization_delay_us(double max_rtt, double rtt);
int onu_verify_serial(const uint32_t sn[4], const uint32_t exp[4]);
uint32_t gpon_key_index(uint32_t frame_num);
void pon_network_print(const pon_network_t *pon);
double pon_upstream_efficiency(const pon_network_t *pon);
double pon_received_power_dbm(const pon_network_t *pon, double dist);
int pon_validate(const pon_network_t *pon);
double gpon_downstream_frame_bytes(pon_standard_t std);

/* XG-PON and NG-PON2 extensions */
typedef struct {
    double twdm_channel_spacing_ghz;
    uint32_t num_twdm_channels;
    double per_channel_bitrate_gbps;
    double tunable_laser_tuning_time_us;
} twdm_pon_params_t;

void twdm_pon_params_init(twdm_pon_params_t *p, uint32_t nch);
double twdm_total_capacity_gbps(const twdm_pon_params_t *p);

/* PON wavelength plan */
typedef struct {
    double ds_wavelength_nm;
    double us_wavelength_nm;
    double video_overlay_wavelength_nm;
    double otdr_wavelength_nm;
} pon_wavelength_plan_t;

void pon_wavelength_plan_init(pon_wavelength_plan_t *wp, pon_standard_t std);
int pon_wavelength_plan_validate(const pon_wavelength_plan_t *wp);
