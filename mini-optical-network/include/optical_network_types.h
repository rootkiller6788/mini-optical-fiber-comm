#ifndef OPTICAL_NETWORK_TYPES_H
#define OPTICAL_NETWORK_TYPES_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>

typedef enum {
    TOPO_POINT_TO_POINT = 0, TOPO_LINEAR_CHAIN = 1, TOPO_RING = 2,
    TOPO_MESH = 3, TOPO_STAR = 4, TOPO_TREE = 5, TOPO_BUS = 6, TOPO_HYBRID = 7
} network_topology_t;

typedef enum { LAYER_OPTICAL_CHANNEL = 0, LAYER_OPTICAL_MULTIPLEX = 1, LAYER_OPTICAL_TRANSMISSION = 2 } optical_layer_t;

typedef enum { PROT_NONE = 0, PROT_ONE_PLUS_ONE = 1, PROT_ONE_TO_ONE = 2, PROT_ONE_TO_N = 3, PROT_SHARED_MESH = 4, PROT_UPSR = 5, PROT_BLSR_TWO_FIBER = 6, PROT_BLSR_FOUR_FIBER = 7 } protection_type_t;

typedef enum { RESTORE_PRIORITY_LOW = 0, RESTORE_PRIORITY_MEDIUM = 1, RESTORE_PRIORITY_HIGH = 2, RESTORE_PRIORITY_CRITICAL = 3 } restoration_priority_t;

typedef enum { SWITCH_ELECTRONIC = 0, SWITCH_THERMO_OPTIC = 1, SWITCH_MEMS = 2, SWITCH_LIQUID_CRYSTAL = 3, SWITCH_SOA_GATE = 4, SWITCH_ACOUSTO_OPTIC = 5 } switch_technology_t;

typedef enum { FEC_NONE = 0, FEC_RS_255_239 = 1, FEC_RS_255_247 = 2, FEC_LDPC = 3, FEC_SD_FEC = 4, FEC_HD_FEC = 5 } fec_type_t;

typedef enum { GRID_100_GHZ = 100, GRID_50_GHZ = 50, GRID_25_GHZ = 25, GRID_12_5_GHZ = 12 } dwdm_grid_spacing_t;

typedef enum { BAND_O = 0, BAND_E = 1, BAND_S = 2, BAND_C = 3, BAND_L = 4, BAND_U = 5 } optical_band_t;

typedef struct { uint32_t channel_id; double center_frequency_thz; double center_wavelength_nm; double channel_spacing_ghz; double bandwidth_ghz; optical_band_t band; } wavelength_channel_t;

typedef struct { wavelength_channel_t *channels; size_t num_channels; double start_frequency_thz; double end_frequency_thz; dwdm_grid_spacing_t spacing; optical_band_t band; } wavelength_grid_t;

typedef enum { NODE_TERMINAL = 0, NODE_OADM = 1, NODE_ROADM = 2, NODE_OXC = 3, NODE_AMPLIFIER = 4, NODE_REGENERATOR = 5 } optical_node_type_t;

typedef struct { uint32_t num_input_ports; uint32_t num_output_ports; uint32_t num_wavelengths_per_port; switch_technology_t technology; double switching_time_ms; double insertion_loss_db; double crosstalk_db; uint8_t is_colorless : 1; uint8_t is_directionless : 1; uint8_t is_contentionless : 1; uint8_t is_gridless : 1; uint8_t reserved : 4; } wavelength_switch_t;

typedef struct { uint32_t node_id; char name[32]; optical_node_type_t type; double latitude; double longitude; wavelength_switch_t switching; uint32_t num_ports; uint32_t *adjacent_nodes; double *link_lengths_km; size_t degree; } optical_node_t;

typedef enum { FIBER_G652_SSMF = 0, FIBER_G653_DSF = 1, FIBER_G654_CUTOFF = 2, FIBER_G655_NZDSF = 3, FIBER_G656_BROAD = 4, FIBER_G657_BEND = 5 } fiber_type_t;

typedef struct { uint32_t link_id; uint32_t src_node_id; uint32_t dst_node_id; double length_km; double attenuation_db_per_km; double attenuation_db; double chromatic_dispersion_ps_nm_km; double dispersion_slope_ps_nm2_km; double pmd_coeff_ps_sqrt_km; double nonlinear_coeff_per_w_km; double effective_area_um2; double splice_loss_db; uint32_t num_splices; double connector_loss_db; fiber_type_t fiber_type; } optical_link_t;

typedef struct { uint32_t srlg_id; char description[64]; uint32_t *link_ids; size_t num_links; } srlg_t;

typedef struct { optical_node_t *nodes; size_t num_nodes; optical_link_t *links; size_t num_links; srlg_t *srlgs; size_t num_srlgs; network_topology_t topology; char name[64]; int32_t **adjacency; double **distance_matrix; } optical_network_t;

typedef struct { uint32_t lightpath_id; uint32_t src_node_id; uint32_t dst_node_id; uint32_t wavelength_channel_id; double center_frequency_thz; uint32_t *node_path; size_t path_length_hops; uint32_t *link_path; double total_distance_km; double osnr_db; double ber; double q_factor_db; uint32_t bitrate_gbps; uint8_t is_protected : 1; uint8_t reserved : 7; } lightpath_t;

typedef enum { ODU0 = 0, ODU1 = 1, ODU2 = 2, ODU2E = 3, ODU3 = 4, ODU4 = 5, ODUFLEX = 6 } oduk_type_t;

typedef struct { oduk_type_t type; double nominal_bitrate_gbps; uint32_t payload_bytes_per_frame; double frame_period_us; double fec_overhead_percent; } oduk_container_t;

typedef struct { double osnr_db; double osnr_per_nm_db; double q_factor_linear; double q_factor_db; double ber; double eye_opening_percent; double jitter_rms_ps; double evm_percent; } signal_quality_t;

typedef struct { double n2_m2_per_W; double gamma_per_W_km; double effective_length_km; double nonlinear_phase_rad; double spm_broadening_ghz; double xpm_phase_shift_rad; double fwm_efficiency; } nonlinear_params_t;

typedef struct { uint32_t dst_node_id; uint32_t next_hop_node_id; uint32_t wavelength_channel_id; double path_cost; uint32_t *full_path_nodes; size_t path_length_hops; } routing_entry_t;

typedef struct { uint32_t node_id; routing_entry_t *entries; size_t num_entries; } routing_table_t;

/* API */
optical_network_t* optical_network_create(const char *name);
void optical_network_destroy(optical_network_t **net);
int optical_network_add_node(optical_network_t *net, const optical_node_t *node);
int optical_network_add_link(optical_network_t *net, const optical_link_t *link);
int optical_network_add_srlg(optical_network_t *net, const srlg_t *srlg);
int optical_network_build_topology(optical_network_t *net);
int optical_network_validate(const optical_network_t *net);
network_topology_t optical_network_detect_topology(const optical_network_t *net);
int optical_network_is_two_connected(const optical_network_t *net);
int optical_network_max_node_degree(const optical_network_t *net);
double optical_network_diameter_km(const optical_network_t *net);
int optical_network_count_components(const optical_network_t *net);
void optical_network_print_summary(const optical_network_t *net);
int optical_network_srlg_conflict(const optical_network_t *net, uint32_t l1, uint32_t l2);
uint32_t optical_network_index_to_node_id(const optical_network_t *net, size_t idx);
size_t optical_network_node_id_to_index(const optical_network_t *net, uint32_t id);


/* Network optimization targets */
typedef enum {
    OPT_MIN_COST = 0,
    OPT_MAX_CAPACITY = 1,
    OPT_MAX_SURVIVABILITY = 2,
    OPT_MIN_LATENCY = 3,
    OPT_GREEN_ENERGY = 4
} optimization_target_t;

/* Optical network planning constraints */
typedef struct {
    double max_span_length_km;
    double max_total_length_km;
    uint32_t max_hops;
    double min_osnr_db;
    double max_ber;
    uint32_t max_wavelengths_per_fiber;
    int require_two_connected;
} planning_constraints_t;

/* Traffic matrix */
typedef struct { double **demand_gbps; size_t num_nodes; } traffic_matrix_t;
traffic_matrix_t* traffic_matrix_create(size_t N);
void traffic_matrix_destroy(traffic_matrix_t *tm);
void traffic_matrix_set_demand(traffic_matrix_t *tm, size_t src, size_t dst, double gbps);
double traffic_matrix_total_demand(const traffic_matrix_t *tm);

/* Additional network APIs */
int optical_network_has_path(const optical_network_t *net, uint32_t src, uint32_t dst);
double optical_network_total_fiber_km(const optical_network_t *net);
double optical_network_average_degree(const optical_network_t *net);
int optical_network_find_link(const optical_network_t *net, uint32_t n1, uint32_t n2);
double optical_dijkstra_heap(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t **path, size_t *path_len);
double optical_network_total_capacity_thz_km(const optical_network_t *net, double spectrum_thz);
int optical_network_is_tree(const optical_network_t *net);
int optical_network_is_ring(const optical_network_t *net);
double optical_network_clustering_coefficient(const optical_network_t *net);
double optical_network_estimate_reach_km(const optical_network_t *net, uint32_t src, uint32_t dst, double launch_dbm, double rx_sens_dbm);
double optical_network_resilience_score(const optical_network_t *net);
int optical_network_count_bidirectional_links(const optical_network_t *net);
int optical_network_count_nodes_by_type(const optical_network_t *net, optical_node_type_t ntype);
double optical_network_average_link_length_km(const optical_network_t *net);
int optical_network_is_connected(const optical_network_t *net);
double optical_network_cost_estimate(const optical_network_t *net, double cost_per_km, double cost_per_node, double cost_per_amp);
double optical_network_spectral_efficiency_bps_hz(const optical_network_t *net, double total_capacity_gbps, double spectrum_thz);

#endif
