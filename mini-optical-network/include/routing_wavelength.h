#ifndef ROUTING_WAVELENGTH_H
#define ROUTING_WAVELENGTH_H

#include "optical_network_types.h"

typedef enum { ROUTE_FIXED = 0, ROUTE_FIXED_ALTERNATE = 1, ROUTE_ADAPTIVE = 2, ROUTE_LEAST_LOADED = 3, ROUTE_CONSTRAINT_BASED = 4 } routing_strategy_t;
typedef enum { WA_FIRST_FIT = 0, WA_RANDOM = 1, WA_MOST_USED = 2, WA_LEAST_USED = 3, WA_MAX_SUM = 4, WA_RELATIVE_CAPACITY = 5 } wavelength_assignment_t;

typedef struct { uint32_t src_node_id; uint32_t dst_node_id; uint32_t bitrate_gbps; uint32_t requested_wavelengths; restoration_priority_t priority; } rwa_request_t;
typedef struct { lightpath_t *lightpaths; size_t num_lightpaths; int success; double total_osnr_db; double max_ber; } rwa_solution_t;
typedef struct { uint8_t **available; size_t num_wavelengths; size_t num_links; } wavelength_availability_t;

double optical_dijkstra_shortest_path(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t **path, size_t *path_len);
int optical_yen_ksp(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t K, uint32_t ***paths, size_t **path_lens, double **costs);
int optical_floyd_warshall(const optical_network_t *net, double **dist, int32_t **next);
double optical_osnr_weighted_path(const optical_network_t *net, uint32_t src, uint32_t dst, double ch_pwr_dbm, double amp_nf_db, uint32_t **path, size_t *path_len);
wavelength_availability_t* wavelength_availability_create(size_t nw, size_t nl);
void wavelength_availability_destroy(wavelength_availability_t *wa);
int wavelength_is_available_along_path(const wavelength_availability_t *wa, uint32_t wl, const uint32_t *lp, size_t nl);
void wavelength_reserve_along_path(wavelength_availability_t *wa, uint32_t wl, const uint32_t *lp, size_t nl);
void wavelength_release_along_path(wavelength_availability_t *wa, uint32_t wl, const uint32_t *lp, size_t nl);
int wavelength_assign_first_fit(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw);
int wavelength_assign_random(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw);
int wavelength_assign_most_used(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw);
int wavelength_assign_least_used(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw);
rwa_solution_t* rwa_solve(const optical_network_t *net, wavelength_availability_t *wa, const rwa_request_t *req);
void rwa_solution_destroy(rwa_solution_t *sol);
double rwa_blocking_probability(size_t nw, size_t nused, double traffic_erlang);
#endif
/* Additional RWA APIs */
int wavelength_count_available_on_path(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw);
routing_table_t* optical_routing_table_build(const optical_network_t *net, uint32_t node_id);
void optical_routing_table_destroy(routing_table_t *rt);
void optical_routing_table_print(const routing_table_t *rt);
int path_compare_length(const uint32_t *p1, size_t l1, const uint32_t *p2, size_t l2);

/* Wavelength conversion capability */
typedef enum {
    WC_NONE = 0,
    WC_FULL = 1,
    WC_LIMITED = 2,
    WC_SPARSE = 3
} wavelength_conversion_t;

typedef struct {
    uint32_t node_id;
    wavelength_conversion_t capability;
    uint32_t *convertible_from;
    size_t num_from;
    uint32_t *convertible_to;
    size_t num_to;
    double conversion_penalty_db;
} wavelength_converter_t;

void wavelength_converter_init(wavelength_converter_t *wc, uint32_t nid, wavelength_conversion_t cap);
int wavelength_converter_can_convert(const wavelength_converter_t *wc, uint32_t from_wl, uint32_t to_wl);
void wavelength_converter_destroy(wavelength_converter_t *wc);

/* Impairment-aware RWA */
double rwa_impairment_score(const optical_network_t *net, const lightpath_t *lp);
int rwa_is_feasible_osnr(const lightpath_t *lp, double min_osnr_db);
