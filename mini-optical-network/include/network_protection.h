#ifndef NETWORK_PROTECTION_H
#define NETWORK_PROTECTION_H
#include "optical_network_types.h"
typedef enum { APS_IDLE = 0, APS_NORMAL = 1, APS_SWITCH_REQUEST = 2, APS_SWITCHED = 3, APS_WAIT_TO_RESTORE = 4, APS_FAILED = 5 } aps_state_t;
typedef enum { APS_REASON_NONE = 0, APS_REASON_SIGNAL_FAIL = 1, APS_REASON_SIGNAL_DEGRADE = 2, APS_REASON_MANUAL_SWITCH = 3, APS_REASON_FORCED_SWITCH = 4, APS_REASON_WAIT_TO_RESTORE = 5, APS_REASON_EXERCISE = 6 } aps_switch_reason_t;
typedef struct { uint32_t group_id; protection_type_t type; uint32_t working_path_id; uint32_t protection_path_id; aps_state_t state; aps_switch_reason_t last_switch_reason; double switch_time_ms; double recovery_time_ms; int revertive; double wtr_timeout_sec; double holdoff_time_ms; } aps_protection_group_t;
typedef struct { uint32_t node_id; uint32_t *disjoint_path; size_t disjoint_path_hops; double path_cost_km; uint32_t *srlg_ids_to_avoid; size_t num_avoided_srlgs; int successfully_found; } protection_path_t;
typedef struct { double availability_percent; double mtbf_hours; double mttr_hours; double downtime_minutes_per_year; double unavailability_seconds_per_year; double cable_cut_rate_per_km_year; double node_failure_rate_per_year; } availability_metrics_t;
void aps_protection_group_init(aps_protection_group_t *g, protection_type_t t);
int aps_trigger_switch(aps_protection_group_t *g, aps_switch_reason_t r);
int aps_restore_working(aps_protection_group_t *g);
const char* aps_state_string(aps_state_t s);
const char* aps_reason_string(aps_switch_reason_t r);
int compute_disjoint_path(const optical_network_t *net, uint32_t src, uint32_t dst, const uint32_t *wp, size_t wplen, protection_path_t *res);
int compute_srlg_disjoint_path(const optical_network_t *net, uint32_t src, uint32_t dst, const uint32_t *wp, size_t wplen, protection_path_t *res);
availability_metrics_t compute_availability_metrics(double len_km, uint32_t nnodes, uint32_t nlinks, protection_type_t prot, double mttr_h);
double compute_protection_availability(double unprot_avail, protection_type_t prot, double sw_time_sec);
void availability_metrics_print(const availability_metrics_t *am);
int ring_protection_upsr_switch(const optical_network_t *net, lightpath_t *lp, uint32_t failed_link);
int ring_protection_blsr_switch(const optical_network_t *net, uint32_t failed_span, lightpath_t **lps, size_t n);
double compute_restoration_time_ms(protection_type_t prot, double det_ms, double sig_ms, double sw_ms);
#endif
/* Additional protection APIs */
void protection_path_print(const protection_path_t *pp);
void aps_protection_group_print(const aps_protection_group_t *g);
uint32_t make_working_path_id(uint32_t src, uint32_t dst);
uint32_t working_path_id_get_src(uint32_t id);
uint32_t working_path_id_get_dst(uint32_t id);

/* Extended protection types for multilayer survivability */
typedef enum {
    MLPR_IDLE = 0,
    MLPR_STANDBY = 1,
    MLPR_ACTIVE = 2,
    MLPR_DEGRADED = 3,
    MLPR_RECOVERING = 4
} mlpr_state_t;

typedef struct {
    uint32_t connection_id;
    protection_type_t primary_protection;
    protection_type_t secondary_protection;
    mlpr_state_t state;
    double primary_switch_time_ms;
    double secondary_switch_time_ms;
    int esn_triggered;
} multilayer_protection_t;

void multilayer_protection_init(multilayer_protection_t *mlp);
int multilayer_protection_escalate(multilayer_protection_t *mlp);
int multilayer_protection_deescalate(multilayer_protection_t *mlp);
const char* mlpr_state_string(mlpr_state_t s);
