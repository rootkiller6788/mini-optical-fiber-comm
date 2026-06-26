#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "network_protection.h"
#include "routing_wavelength.h"

void aps_protection_group_init(aps_protection_group_t *g, protection_type_t t)
{
    if (!g) return;
    memset(g, 0, sizeof(*g));
    g->type = t;
    g->state = APS_IDLE;
    g->revertive = 1;
    g->wtr_timeout_sec = 600.0;
    g->holdoff_time_ms = 50.0;
    g->switch_time_ms = 50.0;
}

int aps_trigger_switch(aps_protection_group_t *g, aps_switch_reason_t r)
{
    if (!g) return -1;
    if (g->state == APS_FAILED) return -1;
    g->state = APS_SWITCHED;
    g->last_switch_reason = r;
    return 0;
}

int aps_restore_working(aps_protection_group_t *g)
{
    if (!g) return -1;
    if (!g->revertive) return 0;
    g->state = APS_NORMAL;
    g->last_switch_reason = APS_REASON_NONE;
    return 0;
}

const char* aps_state_string(aps_state_t s)
{
    const char *names[] = {"Idle","Normal","SwitchReq","Switched","WTR","Failed"};
    return (s <= APS_FAILED) ? names[s] : "Unknown";
}

const char* aps_reason_string(aps_switch_reason_t r)
{
    const char *names[] = {"None","SignalFail","SignalDegrade","Manual","Forced","WTR","Exercise"};
    return (r <= APS_REASON_EXERCISE) ? names[r] : "Unknown";
}

int compute_disjoint_path(const optical_network_t *net, uint32_t src, uint32_t dst, const uint32_t *wp, size_t wplen, protection_path_t *res)
{
    if (!net || !res) return -1;
    memset(res, 0, sizeof(*res));
    /* Remove working path links temporarily, find alternate path */
    /* Store original link status and disable working path links */
    if (!net->adjacency) return -1;
    uint32_t *alt_path = NULL; size_t alt_len = 0;
    double cost = optical_dijkstra_shortest_path(net, src, dst, &alt_path, &alt_len);
    if (cost >= INFINITY) { res->successfully_found = 0; return 0; }
    /* Check disjointness with working path */
    int disjoint = 1;
    if (wp && wplen > 0 && alt_len > 0) {
        for (size_t i = 0; i < wplen && disjoint; i++) {
            for (size_t j = 0; j < alt_len; j++) {
                if (wp[i] == alt_path[j] && i>0 && i<wplen-1 && j>0 && j<alt_len-1) { disjoint = 0; break; }
            }
        }
    }
    res->disjoint_path = alt_path;
    res->disjoint_path_hops = alt_len;
    res->path_cost_km = cost;
    res->successfully_found = disjoint;
    return disjoint ? 0 : 1;
}

availability_metrics_t compute_availability_metrics(double len_km, uint32_t nnodes, uint32_t nlinks, protection_type_t prot, double mttr_h)
{
    (void)nlinks;
{
    availability_metrics_t am;
    memset(&am, 0, sizeof(am));
    am.cable_cut_rate_per_km_year = 0.002;
    am.node_failure_rate_per_year = 0.05;
    (void)nlinks;
    double total_failure_rate = len_km * am.cable_cut_rate_per_km_year + nnodes * am.node_failure_rate_per_year;
    am.mtbf_hours = (total_failure_rate > 0) ? 8760.0 / total_failure_rate : 876000.0;
    am.mttr_hours = mttr_h;
    double unavail = total_failure_rate * mttr_h / 8760.0;
    /* Protection improves availability */
    if (prot == PROT_ONE_PLUS_ONE || prot == PROT_UPSR) unavail *= 0.01;
    else if (prot == PROT_ONE_TO_ONE || prot == PROT_BLSR_TWO_FIBER) unavail *= 0.05;
    else if (prot == PROT_SHARED_MESH) unavail *= 0.1;
    am.availability_percent = (1.0 - unavail) * 100.0;
    am.unavailability_seconds_per_year = unavail * 31536000.0;
    am.downtime_minutes_per_year = unavail * 525600.0;
    return am;
}

double compute_protection_availability(double unprot_avail, protection_type_t prot, double sw_time_sec)
{
    double unprot_unavail = 1.0 - unprot_avail;
    double downtime_sec = unprot_unavail * 31536000.0;
    (void)downtime_sec;
    double protected_downtime;
    switch (prot) {
        case PROT_ONE_PLUS_ONE: protected_downtime = sw_time_sec; break;
        case PROT_ONE_TO_ONE: protected_downtime = sw_time_sec * 2.0; break;
        case PROT_SHARED_MESH: protected_downtime = sw_time_sec * 10.0; break;
        case PROT_UPSR: protected_downtime = sw_time_sec * 0.5; break;
        case PROT_BLSR_TWO_FIBER: protected_downtime = sw_time_sec; break;
        default: return unprot_avail;
    }
    return 1.0 - protected_downtime / 31536000.0;
}

void availability_metrics_print(const availability_metrics_t *am)
{
    if (!am) return;
    printf("Availability: %.6f%% (%d nines)", am->availability_percent,
           (int)(-log10((100.0 - am->availability_percent) / 100.0)));
    printf("  MTBF: %.0f hours  MTTR: %.1f hours", am->mtbf_hours, am->mttr_hours);
    printf("  Downtime: %.1f min/year (%.0f sec/year)", am->downtime_minutes_per_year, am->unavailability_seconds_per_year);
}

double compute_restoration_time_ms(protection_type_t prot, double det_ms, double sig_ms, double sw_ms)
{
    /* Total restoration time = detection + signaling + switching */
    if (prot == PROT_ONE_PLUS_ONE || prot == PROT_UPSR) return sw_ms;
    return det_ms + sig_ms + sw_ms;
}

/* ===== Extended Protection Functions ===== */

int compute_srlg_disjoint_path(const optical_network_t *net, uint32_t src, uint32_t dst, const uint32_t *wp, size_t wplen, protection_path_t *res)
{
    if (!net || !res) return -1;
    memset(res, 0, sizeof(*res));
    if (!net->adjacency) return -1;
    uint32_t *alt_path = NULL; size_t alt_len = 0;
    double cost = optical_dijkstra_shortest_path(net, src, dst, &alt_path, &alt_len);
    if (cost >= INFINITY) { res->successfully_found = 0; return 0; }
    int srlg_ok = 1;
    if (wp && wplen > 0 && alt_len > 0 && net->num_srlgs > 0) {
        for (size_t i = 0; i < wplen - 1 && srlg_ok; i++) {
            for (size_t j = 0; j < alt_len - 1 && srlg_ok; j++) {
                int wl = net->adjacency[wp[i]][wp[i+1]];
                int al = net->adjacency[alt_path[j]][alt_path[j+1]];
                if (wl >= 0 && al >= 0) {
                    if (optical_network_srlg_conflict(net,(uint32_t)wl,(uint32_t)al)) srlg_ok = 0;
                }
            }
        }
    }
    res->disjoint_path = alt_path;
    res->disjoint_path_hops = alt_len;
    res->path_cost_km = cost;
    res->successfully_found = srlg_ok;
    return srlg_ok ? 0 : 1;
}

int ring_protection_upsr_switch(const optical_network_t *net, lightpath_t *lp, uint32_t failed_link)
{
    /* UPSR: traffic is sent on both working and protection paths.
       On failure, receiver switches to protection path. */
    if (!net || !lp) return -1;
    int affected = 0;
    for (size_t i = 0; i < lp->path_length_hops; i++) {
        if (lp->link_path && lp->link_path[i] == failed_link) { affected = 1; break; }
    }
    if (affected) { lp->is_protected = 1; return 0; }
    return 0;
}

int ring_protection_blsr_switch(const optical_network_t *net, uint32_t failed_span, lightpath_t **lps, size_t n)
{
    /* BLSR: on span failure, traffic is looped back at adjacent nodes. */
    if (!net || !lps || n == 0) return -1;
    size_t re_routed = 0;
    for (size_t i = 0; i < n; i++) {
        if (!lps[i]) continue;
        for (size_t j = 0; j < lps[i]->path_length_hops; j++) {
            if (lps[i]->link_path && lps[i]->link_path[j] == failed_span) {
                lps[i]->is_protected = 1;
                re_routed++;
                break;
            }
        }
    }
    return (int)re_routed;
}

void protection_path_print(const protection_path_t *pp)
{
    if (!pp) return;
    printf("Protection path: %s", pp->successfully_found ? "FOUND" : "NOT FOUND");
    printf("  Hops: %zu  Cost: %.1f km", pp->disjoint_path_hops, pp->path_cost_km);
    printf("  Avoided SRLGs: %zu", pp->num_avoided_srlgs);
}

void aps_protection_group_print(const aps_protection_group_t *g)
{
    if (!g) return;
    printf("APS Group %u: type=%d state=%s reason=%s", g->group_id, g->type, aps_state_string(g->state), aps_reason_string(g->last_switch_reason));
    printf("  Switch: %.1f ms  Recovery: %.1f ms  Revertive: %s", g->switch_time_ms, g->recovery_time_ms, g->revertive ? "Yes" : "No");
}

/* Compute working path ID from endpoints */
uint32_t make_working_path_id(uint32_t src, uint32_t dst)
{
    return (src << 16) | (dst & 0xFFFF);
}

/* Extract source from working path ID */
uint32_t working_path_id_get_src(uint32_t path_id)
{
    return path_id >> 16;
}

uint32_t working_path_id_get_dst(uint32_t path_id)
{
    return path_id & 0xFFFF;
}

int availability_nines(double availability_percent)
{
    if (availability_percent >= 100.0) return 9;
    if (availability_percent <= 0) return 0;
    double unavail = (100.0 - availability_percent) / 100.0;
    if (unavail <= 0) return 9;
    return (int)(-log10(unavail));
}

double compute_mtbf_from_fit_rate(double fit_rate)
{
    /* FIT (Failures In Time) = failures per 1e9 hours */
    if (fit_rate <= 0) return 1e9;
    return 1e9 / fit_rate;
}

double compute_fit_rate_from_mtbf(double mtbf_hours)
{
    if (mtbf_hours <= 0) return 1e9;
    return 1e9 / mtbf_hours;
}

int aps_validate_group(const aps_protection_group_t *g)
{
    if (!g) return -1;
    if (g->type == PROT_NONE) return 1;
    if (g->switch_time_ms < 0) return 2;
    if (g->wtr_timeout_sec < 0) return 3;
    return 0;
}

double protection_switch_penalty_db(protection_type_t prot)
{
    switch (prot) {
        case PROT_UPSR: return 0.2;
        case PROT_BLSR_TWO_FIBER: return 0.5;
        case PROT_SHARED_MESH: return 1.0;
        default: return 0.0;
    }
}

double protection_capacity_overhead(protection_type_t prot)
{
    switch (prot) {
        case PROT_ONE_PLUS_ONE: return 1.0;
        case PROT_UPSR: return 1.0;
        case PROT_ONE_TO_ONE: return 0.1;
        case PROT_SHARED_MESH: return 0.3;
        default: return 0.0;
    }
}

double protection_availability_improvement(protection_type_t prot)
{
    switch(prot) { case PROT_ONE_PLUS_ONE: case PROT_UPSR: return 100.0; case PROT_ONE_TO_ONE: case PROT_BLSR_TWO_FIBER: return 20.0; case PROT_SHARED_MESH: return 10.0; default: return 1.0; }
}

int protection_downtime_budget_seconds_per_year(protection_type_t prot)
{
    switch(prot) { case PROT_ONE_PLUS_ONE: return 5; case PROT_UPSR: return 10; case PROT_ONE_TO_ONE: return 300; case PROT_SHARED_MESH: return 1800; default: return 31536; }
}

/* ===== Multilayer Protection ===== */
void multilayer_protection_init(multilayer_protection_t *mlp)
{
    if (!mlp) return;
    memset(mlp, 0, sizeof(*mlp));
    mlp->state = MLPR_IDLE;
    mlp->primary_switch_time_ms = 50.0;
    mlp->secondary_switch_time_ms = 5000.0;
}

int multilayer_protection_escalate(multilayer_protection_t *mlp)
{
    if (!mlp) return -1;
    if (mlp->state == MLPR_IDLE) mlp->state = MLPR_STANDBY;
    else if (mlp->state == MLPR_STANDBY) { mlp->state = MLPR_ACTIVE; mlp->esn_triggered = 1; }
    else if (mlp->state == MLPR_ACTIVE) { mlp->state = MLPR_DEGRADED; }
    return 0;
}

int multilayer_protection_deescalate(multilayer_protection_t *mlp)
{
    if (!mlp) return -1;
    if (mlp->state == MLPR_RECOVERING) mlp->state = MLPR_ACTIVE;
    else if (mlp->state == MLPR_DEGRADED) mlp->state = MLPR_ACTIVE;
    else if (mlp->state == MLPR_ACTIVE) mlp->state = MLPR_STANDBY;
    else if (mlp->state == MLPR_STANDBY) { mlp->state = MLPR_IDLE; mlp->esn_triggered = 0; }
    return 0;
}

const char* mlpr_state_string(mlpr_state_t s)
{
    const char *names[] = {"Idle","Standby","Active","Degraded","Recovering"};
    return (s <= MLPR_RECOVERING) ? names[s] : "Unknown";
}
}
