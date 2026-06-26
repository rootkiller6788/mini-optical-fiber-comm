#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "pon_access.h"
#include "wdm_system.h"
#define FIBER_REFRACTIVE_INDEX 1.468

void pon_network_init(pon_network_t *pon, pon_standard_t std)
{
    if (!pon) return;
    memset(pon, 0, sizeof(*pon));
    pon->standard = std;
    pon->splitter.num_ports = 32;
    pon->splitter.insertion_loss_db = 17.5;
    pon->splitter.split_ratio = 32.0;
    pon->feeder_fiber_km = 10.0;
    pon->distribution_fiber_km = 5.0;
    pon->drop_fiber_max_km = 1.0;
    pon->olt.launch_power_dbm = 4.0;
    pon->olt.receiver_sensitivity_dbm = -28.0;
    pon->olt.downstream_wavelength_nm = 1490.0;
    pon->olt.upstream_wavelength_nm = 1310.0;
    switch (std) {
        case PON_GPON: pon->olt.downstream_bitrate_gbps=2.488; pon->olt.upstream_bitrate_gbps=1.244; break;
        case PON_EPON: pon->olt.downstream_bitrate_gbps=1.25; pon->olt.upstream_bitrate_gbps=1.25; break;
        case PON_XGPON: pon->olt.downstream_bitrate_gbps=10.0; pon->olt.upstream_bitrate_gbps=2.5; break;
        default: break;
    }
}

void pon_network_destroy(pon_network_t *pon)
{
    if (!pon) return;
    for (size_t i=0; i<pon->num_onus; i++) free(pon->onus[i].tconts);
    free(pon->onus); pon->onus=NULL; pon->num_onus=0;
}

int pon_add_onu(pon_network_t *pon, const onu_t *onu)
{
    if (!pon || !onu) return -1;
    onu_t *no = (onu_t*)realloc(pon->onus, (pon->num_onus+1)*sizeof(onu_t));
    if (!no) return -1;
    pon->onus = no;
    memcpy(&pon->onus[pon->num_onus], onu, sizeof(onu_t));
    if (onu->tconts && onu->num_tconts>0) {
        pon->onus[pon->num_onus].tconts=(tcont_t*)malloc(onu->num_tconts*sizeof(tcont_t));
        memcpy(pon->onus[pon->num_onus].tconts, onu->tconts, onu->num_tconts*sizeof(tcont_t));
    }
    pon->num_onus++; return 0;
}

int pon_remove_onu(pon_network_t *pon, uint32_t onu_id)
{
    if (!pon) return -1;
    for (size_t i=0; i<pon->num_onus; i++) {
        if (pon->onus[i].onu_id==onu_id) {
            free(pon->onus[i].tconts);
            if (i<pon->num_onus-1) memmove(&pon->onus[i],&pon->onus[i+1],(pon->num_onus-i-1)*sizeof(onu_t));
            pon->num_onus--; return 0;
        }
    }
    return -1;
}

double pon_power_budget_db(const pon_network_t *pon)
{
    if (!pon) return 0;
    double fl = pon->feeder_fiber_km*0.35 + pon->distribution_fiber_km*0.35 + pon->drop_fiber_max_km*0.40;
    return pon->olt.launch_power_dbm - pon->olt.receiver_sensitivity_dbm - fl - pon->splitter.insertion_loss_db - 3.0;
}

int pon_power_budget_ok(const pon_network_t *pon, double margin_db)
{
    return pon_power_budget_db(pon) >= margin_db ? 1 : 0;
}

double pon_max_reach_km(const pon_network_t *pon, double margin_db)
{
    if (!pon) return 0;
    double avail = pon->olt.launch_power_dbm - pon->olt.receiver_sensitivity_dbm - pon->splitter.insertion_loss_db - margin_db;
    return (avail > 0) ? avail/0.35 : 0;
}

double pon_max_split_ratio(const pon_network_t *pon, double margin_db)
{
    if (!pon) return 0;
    double fl = (pon->feeder_fiber_km+pon->distribution_fiber_km+pon->drop_fiber_max_km)*0.35;
    double budget = pon->olt.launch_power_dbm-pon->olt.receiver_sensitivity_dbm-fl-margin_db;
    if (budget<=3) return 1.0;
    return pow(2.0, floor(log2(pow(10.0, (budget-1.0)/10.0))));
}

double onu_distance_from_rtt(double rtt_us)
{
    return SPEED_OF_LIGHT_VACUUM * (rtt_us*1e-6) / (2.0*FIBER_REFRACTIVE_INDEX) / 1000.0;
}

double onu_rtt_from_distance(double dist_km)
{
    return 2.0 * dist_km * 1000.0 * FIBER_REFRACTIVE_INDEX / SPEED_OF_LIGHT_VACUUM * 1e6;
}
void olt_init(olt_t *olt, pon_standard_t std)
{
    if (!olt) return;
    memset(olt, 0, sizeof(*olt));
    olt->standard = std; olt->launch_power_dbm = 4.0;
    olt->receiver_sensitivity_dbm = -28.0; olt->overload_power_dbm = -8.0;
}

void onu_init(onu_t *onu, uint32_t onu_id, double dist_km, pon_standard_t std)
{
    if (!onu) return;
    memset(onu, 0, sizeof(*onu));
    onu->onu_id = onu_id; onu->distance_km = dist_km;
    onu->state = ONU_INITIAL;
    onu->round_trip_delay_us = onu_rtt_from_distance(dist_km);
}

void tcont_init(tcont_t *tcont, tcont_type_t type, double assured_bps, double max_bps)
{
    if (!tcont) return;
    memset(tcont, 0, sizeof(*tcont));
    tcont->type = type; tcont->assured_bandwidth_bps = assured_bps; tcont->maximum_bandwidth_bps = max_bps;
}

int dba_allocate_fixed(pon_network_t *pon, upstream_frame_map_t *map, double frame_dur_us)
{
    if (!pon || !map) return -1;
    map->num_bursts = pon->num_onus;
    map->bursts = (upstream_burst_t*)calloc(pon->num_onus, sizeof(upstream_burst_t));
    if (!map->bursts) return -1;
    double toff = 0;
    for (size_t i=0; i<pon->num_onus; i++) {
        map->bursts[i].onu_id = pon->onus[i].onu_id;
        map->bursts[i].start_time_us = toff;
        double bw = 0;
        for (size_t t=0; t<pon->onus[i].num_tconts; t++) bw += pon->onus[i].tconts[t].assured_bandwidth_bps;
        map->bursts[i].granted_bytes = bw * frame_dur_us * 1e-6 / 8.0;
        map->bursts[i].duration_us = map->bursts[i].granted_bytes * 8.0 / pon->olt.upstream_bitrate_gbps / 1e3;
        toff += map->bursts[i].duration_us + map->guard_time_us;
    }
    map->total_allocated_bytes = toff * pon->olt.upstream_bitrate_gbps * 1e3 / 8.0;
    return 0;
}

void upstream_frame_map_init(upstream_frame_map_t *map, uint32_t frame_num, double frame_dur_us)
{
    if (!map) return;
    memset(map, 0, sizeof(*map));
    map->frame_number = frame_num; map->frame_duration_us = frame_dur_us;
    map->guard_time_us = 1.0; map->preamble_time_us = 0.5;
}

void upstream_frame_map_destroy(upstream_frame_map_t *map)
{
    if (!map) return;
    free(map->bursts); map->bursts = NULL;
}

double dba_unallocated_bandwidth_bps(const upstream_frame_map_t *map)
{
    if (!map || map->frame_duration_us <= 0) return 0;
    return map->total_allocated_bytes * 8.0 / (map->frame_duration_us * 1e-6);
}

double dba_bandwidth_utilization(const upstream_frame_map_t *map, double total_cap_bps)
{
    if (!map || total_cap_bps <= 0) return 0;
    double used = dba_unallocated_bandwidth_bps(map);
    return used / total_cap_bps;
}

/* ===== Extended PON Functions ===== */

int dba_allocate_status_reporting(pon_network_t *pon, upstream_frame_map_t *map, const double *queue_bytes, size_t n_onus, double frame_dur_us)
{
    if (!pon || !map || !queue_bytes) return -1;
    if (n_onus < pon->num_onus) return -1;
    map->num_bursts = pon->num_onus;
    map->bursts = (upstream_burst_t*)calloc(pon->num_onus, sizeof(upstream_burst_t));
    if (!map->bursts) return -1;
    double toff = 0;
    for (size_t i = 0; i < pon->num_onus; i++) {
        map->bursts[i].onu_id = pon->onus[i].onu_id;
        map->bursts[i].start_time_us = toff;
        double grant_bytes = queue_bytes[i];
        double max_bytes = 0;
        for (size_t t = 0; t < pon->onus[i].num_tconts; t++) {
            max_bytes += pon->onus[i].tconts[t].maximum_bandwidth_bps * frame_dur_us * 1e-6 / 8.0;
        }
        if (grant_bytes > max_bytes) grant_bytes = max_bytes;
        map->bursts[i].granted_bytes = grant_bytes;
        map->bursts[i].duration_us = grant_bytes * 8.0 / pon->olt.upstream_bitrate_gbps / 1e3;
        toff += map->bursts[i].duration_us + map->guard_time_us;
    }
    map->total_allocated_bytes = toff * pon->olt.upstream_bitrate_gbps * 1e3 / 8.0;
    return 0;
}

void pon_network_print(const pon_network_t *pon)
{
    if (!pon) return;
    const char *names[] = {"GPON","EPON","XG-PON","XGS-PON","NG-PON2","25G-PON","50G-PON"};
    printf("PON Network: %s ", names[pon->standard]);
    printf("  OLT: launch=%.1f dBm  sens=%.1f dBm ", pon->olt.launch_power_dbm, pon->olt.receiver_sensitivity_dbm);
    printf("  Splitter: 1:%.0f  loss=%.1f dB ", pon->splitter.split_ratio, pon->splitter.insertion_loss_db);
    printf("  Fiber: feeder=%.1fkm  dist=%.1fkm  drop=%.1fkm ", pon->feeder_fiber_km, pon->distribution_fiber_km, pon->drop_fiber_max_km);
    printf("  ONUs: %zu  Budget: %.1f dB  OK: %s ", pon->num_onus, pon_power_budget_db(pon), pon_power_budget_ok(pon,1.0) ? "Yes" : "No");
}

double pon_upstream_efficiency(const pon_network_t *pon)
{
    /* Efficiency = useful_bytes / total_frame_bytes */
    if (!pon) return 0;
    double frame_us = 125.0;
    double total_bytes = frame_us * pon->olt.upstream_bitrate_gbps * 1e3 / 8.0;
    double overhead_bytes = pon->num_onus * (1.0 + 0.5) * pon->olt.upstream_bitrate_gbps * 1e3 / 8e6;
    if (total_bytes <= 0) return 0;
    return (total_bytes - overhead_bytes) / total_bytes;
}

double pon_received_power_dbm(const pon_network_t *pon, double onu_distance_km)
{
    if (!pon) return -999.0;
    double fiber_loss = onu_distance_km * 0.35;
    return pon->olt.launch_power_dbm - fiber_loss - pon->splitter.insertion_loss_db;
}

int pon_validate(const pon_network_t *pon)
{
    if (!pon) return -1;
    if (pon->num_onus > (size_t)pon->splitter.split_ratio) return 1;
    if (pon->feeder_fiber_km + pon->distribution_fiber_km > 20.0) return 2;
    if (!pon_power_budget_ok(pon, 1.0)) return 3;
    return 0;
}

/* GPON downstream frame: 125 us period, 38880 bytes at 2.488 Gbps */
double gpon_downstream_frame_bytes(pon_standard_t std)
{
    double bitrate;
    switch (std) {
        case PON_GPON: bitrate = 2.488; break;
        case PON_EPON: bitrate = 1.25; break;
        case PON_XGPON: bitrate = 10.0; break;
        default: return 0;
    }
    return bitrate * 1e3 * 125.0 / 8.0;
}

/* ONU state transition */
int onu_state_transition(onu_t *onu, onu_state_t new_state)
{
    if (!onu) return -1;
    switch (onu->state) {
        case ONU_INITIAL: if (new_state == ONU_DISCOVERED) { onu->state = new_state; return 0; } break;
        case ONU_DISCOVERED: if (new_state == ONU_RANGING) { onu->state = new_state; return 0; } break;
        case ONU_RANGING: if (new_state == ONU_OPERATION) { onu->state = new_state; return 0; } break;
        case ONU_OPERATION: if (new_state == ONU_POPUP || new_state == ONU_EMERGENCY) { onu->state = new_state; return 0; } break;
        case ONU_POPUP: if (new_state == ONU_OPERATION) { onu->state = new_state; return 0; } break;
        case ONU_EMERGENCY: if (new_state == ONU_OPERATION) { onu->state = new_state; return 0; } break;
        default: break;
    }
    return -1;
}

const char* onu_state_string(onu_state_t s)
{
    const char *names[] = {"Initial","Discovered","Ranging","Operation","Pop-up","Emergency"};
    return (s <= ONU_EMERGENCY) ? names[s] : "Unknown";
}

/* Calculate downstream frame arrival time at ONU */
double onu_downstream_arrival_us(double olt_tx_time_us, double onu_distance_km)
{
    double prop_delay_us = onu_distance_km * 1000.0 * FIBER_REFRACTIVE_INDEX / SPEED_OF_LIGHT_VACUUM * 1e6;
    return olt_tx_time_us + prop_delay_us;
}

/* Calculate the equalization delay for an ONU */
double onu_equalization_delay_us(double max_rtt_us, double onu_rtt_us)
{
    return max_rtt_us - onu_rtt_us;
}

/* Verify ONU serial number */
int onu_verify_serial(const uint32_t sn[4], const uint32_t expected[4])
{
    for (int i=0; i<4; i++) { if (sn[i]!=expected[i]) return 0; }
    return 1;
}

/* Compute GPON encryption key index */
uint32_t gpon_key_index(uint32_t frame_number)
{
    return frame_number % 256;
}

/* GPON Transmission Convergence layer functions */
double gpon_downstream_rate_mbps(pon_standard_t std)
{
    switch (std) {
        case PON_GPON: return 2488.32;
        case PON_EPON: return 1250.0;
        case PON_XGPON: return 9953.28;
        default: return 0;
    }
}

double gpon_upstream_rate_mbps(pon_standard_t std)
{
    switch (std) {
        case PON_GPON: return 1244.16;
        case PON_EPON: return 1250.0;
        case PON_XGPON: return 2488.32;
        default: return 0;
    }
}

uint32_t gpon_alloc_id_from_onu(uint32_t onu_id, uint32_t tcont_idx)
{
    return (onu_id << 8) | (tcont_idx & 0xFF);
}

void gpon_alloc_id_decode(uint32_t alloc_id, uint32_t *onu_id, uint32_t *tcont_idx)
{
    if (onu_id) *onu_id = alloc_id >> 8;
    if (tcont_idx) *tcont_idx = alloc_id & 0xFF;
}

double pon_downstream_latency_ms(double distance_km)
{
    double prop_delay = distance_km * 1000.0 * FIBER_REFRACTIVE_INDEX / SPEED_OF_LIGHT_VACUUM;
    return prop_delay * 1000.0;
}

double gpon_dba_overhead_bytes_per_onu(void)
{
    return 64.0;
}

double gpon_min_guard_time_us(void)
{
    return 0.025;
}

double onu_rx_optical_power_margin_db(const onu_t *onu)
{
    if (!onu) return 0;
    return onu->optical_power_dbm + 28.0;
}

double pon_class_loss_budget_db(pon_standard_t std, char cls)
{ switch(cls){case 'A':return 25.0;case 'B':return 28.0;case 'C':return 32.0;default:return 28.0;} }

double pon_splitter_loss_for_ratio(uint32_t ratio)
{ return (ratio>1) ? 10.0*log10((double)ratio)+1.5 : 0.5; }

double onu_rx_power_margin(const onu_t *onu, double required_dbm)
{ return (onu) ? onu->optical_power_dbm-required_dbm : -999.0; }

int gpon_tcont_id_for_service_type(tcont_type_t t)
{ return 256+(int)t; }

/* ===== TWDM-PON and Wavelength Plan ===== */
void twdm_pon_params_init(twdm_pon_params_t *p, uint32_t nch)
{
    if (!p) return;
    memset(p, 0, sizeof(*p));
    p->num_twdm_channels = nch;
    p->twdm_channel_spacing_ghz = 100.0;
    p->per_channel_bitrate_gbps = 10.0;
    p->tunable_laser_tuning_time_us = 10.0;
}

double twdm_total_capacity_gbps(const twdm_pon_params_t *p)
{
    if (!p) return 0.0;
    return (double)p->num_twdm_channels * p->per_channel_bitrate_gbps;
}

void pon_wavelength_plan_init(pon_wavelength_plan_t *wp, pon_standard_t std)
{
    if (!wp) return;
    memset(wp, 0, sizeof(*wp));
    switch(std) {
        case PON_GPON:
            wp->ds_wavelength_nm = 1490.0;
            wp->us_wavelength_nm = 1310.0;
            wp->video_overlay_wavelength_nm = 1550.0;
            wp->otdr_wavelength_nm = 1625.0;
            break;
        case PON_XGPON:
            wp->ds_wavelength_nm = 1577.0;
            wp->us_wavelength_nm = 1270.0;
            wp->otdr_wavelength_nm = 1625.0;
            break;
        case PON_NGPON2:
            wp->ds_wavelength_nm = 1596.34;
            wp->us_wavelength_nm = 1524.0;
            break;
        default: break;
    }
}

int pon_wavelength_plan_validate(const pon_wavelength_plan_t *wp)
{
    if (!wp) return -1;
    if (wp->ds_wavelength_nm <= 0 || wp->us_wavelength_nm <= 0) return 1;
    if (wp->ds_wavelength_nm == wp->us_wavelength_nm) return 2;
    return 0;
}
