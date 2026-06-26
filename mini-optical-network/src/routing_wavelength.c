#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "routing_wavelength.h"

static void swap_u32(uint32_t *a, uint32_t *b) { uint32_t t = *a; *a = *b; *b = t; }
static void swap_dbl(double *a, double *b) { double t = *a; *a = *b; *b = t; }

double optical_dijkstra_shortest_path(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t **path, size_t *path_len)
{
    if (!net || !net->adjacency || !path || !path_len) return INFINITY;
    size_t N = net->num_nodes;
    if (src >= N || dst >= N) return INFINITY;
    double *dist = (double*)malloc(N * sizeof(double));
    int *prev = (int*)malloc(N * sizeof(int));
    int *visited = (int*)calloc(N, sizeof(int));
    if (!dist || !prev || !visited) { free(dist); free(prev); free(visited); return INFINITY; }
    for (size_t i = 0; i < N; i++) { dist[i] = INFINITY; prev[i] = -1; }
    dist[src] = 0.0;
    for (size_t iter = 0; iter < N; iter++) {
        double min_d = INFINITY;
        size_t u = N;
        for (size_t i = 0; i < N; i++) {
            if (!visited[i] && dist[i] < min_d) { min_d = dist[i]; u = i; }
        }
        if (u == N) break;
        visited[u] = 1;
        if (u == dst) break;
        for (size_t v = 0; v < N; v++) {
            if (net->adjacency[u][v] >= 0 && !visited[v]) {
                double w = net->distance_matrix[u][v];
                if (dist[u] + w < dist[v]) {
                    dist[v] = dist[u] + w;
                    prev[v] = (int)u;
                }
            }
        }
    }
    double result = dist[dst];
    if (result >= INFINITY) { free(dist); free(prev); free(visited); *path = NULL; *path_len = 0; return INFINITY; }
    size_t len = 0; int cur = (int)dst;
    while (cur != -1) { len++; cur = prev[cur]; }
    *path = (uint32_t*)malloc(len * sizeof(uint32_t));
    if (!*path) { free(dist); free(prev); free(visited); return INFINITY; }
    *path_len = len; cur = (int)dst;
    for (size_t i = len; i > 0; i--) {
        (*path)[i-1] = (uint32_t)cur;
        cur = prev[cur];
    }
    free(dist); free(prev); free(visited);
    return result;
}

int optical_floyd_warshall(const optical_network_t *net, double **dist, int32_t **next)
{
    if (!net || !net->adjacency || !dist || !next) return -1;
    size_t N = net->num_nodes;
    for (size_t i = 0; i < N; i++) {
        for (size_t j = 0; j < N; j++) {
            dist[i][j] = net->distance_matrix[i][j];
            next[i][j] = (net->adjacency[i][j] >= 0) ? (int32_t)j : -1;
        }
        dist[i][i] = 0.0;
    }
    for (size_t k = 0; k < N; k++) {
        for (size_t i = 0; i < N; i++) {
            for (size_t j = 0; j < N; j++) {
                if (dist[i][k] < INFINITY && dist[k][j] < INFINITY && dist[i][k] + dist[k][j] < dist[i][j]) {
                    dist[i][j] = dist[i][k] + dist[k][j];
                    next[i][j] = next[i][k];
                }
            }
        }
    }
    return 0;
}
wavelength_availability_t* wavelength_availability_create(size_t nw, size_t nl)
{
    wavelength_availability_t *wa = (wavelength_availability_t*)calloc(1, sizeof(*wa));
    if (!wa) return NULL;
    wa->num_wavelengths = nw; wa->num_links = nl;
    wa->available = (uint8_t**)malloc(nw * sizeof(uint8_t*));
    if (!wa->available) { free(wa); return NULL; }
    for (size_t w = 0; w < nw; w++) {
        wa->available[w] = (uint8_t*)calloc(nl, sizeof(uint8_t));
        if (!wa->available[w]) { for(size_t j=0;j<w;j++)free(wa->available[j]); free(wa->available); free(wa); return NULL; }
        for (size_t l = 0; l < nl; l++) wa->available[w][l] = 1;
    }
    return wa;
}
void wavelength_availability_destroy(wavelength_availability_t *wa)
{
    if (!wa) return;
    for (size_t w = 0; w < wa->num_wavelengths; w++) free(wa->available[w]);
    free(wa->available); free(wa);
}
int wavelength_is_available_along_path(const wavelength_availability_t *wa, uint32_t wl, const uint32_t *lp, size_t nl)
{
    if (!wa || !lp || wl >= wa->num_wavelengths) return 0;
    for (size_t i = 0; i < nl; i++) { if (lp[i] < wa->num_links && !wa->available[wl][lp[i]]) return 0; }
    return 1;
}
void wavelength_reserve_along_path(wavelength_availability_t *wa, uint32_t wl, const uint32_t *lp, size_t nl)
{
    if (!wa || !lp || wl >= wa->num_wavelengths) return;
    for (size_t i = 0; i < nl; i++) { if (lp[i] < wa->num_links) wa->available[wl][lp[i]] = 0; }
}
void wavelength_release_along_path(wavelength_availability_t *wa, uint32_t wl, const uint32_t *lp, size_t nl)
{
    if (!wa || !lp || wl >= wa->num_wavelengths) return;
    for (size_t i = 0; i < nl; i++) { if (lp[i] < wa->num_links) wa->available[wl][lp[i]] = 1; }
}

int wavelength_assign_first_fit(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw)
{
    for (size_t w = 0; w < nw; w++) {
        if (wavelength_is_available_along_path(wa, (uint32_t)w, lp, nl)) return (int)w;
    }
    return -1;
}

int wavelength_assign_random(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw)
{
    size_t *avail = (size_t*)malloc(nw * sizeof(size_t));
    if (!avail) return -1;
    size_t cnt = 0;
    for (size_t w = 0; w < nw; w++) { if (wavelength_is_available_along_path(wa,(uint32_t)w,lp,nl)) avail[cnt++]=w; }
    int result = -1;
    if (cnt > 0) { result = (int)avail[rand() % cnt]; }
    free(avail);
    return result;
}

int wavelength_assign_most_used(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw)
{
    /* Most-Used: select avail wl with highest global usage (fewest free links) */
    int best = -1; size_t best_used = 0;
    for (size_t w = 0; w < nw; w++) {
        if (!wavelength_is_available_along_path(wa,(uint32_t)w,lp,nl)) continue;
        size_t used = 0;
        for (size_t l = 0; l < wa->num_links; l++) { if (!wa->available[w][l]) used++; }
        if ((int)used > (int)best_used) { best_used = used; best = (int)w; }
    }
    return best;
}

int wavelength_assign_least_used(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw)
{
    /* Least-Used: select avail wl with lowest global usage (most free links) */
    int best = -1; size_t best_free = (size_t)-1;
    for (size_t w = 0; w < nw; w++) {
        if (!wavelength_is_available_along_path(wa,(uint32_t)w,lp,nl)) continue;
        size_t free_cnt = 0;
        for (size_t l = 0; l < wa->num_links; l++) { if (wa->available[w][l]) free_cnt++; }
        if (free_cnt < best_free) { best_free = free_cnt; best = (int)w; }
    }
    return best;
}

rwa_solution_t* rwa_solve(const optical_network_t *net, wavelength_availability_t *wa, const rwa_request_t *req)
{
    if (!net || !wa || !req) return NULL;
    rwa_solution_t *sol = (rwa_solution_t*)calloc(1, sizeof(rwa_solution_t));
    if (!sol) return NULL;
    sol->lightpaths = (lightpath_t*)calloc(req->requested_wavelengths, sizeof(lightpath_t));
    if (!sol->lightpaths) { free(sol); return NULL; }
    for (uint32_t w = 0; w < req->requested_wavelengths; w++) {
        uint32_t *node_path = NULL; size_t path_len = 0;
        double cost = optical_dijkstra_shortest_path(net, req->src_node_id, req->dst_node_id, &node_path, &path_len);
        if (cost >= INFINITY) {
            sol->success = 0;
            while (w > 0) { w--; free(sol->lightpaths[w].node_path); free(sol->lightpaths[w].link_path); }
            free(sol->lightpaths); sol->lightpaths = NULL;
            return sol;
        }
        int wl = wavelength_assign_first_fit(wa, NULL, 0, wa->num_wavelengths);
        if (wl < 0) { free(node_path); sol->success = 0; return sol; }
        sol->lightpaths[w].src_node_id = req->src_node_id;
        sol->lightpaths[w].dst_node_id = req->dst_node_id;
        sol->lightpaths[w].wavelength_channel_id = (uint32_t)wl;
        sol->lightpaths[w].node_path = node_path;
        sol->lightpaths[w].path_length_hops = path_len;
        sol->lightpaths[w].total_distance_km = cost;
        sol->num_lightpaths++;
    }
    sol->success = 1;
    return sol;
}
void rwa_solution_destroy(rwa_solution_t *sol)
{
    if (!sol) return;
    for (size_t i = 0; i < sol->num_lightpaths; i++) { free(sol->lightpaths[i].node_path); free(sol->lightpaths[i].link_path); }
    free(sol->lightpaths);
    free(sol);
}

double rwa_blocking_probability(size_t nw, size_t nused, double traffic_erlang)
{
    /* Erlang-B formula: B = (A^N / N!) / sum(A^k / k!, k=0..N) */
    if (nw == 0) return 1.0;
    if (nused >= nw) return 1.0;
    size_t avail = nw - nused;
    double A = traffic_erlang;
    double sum = 1.0, term = 1.0;
    for (size_t k = 1; k <= avail; k++) {
        term *= A / (double)k;
        sum += term;
    }
    return term / sum;
}

/* ===== Extended RWA: Yen K-Shortest Paths ===== */

int optical_yen_ksp(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t K, uint32_t ***paths, size_t **path_lens, double **costs)
{
    if (!net || !net->adjacency || !paths || !path_lens || !costs || K == 0) return 0;
    if (src >= net->num_nodes || dst >= net->num_nodes) return 0;

    *paths = (uint32_t**)calloc(K, sizeof(uint32_t*));
    *path_lens = (size_t*)calloc(K, sizeof(size_t));
    *costs = (double*)calloc(K, sizeof(double));
    if (!*paths || !*path_lens || !*costs) { free(*paths); free(*path_lens); free(*costs); return 0; }

    /* First shortest path via Dijkstra */
    uint32_t *p0 = NULL; size_t l0 = 0;
    double c0 = optical_dijkstra_shortest_path(net, src, dst, &p0, &l0);
    if (c0 >= INFINITY) { return 0; }
    (*paths)[0] = p0; (*path_lens)[0] = l0; (*costs)[0] = c0;
    size_t found = 1;

    /* For K > 1: deviation method */
    for (uint32_t k = 1; k < K && found < K; k++) {
        uint32_t *prev_path = (*paths)[k-1];
        size_t prev_len = (*path_lens)[k-1];
        double best_cost = INFINITY;
        uint32_t *best_path = NULL;
        size_t best_len = 0;
        for (size_t i = 0; i < prev_len - 1; i++) {
            /* The spur node is prev_path[i] */
            uint32_t *root_path = (uint32_t*)malloc((i+1) * sizeof(uint32_t));
            for (size_t j = 0; j <= i; j++) root_path[j] = prev_path[j];
            uint32_t spur_node = prev_path[i];
            uint32_t *spur_path = NULL; size_t spur_len = 0;
            double spur_cost = optical_dijkstra_shortest_path(net, spur_node, dst, &spur_path, &spur_len);
            if (spur_cost < INFINITY && spur_len > 0) {
                size_t total_len = i + spur_len;
                uint32_t *cand = (uint32_t*)malloc(total_len * sizeof(uint32_t));
                for (size_t j = 0; j <= i; j++) cand[j] = root_path[j];
                for (size_t j = 1; j < spur_len; j++) cand[i+j] = spur_path[j];
                double cand_cost = 0;
                for (size_t j = 0; j < total_len-1; j++) cand_cost += net->distance_matrix[cand[j]][cand[j+1]];
                if (cand_cost < best_cost) {
                    best_cost = cand_cost;
                    free(best_path);
                    best_path = cand; best_len = total_len;
                } else { free(cand); }
            }
            free(root_path);
            free(spur_path);
        }
        if (best_path && best_cost < INFINITY) {
            (*paths)[found] = best_path;
            (*path_lens)[found] = best_len;
            (*costs)[found] = best_cost;
            found++;
        } else { break; }
    }
    return (int)found;
}

/* OSNR-weighted shortest path using inverse OSNR-contribution as link weight */
double optical_osnr_weighted_path(const optical_network_t *net, uint32_t src, uint32_t dst, double ch_pwr_dbm, double amp_nf_db, uint32_t **path, size_t *path_len)
{
    if (!net || !net->adjacency || !path || !path_len) return -999.0;
    size_t N = net->num_nodes;
    if (src >= N || dst >= N) return -999.0;
    /* Use Dijkstra with OSNR-based cost: 1/(OSNR contribution) = noise/signal */
    double *dist = (double*)malloc(N * sizeof(double));
    int *prev = (int*)malloc(N * sizeof(int));
    int *visited = (int*)calloc(N, sizeof(int));
    if (!dist || !prev || !visited) { free(dist); free(prev); free(visited); return -999.0; }
    for (size_t i = 0; i < N; i++) { dist[i] = INFINITY; prev[i] = -1; }
    dist[src] = 0.0;
    for (size_t iter = 0; iter < N; iter++) {
        double min_d = INFINITY; size_t u = N;
        for (size_t i = 0; i < N; i++) { if (!visited[i] && dist[i] < min_d) { min_d = dist[i]; u = i; } }
        if (u == N || u == dst) break;
        visited[u] = 1;
        for (size_t v = 0; v < N; v++) {
            if (net->adjacency[u][v] < 0 || visited[v]) continue;
            double L_km = net->distance_matrix[u][v];
            if (L_km >= INFINITY) continue;
            double link_osnr = ch_pwr_dbm - L_km*0.2 - amp_nf_db - (-58.0);
            if (link_osnr <= 0) continue;
            double cost = 1.0 / link_osnr;
            if (dist[u] + cost < dist[v]) { dist[v] = dist[u] + cost; prev[v] = (int)u; }
        }
    }
    if (dist[dst] >= INFINITY) { free(dist); free(prev); free(visited); *path=NULL; *path_len=0; return -999.0; }
    size_t len = 0; int cur = (int)dst;
    while (cur != -1) { len++; cur = prev[cur]; }
    *path = (uint32_t*)malloc(len * sizeof(uint32_t));
    if (!*path) { free(dist); free(prev); free(visited); return -999.0; }
    *path_len = len; cur = (int)dst;
    for (size_t i = len; i > 0; i--) { (*path)[i-1] = (uint32_t)cur; cur = prev[cur]; }
    double total_len = 0; for (size_t i=0; i<len-1; i++) total_len += net->distance_matrix[(*path)[i]][(*path)[i+1]];
    double est_osnr = ch_pwr_dbm - total_len*0.2 - amp_nf_db - (-58.0) - 10.0*log10((double)(len-1));
    free(dist); free(prev); free(visited);
    return est_osnr;
}

/* Compute the number of available wavelengths on a path */
int wavelength_count_available_on_path(const wavelength_availability_t *wa, const uint32_t *lp, size_t nl, size_t nw)
{
    if (!wa || !lp) return 0;
    int count = 0;
    for (size_t w = 0; w < nw; w++) { if (wavelength_is_available_along_path(wa,(uint32_t)w,lp,nl)) count++; }
    return count;
}

/* Build routing table for a given node */
routing_table_t* optical_routing_table_build(const optical_network_t *net, uint32_t node_id)
{
    if (!net || node_id >= net->num_nodes) return NULL;
    routing_table_t *rt = (routing_table_t*)calloc(1, sizeof(*rt));
    if (!rt) return NULL;
    rt->node_id = node_id;
    rt->num_entries = net->num_nodes - 1;
    rt->entries = (routing_entry_t*)calloc(rt->num_entries, sizeof(routing_entry_t));
    if (!rt->entries) { free(rt); return NULL; }
    size_t entry_idx = 0;
    for (uint32_t dst = 0; dst < (uint32_t)net->num_nodes; dst++) {
        if (dst == node_id) continue;
        uint32_t *path = NULL; size_t plen = 0;
        double cost = optical_dijkstra_shortest_path(net, node_id, dst, &path, &plen);
        rt->entries[entry_idx].dst_node_id = dst;
        rt->entries[entry_idx].path_cost = cost;
        rt->entries[entry_idx].path_length_hops = plen;
        if (plen >= 2) rt->entries[entry_idx].next_hop_node_id = path[1];
        else rt->entries[entry_idx].next_hop_node_id = dst;
        rt->entries[entry_idx].full_path_nodes = path;
        entry_idx++;
    }
    return rt;
}
void optical_routing_table_destroy(routing_table_t *rt)
{
    if (!rt) return;
    for (size_t i = 0; i < rt->num_entries; i++) free(rt->entries[i].full_path_nodes);
    free(rt->entries); free(rt);
}
void optical_routing_table_print(const routing_table_t *rt)
{
    if (!rt) return;
    printf("Routing table for node %u: ", rt->node_id);
    for (size_t i = 0; i < rt->num_entries; i++)
        printf("  -> %u: next=%u cost=%.1f hops=%zu ", rt->entries[i].dst_node_id, rt->entries[i].next_hop_node_id, rt->entries[i].path_cost, rt->entries[i].path_length_hops);
}

/* Compare two paths by length */
int path_compare_length(const uint32_t *p1, size_t l1, const uint32_t *p2, size_t l2)
{
    if (l1 < l2) return -1;
    if (l1 > l2) return 1;
    for (size_t i=0; i<l1; i++) { if (p1[i]!=p2[i]) return (p1[i]<p2[i])?-1:1; }
    return 0;
}

/* Adaptive routing with OSNR constraint */
int optical_adaptive_routing(const optical_network_t *net, uint32_t src, uint32_t dst, double min_osnr_db, uint32_t **path, size_t *path_len)
{
    if (!net || !net->adjacency || !path || !path_len) return -1;
    size_t N = net->num_nodes;
    if (src >= N || dst >= N) return -1;
    uint32_t *spath = NULL; size_t splen = 0;
    double cost = optical_dijkstra_shortest_path(net, src, dst, &spath, &splen);
    if (cost >= INFINITY) return -1;
    /* Estimate OSNR along path (simplified) */
    double total_loss = cost * 0.22;
    double est_osnr = 3.0 - total_loss - 5.0 - (-58.0) - 10.0*log10((double)splen);
    if (est_osnr >= min_osnr_db) { *path = spath; *path_len = splen; return 0; }
    free(spath);
    *path = NULL; *path_len = 0;
    return -1;
}

/* Compute wavelength utilization percentage */
double wavelength_utilization_pct(const wavelength_availability_t *wa)
{
    if (!wa || wa->num_wavelengths == 0 || wa->num_links == 0) return 0;
    size_t total_slots = wa->num_wavelengths * wa->num_links;
    size_t used = 0;
    for (size_t w = 0; w < wa->num_wavelengths; w++)
        for (size_t l = 0; l < wa->num_links; l++)
            if (!wa->available[w][l]) used++;
    return 100.0 * (double)used / (double)total_slots;
}

/* Path diversity check */
int optical_path_diversity_check(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t K)
{
    if (!net || !net->adjacency) return -1;
    uint32_t **paths = NULL; size_t *lens = NULL; double *costs = NULL;
    int found = optical_yen_ksp(net, src, dst, K, &paths, &lens, &costs);
    if (paths) { for (int i=0; i<found; i++) free(paths[i]); free(paths); }
    free(lens); free(costs);
    return found;
}

void wdm_wavelength_plan_print(const wavelength_grid_t *g)
{
    if (!g) return;
    printf("Wavelength Plan: %zu ch, %u GHz spacing, band %d ", g->num_channels, g->spacing, g->band);
    for (size_t i=0; i<g->num_channels && i<80; i++)
        printf("  CH%u: %.4f THz ", g->channels[i].channel_id, g->channels[i].center_frequency_thz);
}

int wavelength_defrag_benefit(const wavelength_availability_t *wa)
{
    if (!wa) return 0; size_t frag=0;
    for (size_t w=0; w<wa->num_wavelengths; w++) {
        int chg=0; uint8_t prev=wa->available[w][0];
        for (size_t l=1; l<wa->num_links; l++) { if (wa->available[w][l]!=prev) { chg++; prev=wa->available[w][l]; } }
        frag+=(size_t)chg;
    }
    return (int)frag;
}

int paths_are_node_disjoint(const uint32_t *p1, size_t l1, const uint32_t *p2, size_t l2)
{
    if (!p1||!p2||l1<2||l2<2) return 0;
    for (size_t i=1;i<l1-1;i++) for (size_t j=1;j<l2-1;j++) if (p1[i]==p2[j]) return 0;
    return 1;
}

/* ===== Wavelength Conversion ===== */
void wavelength_converter_init(wavelength_converter_t *wc, uint32_t nid, wavelength_conversion_t cap)
{
    if (!wc) return;
    memset(wc, 0, sizeof(*wc));
    wc->node_id = nid;
    wc->capability = cap;
    wc->conversion_penalty_db = (cap == WC_FULL) ? 1.0 : 2.5;
}

int wavelength_converter_can_convert(const wavelength_converter_t *wc, uint32_t from_wl, uint32_t to_wl)
{
    if (!wc) return 0;
    if (wc->capability == WC_FULL) return 1;
    if (wc->capability == WC_NONE) return 0;
    if (wc->capability == WC_LIMITED) {
        for (size_t i=0; i<wc->num_from; i++) if (wc->convertible_from[i]==from_wl) {
            for (size_t j=0; j<wc->num_to; j++) if (wc->convertible_to[j]==to_wl) return 1;
            return 0;
        }
    }
    return 0;
}

void wavelength_converter_destroy(wavelength_converter_t *wc)
{
    if (!wc) return;
    free(wc->convertible_from);
    free(wc->convertible_to);
    wc->convertible_from = NULL;
    wc->convertible_to = NULL;
}

double rwa_impairment_score(const optical_network_t *net, const lightpath_t *lp)
{
    if (!net || !lp) return 999.0;
    double score = 0.0;
    score += lp->total_distance_km * 0.01;
    score += (lp->osnr_db < 20.0) ? (20.0 - lp->osnr_db) * 2.0 : 0.0;
    return score;
}

int rwa_is_feasible_osnr(const lightpath_t *lp, double min_osnr_db)
{
    if (!lp) return 0;
    return (lp->osnr_db >= min_osnr_db) ? 1 : 0;
}
