/**
 * wdm_rwa.c — Routing and Wavelength Assignment Implementation (L5, L6, L7)
 *
 * Implements wavelength assignment heuristics (First-Fit, Most-Used,
 * Least-Used, Random-Fit), wavelength continuity checking, and a
 * static RWA solver for wavelength-routed optical networks.
 *
 * The RWA problem (NP-complete in general) is the core resource
 * allocation challenge in WDM networks: given a set of lightpath
 * requests, assign routes and wavelengths while respecting:
 *   - Wavelength continuity: same λ on all links of a lightpath
 *   - Distinct wavelength: different lightpaths on same link
 *     must use different λ
 *
 * References:
 *   - Ramaswami & Sivarajan, IEEE/ACM Trans. Networking, 1995
 *   - Zang et al., IEEE Comm. Surveys & Tutorials, 2000
 *   - Mukherjee, "Optical WDM Networks" (2006), Ch. 3-5
 */

#include "wdm_rwa.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* =========================================================================
 * Wavelength Continuity Checking (L2, L5)
 * ========================================================================= */

bool rwa_is_wavelength_available(const wdm_network_state_t *net_state,
                                  int wavelength,
                                  const int *route, int num_hops)
{
    /* Check wavelength continuity: is this wavelength free on
     * every link along the route?
     *
     * For each hop (route[k] → route[k+1]), we need to find the
     * corresponding link in the adjacency matrix and check if
     * the wavelength is free.
     */

    if (!net_state || !route || num_hops < 1) return false;
    if (wavelength < 0 || wavelength >= net_state->num_wavelengths)
        return false;

    for (int h = 0; h < num_hops; h++) {
        int u = route[h];
        int v = route[h + 1];

        if (u < 0 || v < 0 || u >= net_state->num_nodes
            || v >= net_state->num_nodes)
            return false;

        int link_id = net_state->adjacency[u][v];
        if (link_id < 0 || link_id >= net_state->num_links)
            return false; /* No link between u and v */

        if (net_state->link_wavelengths[link_id][wavelength] != 0)
            return false; /* Wavelength occupied on this link */
    }

    return true;
}

int rwa_available_wavelengths(const wdm_network_state_t *net_state,
                               const int *route, int num_hops,
                               int *available, int max_available)
{
    /* Find all wavelengths that are free on all links of a route.
     *
     * Returns the count of available wavelengths.
     */

    if (!net_state || !route || !available || num_hops < 1)
        return 0;

    int count = 0;
    for (int w = 0; w < net_state->num_wavelengths && count < max_available; w++) {
        if (rwa_is_wavelength_available(net_state, w, route, num_hops)) {
            available[count++] = w;
        }
    }
    return count;
}

int rwa_allocate_wavelength(wdm_network_state_t *net_state,
                             int wavelength,
                             const int *route, int num_hops)
{
    /* Allocate a wavelength on all links of a route.
     * Marks the wavelength as used on each traversed link.
     */

    if (!net_state || !route || num_hops < 1)
        return WDM_ERR_NULL_PTR;
    if (wavelength < 0 || wavelength >= net_state->num_wavelengths)
        return WDM_ERR_INVALID_PARAM;

    if (!rwa_is_wavelength_available(net_state, wavelength, route, num_hops))
        return WDM_ERR_WAVELENGTH_UNAVAIL;

    for (int h = 0; h < num_hops; h++) {
        int link_id = net_state->adjacency[route[h]][route[h + 1]];
        if (link_id < 0) return WDM_ERR_INVALID_PARAM;
        net_state->link_wavelengths[link_id][wavelength] = 1;
    }

    /* Update global wavelength usage count */
    net_state->wavelength_count[wavelength]++;

    return WDM_OK;
}

int rwa_release_wavelength(wdm_network_state_t *net_state,
                            int wavelength,
                            const int *route, int num_hops)
{
    /* Release a previously allocated wavelength on all links.
     */

    if (!net_state || !route || num_hops < 1)
        return WDM_ERR_NULL_PTR;
    if (wavelength < 0 || wavelength >= net_state->num_wavelengths)
        return WDM_ERR_INVALID_PARAM;

    for (int h = 0; h < num_hops; h++) {
        int link_id = net_state->adjacency[route[h]][route[h + 1]];
        if (link_id < 0) continue;
        net_state->link_wavelengths[link_id][wavelength] = 0;
    }

    if (net_state->wavelength_count[wavelength] > 0)
        net_state->wavelength_count[wavelength]--;

    return WDM_OK;
}

/* =========================================================================
 * Wavelength Assignment Heuristics (L5)
 * ========================================================================= */

int rwa_first_fit(wdm_network_state_t *net_state,
                   const int *route, int num_hops)
{
    /* First-Fit: scan wavelengths in order, pick the first available.
     *
     * This is the most widely used heuristic because:
     * 1. Simplicity — O(W * |route|)
     * 2. Packs connections into lower-index wavelengths
     * 3. Reduces fragmentation: higher-index wavelengths stay free
     *    for long lightpaths that need contiguous spectrum
     * 4. No global state tracking needed
     *
     * Reference: Chlamtac et al., INFOCOM 1992
     */

    if (!net_state || !route || num_hops < 1) return -1;

    for (int w = 0; w < net_state->num_wavelengths; w++) {
        if (rwa_is_wavelength_available(net_state, w, route, num_hops))
            return w;
    }
    return -1;
}

int rwa_most_used(wdm_network_state_t *net_state,
                   const int *route, int num_hops)
{
    /* Most-Used: pick the wavelength that is currently most utilized
     * globally (across all links). This maximizes wavelength reuse
     * and can reduce the total number of wavelengths needed.
     *
     * Strategy: among available wavelengths, find the one with
     * highest global usage count. Ties broken by lowest index.
     */

    if (!net_state || !route || num_hops < 1) return -1;

    int best_w = -1;
    int best_usage = -1;

    for (int w = 0; w < net_state->num_wavelengths; w++) {
        if (rwa_is_wavelength_available(net_state, w, route, num_hops)) {
            int usage = net_state->wavelength_count[w];
            if (usage > best_usage) {
                best_usage = usage;
                best_w = w;
            }
        }
    }

    return best_w;
}

int rwa_least_used(const wdm_network_state_t *net_state,
                    const int *route, int num_hops)
{
    /* Least-Used: pick the wavelength that is least utilized globally.
     *
     * This spreads load evenly to minimize physical-layer impairments.
     * In networks where some wavelengths have worse performance
     * (e.g., due to FWM or SRS), spreading connections avoids
     * concentrating them on clean wavelengths.
     *
     * Ties broken by lowest index.
     */

    if (!net_state || !route || num_hops < 1) return -1;

    int best_w = -1;
    int best_usage = net_state->num_links + 999; /* large */

    for (int w = 0; w < net_state->num_wavelengths; w++) {
        if (rwa_is_wavelength_available(net_state, w, route, num_hops)) {
            int usage = net_state->wavelength_count[w];
            if (usage < best_usage) {
                best_usage = usage;
                best_w = w;
            }
        }
    }

    return best_w;
}

int rwa_random_fit(const wdm_network_state_t *net_state,
                    const int *route, int num_hops,
                    unsigned int seed)
{
    /* Random-Fit: collect available wavelengths, pick one randomly.
     *
     * Advantages:
     *   - No global state tracking
     *   - Natural load balancing over many requests
     *   - Simple distributed implementation
     *
     * Uses a simple LCG pseudo-random number generator.
     */

    if (!net_state || !route || num_hops < 1) return -1;

    int available[RWA_MAX_WAVELENGTHS];
    int count = rwa_available_wavelengths(net_state, route, num_hops,
                                           available, RWA_MAX_WAVELENGTHS);
    if (count <= 0) return -1;

    /* Simple LCG: X_{n+1} = (a * X_n + c) mod m */
    seed = (seed * 1103515245 + 12345) & 0x7fffffff;
    int pick = seed % count;

    return available[pick];
}

/* =========================================================================
 * RWA Solver (L5, L6)
 * ========================================================================= */

int rwa_solve_static(wdm_network_state_t *net_state,
                      int heuristic, unsigned int seed)
{
    /* Solve the static RWA problem for a batch of lightpath requests.
     *
     * Processes requests in priority order (highest priority first).
     * Routes must be pre-assigned (via rwa_set_route). The solver
     * only assigns wavelengths using the selected heuristic.
     *
     * For each unassigned request:
     *   1. Check wavelength availability on its route
     *   2. Apply heuristic to select wavelength
     *   3. Allocate and mark as assigned
     *
     * Returns the number of successfully assigned lightpaths.
     *
     * Heuristic codes:
     *   0 = First-Fit
     *   1 = Most-Used
     *   2 = Least-Used
     *   3 = Random-Fit
     */

    if (!net_state) return 0;

    int assigned_count = 0;
    unsigned int local_seed = seed;

    /* Sort requests by priority (descending) — stable sort not needed,
     * just process in order. Requests are already in their array order;
     * we'll do a simple priority-based processing: iterate all, find
     * highest-priority unassigned each round. */

    for (int round = 0; round < net_state->num_lightpaths; round++) {
        int best_idx = -1;
        int best_priority = -1;

        /* Find highest-priority unassigned request that has a route */
        for (int i = 0; i < net_state->num_lightpaths; i++) {
            if (!net_state->lightpaths[i].assigned
                && net_state->lightpaths[i].num_hops > 0
                && net_state->lightpaths[i].priority > best_priority) {
                best_priority = net_state->lightpaths[i].priority;
                best_idx = i;
            }
        }

        if (best_idx < 0) break; /* No more processable requests */

        lightpath_request_t *lp = &net_state->lightpaths[best_idx];

        /* Select wavelength */
        int wl = -1;
        switch (heuristic) {
            case 0: wl = rwa_first_fit(net_state, lp->route, lp->num_hops); break;
            case 1: wl = rwa_most_used(net_state, lp->route, lp->num_hops); break;
            case 2: wl = rwa_least_used(net_state, lp->route, lp->num_hops); break;
            case 3: wl = rwa_random_fit(net_state, lp->route, lp->num_hops,
                                         local_seed); break;
            default: wl = rwa_first_fit(net_state, lp->route, lp->num_hops); break;
        }

        if (wl >= 0) {
            /* Allocate */
            int ret = rwa_allocate_wavelength(net_state, wl,
                                               lp->route, lp->num_hops);
            if (ret == WDM_OK) {
                lp->wavelength = wl;
                lp->assigned = true;
                assigned_count++;
            }
        }
        /* If no wavelength available (wl < 0 or allocate fails),
         * request is blocked — leave it unassigned. */

        /* Advance seed for randomness */
        local_seed = (local_seed * 1103515245 + 12345) & 0x7fffffff;
    }

    return assigned_count;
}

double rwa_blocking_probability(const wdm_network_state_t *net_state)
{
    /* Blocking probability = fraction of lightpath requests that
     * could not be assigned a wavelength.
     *
     * B = 1 - N_assigned / N_total
     */

    if (!net_state || net_state->num_lightpaths <= 0) return 0.0;

    int assigned = 0;
    for (int i = 0; i < net_state->num_lightpaths; i++) {
        if (net_state->lightpaths[i].assigned) assigned++;
    }

    return 1.0 - (double)assigned / net_state->num_lightpaths;
}

void rwa_utilization_stats(const wdm_network_state_t *net_state,
                            double *mean_util,
                            double *max_util,
                            double *min_util)
{
    /* Compute wavelength utilization statistics across all links.
     *
     * Utilization per link = (number of used wavelengths) / W_total
     *
     * Mean: average across all links
     * Max:  most congested link
     * Min:  least congested link
     */

    if (!net_state || !mean_util || !max_util || !min_util) return;
    if (net_state->num_links <= 0 || net_state->num_wavelengths <= 0) {
        *mean_util = *max_util = *min_util = 0.0;
        return;
    }

    int num_valid_links = 0;
    double sum_util = 0.0;
    double util_max = 0.0;
    double util_min = 1.0;

    for (int l = 0; l < net_state->num_links; l++) {
        int used = 0;
        for (int w = 0; w < net_state->num_wavelengths; w++) {
            if (net_state->link_wavelengths[l][w]) used++;
        }
        double util = (double)used / net_state->num_wavelengths;
        sum_util += util;
        num_valid_links++;
        if (util > util_max) util_max = util;
        if (util < util_min) util_min = util;
    }

    if (num_valid_links > 0) {
        *mean_util = sum_util / num_valid_links;
        *max_util = util_max;
        *min_util = (util_min <= 1.0) ? util_min : 0.0;
    } else {
        *mean_util = *max_util = *min_util = 0.0;
    }
}

/* =========================================================================
 * Network State Management (L2)
 * ========================================================================= */

void rwa_init_network(wdm_network_state_t *net_state,
                       int num_nodes,
                       const int adjacency[RWA_MAX_NODES][RWA_MAX_NODES],
                       int num_links, int num_wavelengths)
{
    /* Initialize a WDM network with given topology.
     * Clears all wavelength allocations and lightpath requests.
     */

    if (!net_state) return;

    memset(net_state, 0, sizeof(wdm_network_state_t));

    net_state->num_nodes = num_nodes;
    net_state->num_links = num_links;
    net_state->num_wavelengths = num_wavelengths;

    if (adjacency) {
        for (int i = 0; i < num_nodes && i < RWA_MAX_NODES; i++) {
            for (int j = 0; j < num_nodes && j < RWA_MAX_NODES; j++) {
                net_state->adjacency[i][j] = adjacency[i][j];
            }
        }
    }
}

int rwa_add_request(wdm_network_state_t *net_state,
                     int src, int dst, int priority)
{
    /* Add a lightpath request to the network.
     * Returns the request ID, or -1 if the request table is full.
     */

    if (!net_state) return -1;
    if (net_state->num_lightpaths >= RWA_MAX_LIGHTPATHS) return -1;

    int id = net_state->num_lightpaths;
    lightpath_request_t *lp = &net_state->lightpaths[id];

    lp->request_id = id;
    lp->src_node = src;
    lp->dst_node = dst;
    lp->wavelength = -1;
    lp->num_hops = 0;
    lp->assigned = false;
    lp->priority = priority;

    net_state->num_lightpaths++;
    return id;
}

int rwa_set_route(wdm_network_state_t *net_state,
                   int request_id, const int *route, int num_hops)
{
    /* Set the route for a lightpath request.
     * The route is an array of node indices from source to destination.
     * A route with N nodes has N-1 hops (links).
     */

    if (!net_state || !route) return WDM_ERR_NULL_PTR;
    if (request_id < 0 || request_id >= net_state->num_lightpaths)
        return WDM_ERR_INVALID_PARAM;
    if (num_hops < 1 || num_hops >= RWA_MAX_HOPS)
        return WDM_ERR_INVALID_PARAM;

    lightpath_request_t *lp = &net_state->lightpaths[request_id];

    lp->num_hops = num_hops;
    for (int i = 0; i <= num_hops; i++) { /* num_hops+1 nodes */
        lp->route[i] = route[i];
    }

    return WDM_OK;
}
