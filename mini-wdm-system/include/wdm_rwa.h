/**
 * wdm_rwa.h — Routing and Wavelength Assignment for WDM Networks (L5, L6, L7)
 *
 * In wavelength-routed optical networks, each lightpath (end-to-end
 * connection) must be assigned a route and a wavelength, subject to:
 *   1. Wavelength continuity constraint: same wavelength on all links
 *   2. Distinct wavelength constraint: no two lightpaths share a wavelength
 *      on the same fiber link
 *
 * The RWA problem is NP-complete in general networks. Heuristic algorithms
 * (first-fit, random-fit, most-used, least-used) are used in practice.
 *
 * References:
 *   - Ramaswami & Sivarajan, "Routing and Wavelength Assignment in
 *     All-Optical Networks", IEEE/ACM Trans. Networking, 1995
 *   - Zang et al., "A Review of Routing and Wavelength Assignment
 *     Approaches", IEEE Comm. Surveys, 2000
 *   - Mukherjee, "Optical WDM Networks" (2006)
 *   - Stern et al., "Multiwavelength Optical Networks" (2009), Ch. 7
 */

#ifndef WDM_RWA_H
#define WDM_RWA_H

#include "wdm_types.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * RWA Network Representation (L2)
 * ========================================================================= */

/** Maximum number of nodes and wavelengths for static allocation */
#define RWA_MAX_NODES         64
#define RWA_MAX_WAVELENGTHS  128
#define RWA_MAX_LINKS        256
#define RWA_MAX_LIGHTPATHS   256
#define RWA_MAX_HOPS          32

/** A lightpath request in a WDM network */
typedef struct {
    int   request_id;       /**< Unique request identifier */
    int   src_node;         /**< Source node index */
    int   dst_node;         /**< Destination node index */
    int   wavelength;       /**< Assigned wavelength (-1 if unassigned) */
    int   route[RWA_MAX_HOPS]; /**< Node sequence of assigned route */
    int   num_hops;         /**< Number of hops (links) in route */
    bool  assigned;         /**< Whether request has been assigned */
    int   priority;         /**< Request priority (higher = more important) */
} lightpath_request_t;

/** WDM network state for RWA solver */
typedef struct {
    int                   num_nodes;              /**< Number of network nodes */
    int                   num_links;              /**< Number of fiber links */
    int                   num_wavelengths;        /**< Wavelengths per fiber */
    int                   adjacency[RWA_MAX_NODES][RWA_MAX_NODES]; /**< Adjacency matrix */
    int                   link_wavelengths[RWA_MAX_LINKS][RWA_MAX_WAVELENGTHS]; /**< Link-wavelength usage */
    lightpath_request_t   lightpaths[RWA_MAX_LIGHTPATHS]; /**< Lightpath requests */
    int                   num_lightpaths;         /**< Number of requests */
    int                   wavelength_count[RWA_MAX_WAVELENGTHS]; /**< Global usage count per λ */
} wdm_network_state_t;

/* =========================================================================
 * Wavelength Assignment Heuristics (L5)
 * ========================================================================= */

/**
 * Assign a wavelength using the First-Fit heuristic.
 *
 * First-Fit: scan wavelengths in fixed order (0, 1, 2, ...),
 * assign the first wavelength that is available on all links
 * of the given route.
 *
 * Complexity: O(W * |route|) where W = number of wavelengths.
 *
 * First-Fit packs connections into lower-index wavelengths,
 * reducing wavelength fragmentation and increasing the
 * probability that higher-index wavelengths remain free for
 * longer lightpaths.
 *
 * @param net_state     Network state
 * @param route         Array of node indices forming the route
 * @param num_hops      Number of hops (links) in route
 * @return Assigned wavelength index, or -1 if no wavelength available
 */
int rwa_first_fit(wdm_network_state_t *net_state,
                   const int *route, int num_hops);

/**
 * Assign a wavelength using the Most-Used heuristic.
 *
 * Most-Used: select the wavelength that is currently most utilized
 * across the entire network. This attempts to maximize wavelength
 * reuse and pack lightpaths efficiently.
 *
 * Ties are broken choosing the lowest wavelength index.
 *
 * @param net_state     Network state
 * @param route         Array of node indices forming the route
 * @param num_hops      Number of hops (links) in route
 * @return Assigned wavelength index, or -1 if no wavelength available
 */
int rwa_most_used(wdm_network_state_t *net_state,
                   const int *route, int num_hops);

/**
 * Assign a wavelength using the Least-Used heuristic.
 *
 * Least-Used: select the wavelength that is currently least utilized
 * globally. This spreads load evenly across wavelengths, which can
 * help in networks with wavelength-dependent impairments.
 *
 * @param net_state     Network state
 * @param route         Route node sequence
 * @param num_hops      Number of hops
 * @return Assigned wavelength index, or -1 if none available
 */
int rwa_least_used(const wdm_network_state_t *net_state,
                    const int *route, int num_hops);

/**
 * Assign a wavelength using the Random-Fit heuristic.
 *
 * Random-Fit: collect all available wavelengths for the route,
 * then pick one uniformly at random.
 *
 * This provides load balancing over many requests without
 * tracking global state.
 *
 * @param net_state     Network state
 * @param route         Route node sequence
 * @param num_hops      Number of hops
 * @param seed          Random seed for reproducibility
 * @return Assigned wavelength index, or -1 if none available
 */
int rwa_random_fit(const wdm_network_state_t *net_state,
                    const int *route, int num_hops,
                    unsigned int seed);

/* =========================================================================
 * Wavelength Continuity & Feasibility (L2, L5)
 * ========================================================================= */

/**
 * Check whether a wavelength is available on all links of a route.
 *
 * Wavelength continuity constraint: a lightpath must use the same
 * wavelength on every fiber link it traverses (assuming no wavelength
 * converters).
 *
 * @param net_state    Network state
 * @param wavelength   Wavelength index to check
 * @param route        Route node sequence
 * @param num_hops     Number of hops
 * @return true if wavelength is free on all links of the route
 */
bool rwa_is_wavelength_available(const wdm_network_state_t *net_state,
                                  int wavelength,
                                  const int *route, int num_hops);

/**
 * Find all available wavelengths for a given route.
 *
 * @param net_state      Network state
 * @param route          Route node sequence
 * @param num_hops       Number of hops
 * @param available      [out] Array of available wavelength indices
 * @param max_available  Maximum size of available array
 * @return Number of available wavelengths found
 */
int rwa_available_wavelengths(const wdm_network_state_t *net_state,
                               const int *route, int num_hops,
                               int *available, int max_available);

/**
 * Allocate a wavelength on all links of a route.
 * Mark the wavelength as used on each link the route traverses.
 *
 * @param net_state   Network state (modified)
 * @param wavelength  Wavelength to allocate
 * @param route       Route node sequence
 * @param num_hops    Number of hops
 * @return WDM_OK on success, WDM_ERR_WAVELENGTH_UNAVAIL if occupied
 */
int rwa_allocate_wavelength(wdm_network_state_t *net_state,
                             int wavelength,
                             const int *route, int num_hops);

/**
 * Release a wavelength on all links of a route.
 *
 * @param net_state   Network state (modified)
 * @param wavelength  Wavelength to release
 * @param route       Route node sequence
 * @param num_hops    Number of hops
 * @return WDM_OK on success
 */
int rwa_release_wavelength(wdm_network_state_t *net_state,
                            int wavelength,
                            const int *route, int num_hops);

/* =========================================================================
 * RWA Solver (L5, L6)
 * ========================================================================= */

/**
 * Solve the static RWA problem for a batch of lightpath requests.
 *
 * This function processes lightpath requests in priority order (highest
 * first). Each request is pre-computed with a route; the solver only
 * assigns wavelengths.
 *
 * Algorithm: for each unassigned request (in priority order):
 *   1. Check which wavelengths are free on the pre-assigned route
 *   2. Apply the selected heuristic to pick a wavelength
 *   3. Allocate and mark the request as assigned
 *
 * @param net_state   Network state with lightpath requests
 * @param heuristic   0=First-Fit, 1=Most-Used, 2=Least-Used, 3=Random-Fit
 * @param seed        Random seed (for random-fit only)
 * @return Number of successfully assigned lightpaths
 */
int rwa_solve_static(wdm_network_state_t *net_state,
                      int heuristic, unsigned int seed);

/**
 * Compute the blocking probability for the current state.
 *
 * Blocking = 1 - (num_assigned / num_requests)
 *
 * @param net_state  Network state after RWA solving
 * @return Blocking probability (0..1)
 */
double rwa_blocking_probability(const wdm_network_state_t *net_state);

/**
 * Compute wavelength utilization statistics.
 *
 * @param net_state       Network state
 * @param mean_util       [out] Mean wavelength utilization across links
 * @param max_util        [out] Maximum utilization on any link
 * @param min_util        [out] Minimum utilization on any link
 */
void rwa_utilization_stats(const wdm_network_state_t *net_state,
                            double *mean_util,
                            double *max_util,
                            double *min_util);

/* =========================================================================
 * Network State Management (L2)
 * ========================================================================= */

/**
 * Initialize a WDM network state with given topology.
 *
 * @param net_state      Network state to initialize
 * @param num_nodes      Number of nodes
 * @param adjacency      Adjacency matrix (adj[i][j] = link_id or -1)
 * @param num_links      Number of fiber links
 * @param num_wavelengths Wavelengths per fiber
 */
void rwa_init_network(wdm_network_state_t *net_state,
                       int num_nodes,
                       const int adjacency[RWA_MAX_NODES][RWA_MAX_NODES],
                       int num_links, int num_wavelengths);

/**
 * Add a lightpath request to the network state.
 *
 * @param net_state   Network state
 * @param src         Source node
 * @param dst         Destination node
 * @param priority    Request priority
 * @return Request ID, or -1 if full
 */
int rwa_add_request(wdm_network_state_t *net_state,
                     int src, int dst, int priority);

/**
 * Set the route for a lightpath request.
 *
 * @param net_state  Network state
 * @param request_id Request to update
 * @param route      Node sequence
 * @param num_hops   Number of hops
 * @return WDM_OK on success
 */
int rwa_set_route(wdm_network_state_t *net_state,
                   int request_id, const int *route, int num_hops);

#ifdef __cplusplus
}
#endif

#endif /* WDM_RWA_H */
