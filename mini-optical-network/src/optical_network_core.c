#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include "optical_network_types.h"
#include "routing_wavelength.h"
#include "wdm_system.h"

optical_network_t* optical_network_create(const char *name)
{
    optical_network_t *net = (optical_network_t*)calloc(1, sizeof(optical_network_t));
    if (!net) { fprintf(stderr, "optical_network_create: alloc failed "); return NULL; }
    if (name) { strncpy(net->name, name, sizeof(net->name) - 1); net->name[sizeof(net->name)-1] = 0; }
    net->topology = TOPO_POINT_TO_POINT;
    return net;
}

void optical_network_destroy(optical_network_t **net)
{
    if (!net || !*net) return;
    optical_network_t *n = *net;
    for (size_t i = 0; i < n->num_nodes; i++) { free(n->nodes[i].adjacent_nodes); free(n->nodes[i].link_lengths_km); }
    free(n->nodes); free(n->links);
    for (size_t i = 0; i < n->num_srlgs; i++) free(n->srlgs[i].link_ids);
    free(n->srlgs);
    if (n->adjacency) { for (size_t i = 0; i < n->num_nodes; i++) free(n->adjacency[i]); free(n->adjacency); }
    if (n->distance_matrix) { for (size_t i = 0; i < n->num_nodes; i++) free(n->distance_matrix[i]); free(n->distance_matrix); }
    free(n); *net = NULL;
}

int optical_network_add_node(optical_network_t *net, const optical_node_t *node)
{
    if (!net || !node) return -1;
    optical_node_t *nd = (optical_node_t*)realloc(net->nodes, (net->num_nodes + 1) * sizeof(optical_node_t));
    if (!nd) return -1;
    net->nodes = nd;
    optical_node_t *dst = &net->nodes[net->num_nodes];
    memcpy(dst, node, sizeof(optical_node_t));
    if (node->adjacent_nodes && node->degree > 0) {
        dst->adjacent_nodes = (uint32_t*)malloc(node->degree * sizeof(uint32_t));
        dst->link_lengths_km = (double*)malloc(node->degree * sizeof(double));
        if (!dst->adjacent_nodes || !dst->link_lengths_km) { free(dst->adjacent_nodes); free(dst->link_lengths_km); return -1; }
        memcpy(dst->adjacent_nodes, node->adjacent_nodes, node->degree * sizeof(uint32_t));
        memcpy(dst->link_lengths_km, node->link_lengths_km, node->degree * sizeof(double));
    } else { dst->adjacent_nodes = NULL; dst->link_lengths_km = NULL; }
    net->num_nodes++;
    return 0;
}

int optical_network_add_link(optical_network_t *net, const optical_link_t *link)
{
    if (!net || !link) return -1;
    if (link->src_node_id >= net->num_nodes || link->dst_node_id >= net->num_nodes) return -1;
    if (net->adjacency && net->adjacency[link->src_node_id][link->dst_node_id] >= 0) return -1;
    optical_link_t *nl = (optical_link_t*)realloc(net->links, (net->num_links + 1) * sizeof(optical_link_t));
    if (!nl) return -1;
    net->links = nl;
    optical_link_t *ld = &net->links[net->num_links];
    memcpy(ld, link, sizeof(optical_link_t));
    ld->link_id = (uint32_t)net->num_links;
    net->num_links++;
    optical_node_t *sn = &net->nodes[link->src_node_id];
    uint32_t *sa = (uint32_t*)realloc(sn->adjacent_nodes, (sn->degree + 1) * sizeof(uint32_t));
    double *sl = (double*)realloc(sn->link_lengths_km, (sn->degree + 1) * sizeof(double));
    if (!sa || !sl) { free(sa); free(sl); return -1; }
    sn->adjacent_nodes = sa; sn->link_lengths_km = sl;
    sn->adjacent_nodes[sn->degree] = link->dst_node_id;
    sn->link_lengths_km[sn->degree] = link->length_km;
    sn->degree++; sn->num_ports++;
    optical_node_t *dn = &net->nodes[link->dst_node_id];
    uint32_t *da = (uint32_t*)realloc(dn->adjacent_nodes, (dn->degree + 1) * sizeof(uint32_t));
    double *dl = (double*)realloc(dn->link_lengths_km, (dn->degree + 1) * sizeof(double));
    if (!da || !dl) { free(da); free(dl); return -1; }
    dn->adjacent_nodes = da; dn->link_lengths_km = dl;
    dn->adjacent_nodes[dn->degree] = link->src_node_id;
    dn->link_lengths_km[dn->degree] = link->length_km;
    dn->degree++; dn->num_ports++;
    if (net->adjacency) {
        for (size_t i=0; i<net->num_nodes; i++) { free(net->adjacency[i]); free(net->distance_matrix[i]); }
        free(net->adjacency); free(net->distance_matrix);
        net->adjacency = NULL; net->distance_matrix = NULL;
    }
    return 0;
}

int optical_network_add_srlg(optical_network_t *net, const srlg_t *srlg)
{
    if (!net || !srlg) return -1;
    srlg_t *ns = (srlg_t*)realloc(net->srlgs, (net->num_srlgs + 1) * sizeof(srlg_t));
    if (!ns) return -1;
    net->srlgs = ns;
    srlg_t *sd = &net->srlgs[net->num_srlgs];
    memcpy(sd, srlg, sizeof(srlg_t));
    if (srlg->link_ids && srlg->num_links > 0) {
        sd->link_ids = (uint32_t*)malloc(srlg->num_links * sizeof(uint32_t));
        if (!sd->link_ids) return -1;
        memcpy(sd->link_ids, srlg->link_ids, srlg->num_links * sizeof(uint32_t));
    } else { sd->link_ids = NULL; sd->num_links = 0; }
    net->num_srlgs++;
    return 0;
}
int optical_network_build_topology(optical_network_t *net)
{
    if (!net || net->num_nodes == 0) return -1;
    size_t N = net->num_nodes;
    net->adjacency = (int32_t**)malloc(N * sizeof(int32_t*));
    net->distance_matrix = (double**)malloc(N * sizeof(double*));
    if (!net->adjacency || !net->distance_matrix) return -1;
    for (size_t i = 0; i < N; i++) {
        net->adjacency[i] = (int32_t*)malloc(N * sizeof(int32_t));
        net->distance_matrix[i] = (double*)malloc(N * sizeof(double));
        if (!net->adjacency[i] || !net->distance_matrix[i]) return -1;
        for (size_t j = 0; j < N; j++) {
            net->adjacency[i][j] = -1;
            net->distance_matrix[i][j] = (i == j) ? 0.0 : INFINITY;
        }
    }
    for (size_t l = 0; l < net->num_links; l++) {
        uint32_t u = net->links[l].src_node_id;
        uint32_t v = net->links[l].dst_node_id;
        if (u >= N || v >= N) continue;
        net->adjacency[u][v] = (int32_t)l;
        net->adjacency[v][u] = (int32_t)l;
        net->distance_matrix[u][v] = net->links[l].length_km;
        net->distance_matrix[v][u] = net->links[l].length_km;
    }
    for (size_t i = 0; i < N; i++) {
        size_t deg = 0;
        for (size_t j = 0; j < N; j++) { if (net->adjacency[i][j] >= 0) deg++; }
        net->nodes[i].degree = deg;
        net->nodes[i].num_ports = (uint32_t)deg;
    }
    net->topology = optical_network_detect_topology(net);
    return 0;
}

network_topology_t optical_network_detect_topology(const optical_network_t *net)
{
    if (!net || net->num_nodes < 2) return TOPO_POINT_TO_POINT;
    size_t N = net->num_nodes;
    size_t L = net->num_links;
    size_t max_deg = 0, deg1_count = 0;
    for (size_t i = 0; i < N; i++) {
        if (net->nodes[i].degree > max_deg) max_deg = net->nodes[i].degree;
        if (net->nodes[i].degree == 1) deg1_count++;
    }
    if (max_deg == 2 && N >= 3 && L == N) return TOPO_RING;
    if (max_deg == 2 && deg1_count == 2 && L == N - 1) return TOPO_LINEAR_CHAIN;
    if (max_deg == N - 1 && deg1_count == N - 1 && L == N - 1) return TOPO_STAR;
    if (L == N - 1 && N >= 3) return TOPO_TREE;
    if (L > N && N >= 4) return TOPO_MESH;
    if (N == 2 && L == 1) return TOPO_POINT_TO_POINT;
    return TOPO_HYBRID;
}

static size_t bfs_reachable(const optical_network_t *net, size_t start, int *visited)
{
    if (!net->adjacency) return 0;
    size_t N = net->num_nodes;
    size_t *q = (size_t*)malloc(N * sizeof(size_t));
    if (!q) return 0;
    size_t head = 0, tail = 0, reachable = 0;
    for (size_t i = 0; i < N; i++) visited[i] = 0;
    q[tail++] = start; visited[start] = 1; reachable = 1;
    while (head < tail) {
        size_t u = q[head++];
        for (size_t v = 0; v < N; v++) {
            if (net->adjacency[u][v] >= 0 && !visited[v]) {
                visited[v] = 1; q[tail++] = v; reachable++;
            }
        }
    }
    free(q);
    return reachable;
}

int optical_network_count_components(const optical_network_t *net)
{
    if (!net || net->num_nodes == 0) return -1;
    size_t N = net->num_nodes;
    int *visited = (int*)malloc(N * sizeof(int));
    if (!visited) return -1;
    int comps = 0;
    for (size_t i = 0; i < N; i++) visited[i] = 0;
    for (size_t i = 0; i < N; i++) {
        if (!visited[i]) { comps++; bfs_reachable(net, i, visited); }
    }
    free(visited);
    return comps;
}
int optical_network_validate(const optical_network_t *net)
{
    if (!net) return -1;
    if (net->num_nodes < 2) return 1;
    if (net->num_links < 1) return 2;
    int comps = optical_network_count_components(net);
    if (comps < 0) return 3;
    if (comps > 1) return 4;
    for (size_t l = 0; l < net->num_links; l++) {
        if (net->links[l].src_node_id >= net->num_nodes || net->links[l].dst_node_id >= net->num_nodes) return 5;
        if (net->links[l].src_node_id == net->links[l].dst_node_id) return 6;
        if (net->links[l].length_km <= 0) return 7;
    }
    for (size_t s = 0; s < net->num_srlgs; s++) {
        for (size_t l = 0; l < net->srlgs[s].num_links; l++) {
            if (net->srlgs[s].link_ids[l] >= net->num_links) return 8;
        }
    }
    return 0;
}

static void tarjan_dfs(const optical_network_t *net, size_t u, int *disc, int *low, int *parent, int *is_art, int *time)
{
    size_t N = net->num_nodes;
    int children = 0;
    disc[u] = low[u] = ++(*time);
    for (size_t v = 0; v < N; v++) {
        if (net->adjacency[u][v] < 0) continue;
        if (disc[v] == -1) {
            children++; parent[v] = (int)u;
            tarjan_dfs(net, v, disc, low, parent, is_art, time);
            if (low[v] < low[u]) low[u] = low[v];
            if (parent[u] != -1 && low[v] >= disc[u]) is_art[u] = 1;
        } else if ((int)v != parent[u]) {
            if (disc[v] < low[u]) low[u] = disc[v];
        }
    }
    if (parent[u] == -1 && children > 1) is_art[u] = 1;
}

int optical_network_is_two_connected(const optical_network_t *net)
{
    if (!net || net->num_nodes < 3 || !net->adjacency) return 0;
    size_t N = net->num_nodes;
    int *disc = (int*)malloc(N * sizeof(int));
    int *low = (int*)malloc(N * sizeof(int));
    int *parent = (int*)malloc(N * sizeof(int));
    int *is_art = (int*)calloc(N, sizeof(int));
    if (!disc || !low || !parent || !is_art) { free(disc); free(low); free(parent); free(is_art); return -1; }
    for (size_t i = 0; i < N; i++) { disc[i] = -1; low[i] = -1; parent[i] = -1; }
    int time = 0;
    tarjan_dfs(net, 0, disc, low, parent, is_art, &time);
    for (size_t i = 0; i < N; i++) { if (disc[i] == -1) { free(disc); free(low); free(parent); free(is_art); return 0; } }
    int has_art = 0;
    for (size_t i = 0; i < N; i++) { if (is_art[i]) { has_art = 1; break; } }
    free(disc); free(low); free(parent); free(is_art);
    return has_art ? 0 : 1;
}

int optical_network_max_node_degree(const optical_network_t *net)
{
    if (!net || net->num_nodes == 0) return -1;
    int max_deg = 0;
    for (size_t i = 0; i < net->num_nodes; i++) { if ((int)net->nodes[i].degree > max_deg) max_deg = (int)net->nodes[i].degree; }
    return max_deg;
}

double optical_network_diameter_km(const optical_network_t *net)
{
    if (!net || !net->distance_matrix || net->num_nodes < 2) return -1.0;
    size_t N = net->num_nodes;
    double diam = 0.0;
    for (size_t i = 0; i < N; i++) {
        for (size_t j = i+1; j < N; j++) {
            double d = net->distance_matrix[i][j];
            if (d < INFINITY && d > diam) diam = d;
        }
    }
    return (diam > 0.0) ? diam : -1.0;
}

int optical_network_srlg_conflict(const optical_network_t *net, uint32_t l1, uint32_t l2)
{
    if (!net) return 0;
    for (size_t s = 0; s < net->num_srlgs; s++) {
        int h1=0, h2=0;
        for (size_t l = 0; l < net->srlgs[s].num_links; l++) {
            if (net->srlgs[s].link_ids[l] == l1) h1=1;
            if (net->srlgs[s].link_ids[l] == l2) h2=1;
        }
        if (h1 && h2) return 1;
    }
    return 0;
}

uint32_t optical_network_index_to_node_id(const optical_network_t *net, size_t idx)
{
    if (!net || idx >= net->num_nodes) return UINT32_MAX;
    return net->nodes[idx].node_id;
}

size_t optical_network_node_id_to_index(const optical_network_t *net, uint32_t id)
{
    if (!net) return SIZE_MAX;
    for (size_t i=0; i<net->num_nodes; i++) { if (net->nodes[i].node_id==id) return i; }
    return SIZE_MAX;
}

void optical_network_print_summary(const optical_network_t *net)
{
    if (!net) { printf("Network: NULL "); return; }
    printf("=== Optical Network: %s === ", net->name);
    printf("Nodes: %zu  Links: %zu  SRLGs: %zu ", net->num_nodes, net->num_links, net->num_srlgs);
    const char *tnames[] = {"P2P","Chain","Ring","Mesh","Star","Tree","Bus","Hybrid"};
    printf("Topology: %s ", tnames[net->topology <= TOPO_HYBRID ? net->topology : 7]);
    printf("Max Degree: %d ", optical_network_max_node_degree(net));
    printf("Components: %d ", optical_network_count_components(net));
    printf("2-Connected: %s ", optical_network_is_two_connected(net) ? "Yes" : "No");
    printf("Diameter: %.1f km ", optical_network_diameter_km(net));
    const char *ntypes[] = {"Terminal","OADM","ROADM","OXC","Amp","Regen"};
    for (size_t i=0; i<net->num_nodes; i++)
        printf("  [%zu] %s (%s) deg=%zu ", i, net->nodes[i].name, ntypes[net->nodes[i].type], net->nodes[i].degree);
}

/* ===== Extended Network Algorithms ===== */

typedef struct {
    size_t node_index;
    double cost;
} heap_node_t;

static void heap_sift_up(heap_node_t *heap, size_t *pos, size_t idx)
{
    while (idx > 0) {
        size_t parent = (idx - 1) / 2;
        if (heap[idx].cost < heap[parent].cost) {
            heap_node_t tmp = heap[idx]; heap[idx] = heap[parent]; heap[parent] = tmp;
            pos[heap[idx].node_index] = idx;
            pos[heap[parent].node_index] = parent;
            idx = parent;
        } else break;
    }
}

static void heap_sift_down(heap_node_t *heap, size_t *pos, size_t idx, size_t size)
{
    while (1) {
        size_t left = 2*idx + 1, right = 2*idx + 2, smallest = idx;
        if (left < size && heap[left].cost < heap[smallest].cost) smallest = left;
        if (right < size && heap[right].cost < heap[smallest].cost) smallest = right;
        if (smallest != idx) {
            heap_node_t tmp = heap[idx]; heap[idx] = heap[smallest]; heap[smallest] = tmp;
            pos[heap[idx].node_index] = idx;
            pos[heap[smallest].node_index] = smallest;
            idx = smallest;
        } else break;
    }
}

double optical_dijkstra_heap(const optical_network_t *net, uint32_t src, uint32_t dst, uint32_t **path, size_t *path_len)
{
    if (!net || !net->adjacency || !path || !path_len) return INFINITY;
    size_t N = net->num_nodes;
    if (src >= N || dst >= N) return INFINITY;
    double *dist = (double*)malloc(N * sizeof(double));
    int *prev = (int*)malloc(N * sizeof(int));
    size_t *hpos = (size_t*)malloc(N * sizeof(size_t));
    heap_node_t *heap = (heap_node_t*)malloc(N * sizeof(heap_node_t));
    if (!dist || !prev || !hpos || !heap) { free(dist); free(prev); free(hpos); free(heap); return INFINITY; }
    size_t heap_size = 0;
    for (size_t i = 0; i < N; i++) { dist[i] = INFINITY; prev[i] = -1; hpos[i] = SIZE_MAX; }
    dist[src] = 0.0;
    heap[heap_size] = (heap_node_t){src, 0.0}; hpos[src] = heap_size; heap_size++;
    while (heap_size > 0) {
        heap_node_t u_node = heap[0];
        size_t u = u_node.node_index;
        if (u_node.cost > dist[u]) { heap[0] = heap[--heap_size]; if (heap_size>0) heap_sift_down(heap,hpos,0,heap_size); continue; }
        if (u == dst) break;
        heap[0] = heap[--heap_size];
        if (heap_size > 0) heap_sift_down(heap, hpos, 0, heap_size);
        hpos[u] = SIZE_MAX;
        for (size_t v = 0; v < N; v++) {
            if (net->adjacency[u][v] < 0) continue;
            double alt = dist[u] + net->distance_matrix[u][v];
            if (alt < dist[v]) {
                dist[v] = alt; prev[v] = (int)u;
                if (hpos[v] == SIZE_MAX) {
                    heap[heap_size] = (heap_node_t){v, alt}; hpos[v] = heap_size; heap_size++;
                    heap_sift_up(heap, hpos, heap_size - 1);
                } else {
                    heap[hpos[v]].cost = alt;
                    heap_sift_up(heap, hpos, hpos[v]);
                }
            }
        }
    }
    double result = dist[dst];
    if (result >= INFINITY) { free(dist); free(prev); free(hpos); free(heap); *path=NULL; *path_len=0; return INFINITY; }
    size_t len = 0; int cur = (int)dst;
    while (cur != -1) { len++; cur = prev[cur]; }
    *path = (uint32_t*)malloc(len * sizeof(uint32_t));
    if (!*path) { free(dist); free(prev); free(hpos); free(heap); return INFINITY; }
    *path_len = len; cur = (int)dst;
    for (size_t i = len; i > 0; i--) { (*path)[i-1] = (uint32_t)cur; cur = prev[cur]; }
    free(dist); free(prev); free(hpos); free(heap);
    return result;
}

/* Check if a network path exists between src and dst */
int optical_network_has_path(const optical_network_t *net, uint32_t src, uint32_t dst)
{
    if (!net || src >= net->num_nodes || dst >= net->num_nodes) return 0;
    uint32_t *path = NULL; size_t plen = 0;
    double cost = optical_dijkstra_shortest_path(net, src, dst, &path, &plen);
    free(path);
    return (cost < INFINITY) ? 1 : 0;
}

/* Compute average node degree */
double optical_network_average_degree(const optical_network_t *net)
{
    if (!net || net->num_nodes == 0) return 0.0;
    size_t total = 0;
    for (size_t i = 0; i < net->num_nodes; i++) total += net->nodes[i].degree;
    return (double)total / (double)net->num_nodes;
}

/* Compute total fiber length in the network */
double optical_network_total_fiber_km(const optical_network_t *net)
{
    if (!net) return 0.0;
    double total = 0.0;
    for (size_t l = 0; l < net->num_links; l++) total += net->links[l].length_km;
    return total;
}

/* Traffic matrix operations */

traffic_matrix_t* traffic_matrix_create(size_t N)
{
    traffic_matrix_t *tm = (traffic_matrix_t*)calloc(1, sizeof(*tm));
    if (!tm) return NULL;
    tm->num_nodes = N;
    tm->demand_gbps = (double**)malloc(N * sizeof(double*));
    if (!tm->demand_gbps) { free(tm); return NULL; }
    for (size_t i = 0; i < N; i++) {
        tm->demand_gbps[i] = (double*)calloc(N, sizeof(double));
        if (!tm->demand_gbps[i]) { for(size_t j=0;j<i;j++)free(tm->demand_gbps[j]); free(tm->demand_gbps); free(tm); return NULL; }
    }
    return tm;
}
void traffic_matrix_destroy(traffic_matrix_t *tm)
{
    if (!tm) return;
    for (size_t i=0; i<tm->num_nodes; i++) free(tm->demand_gbps[i]);
    free(tm->demand_gbps); free(tm);
}
void traffic_matrix_set_demand(traffic_matrix_t *tm, size_t src, size_t dst, double gbps)
{
    if (!tm || src>=tm->num_nodes||dst>=tm->num_nodes) return;
    tm->demand_gbps[src][dst] = gbps;
}
double traffic_matrix_total_demand(const traffic_matrix_t *tm)
{
    if (!tm) return 0;
    double total=0;
    for(size_t i=0;i<tm->num_nodes;i++)for(size_t j=0;j<tm->num_nodes;j++) total+=tm->demand_gbps[i][j];
    return total;
}

/* Network capacity estimation */
double optical_network_total_capacity_thz_km(const optical_network_t *net, double spectrum_thz)
{
    if (!net) return 0;
    double total_km = optical_network_total_fiber_km(net);
    return spectrum_thz * total_km;
}

/* Find the link ID between two adjacent nodes, -1 if not adjacent */
int optical_network_find_link(const optical_network_t *net, uint32_t n1, uint32_t n2)
{
    if (!net || !net->adjacency) return -1;
    if (n1 >= net->num_nodes || n2 >= net->num_nodes) return -1;
    return net->adjacency[n1][n2];
}

/* ===== Network Economics and Planning ===== */

double optical_network_cost_estimate(const optical_network_t *net, double cost_per_km, double cost_per_node, double cost_per_amp)
{
    if (!net) return 0.0;
    double fiber_cost = optical_network_total_fiber_km(net) * cost_per_km;
    double node_cost = (double)net->num_nodes * cost_per_node;
    size_t amp_count = 0;
    for (size_t i = 0; i < net->num_nodes; i++) {
        if (net->nodes[i].type == NODE_AMPLIFIER) amp_count++;
    }
    double amp_cost = (double)amp_count * cost_per_amp;
    return fiber_cost + node_cost + amp_cost;
}

double optical_network_spectral_efficiency_bps_hz(const optical_network_t *net, double total_capacity_gbps, double spectrum_thz)
{
    if (spectrum_thz <= 0) return 0.0;
    return total_capacity_gbps / (spectrum_thz * 1000.0);
}

int optical_network_count_nodes_by_type(const optical_network_t *net, optical_node_type_t ntype)
{
    if (!net) return 0;
    int count = 0;
    for (size_t i = 0; i < net->num_nodes; i++) { if (net->nodes[i].type == ntype) count++; }
    return count;
}

double optical_network_average_link_length_km(const optical_network_t *net)
{
    if (!net || net->num_links == 0) return 0.0;
    double total = 0.0;
    for (size_t l = 0; l < net->num_links; l++) total += net->links[l].length_km;
    return total / (double)net->num_links;
}

int optical_network_is_connected(const optical_network_t *net)
{
    int comps = optical_network_count_components(net);
    return (comps == 1) ? 1 : 0;
}

/* Network resilience score */
double optical_network_resilience_score(const optical_network_t *net)
{
    if (!net) return 0.0;
    double score = 0.0;
    if (optical_network_is_two_connected(net) == 1) score += 50.0;
    double avg_deg = optical_network_average_degree(net);
    if (avg_deg >= 3.0) score += 30.0;
    else if (avg_deg >= 2.0) score += 15.0;
    int num_srlg = (net->num_srlgs > 0) ? 1 : 0;
    if (!num_srlg) score += 20.0;
    return (score > 100.0) ? 100.0 : score;
}

int optical_network_count_bidirectional_links(const optical_network_t *net)
{
    if (!net || !net->adjacency) return 0;
    int count = 0;
    for (size_t i = 0; i < net->num_nodes; i++)
        for (size_t j = i+1; j < net->num_nodes; j++)
            if (net->adjacency[i][j] >= 0 && net->adjacency[j][i] >= 0) count++;
    return count;
}

int optical_network_is_tree(const optical_network_t *net)
{ if (!net) return 0; return (net->num_links == net->num_nodes - 1 && optical_network_is_connected(net)) ? 1 : 0; }

int optical_network_is_ring(const optical_network_t *net)
{ if (!net) return 0; return (net->num_links == net->num_nodes && optical_network_max_node_degree(net) == 2 && optical_network_is_connected(net)) ? 1 : 0; }

double optical_network_clustering_coefficient(const optical_network_t *net)
{
    if (!net || !net->adjacency || net->num_nodes < 3) return 0.0;
    double total = 0.0;
    for (size_t i = 0; i < net->num_nodes; i++) {
        size_t nb = net->nodes[i].degree;
        if (nb < 2) continue;
        size_t links_between = 0;
        for (size_t j=0; j<net->num_nodes; j++)
            for (size_t k=j+1; k<net->num_nodes; k++)
                if (net->adjacency[i][j]>=0 && net->adjacency[i][k]>=0 && net->adjacency[j][k]>=0) links_between++;
        double max_links = (double)(nb*(nb-1))/2.0;
        total += (max_links>0) ? (double)links_between/max_links : 0.0;
    }
    return total / (double)net->num_nodes;
}

double optical_network_estimate_reach_km(const optical_network_t *net, uint32_t src, uint32_t dst, double launch_dbm, double rx_sens_dbm)
{
    if (!net || src>=net->num_nodes||dst>=net->num_nodes) return 0.0;
    uint32_t *path=NULL; size_t plen=0;
    double dist=optical_dijkstra_shortest_path(net,src,dst,&path,&plen); free(path);
    return (dist<INFINITY) ? (launch_dbm-rx_sens_dbm)/0.25 : 0.0;
}

/* Module: mini-optical-network -- Optical networking fundamentals.
 * Covers: DWDM, OSNR, RWA, PON, protection, OTN, nonlinear effects.
 * Reference: Agrawal (2021), Ramaswami & Sivarajan (2010), ITU-T G.694.1/G.709/G.984.
 */
