#include <stdio.h>
#include <stdlib.h>
#include "../include/optical_network_types.h"
#include "../include/routing_wavelength.h"

int main(void) {
    printf("=== Optical Network Topology Example ===
");
    optical_network_t *net = optical_network_create("MetroRing");
    
    for (int i = 0; i < 5; i++) {
        optical_node_t n;
        memset(&n, 0, sizeof(n));
        n.node_id = i;
        snprintf(n.name, sizeof(n.name), "Node_%d", i);
        n.type = (i == 2) ? NODE_OADM : NODE_TERMINAL;
        optical_network_add_node(net, &n);
    }
    
    for (int i = 0; i < 5; i++) {
        optical_link_t l;
        memset(&l, 0, sizeof(l));
        l.src_node_id = i;
        l.dst_node_id = (i + 1) % 5;
        l.length_km = 80.0;
        l.attenuation_db_per_km = 0.22;
        l.fiber_type = FIBER_G652_SSMF;
        optical_network_add_link(net, &l);
    }
    
    optical_network_build_topology(net);
    optical_network_print_summary(net);
    
    uint32_t *path = NULL; size_t plen = 0;
    double cost = optical_dijkstra_shortest_path(net, 0, 3, &path, &plen);
    printf("
Shortest path 0->3: cost=%.1f km, hops=%zu
", cost, plen);
    for (size_t i = 0; i < plen; i++) printf("  -> %u", path[i]);
    printf("
");
    free(path);
    optical_network_destroy(&net);
    return 0;
}
