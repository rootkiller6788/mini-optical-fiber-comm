#include <stdio.h>
#include <stdlib.h>
#include "../include/pon_access.h"

int main(void) {
    printf("=== PON Access Network Example ===
");
    pon_network_t pon;
    pon_network_init(&pon, PON_GPON);
    
    pon.feeder_fiber_km = 10.0;
    pon.distribution_fiber_km = 3.0;
    pon.drop_fiber_max_km = 0.5;
    pon.splitter.split_ratio = 32.0;
    pon.splitter.insertion_loss_db = 17.5;
    
    double budget = pon_power_budget_db(&pon);
    printf("PON power budget: %.1f dB
", budget);
    printf("Budget OK (2 dB margin): %s
", pon_power_budget_ok(&pon, 2.0) ? "YES" : "NO");
    printf("Max reach: %.1f km
", pon_max_reach_km(&pon, 2.0));
    printf("Max split: 1:%.0f
", pon_max_split_ratio(&pon, 2.0));
    
    for (int i = 0; i < 8; i++) {
        onu_t onu;
        onu_init(&onu, i+1, 0.3*(double)i, PON_GPON);
        onu.state = ONU_OPERATION;
        pon_add_onu(&pon, &onu);
    }
    pon_network_print(&pon);
    pon_network_destroy(&pon);
    return 0;
}
