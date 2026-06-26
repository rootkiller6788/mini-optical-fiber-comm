#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>
#include "../include/optical_network_types.h"
#include "../include/wdm_system.h"
#include "../include/optical_link_budget.h"

static int test_network_create() {
    optical_network_t *net = optical_network_create("test");
    assert(net != NULL);
    assert(net->num_nodes == 0);
    optical_network_destroy(&net);
    assert(net == NULL);
    return 1;
}

static int test_frequency_conversion() {
    double wl = frequency_to_wavelength_nm(193.1);
    assert(fabs(wl - 1552.52) < 0.1);
    double freq = wavelength_to_frequency_thz(1552.52);
    assert(fabs(freq - 193.1) < 0.01);
    return 1;
}

static int test_q_to_ber() {
    double ber = q_factor_to_ber(7.0);
    assert(ber < 1e-11);
    assert(ber > 0);
    double q = ber_to_q_factor(1e-12);
    assert(fabs(q - 7.0) < 2.0);
    return 1;
}

static int test_noise_calculations() {
    double thermal = compute_thermal_noise_dbm(1e9, 300.0);
    assert(thermal < -80.0);
    double nl_shift = compute_nonlinear_phase_shift(1.3, 0.001, 20.0);
    assert(nl_shift > 0);
    assert(nl_shift < 1.0);
    return 1;
}

static int test_link_budget() {
    double max_reach = compute_max_reach_km(3.0, -28.0, 0.22, 0.1, 4, 3.0);
    assert(max_reach > 0);
    assert(max_reach < 200);
    return 1;
}

static int test_dispersion_penalty() {
    double penalty = compute_dispersion_penalty_db(1700.0, 10.0, 1550.0);
    assert(penalty >= 0);
    return 1;
}

int main(void) {
    int passed = 0, total = 0;
    printf("=== Optical Network Tests === ");
    total++; if (test_network_create()) { passed++; printf("PASS: network_create "); }
    total++; if (test_frequency_conversion()) { passed++; printf("PASS: frequency_conversion "); }
    total++; if (test_q_to_ber()) { passed++; printf("PASS: q_to_ber "); }
    total++; if (test_noise_calculations()) { passed++; printf("PASS: noise_calculations "); }
    total++; if (test_link_budget()) { passed++; printf("PASS: link_budget "); }
    total++; if (test_dispersion_penalty()) { passed++; printf("PASS: dispersion_penalty "); }
    printf(" %d / %d tests passed ", passed, total);
    return (passed == total) ? 0 : 1;
}
