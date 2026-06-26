/**
 * @file test_photonic.c
 * @brief Tests for core photonic definitions (L1-L2)
 */

#include <math.h>
#include <assert.h>
#include <stdio.h>
#include "photonic_defs.h"

#define TOL 1e-10

static void test_wavelength_conversion(void) {
    double lambda = 1550e-9;
    double freq = photonic_wavelength_to_frequency(lambda);
    double lambda_back = photonic_frequency_to_wavelength(freq);
    assert(fabs(lambda - lambda_back) / lambda < TOL);
    double omega = photonic_wavelength_to_omega(lambda);
    assert(omega > 0.0);
    assert(fabs(omega - 2.0 * PHOTONIC_PI * freq) / omega < TOL);
    printf("PASS: wavelength conversion\n");
}

static void test_photon_energy(void) {
    double lambda = 1550e-9;
    double e_j = photonic_photon_energy_j(lambda);
    assert(e_j > 0.0 && e_j < 2e-19);
    double e_ev = photonic_photon_energy_ev(lambda);
    assert(fabs(e_ev - 0.8) < 0.01);
    printf("PASS: photon energy\n");
}

static void test_waveguide_init(void) {
    photonic_waveguide_t wg;
    photonic_waveguide_init_soi(&wg, 500.0, 220.0, 1e-3);
    assert(wg.type == PHOTONIC_WG_STRIP);
    assert(fabs(wg.width - 500e-9) < 1e-15);
    assert(wg.n_modes == 1);
    assert(wg.te_mode.n_eff > wg.clad_index);
    assert(wg.te_mode.confinement > 0.0);
    printf("PASS: waveguide init\n");
}

static void test_pd_noise(void) {
    photonic_pd_t pd;
    photonic_pd_init_wg_ge(&pd);
    double shot_noise = photonic_pd_shot_noise(&pd, 1e-3, 10e9);
    assert(shot_noise > 0.0);
    double thermal_noise = photonic_pd_thermal_noise(300.0, 10e9, 50.0);
    assert(thermal_noise > 0.0);
    double snr = photonic_pd_snr(&pd, 1e-3, 10e9, 300.0, 50.0, -150.0);
    assert(snr > 1.0);
    printf("PASS: PD noise models\n");
}

static void test_laser(void) {
    photonic_laser_t laser;
    photonic_laser_init_dfb_1550(&laser);
    assert(laser.type == PHOTONIC_LASER_DFB);
    assert(fabs(laser.wavelength_nm - 1550.0) < 1.0);
    assert(laser.threshold_current_ma > 0.0);
    double n_th = photonic_laser_threshold_carrier_density(&laser);
    assert(n_th > 1e23);
    printf("PASS: laser model\n");
}

static void test_power_conversion(void) {
    double dbm = 0.0;
    double watts = photonic_dbm_to_watts(dbm);
    assert(fabs(watts - 0.001) < 1e-6);
    double dbm_back = photonic_watts_to_dbm(watts);
    assert(fabs(dbm - dbm_back) < 1e-6);
    printf("PASS: power conversion\n");
}

static void test_v_parameter(void) {
    double V = photonic_v_parameter_slab(250e-9, 3.477, 1.444, 1550e-9);
    assert(V > 0.0 && V < 5.0);
    double na = photonic_numerical_aperture(3.477, 1.444);
    assert(fabs(na - 3.164) < 0.01);
    printf("PASS: V-parameter\n");
}

static void test_critical_angle(void) {
    double theta_c = photonic_critical_angle_rad(3.477, 1.444);
    assert(theta_c > 0.0 && theta_c < PHOTONIC_PI / 2.0);
    double sin_c = sin(theta_c);
    assert(fabs(sin_c - 1.444/3.477) < 0.05);
    printf("PASS: critical angle (Snell)\n");
}

static void test_link_budget(void) {
    double prx = photonic_link_budget(0.0, 0.0, 10.0, 0.0);
    assert(fabs(prx + 10.0) < 1e-6);
    printf("PASS: link budget (Friis)\n");
}

int main(void) {
    printf("=== test_photonic: Core Definitions ===\n");
    test_wavelength_conversion();
    test_photon_energy();
    test_waveguide_init();
    test_pd_noise();
    test_laser();
    test_power_conversion();
    test_v_parameter();
    test_critical_angle();
    test_link_budget();
    printf("All tests passed.\n");
    return 0;
}
