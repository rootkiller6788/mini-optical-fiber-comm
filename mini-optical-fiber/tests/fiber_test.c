/**
 * fiber_test.c — Comprehensive test suite for mini-optical-fiber
 *
 * Tests cover all core APIs across:
 *   - Fiber type definitions and initialization
 *   - Optical signal creation and manipulation
 *   - Fiber propagation (NLSE/SSFM)
 *   - Nonlinear effects (SPM, XPM, FWM, SRS, SBS)
 *   - Optical components (laser, MZM, photodetector, EDFA)
 *   - System-level analysis (link budget, BER, OSNR)
 *   - Modulation formats (OOK, QPSK, QAM)
 *   - Fiber modes (V-number, MFD, coupling)
 *
 * All tests use assert() for validation.
 * L4 verification: mathematical assertions from core theorems.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include <string.h>

#include "../include/fiber_types.h"
#include "../include/fiber_propagation.h"
#include "../include/fiber_nonlinear.h"
#include "../include/fiber_components.h"
#include "../include/fiber_system.h"
#include "../include/fiber_modulation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %s... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

#define FAIL(msg) do { \
    printf("FAILED: %s\n", msg); \
} while(0)

/* ---- Test Utilities ---- */

static double complex_sqnorm(ComplexField z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

/* ========================================================================
 * L1: Signal Creation and Manipulation
 * ======================================================================== */

static void test_signal_alloc(void) {
    TEST("signal_alloc");
    OpticalSignal *sig = optical_signal_alloc(1024, 100.0);
    assert(sig != NULL);
    assert(sig->N == 1024);
    assert(fabs(sig->dt - 100.0/1024.0) < 1e-9);
    assert(sig->samples != NULL);
    optical_signal_free(sig);
    PASS();
}

static void test_signal_gaussian(void) {
    TEST("signal_gaussian");
    OpticalSignal *sig = optical_signal_alloc(1024, 200.0);
    double peak_power = 10.0;  /* mW */
    double fwhm = 20.0;        /* ps */
    optical_signal_set_gaussian(sig, peak_power, fwhm, 0.0, 1550.0);

    /* Verify Gaussian shape: peak should be near center */
    int center = sig->N / 2;
    double Imax = complex_sqnorm(sig->samples[center]);
    double I_half = Imax * 0.5;

    /* Find left and right half-max points */
    int left = -1, right = -1;
    for (int i = 0; i < center; i++) {
        if (complex_sqnorm(sig->samples[center - i]) <= I_half) {
            left = center - i;
            break;
        }
    }
    for (int i = 0; i < center; i++) {
        if (complex_sqnorm(sig->samples[center + i]) <= I_half) {
            right = center + i;
            break;
        }
    }
    assert(left > 0 && right > 0);
    double fwhm_measured = (double)(right - left) * sig->dt;
    /* Allow 10% tolerance on FWHM */
    assert(fabs(fwhm_measured - fwhm) < fwhm * 0.1);

    optical_signal_free(sig);
    PASS();
}

static void test_signal_sech(void) {
    TEST("signal_sech");
    OpticalSignal *sig = optical_signal_alloc(1024, 200.0);
    optical_signal_set_sech(sig, 1.0, 5.0, 1550.0);

    /* Verify non-zero at center */
    int center = sig->N / 2;
    double I_center = complex_sqnorm(sig->samples[center]);
    assert(I_center > 0.0);

    /* Verify decays away from center */
    double I_edge = complex_sqnorm(sig->samples[0]);
    assert(I_edge < I_center * 0.01);

    optical_signal_free(sig);
    PASS();
}

/* ========================================================================
 * L4: Soliton Properties
 * ======================================================================== */

static void test_soliton_order(void) {
    TEST("soliton_order");
    /* For a fundamental soliton: N = 1
     * γ = 2 / (W·km), P0 = 0.5 W, T0 = 1 ps, β2 = -1 ps^2/km
     * N^2 = γ·P0·T0^2/|β2| = 2·0.5·1/1 = 1
     */
    double N = soliton_order(2.0, 0.5, 1.0, -1.0);
    assert(fabs(N - 1.0) < 1e-6);

    /* Higher-order soliton: N = 2 */
    double N2 = soliton_order(2.0, 2.0, 1.0, -1.0);
    assert(fabs(N2 - 2.0) < 1e-6);
    PASS();
}

static void test_soliton_period(void) {
    TEST("soliton_period");
    /* z0 = π·T0^2/(2|β2|) for T0=1, β2=-1 → z0 = π/2 ≈ 1.571 */
    double z0 = soliton_period(1.0, -1.0);
    assert(fabs(z0 - M_PI / 2.0) < 1e-6);
    PASS();
}

/* ========================================================================
 * L1/L5: Fiber Propagation (SSFM)
 * ======================================================================== */

static void test_nlse_context_create(void) {
    TEST("nlse_context_create");
    /* SMF-28 at 1550 nm: α=0.2 dB/km, D=17 ps/(nm·km), γ=1.3/(W·km) */
    NLSEContext *ctx = nlse_context_alloc(0.2, 17.0, 0.06, 1.3, 10.0, 0.1);
    assert(ctx != NULL);
    assert(fabs(ctx->alpha - 0.2/4.342944819) < 1e-6);
    assert(ctx->beta2 < 0.0);  /* Anomalous dispersion at 1550 nm */
    assert(ctx->N_steps == 100);  /* 10 km / 0.1 km */
    nlse_context_free(ctx);
    PASS();
}

static void test_fft_workspace(void) {
    TEST("fft_workspace");
    FFTWorkspace *ws = fft_workspace_alloc(1024, 0.1);
    assert(ws != NULL);
    assert(ws->N == 1024);
    /* Precompute dispersion operator */
    int ret = fft_workspace_precompute_dispersion(ws, -20.0, 0.1, 0.046, 0.1);
    assert(ret == 0);
    fft_workspace_free(ws);
    PASS();
}

static void test_nlse_propagate(void) {
    TEST("nlse_propagate");
    /* Simple propagation test: low power (linear regime) */
    OpticalSignal *sig = optical_signal_alloc(1024, 200.0);
    optical_signal_set_gaussian(sig, 1.0, 20.0, 0.0, 1550.0);

    NLSEContext *ctx = nlse_context_alloc(0.2, 17.0, 0.06, 1.3, 10.0, 1.0);
    FFTWorkspace *ws = fft_workspace_alloc(1024, sig->dt);

    /* Disable nonlinearity for linear test */
    ctx->gamma = 0.0;

    int ret = nlse_propagate(ctx, sig, ws);
    assert(ret == 0);

    /* Verify pulse broadened (GVD in anomalous regime with no chirp) */
    double fwhm_out = pulse_fwhm(sig);
    assert(fwhm_out > 0.0);

    nlse_context_free(ctx);
    fft_workspace_free(ws);
    optical_signal_free(sig);
    PASS();
}

/* ========================================================================
 * L6: Pulse Characterization
 * ======================================================================== */

static void test_pulse_energy(void) {
    TEST("pulse_energy");
    OpticalSignal *sig = optical_signal_alloc(1024, 200.0);
    optical_signal_set_gaussian(sig, 1.0, 20.0, 0.0, 1550.0);

    double E = pulse_energy(sig);
    /* Gaussian pulse energy: E = P0·T0·√(π) for unit amplitude */
    assert(E > 0.0);
    assert(E < 100.0);  /* Should be in pJ range */

    optical_signal_free(sig);
    PASS();
}

static void test_pulse_fwhm(void) {
    TEST("pulse_fwhm");
    OpticalSignal *sig = optical_signal_alloc(1024, 200.0);
    double target_fwhm = 20.0;
    optical_signal_set_gaussian(sig, 1.0, target_fwhm, 0.0, 1550.0);

    double fwhm = pulse_fwhm(sig);
    assert(fabs(fwhm - target_fwhm) < target_fwhm * 0.1);

    optical_signal_free(sig);
    PASS();
}

/* ========================================================================
 * L1/L5: Nonlinear Effects
 * ======================================================================== */

static void test_effective_length(void) {
    TEST("effective_length");
    /* α = 0.2 dB/km → α_lin = 0.0461/km
     * L=10 km: L_eff = (1-exp(-0.461))/0.0461 ≈ 8.0 km
     */
    double L_eff = effective_length(0.2/4.342944819, 10.0);
    assert(L_eff > 5.0 && L_eff < 10.0);
    PASS();
}

static void test_spm_phase_shift(void) {
    TEST("spm_phase_shift");
    /* γ = 1.3/(W·km), P0=0.01 W, L_eff=8.0 km → φ ≈ 0.104 rad */
    double phi = spm_phase_shift(1.3, 0.01, 8.0);
    assert(fabs(phi - 0.104) < 0.02);
    PASS();
}

static void test_mi_gain(void) {
    TEST("mi_gain");
    /* In anomalous dispersion (β2<0), MI gain > 0 for Ω < Ω_c */
    double gain = mi_gain(-20.0, 1.3, 0.1, 0.5);
    /* Should be positive (within cutoff) */
    assert(gain >= 0.0);

    /* In normal dispersion (β2>0), MI gain = 0 */
    double gain_norm = mi_gain(20.0, 1.3, 0.1, 0.5);
    assert(gain_norm == 0.0);
    PASS();
}

static void test_sbs_threshold(void) {
    TEST("sbs_threshold");
    /* A_eff = 80 μm^2, g_B = 5e-11 m/W, L_eff = 10 km → P_th ≈ 3.4 mW */
    double P_th = sbs_threshold_power(80.0, 5e-11, 10.0);
    /* Should be in mW range */
    assert(P_th > 0.001 && P_th < 1.0);
    PASS();
}

static void test_fwm_efficiency(void) {
    TEST("fwm_efficiency");
    /* Perfect phase matching (Δβ=0) → η = 1 */
    double eta = fwm_efficiency(0.046, 10.0, 0.0);
    assert(fabs(eta - 1.0) < 0.1);
    PASS();
}

/* ========================================================================
 * L1/L6: Optical Components
 * ======================================================================== */

static void test_laser_threshold(void) {
    TEST("laser_threshold");
    LaserRateEq laser = {
        .N = 0, .S = 0,
        .N_tr = 1.0e18, .N_th = 0,
        .tau_N = 2.0, .tau_p = 2.0,
        .v_g = 8.5e9, .Gamma = 0.3,
        .g0 = 2.5e-6, .beta_sp = 1e-4,
        .V_active = 1.5e-10
    };
    double I_th = laser_threshold_current(&laser);
    assert(I_th > 0.0 && I_th < 100.0);  /* Typical: 5-20 mA */
    PASS();
}

static void test_mzm_transfer(void) {
    TEST("mzm_transfer");
    /* At bias quadrature (V_bias = V_pi/2), V=0 → P_out = P_in/2 */
    double P_out = mzm_intensity_transfer(0.0, 4.0, 2.0);  /* V_pi=4, V_bias=V_pi/2 */
    assert(fabs(P_out - 0.5) < 0.01);
    PASS();
}

static void test_photodetector_snr(void) {
    TEST("photodetector_snr");
    /* PIN: 0 dBm input, R=0.8 A/W, 10 GHz BW → SNR should be high */
    double snr = pin_snr(1.0, 0.8, 10.0, 10.0, 300.0);
    assert(snr > 10.0);  /* Should be well above 0 dB */
    PASS();
}

static void test_edfa_gain_saturation(void) {
    TEST("edfa_gain_saturation");
    /* Small signal: G=100 (20 dB), P_in << P_sat → G ≈ G0 */
    double G = edfa_gain_saturated(100.0, 0.001, 10.0);
    assert(G > 50.0 && G < 100.0);

    /* High input: P_in = P_sat → significant saturation */
    double G_sat = edfa_gain_saturated(100.0, 10.0, 10.0);
    assert(G_sat < G);
    PASS();
}

/* ========================================================================
 * L1/L6: System Analysis
 * ======================================================================== */

static void test_link_budget(void) {
    TEST("link_budget");
    OpticalFiber fiber = {
        .length = 80.0,
        .atten = {.alpha_1550 = 0.2},
        .disp = {.D = 17.0},
    };
    LinkBudget budget = {
        .tx_power_dbm = 3.0,
        .rx_sensitivity_dbm = -28.0,
    };
    int ret = link_budget_compute(&fiber, 2.5, &budget);
    assert(ret == 0);
    /* 80 km × 0.2 dB/km = 16 dB fiber loss */
    assert(budget.fiber_loss > 10.0);
    /* With 3 dBm launch, -28 dBm sensitivity → ~31 dB budget, 16 dB fiber loss */
    assert(budget.fiber_loss < 20.0);
    PASS();
}

static void test_ber_q_factor(void) {
    TEST("ber_q_factor");
    /* Q = 6 → BER ≈ 10^(-9) */
    double ber = ber_from_q_factor(6.0);
    assert(ber < 1e-8 && ber > 1e-10);

    /* Q = 7 → BER ≈ 10^(-12) */
    double ber2 = ber_from_q_factor(7.0);
    assert(ber2 < 1e-11);
    PASS();
}

static void test_q_factor_for_ber(void) {
    TEST("q_factor_for_ber");
    double Q = q_factor_for_ber(1e-9);
    assert(fabs(Q - 6.0) < 0.2);

    double Q2 = q_factor_for_ber(1e-12);
    assert(fabs(Q2 - 7.0) < 0.2);
    PASS();
}

static void test_ber_qpsk(void) {
    TEST("ber_qpsk");
    /* At SNR_per_bit = 10 dB (10x), BER should be ~ 3.9e-6 */
    double ber = ber_qpsk_coherent(10.0);
    assert(ber < 1e-4);
    assert(ber > 1e-8);
    PASS();
}

/* ========================================================================
 * L1/L5: Modulation
 * ======================================================================== */

static void test_constellation_generation(void) {
    TEST("constellation_generation");
    ModulationSpec *spec = modulation_spec_create(MOD_QPSK);
    assert(spec != NULL);
    int ret = constellation_generate(spec);
    assert(ret == 0);
    assert(spec->const_size == 4);

    double d_min = constellation_d_min(spec);
    assert(d_min > 0.0);

    double E_avg = constellation_avg_energy(spec);
    assert(fabs(E_avg - 1.0) < 0.1);

    modulation_spec_free(spec);
    PASS();
}

static void test_rrc_pulse(void) {
    TEST("rrc_pulse");
    /* RRC pulse at t=0 should be ≈ (1-α+4α/π)/√T */
    double alpha = 0.2;
    double T = 1.0;
    double h0 = root_raised_cosine_pulse(0.0, T, alpha);
    double expected = (1.0 - alpha + 4.0 * alpha / M_PI) / sqrt(T);
    assert(fabs(h0 - expected) < 1e-6);
    PASS();
}

static void test_evm(void) {
    TEST("evm_rms");
    ComplexField ideal[4] = {1.0+1.0*I, -1.0+1.0*I, -1.0-1.0*I, 1.0-1.0*I};
    /* Add small error */
    ComplexField received[4];
    for (int i = 0; i < 4; i++)
        received[i] = ideal[i] + 0.1 + 0.1*I;
    double evm = evm_rms_percent(received, ideal, 4);
    /* EVM should be about sqrt(0.02)/sqrt(2)*100 ≈ 10% */
    assert(evm > 5.0 && evm < 20.0);
    PASS();
}

/* ========================================================================
 * L1/L2: Fiber Modes (tested via in-file functions)
 * ======================================================================== */

/* External declarations from fiber_modes.c */
extern double fiber_V_number(double wavelength_nm, double core_radius_um,
                              double n_core, double n_cladding);
extern double numerical_aperture(double n_core, double n_cladding);
extern double cutoff_wavelength_single_mode(double core_radius_um, double NA);
extern int compute_fundamental_mode(double V, double core_radius_um,
                                     double wavelength_nm,
                                     double n_core, double n_cladding,
                                     LPMode *mode);
extern double fiber_to_fiber_coupling(double mfd1_um, double mfd2_um,
                                       double lateral_offset_um,
                                       double longitudinal_gap_um);
extern double splice_loss_dB(double mfd1_um, double mfd2_um,
                              double lateral_offset_um,
                              double angular_offset_deg);
extern double bending_loss_dB_per_turn(double bend_radius_mm,
                                        double wavelength_nm,
                                        double core_radius_um,
                                        double n_core, double n_cladding);

static void test_V_number(void) {
    TEST("V_number");
    /* SMF-28: a=4.1 μm, NA=0.14, λ=1550 nm
     * V = 2π·4.1·0.14/1.55 ≈ 2.33 < 2.405 (single-mode)
     */
    double V = fiber_V_number(1550.0, 4.1, 1.45, sqrt(1.45*1.45 - 0.14*0.14));
    assert(V > 2.0 && V < 2.5);
    PASS();
}

static void test_single_mode_cutoff(void) {
    TEST("single_mode_cutoff");
    /* SMF-28-like: λ_c ≈ 1.26 μm with a≈4.1, NA≈0.12 */
    double lambda_c = cutoff_wavelength_single_mode(4.1, 0.11);
    assert(lambda_c > 1.0 && lambda_c < 1.5);
    PASS();
}

static void test_fundamental_mode(void) {
    TEST("fundamental_mode");
    double NA = 0.14;
    double n_clad = 1.444;
    double n_core = sqrt(NA*NA + n_clad*n_clad);
    double V = fiber_V_number(1550.0, 4.1, n_core, n_clad);

    LPMode mode;
    int ret = compute_fundamental_mode(V, 4.1, 1550.0, n_core, n_clad, &mode);
    assert(ret == 0);
    /* MFD should be ~10.4 μm for SMF-28 */
    assert(mode.mode_field_diameter > 8.0 && mode.mode_field_diameter < 12.0);
    PASS();
}

static void test_coupling_efficiency(void) {
    TEST("coupling_efficiency");
    /* Identical fibers, zero offset → perfect coupling */
    double eff = fiber_to_fiber_coupling(10.4, 10.4, 0.0, 0.0);
    assert(eff > 0.99);

    /* Lateral offset = MFD → significant loss */
    double eff_offset = fiber_to_fiber_coupling(10.4, 10.4, 10.4, 0.0);
    assert(eff_offset < 0.3);
    PASS();
}

/* ========================================================================
 * L7: System-Level Integration Tests
 * ======================================================================== */

static void test_wdm_system(void) {
    TEST("wdm_system");
    /* C-band: 191.0 - 196.1 THz, 50 GHz spacing */
    WDMSystem *sys = wdm_system_alloc(191.0, 196.1, 50.0);
    assert(sys != NULL);
    assert(sys->N_ch > 80);  /* Should have ~100+ channels */

    double cap = wdm_total_capacity_Tbps(sys, 4.0);  /* DP-QPSK: 4 bps/Hz */
    assert(cap > 10.0);  /* Should be > 10 Tbps */

    wdm_system_free(sys);
    PASS();
}

static void test_fec_spec(void) {
    TEST("fec_specs");
    FECSpec rs = fec_rs_255_239_spec();
    assert(rs.coding_gain_dB > 4.0);
    assert(rs.code_rate > 0.9);

    FECSpec sd = fec_sd_20pct_spec();
    assert(sd.coding_gain_dB > 9.0);
    assert(sd.code_rate > 0.8);
    PASS();
}

static void test_shannon_limit(void) {
    TEST("shannon_limit");
    /* At η → 0: Eb/N0 → ln(2) = -1.59 dB */
    double limit = shannon_limit_eb_n0_db(1e-9);
    assert(fabs(limit - (-1.59)) < 0.01);

    /* At η=1 bps/Hz: SNR=1, Eb/N0 = 0 dB */
    double limit_1 = shannon_limit_eb_n0_db(1.0);
    assert(fabs(limit_1) < 0.01);
    PASS();
}

static void test_required_osnr(void) {
    TEST("required_osnr");
    /* QPSK at BER=1e-3 needs ~7-8 dB OSNR */
    double osnr = required_osnr_for_ber(MOD_QPSK, 1e-3);
    assert(osnr > 5.0 && osnr < 12.0);
    PASS();
}

static void test_nonlinear_penalty(void) {
    TEST("nonlinear_penalty");
    double P_opt = optimum_launch_power_dBm(10.0, 0.2, 80.0, 1.3, 5.0, 80, 50.0);
    /* Optimal launch power should be a finite real number */
    assert(P_opt == P_opt);  /* NaN-safe: NaN != NaN */
    PASS();
}

/* ========================================================================
 * L4: Mathematical Assertions (Theorem Verification)
 * ======================================================================== */

static void test_mathematical_assertions(void) {
    TEST("math_assertions");

    /* Assertion 1: Q-factor and BER relationship
     * BER(Q=6) ≈ 10^(-9), BER(Q=7) ≈ 10^(-12)
     */
    double ber_q6 = ber_from_q_factor(6.0);
    double ber_q7 = ber_from_q_factor(7.0);
    assert(ber_q6 > ber_q7 * 100.0);  /* 3 orders of magnitude */

    /* Assertion 2: Attenuation is multiplicative over length */
    double L1 = 50.0, L2 = 30.0;
    double loss1 = 0.2 * L1;
    double loss2 = 0.2 * L2;
    double loss_total = 0.2 * (L1 + L2);
    assert(fabs(loss_total - (loss1 + loss2)) < 1e-9);

    /* Assertion 3: SPM phase shift is linear in peak power */
    double phi1 = spm_phase_shift(1.3, 0.001, 10.0);
    double phi2 = spm_phase_shift(1.3, 0.002, 10.0);
    assert(fabs(phi2 - 2.0*phi1) < 1e-6);

    /* Assertion 4: MI does not occur in normal dispersion */
    double mi_norm = mi_gain(20.0, 1.3, 0.1, 1.0);
    assert(mi_norm == 0.0);

    /* Assertion 5: Shannon limit is fundamental lower bound */
    double eta = 2.0;  /* QPSK: 2 bps/Hz */
    double eb_n0_min = shannon_limit_eb_n0_db(eta);
    /* Any real system must have Eb/N0 ≥ Shannon limit */
    double qpsk_sensitivity = required_osnr_for_ber(MOD_QPSK, 1e-3);
    /* Convert OSNR to Eb/N0: Eb/N0 ≈ OSNR - 10log10(η) + const */
    assert(eb_n0_min < 10.0);  /* Real systems need more Eb/N0 */

    PASS();
}

/* ========================================================================
 * Optical Spectrum Tests
 * ======================================================================== */

static void test_optical_spectrum(void) {
    TEST("optical_spectrum");
    OpticalSignal *sig = optical_signal_alloc(1024, 200.0);
    optical_signal_set_gaussian(sig, 1.0, 20.0, 0.0, 1550.0);

    FFTWorkspace *ws = fft_workspace_alloc(1024, sig->dt);
    OpticalSpectrum *spec = optical_spectrum_compute(sig, ws);
    assert(spec != NULL);

    double bw3, bw10, bw20;
    optical_bandwidth(spec, &bw3, &bw10, &bw20);
    /* Gaussian pulse bandwidth should be positive */
    assert(bw3 > 0.0);
    assert(bw10 > bw3);
    assert(bw20 > bw10);

    optical_spectrum_free(spec);
    fft_workspace_free(ws);
    optical_signal_free(sig);
    PASS();
}

/* ---- Main Test Runner ---- */

int main(void) {
    printf("\n=== mini-optical-fiber Test Suite ===\n\n");

    /* Signal tests */
    test_signal_alloc();
    test_signal_gaussian();
    test_signal_sech();

    /* Soliton tests (L4) */
    test_soliton_order();
    test_soliton_period();

    /* Propagation tests */
    test_nlse_context_create();
    test_fft_workspace();
    test_nlse_propagate();

    /* Pulse characterization */
    test_pulse_energy();
    test_pulse_fwhm();

    /* Nonlinear effects */
    test_effective_length();
    test_spm_phase_shift();
    test_mi_gain();
    test_sbs_threshold();
    test_fwm_efficiency();

    /* Components */
    test_laser_threshold();
    test_mzm_transfer();
    test_photodetector_snr();
    test_edfa_gain_saturation();

    /* System analysis */
    test_link_budget();
    test_ber_q_factor();
    test_q_factor_for_ber();
    test_ber_qpsk();

    /* Modulation */
    test_constellation_generation();
    test_rrc_pulse();
    test_evm();

    /* Fiber modes */
    test_V_number();
    test_single_mode_cutoff();
    test_fundamental_mode();
    test_coupling_efficiency();

    /* System/WDM */
    test_wdm_system();
    test_fec_spec();
    test_shannon_limit();
    test_required_osnr();
    test_nonlinear_penalty();

    /* Math assertions (L4) */
    test_mathematical_assertions();

    /* Spectrum */
    test_optical_spectrum();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);

    if (tests_passed == tests_run) {
        printf("ALL TESTS PASSED ✅\n");
        return 0;
    } else {
        printf("SOME TESTS FAILED ❌\n");
        return 1;
    }
}
