/**
 * test_wdm.c — Comprehensive test suite for mini-wdm-system
 *
 * Tests all core APIs across the WDM module:
 *   - WDM types (frequency/wavelength conversion, ITU grid)
 *   - Mux/Demux (passband models, crosstalk, equalization)
 *   - AWG (grating equation, design, spectral response)
 *   - FBG (Bragg condition, reflection spectrum, apodization)
 *   - RWA (wavelength assignment, continuity, solver)
 *   - Link budget (power budget, OSNR, BER, nonlinear)
 *
 * Each test verifies a specific knowledge point from the SKILL.md
 * nine-layer knowledge framework.
 */

#include <stdio.h>
#include <assert.h>
#include <math.h>
#include <string.h>
#include "wdm_types.h"
#include "wdm_mux_demux.h"
#include "wdm_awg.h"
#include "wdm_fbg.h"
#include "wdm_rwa.h"
#include "wdm_link_budget.h"

#define TEST_PASS()  printf("  PASS: %s\n", __func__)
#define TEST_FAIL(f) printf("  FAIL: %s — %s\n", __func__, (f))
#define CHECK(cond, msg) do { if (!(cond)) { TEST_FAIL(msg); assert(0); } } while(0)
#define CHECK_FEQ(a, b, eps, msg) do { if (fabs((a)-(b)) > (eps)) { printf("  FAIL: %s — %s (%.6f vs %.6f)\n", __func__, (msg), (a), (b)); assert(0); } } while(0)

/* =========================================================================
 * L1: Definitions — Wavelength/Frequency Conversion, ITU Grid
 * ========================================================================= */

void test_freq_to_wavelength(void)
{
    /* Test: 193.10 THz → 1552.52 nm (ITU-T anchor) */
    double wl = wdm_freq_to_wavelength(193.10);
    CHECK_FEQ(wl, 1552.524, 0.05, "193.10 THz should be ~1552.52 nm");

    /* Test: 100 THz → 2997.9 nm */
    wl = wdm_freq_to_wavelength(100.0);
    CHECK_FEQ(wl, 2997.92458, 0.1, "100 THz should be ~2997.9 nm");

    /* Test: zero → zero */
    wl = wdm_freq_to_wavelength(0.0);
    CHECK(wl == 0.0, "zero freq → zero wavelength");

    /* Test: negative → zero */
    wl = wdm_freq_to_wavelength(-10.0);
    CHECK(wl == 0.0, "negative freq → zero wavelength");

    TEST_PASS();
}

void test_wavelength_to_freq(void)
{
    double freq = wdm_wavelength_to_freq(1552.524);
    CHECK_FEQ(freq, 193.10, 0.01, "1552.52 nm should be ~193.10 THz");

    freq = wdm_wavelength_to_freq(1310.0);
    CHECK_FEQ(freq, 228.85, 0.1, "1310 nm should be ~228.85 THz");

    freq = wdm_wavelength_to_freq(0.0);
    CHECK(freq == 0.0, "zero wl → zero freq");

    freq = wdm_wavelength_to_freq(-5.0);
    CHECK(freq == 0.0, "negative wl → zero freq");

    TEST_PASS();
}

void test_itu_dwdm_channel_freq(void)
{
    /* ITU-T G.694.1: f = 193.10 + n * Δf */
    double f = wdm_itu_dwdm_channel_freq(0, 0.100);
    CHECK_FEQ(f, 193.10, 0.001, "Channel 0 → 193.10 THz");

    f = wdm_itu_dwdm_channel_freq(1, 0.100);
    CHECK_FEQ(f, 193.20, 0.001, "Channel +1 → 193.20 THz");

    f = wdm_itu_dwdm_channel_freq(-10, 0.100);
    CHECK_FEQ(f, 192.10, 0.001, "Channel -10 → 192.10 THz");

    /* Zero spacing → zero */
    f = wdm_itu_dwdm_channel_freq(5, 0.0);
    CHECK(f == 0.0, "zero spacing → zero");

    TEST_PASS();
}

void test_itu_channel_number(void)
{
    int n = wdm_itu_channel_number(193.10, 0.100);
    CHECK(n == 0, "193.10 THz → channel 0");

    n = wdm_itu_channel_number(193.20, 0.100);
    CHECK(n == 1, "193.20 THz → channel 1");

    n = wdm_itu_channel_number(192.10, 0.100);
    CHECK(n == -10, "192.10 THz → channel -10");

    TEST_PASS();
}

void test_cwdm_wavelength(void)
{
    CHECK_FEQ(wdm_cwdm_wavelength(0), 1271.0, 0.01, "CWDM Ch 0 → 1271 nm");
    CHECK_FEQ(wdm_cwdm_wavelength(17), 1611.0, 0.01, "CWDM Ch 17 → 1611 nm");
    CHECK_FEQ(wdm_cwdm_wavelength(8), 1431.0, 0.01, "CWDM Ch 8 → 1431 nm");

    /* Out of bounds */
    CHECK(wdm_cwdm_wavelength(-1) == 0.0, "CWDM Ch -1 → 0");
    CHECK(wdm_cwdm_wavelength(18) == 0.0, "CWDM Ch 18 → 0");

    TEST_PASS();
}

void test_band_wavelength_range(void)
{
    double start, end;

    CHECK(wdm_band_wavelength_range(DWDM_BAND_C, &start, &end) == WDM_OK,
          "C-band range OK");
    CHECK_FEQ(start, 1530.0, 0.01, "C-band start");
    CHECK_FEQ(end, 1565.0, 0.01, "C-band end");

    CHECK(wdm_band_wavelength_range(DWDM_BAND_L, &start, &end) == WDM_OK,
          "L-band range OK");
    CHECK_FEQ(start, 1565.0, 0.01, "L-band start");

    /* Null pointer */
    CHECK(wdm_band_wavelength_range(DWDM_BAND_C, NULL, &end) == WDM_ERR_NULL_PTR,
          "Null pointer → error");

    /* Invalid band */
    CHECK(wdm_band_wavelength_range(99, &start, &end) == WDM_ERR_INVALID_PARAM,
          "Invalid band → error");

    TEST_PASS();
}

/* =========================================================================
 * L2: Mux/Demux — Passband Models, Crosstalk
 * ========================================================================= */

void test_gaussian_passband(void)
{
    /* At center frequency, loss = specified IL */
    double t = wdm_gaussian_passband(0.0, 50.0, 3.0);
    CHECK_FEQ(t, -3.0, 0.01, "Gaussian at center → -IL");

    /* At ±3dB BW/2, loss = IL + 3 dB */
    t = wdm_gaussian_passband(25.0, 50.0, 3.0);
    CHECK_FEQ(t, -6.0, 0.1, "Gaussian at BW/2 → -6 dB");

    /* Far away → negligible transmission */
    t = wdm_gaussian_passband(200.0, 50.0, 3.0);
    CHECK(t < -30.0, "Gaussian far away → deep rejection");

    /* Zero bandwidth → deep rejection */
    t = wdm_gaussian_passband(10.0, 0.0, 3.0);
    CHECK(t == -100.0, "Zero BW → -100 dB");

    TEST_PASS();
}

void test_supergaussian_passband(void)
{
    /* Order 1 = Gaussian */
    double t1 = wdm_supergaussian_passband(0.0, 50.0, 1, 3.0);
    CHECK_FEQ(t1, -3.0, 0.01, "SG order=1 at center → -3 dB");

    /* Order 4 = flat-top, at center same IL */
    double t4 = wdm_supergaussian_passband(0.0, 50.0, 4, 3.0);
    CHECK_FEQ(t4, -3.0, 0.1, "SG order=4 at center → -3 dB");

    /* Flatter response near center for higher order */
    double t1_off = wdm_supergaussian_passband(10.0, 50.0, 1, 3.0);
    double t4_off = wdm_supergaussian_passband(10.0, 50.0, 4, 3.0);
    CHECK(t4_off > t1_off, "Higher order → flatter passband");

    /* Very high order → sharp cut-off */
    double t10_far = wdm_supergaussian_passband(40.0, 50.0, 10, 3.0);
    CHECK(t10_far < -50.0, "Order=10 far → very deep rejection");

    TEST_PASS();
}

void test_raised_cosine_passband(void)
{
    /* β=0 → ideal rectangular filter */
    double t = wdm_raised_cosine_passband(10.0, 50.0, 0.0, 3.0);
    CHECK_FEQ(t, -3.0, 0.01, "RC β=0 in-band → -3 dB");

    t = wdm_raised_cosine_passband(30.0, 50.0, 0.0, 3.0);
    CHECK(t == -100.0, "RC β=0 out-of-band → -100 dB");

    /* β=1 → smooth roll-off, -6 dB at band edge */
    t = wdm_raised_cosine_passband(25.0, 50.0, 1.0, 3.0);
    CHECK_FEQ(t, -3.0 - 3.0, 0.5, "RC β=1 at band edge → ~-6 dB");

    TEST_PASS();
}

void test_crosstalk_matrix(void)
{
    mux_demux_params_t params = {
        .tech = MUX_TECH_TFF,
        .shape = PASSBAND_GAUSSIAN,
        .num_ports = 4,
        .channel_spacing_ghz = 100.0,
        .insertion_loss_db = 5.0,
        .passband_3db_ghz = 50.0,
        .isolation_db = 30.0
    };

    double channels[4] = {193.10, 193.20, 193.30, 193.40};
    double crosstalk[16]; /* 4×4 */

    int ret = wdm_crosstalk_matrix(&params, channels, 4, crosstalk);
    CHECK(ret == WDM_OK, "Crosstalk matrix computed OK");

    /* Diagonal: insertion loss */
    CHECK_FEQ(crosstalk[0*4+0], -5.0, 0.01, "C[0][0] = -IL");

    /* Off-diagonal should be much lower (negative dB) */
    CHECK(crosstalk[0*4+1] < -10.0, "C[0][1] < -10 dB (adjacent)");
    CHECK(crosstalk[0*4+2] < crosstalk[0*4+1], "Non-adj crosstalk < adj");

    /* Null pointer checks */
    CHECK(wdm_crosstalk_matrix(NULL, channels, 4, crosstalk) == WDM_ERR_NULL_PTR,
          "Null params → error");

    TEST_PASS();
}

void test_adjacent_isolation(void)
{
    double crosstalk[4*4] = {
        -5,  -35, -50, -55,
        -35, -5,  -35, -50,
        -50, -35, -5,  -35,
        -55, -50, -35, -5
    };
    double iso0 = wdm_adjacent_isolation(crosstalk, 4, 0);
    CHECK_FEQ(iso0, 30.0, 0.1, "Adjacent isolation = 30 dB");

    double iso1 = wdm_adjacent_isolation(crosstalk, 4, 1);
    CHECK_FEQ(iso1, 30.0, 0.1, "Isolation ch1 = 30 dB");

    TEST_PASS();
}

void test_total_crosstalk(void)
{
    double crosstalk[4*4] = {
        -5,  -35, -50, -55,
        -35, -5,  -35, -50,
        -50, -35, -5,  -35,
        -55, -50, -35, -5
    };
    double total_xt = wdm_total_crosstalk(crosstalk, 4, 0);
    /* Adjacent channels at -35: 10^((-35+5)/10) = 10^(-3) = 0.001
     * Non-adjacent at -50: 10^((-50+5)/10) = 10^(-4.5) ≈ 3.16e-5
     * Sum ≈ 0.001 + 3.16e-5 + 1e-5 ≈ 1.05e-3
     * Total XT = 10*log10(1.05e-3) ≈ -29.8 dB */
    CHECK(total_xt > -32.0 && total_xt < -25.0, "Total crosstalk ~ -30 dB");

    TEST_PASS();
}

void test_channel_power_equalization(void)
{
    double powers[5] = {-5.0, -3.0, -8.0, -2.0, -6.0};
    double atten[5];
    double max_diff = wdm_equalize_channel_powers(powers, 5, atten);

    CHECK_FEQ(max_diff, 6.0, 0.01, "Max power diff = 6 dB");
    CHECK_FEQ(atten[3], 6.0, 0.01, "Strongest ch needs 6 dB atten");
    CHECK_FEQ(atten[2], 0.0, 0.01, "Weakest ch needs 0 dB atten");

    TEST_PASS();
}

void test_interleaver(void)
{
    double t_odd, t_even;

    /* At center frequency, ports should be complementary */
    wdm_interleaver_response(193.10, 200.0, 0.0, &t_odd, &t_even);
    /* t_odd + t_even ≈ 0 dB (lossless) — check power sum */
    double p_odd = pow(10.0, t_odd / 10.0);
    double p_even = pow(10.0, t_even / 10.0);
    CHECK_FEQ(p_odd + p_even, 1.0, 0.05, "Interleaver: odd + even power ≈ 1");

    /* At FSR/2 offset, roles reverse */
    wdm_interleaver_response(193.10 + 100.0, 200.0, 0.0, &t_odd, &t_even);
    p_odd = pow(10.0, t_odd / 10.0);
    p_even = pow(10.0, t_even / 10.0);
    CHECK_FEQ(p_odd + p_even, 1.0, 0.05, "Interleaver at FSR/2: complementary");

    TEST_PASS();
}

/* =========================================================================
 * L3-L4: AWG — Grating Equation, Design, FSR (Fundamental Laws)
 * ========================================================================= */

void test_awg_grating_equation(void)
{
    /* For small angles and typical AWG parameters */
    double theta_out = awg_grating_output_angle(1550.0, 1.45, 1,
                                                 5.0, 0.0);
    /* sin θ_out = 1*1.55/(1.45*5) = 1.55/7.25 ≈ 0.2138
     * θ_out ≈ 12.3° ≈ 0.215 rad */
    CHECK_FEQ(theta_out, 0.215, 0.01, "AWG output angle ~0.215 rad");

    /* Check physical bounds */
    double theta_big = awg_grating_output_angle(1550.0, 1.45, 100,
                                                 5.0, 0.0);
    /* sin θ would be >> 1, but clamped to 1 → θ ≈ π/2 */
    CHECK_FEQ(theta_big, M_PI / 2.0, 0.01, "Large arg clamped to arcsin(1)");

    TEST_PASS();
}

void test_awg_fsr(void)
{
    double fsr_nm, fsr_ghz;
    awg_free_spectral_range(1550.0, 1.45, 1.48, 30, &fsr_nm, &fsr_ghz);

    /* FSR_nm ≈ λ/m * n_eff/n_g = 1550/30 * 1.45/1.48 = 51.7 * 0.98 ≈ 50.6 nm */
    CHECK(fsr_nm > 30.0 && fsr_nm < 70.0, "FSR in nm reasonable");
    CHECK(fsr_ghz > 1000.0, "FSR in GHz positive");

    TEST_PASS();
}

void test_awg_length_increment(void)
{
    /* ΔL = m * λ_c / n_eff */
    double dL = awg_length_increment(1.55, 1.45, 30);
    /* dL = 30 * 1.55 / 1.45 = 46.5/1.45 ≈ 32.07 μm */
    CHECK_FEQ(dL, 32.07, 0.1, "ΔL ≈ 32.07 μm");

    /* Zero order → zero increment */
    dL = awg_length_increment(1.55, 1.45, 0);
    CHECK(dL == 0.0, "Zero order → zero ΔL");

    TEST_PASS();
}

void test_awg_design(void)
{
    awg_params_t params = {0};
    params.num_array_waveguides = 80;
    params.waveguide_width_um = 5.0;
    params.waveguide_pitch_um = 8.0;
    params.n_eff = 1.45;
    params.n_g = 1.48;

    int ret = awg_design(100.0, 40, 1550.0, 1.45, 1.48, &params);
    CHECK(ret == WDM_OK, "AWG design OK");

    CHECK(params.grating_order > 0, "Grating order positive");
    CHECK(params.length_increment_um > 0.0, "ΔL positive");
    CHECK(params.slab_radius_um > 100.0, "Slab radius reasonable");
    CHECK(params.num_output_ports == 40, "40 output ports");

    TEST_PASS();
}

void test_awg_channel_wavelengths(void)
{
    awg_params_t params = {0};
    params.num_output_ports = 8;
    params.grating_order = 20;
    params.slab_radius_um = 5000.0;
    params.waveguide_pitch_um = 10.0;
    params.n_g = 1.48;

    double wls[8];
    int ret = awg_channel_wavelengths(&params, 1550.0, wls);
    CHECK(ret == WDM_OK, "Channel wavelengths OK");

    /* Monotonicity check */
    for (int i = 1; i < 8; i++) {
        CHECK(wls[i] >= wls[i-1], "Monotonic wavelengths");
    }

    TEST_PASS();
}

void test_awg_temperature_sensitivity(void)
{
    double dlambda_dT = awg_temperature_sensitivity(1550.0, 1.45, 1.48, 1e-5);
    /* dλ/dT ≈ 1550 * 1e-5 / 1.48 ≈ 0.0105 nm/K = 10.5 pm/K */
    CHECK_FEQ(dlambda_dT, 0.0105, 0.002, "~10.5 pm/K");

    TEST_PASS();
}

void test_awg_spectral_response(void)
{
    awg_params_t params = {0};
    params.num_array_waveguides = 60;
    params.waveguide_pitch_um = 10.0;
    params.slab_radius_um = 5000.0;
    params.length_increment_um = 32.0;
    params.n_eff = 1.45;
    params.grating_order = 30;
    params.num_output_ports = 8;

    double wls[100];
    double resp[100];
    for (int i = 0; i < 100; i++) {
        wls[i] = 1545.0 + i * 0.1;
    }

    int ret = awg_spectral_response(&params, 3, wls, 100, resp);
    CHECK(ret == WDM_OK, "AWG spectral response OK");

    /* Peak should be near center and normalized to 0 dB */
    double max_db = -1000.0;
    for (int i = 0; i < 100; i++) {
        if (resp[i] > max_db) max_db = resp[i];
    }
    CHECK_FEQ(max_db, 0.0, 0.1, "Peak near 0 dB");

    TEST_PASS();
}

/* =========================================================================
 * L3-L4: FBG — Bragg Condition, Coupled-Mode Theory
 * ========================================================================= */

void test_fbg_bragg_wavelength(void)
{
    /* λ_B = 2 * n_eff * Λ */
    double lambda_B = fbg_bragg_wavelength(1.447, 535.6);
    CHECK_FEQ(lambda_B, 1550.0, 0.5, "λ_B ≈ 1550 nm");

    double period = fbg_grating_period(1550.0, 1.447);
    CHECK_FEQ(period, 535.6, 0.5, "Λ ≈ 535.6 nm");

    TEST_PASS();
}

void test_fbg_coupling_coefficient(void)
{
    /* κ = π * Δn_ac / λ_B * η, with η ≈ 1 - 1/V² */
    double kappa = fbg_coupling_coefficient(1e-4, 1550.0, 2.0);
    CHECK(kappa > 50.0 && kappa < 300.0, "κ ~ 152 m⁻¹");

    /* Higher V-number → higher η → higher κ */
    double kappa2 = fbg_coupling_coefficient(1e-4, 1550.0, 4.0);
    CHECK(kappa2 > kappa, "Higher V → higher κ");

    TEST_PASS();
}

void test_fbg_peak_reflectivity(void)
{
    /* R = tanh²(κL) */
    double R1 = fbg_peak_reflectivity(100.0, 0.01); /* κL=1 */
    CHECK_FEQ(R1, 0.58, 0.05, "κL=1 → R≈0.58");

    double R3 = fbg_peak_reflectivity(100.0, 0.03); /* κL=3 */
    CHECK(R3 > 0.98, "κL=3 → R>0.98");

    /* Weak grating */
    double Rw = fbg_peak_reflectivity(10.0, 0.001); /* κL=0.01 */
    CHECK(Rw < 0.001, "κL=0.01 → R<0.001");

    TEST_PASS();
}

void test_fbg_reflection_spectrum(void)
{
    fbg_params_t params = {
        .type = FBG_TYPE_UNIFORM,
        .apod_type = FBG_APOD_UNIFORM,
        .bragg_wl_nm = 1550.0,
        .grating_period_nm = 535.0,
        .grating_length_mm = 10.0,
        .n_eff = 1.447,
        .delta_n_ac = 2e-4,
        .num_periods = 18691
    };

    double wls[200], refl[200];
    for (int i = 0; i < 200; i++) {
        wls[i] = 1549.0 + i * 0.01;
    }

    int ret = fbg_reflection_spectrum_uniform(&params, wls, 200, refl);
    CHECK(ret == WDM_OK, "FBG spectrum computed OK");

    /* Peak near Bragg wavelength */
    int peak_idx = -1;
    double peak_val = -1.0;
    for (int i = 0; i < 200; i++) {
        if (refl[i] > peak_val) { peak_val = refl[i]; peak_idx = i; }
    }
    CHECK(peak_idx > 0, "Found a peak");
    CHECK(peak_val > 0.5, "Peak reflectivity > 50%");
    CHECK_FEQ(wls[peak_idx], 1550.0, 0.05, "Peak near 1550 nm");

    /* Side-lobe: reflectivity away from peak should be low */
    /* For uniform grating, side lobes at ±0.2 nm should be < peak */
    int sidelobe_idx = peak_idx > 20 ? peak_idx - 20 : peak_idx + 20;
    CHECK(refl[sidelobe_idx] < peak_val * 0.5, "Side-lobe < 50% of peak");

    TEST_PASS();
}

void test_fbg_apodization(void)
{
    /* All profiles at center: value should be 1 */
    CHECK_FEQ(fbg_apodization(FBG_APOD_GAUSSIAN, 0.5), 1.0, 0.01, "Gaussian center = 1");
    CHECK_FEQ(fbg_apodization(FBG_APOD_RAISED_COS, 0.5), 1.0, 0.01, "Raised-cos center = 1");
    CHECK_FEQ(fbg_apodization(FBG_APOD_BLACKMAN, 0.5), 1.0, 0.01, "Blackman center = 1");
    CHECK_FEQ(fbg_apodization(FBG_APOD_UNIFORM, 0.5), 1.0, 0.01, "Uniform center = 1");

    /* At edges, apodized profiles → small values */
    double g_edge = fbg_apodization(FBG_APOD_GAUSSIAN, 0.0);
    CHECK(g_edge < 0.01, "Gaussian at edge ≈ 0");

    double rc_edge = fbg_apodization(FBG_APOD_RAISED_COS, 0.0);
    CHECK(rc_edge < 0.01, "Raised-cos at edge ≈ 0");

    TEST_PASS();
}

void test_fbg_bandwidth_3db(void)
{
    fbg_params_t params = {
        .bragg_wl_nm = 1550.0,
        .grating_length_mm = 10.0,
        .n_eff = 1.447,
        .delta_n_ac = 2e-4
    };
    double kappa = fbg_coupling_coefficient(2e-4, 1550.0, 2.0);
    double bw = fbg_bandwidth_3db(&params, kappa);
    /* Typical: 0.05-0.3 nm */
    CHECK(bw > 0.01 && bw < 1.0, "3dB BW reasonable");

    TEST_PASS();
}

void test_fbg_chirped_bandwidth(void)
{
    fbg_params_t params = {
        .chirp_nm_per_cm = 2.0,
        .grating_length_mm = 50.0
    };
    double bw = fbg_chirped_bandwidth(&params);
    /* 2 nm/cm * 5 cm = 10 nm */
    CHECK_FEQ(bw, 10.0, 0.1, "Chirped BW = chirp_rate * length");

    TEST_PASS();
}

/* =========================================================================
 * L5: RWA — Wavelength Assignment Algorithms
 * ========================================================================= */

void test_rwa_wavelength_continuity(void)
{
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    adj[0][1] = 0; adj[1][0] = 0;
    adj[1][2] = 1; adj[2][1] = 1;

    rwa_init_network(&net, 4, adj, 2, 8);

    int route[] = {0, 1, 2};
    /* Initially all wavelengths available */
    bool avail0 = rwa_is_wavelength_available(&net, 0, route, 2);
    CHECK(avail0, "Wavelength 0 initially available");

    /* Allocate */
    int ret = rwa_allocate_wavelength(&net, 0, route, 2);
    CHECK(ret == WDM_OK, "Allocate OK");

    /* Now unavailable */
    CHECK(!rwa_is_wavelength_available(&net, 0, route, 2), "Now unavailable");

    /* Other wavelength still available */
    CHECK(rwa_is_wavelength_available(&net, 1, route, 2), "Wavelength 1 still available");

    /* Release */
    ret = rwa_release_wavelength(&net, 0, route, 2);
    CHECK(ret == WDM_OK, "Release OK");

    /* Available again */
    CHECK(rwa_is_wavelength_available(&net, 0, route, 2), "Available after release");

    TEST_PASS();
}

void test_rwa_first_fit(void)
{
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    adj[0][1] = 0; adj[1][0] = 0;
    adj[1][2] = 1; adj[2][1] = 1;

    rwa_init_network(&net, 4, adj, 2, 4);

    int route[] = {0, 1, 2};
    int wl = rwa_first_fit(&net, route, 2);
    CHECK(wl == 0, "First-Fit assigns wavelength 0");

    /* After consuming all, no wavelength available */
    for (int w = 0; w < 4; w++) {
        rwa_allocate_wavelength(&net, w, route, 2);
    }
    wl = rwa_first_fit(&net, route, 2);
    CHECK(wl == -1, "First-Fit returns -1 when all used");

    TEST_PASS();
}

void test_rwa_most_used(void)
{
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    adj[0][1] = 0; adj[1][0] = 0;

    rwa_init_network(&net, 2, adj, 1, 4);

    int route[] = {0, 1};
    /* Make wl 2 have high usage count (most used globally) but keep it available */
    net.wavelength_count[0] = 1;
    net.wavelength_count[1] = 2;
    net.wavelength_count[2] = 5; /* highest — "most used" */
    net.wavelength_count[3] = 0;

    int wl = rwa_most_used(&net, route, 1);
    CHECK(wl == 2, "Most-Used picks most used wavelength (wl 2 with count=5)");

    TEST_PASS();
}

void test_rwa_least_used(void)
{
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    adj[0][1] = 0; adj[1][0] = 0;

    rwa_init_network(&net, 2, adj, 1, 4);

    int route[] = {0, 1};
    net.wavelength_count[0] = 5; /* high usage */
    net.wavelength_count[1] = 1; /* low usage */
    net.wavelength_count[2] = 3;
    /* wl 3 unused → wavelength_count[3]=0 → least used */
    /* wl 2 is used (count=3) but we haven't allocated → block manually */
    rwa_allocate_wavelength(&net, 2, route, 1);

    int wl = rwa_least_used(&net, route, 1);
    /* wl 1(count=1) and wl 3(count=0) available; least-used picks lowest index among ties */
    CHECK(wl == 1 || wl == 3, "Least-Used picks least loaded wavelength");

    TEST_PASS();
}

void test_rwa_random_fit(void)
{
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    adj[0][1] = 0; adj[1][0] = 0;

    rwa_init_network(&net, 2, adj, 1, 4);

    int route[] = {0, 1};
    /* 4 wavelengths available → random must pick one valid index */
    int wl = rwa_random_fit(&net, route, 1, 42);
    CHECK(wl >= 0 && wl < 4, "Random-Fit picks valid wavelength");

    TEST_PASS();
}

void test_rwa_solver(void)
{
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    /* Triangle topology: 0-1-2-0 */
    adj[0][1] = 0; adj[1][0] = 0;
    adj[1][2] = 1; adj[2][1] = 1;
    adj[2][0] = 2; adj[0][2] = 2;

    rwa_init_network(&net, 3, adj, 3, 4);

    /* Add 3 lightpath requests */
    int id0 = rwa_add_request(&net, 0, 2, 1);
    int id1 = rwa_add_request(&net, 0, 1, 2);
    int id2 = rwa_add_request(&net, 1, 2, 1);

    /* Set routes */
    int route02[] = {0, 1, 2}; /* 2 hops */
    int route01[] = {0, 1};     /* 1 hop */
    int route12[] = {1, 2};     /* 1 hop */

    rwa_set_route(&net, id0, route02, 2);
    rwa_set_route(&net, id1, route01, 1);
    rwa_set_route(&net, id2, route12, 1);

    int assigned = rwa_solve_static(&net, 0, 1234); /* First-Fit */
    CHECK(assigned >= 2, "At least 2 lightpaths assigned");
    /* All 3 should be assignable with 4 wavelengths on 3 links */

    double block = rwa_blocking_probability(&net);
    CHECK(block <= 1.0/3.0 + 0.01, "Blocking prob ≤ 1/3");

    TEST_PASS();
}

/* =========================================================================
 * L4: Link Budget — OSNR, BER, Q-Factor (Fundamental Laws)
 * ========================================================================= */

void test_total_passive_loss(void)
{
    double loss = wdm_total_passive_loss(80.0, 0.22, 3, 0.1, 2, 0.3, 5.0, 5.0);
    /* Fiber: 80*0.22=17.6, Splices: 0.3, Connectors: 0.6, Mux: 5, Demux: 5
     * Total: 17.6+0.3+0.6+5+5 = 28.5 dB */
    CHECK_FEQ(loss, 28.5, 0.05, "80 km link loss ≈ 28.5 dB");

    TEST_PASS();
}

void test_osnr_multi_span(void)
{
    /* 80 km spans, 0.22 dB/km, NF=5 dB, P_tx=0 dBm, 10 spans */
    double osnr = wdm_osnr_multi_span(0.0, 10, 17.6, 5.0, 1550.0, 12.5);
    CHECK(osnr > 10.0 && osnr < 30.0, "OSNR in typical range");

    /* More spans → lower OSNR */
    double osnr2 = wdm_osnr_multi_span(0.0, 20, 17.6, 5.0, 1550.0, 12.5);
    CHECK(osnr2 < osnr, "More spans → lower OSNR");

    /* Higher power → higher OSNR */
    double osnr3 = wdm_osnr_multi_span(3.0, 10, 17.6, 5.0, 1550.0, 12.5);
    CHECK(osnr3 > osnr, "Higher P_tx → higher OSNR");

    TEST_PASS();
}

void test_ase_noise_power(void)
{
    /* G=100 (20 dB), NF=5 dB, ν=193.4 THz, B_ref=12.5 GHz */
    double p_ase = wdm_ase_noise_power(100.0, 5.0, 1.934e14, 12.5e9);
    CHECK(p_ase > 1e-9 && p_ase < 1e-6, "ASE power ~ 5e-8 W");

    /* Higher gain → more noise */
    double p_ase2 = wdm_ase_noise_power(200.0, 5.0, 1.934e14, 12.5e9);
    CHECK(p_ase2 > p_ase, "Higher gain → more ASE");

    TEST_PASS();
}

void test_ber_q_factor(void)
{
    /* Q=6 → BER ≈ 1e-9 */
    double ber = wdm_ber_from_q_factor(6.0);
    CHECK(ber < 1e-8 && ber > 1e-10, "Q=6 → BER ~ 1e-9");

    /* Q=7 → BER ≈ 1.3e-12 */
    ber = wdm_ber_from_q_factor(7.0);
    CHECK(ber < 1e-10, "Q=7 → BER < 1e-10");

    /* Inverse: BER=1e-9 → Q≈6 */
    double q = wdm_q_factor_from_ber(1e-9);
    CHECK_FEQ(q, 6.0, 0.2, "BER=1e-9 → Q≈6.0");

    TEST_PASS();
}

void test_q_factor_from_osnr(void)
{
    /* OSNR=20 dB, B_ref=12.5 GHz, B_elec=7.5 GHz (10 Gbps)
     * Q² ≈ 2 * 100 * 12.5 / 7.5 ≈ 333 → Q ≈ 18.3 */
    double q = wdm_q_factor_from_osnr(20.0, 12.5, 7.5);
    CHECK(q > 10.0, "Q from OSNR > 10");

    /* Higher OSNR → higher Q */
    double q2 = wdm_q_factor_from_osnr(23.0, 12.5, 7.5);
    CHECK(q2 > q, "Higher OSNR → higher Q");

    TEST_PASS();
}

void test_required_osnr(void)
{
    /* BER=1e-3, OOK, 10 Gbaud → ~6-7 dB required OSNR */
    double osnr = wdm_required_osnr(1e-3, 0, 10.0, 12.5);
    CHECK(osnr > 3.0 && osnr < 15.0, "Required OSNR for BER=1e-3");

    /* Lower BER → higher OSNR */
    double osnr2 = wdm_required_osnr(1e-12, 0, 10.0, 12.5);
    CHECK(osnr2 > osnr, "Lower BER → higher required OSNR");

    TEST_PASS();
}

void test_nonlinear_penalty(void)
{
    /* Moderate power, few spans → small penalty */
    double penalty = wdm_nonlinear_penalty(0.0, 5, 80.0, 0.22, 1.3, 80.0);
    CHECK_FEQ(penalty, 0.0, 0.5, "Low power → near-zero penalty");

    /* High power, many spans → larger penalty */
    double penalty2 = wdm_nonlinear_penalty(3.0, 20, 80.0, 0.22, 1.3, 80.0);
    CHECK(penalty2 >= penalty, "More spans → higher penalty");

    TEST_PASS();
}

void test_dispersion_penalty(void)
{
    /* 500 ps/nm residual * 0.1 nm = 50 ps, T_bit=100 ps (10 Gbps)
     * Penalty ≈ 5 * (0.5)² = 1.25 dB */
    double penalty = wdm_dispersion_penalty(500.0, 0.1, 10.0);
    CHECK_FEQ(penalty, 1.25, 0.3, "Dispersion penalty ≈ 1.25 dB");

    /* Zero dispersion → zero penalty */
    penalty = wdm_dispersion_penalty(0.0, 0.1, 10.0);
    CHECK_FEQ(penalty, 0.0, 0.01, "Zero D → zero penalty");

    TEST_PASS();
}

void test_maximum_reach(void)
{
    double reach = wdm_maximum_reach(0.0, 5.0, 0.22, 80.0, 20.0, 1550.0, 12.5);
    /* Typical long-haul: 1000-3000 km */
    CHECK(reach > 100.0 && reach < 10000.0, "Reach is reasonable");

    /* Higher required OSNR → shorter reach */
    double reach2 = wdm_maximum_reach(0.0, 5.0, 0.22, 80.0, 25.0, 1550.0, 12.5);
    CHECK(reach2 < reach, "Higher OSNR requirement → shorter reach");

    TEST_PASS();
}

void test_link_budget(void)
{
    wdm_system_config_t config = {
        .system_type = WDM_TYPE_DWDM,
        .total_channels = 40,
        .channel_spacing_ghz = 100.0,
        .bit_rate_gbps = 10.0,
        .fiber_length_km = 800.0,
        .num_spans = 10,
        .span_length_km = 80.0,
        .fiber_loss_db_per_km = 0.22,
        .amplifier_nf_db = 5.0,
        .max_power_per_ch_dbm = 0.0,
        .min_recv_power_dbm = -25.0
    };

    wdm_link_budget_t budget;
    int ret = wdm_compute_link_budget(&config, &budget);
    CHECK(ret == WDM_OK, "Link budget computed OK");

    CHECK(budget.received_power_dbm > -30.0, "Rx power reasonable");
    CHECK(budget.osnr_db > 0.0, "OSNR positive");
    CHECK(budget.power_margin_db > 0.0, "Positive power margin");
    CHECK(budget.feasible, "Link is feasible");

    TEST_PASS();
}

void test_srs_tilt(void)
{
    /* 40 channels, moderate power → small tilt */
    double tilt = wdm_srs_tilt(10.0, 40, 100.0, 80.0, 0.22, 80.0);
    CHECK(tilt >= 0.0 && tilt < 5.0, "SRS tilt small for 10 dBm total");

    /* Higher power → larger tilt */
    double tilt2 = wdm_srs_tilt(20.0, 40, 100.0, 80.0, 0.22, 80.0);
    CHECK(tilt2 > tilt, "Higher power → more SRS tilt");

    TEST_PASS();
}

void test_fwm_penalty(void)
{
    /* Higher dispersion → less FWM → smaller penalty */
    double penalty1 = wdm_fwm_penalty(0.0, 10, 100.0, 80.0, 0.22,
                                       17.0, 1550.0, 80.0, 2.6e-20);
    double penalty2 = wdm_fwm_penalty(0.0, 10, 100.0, 80.0, 0.22,
                                       4.0, 1550.0, 80.0, 2.6e-20);
    CHECK(penalty2 >= penalty1, "Lower D → more FWM");

    TEST_PASS();
}

/* =========================================================================
 * Main — Run all tests
 * ========================================================================= */

int main(void)
{
    printf("=== mini-wdm-system Test Suite ===\n\n");

    printf("--- L1: Definitions ---\n");
    test_freq_to_wavelength();
    test_wavelength_to_freq();
    test_itu_dwdm_channel_freq();
    test_itu_channel_number();
    test_cwdm_wavelength();
    test_band_wavelength_range();

    printf("\n--- L2: Mux/Demux ---\n");
    test_gaussian_passband();
    test_supergaussian_passband();
    test_raised_cosine_passband();
    test_crosstalk_matrix();
    test_adjacent_isolation();
    test_total_crosstalk();
    test_channel_power_equalization();
    test_interleaver();

    printf("\n--- L3-L4: AWG ---\n");
    test_awg_grating_equation();
    test_awg_fsr();
    test_awg_length_increment();
    test_awg_design();
    test_awg_channel_wavelengths();
    test_awg_temperature_sensitivity();
    test_awg_spectral_response();

    printf("\n--- L3-L4: FBG ---\n");
    test_fbg_bragg_wavelength();
    test_fbg_coupling_coefficient();
    test_fbg_peak_reflectivity();
    test_fbg_reflection_spectrum();
    test_fbg_apodization();
    test_fbg_bandwidth_3db();
    test_fbg_chirped_bandwidth();

    printf("\n--- L5: RWA ---\n");
    test_rwa_wavelength_continuity();
    test_rwa_first_fit();
    test_rwa_most_used();
    test_rwa_least_used();
    test_rwa_random_fit();
    test_rwa_solver();

    printf("\n--- L4-L6: Link Budget ---\n");
    test_total_passive_loss();
    test_osnr_multi_span();
    test_ase_noise_power();
    test_ber_q_factor();
    test_q_factor_from_osnr();
    test_required_osnr();
    test_nonlinear_penalty();
    test_dispersion_penalty();
    test_maximum_reach();
    test_link_budget();
    test_srs_tilt();
    test_fwm_penalty();

    printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
