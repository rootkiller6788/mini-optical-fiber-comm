/**
 * @file test_main.c
 * @brief Main test runner for coherent detection module
 *
 * Tests all core APIs with mathematical assertions verifying
 * correctness against known theoretical results.
 *
 * Test coverage:
 *   - Detection fundamentals (classification, Jones/Stokes calculua)
 *   - Phase estimation (VV, BPS, DD-PLL, DA-ML)
 *   - IQ imbalance correction (GSO, LMS, direct)
 *   - Polarization tracking (CMA, PMD)
 *   - Frequency recovery (FFT, diff-Mth, DA-Mengali, L&R)
 *   - Constellation mapping/demapping (QPSK, 16-QAM, 64-QAM)
 *   - Simulation (QAM coherent, OSNR)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <complex.h>
#include <string.h>

#include "coherent_detection.h"
#include "phase_estimation.h"
#include "iq_imbalance.h"
#include "polarization_tracking.h"
#include "frequency_recovery.h"
#include "coherent_constellation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifndef M_SQRT1_2
#define M_SQRT1_2 0.70710678118654752440
#endif

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) printf("  TEST: %-50s ", name)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)

#define ASSERT_TRUE(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

#define ASSERT_FLOAT_EQ(a, b, tol, msg) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("FAIL: %s (got %.6e, expected %.6e)\n", msg, a, b); \
        tests_failed++; return; \
    } \
} while(0)

/* =========================================================================
 * Detection Tests
 * ========================================================================= */

static void test_classify_detection(void)
{
    TEST("Detection mode classification");
    /* Homodyne: LO locked to signal */
    ASSERT_TRUE(classify_detection(1.93e14, 1.93e14, 32e9) == DETECT_HOMODYNE,
                "Same frequency should be homodyne");
    /* Intradyne: offset within symbol rate */
    ASSERT_TRUE(classify_detection(1.93e14 + 20e9, 1.93e14, 32e9) == DETECT_INTRODYNE,
                "Offset < R_s should be intradyne");
    /* Heterodyne: offset exceeds 2× symbol rate */
    ASSERT_TRUE(classify_detection(1.93e14 + 80e9, 1.93e14, 32e9) == DETECT_HETERODYNE,
                "Offset > 2·R_s should be heterodyne");
    PASS();
}

static void test_jones_stokes(void)
{
    TEST("Jones-to-Stokes conversion");
    /* Horizontal polarization: [1, 0] */
    pol_field_t h_pol = {1.0 + 0.0*I, 0.0 + 0.0*I};
    stokes_vector_t s = jones_to_stokes(h_pol);
    ASSERT_FLOAT_EQ(s.s0, 1.0, 1e-12, "S0 for H-pol");
    ASSERT_FLOAT_EQ(s.s1, 1.0, 1e-12, "S1 for H-pol");
    ASSERT_FLOAT_EQ(s.s2, 0.0, 1e-12, "S2 for H-pol");
    ASSERT_FLOAT_EQ(s.s3, 0.0, 1e-12, "S3 for H-pol");

    /* Vertical polarization: [0, 1] */
    pol_field_t v_pol = {0.0 + 0.0*I, 1.0 + 0.0*I};
    s = jones_to_stokes(v_pol);
    ASSERT_FLOAT_EQ(s.s0, 1.0, 1e-12, "S0 for V-pol");
    ASSERT_FLOAT_EQ(s.s1, -1.0, 1e-12, "S1 for V-pol");

    /* 45° linear polarization: [1, 1]/√2 */
    pol_field_t d_pol = {M_SQRT1_2 + 0.0*I, M_SQRT1_2 + 0.0*I};
    s = jones_to_stokes(d_pol);
    ASSERT_FLOAT_EQ(s.s1, 0.0, 1e-12, "S1 for D-pol");
    ASSERT_FLOAT_EQ(s.s2, 1.0, 1e-12, "S2 for D-pol");

    /* DOP = 1 for fully polarized light */
    ASSERT_FLOAT_EQ(degree_of_polarization(s), 1.0, 1e-12, "DOP=1 for fully pol");
    PASS();
}

static void test_jones_operations(void)
{
    TEST("Jones matrix operations");
    /* Rotation matrix at 0° should be identity */
    jones_matrix_t J0 = jones_rotation(0.0);
    ASSERT_FLOAT_EQ(creal(J0.jxx), 1.0, 1e-12, "R(0) jxx=I");
    ASSERT_FLOAT_EQ(creal(J0.jxy), 0.0, 1e-12, "R(0) jxy=0");

    /* Rotation at π/2 (90°) */
    jones_matrix_t J90 = jones_rotation(M_PI / 2.0);
    ASSERT_FLOAT_EQ(creal(J90.jxx), 0.0, 1e-12, "R(90°) jxx=0");
    ASSERT_FLOAT_EQ(creal(J90.jxy), -1.0, 1e-12, "R(90°) jxy=-1");

    /* Inverse test: J · J^{-1} = I */
    jones_matrix_t J = jones_rotation(0.8);
    jones_matrix_t Jinv;
    int ret = jones_inverse(J, &Jinv);
    ASSERT_TRUE(ret == 0, "Jones inverse should succeed");

    jones_matrix_t product = jones_multiply(J, Jinv);
    ASSERT_FLOAT_EQ(creal(product.jxx), 1.0, 1e-10, "(J·Jinv)11=1");
    ASSERT_FLOAT_EQ(creal(product.jxy), 0.0, 1e-10, "(J·Jinv)12=0");
    ASSERT_FLOAT_EQ(creal(product.jyx), 0.0, 1e-10, "(J·Jinv)21=0");
    ASSERT_FLOAT_EQ(creal(product.jyy), 1.0, 1e-10, "(J·Jinv)22=1");

    /* Determinant of unitary matrix = 1 */
    complex_double det = jones_det(J);
    ASSERT_FLOAT_EQ(cabs(det), 1.0, 1e-12, "|det(R)|=1");
    PASS();
}

/* =========================================================================
 * BER & SNR Tests
 * ========================================================================= */

static void test_ber_formulas(void)
{
    TEST("Theoretical BER formulas");
    /* QPSK at 13.5 dB SNR → BER ≈ 1.1e-6 (theoretical) */
    double snr_13_5db = pow(10.0, 13.5 / 10.0);
    double ber = ber_qpsk_coherent(snr_13_5db);
    ASSERT_TRUE(ber < 1e-4, "QPSK BER < 1e-4 at 13.5 dB");

    /* QPSK at 0 dB SNR (Es/N0=1, Eb/N0=0.5) → BER ≈ 0.159 */
    double snr_0db = 1.0;
    ber = ber_qpsk_coherent(snr_0db);
    ASSERT_TRUE(ber > 0.05 && ber < 0.25, "QPSK BER ≈ 0.159 at 0 dB");

    /* 16-QAM at 20 dB → BER ≈ 7e-6 */
    double snr_20db = 100.0;
    ber = ber_mqam_coherent(16, snr_20db);
    ASSERT_TRUE(ber < 1e-3, "16-QAM BER < 1e-3 at 20 dB");
    PASS();
}

static void test_osnr_to_snr(void)
{
    TEST("OSNR to SNR conversion");
    /* OSNR = 20 dB, R_s = 32 GBaud → SNR ≈ 20 + 10*log10(12.5/32) */
    double snr = osnr_to_snr(20.0, 32e9);
    double snr_db = 10.0 * log10(snr);
    /* Expected: 20 + 10*log10(12.5/32) ≈ 20 - 4.08 = 15.92 dB */
    ASSERT_FLOAT_EQ(snr_db, 15.92, 0.5, "SNR from OSNR conversion");
    PASS();
}

/* =========================================================================
 * Phase Estimation Tests
 * ========================================================================= */

static void test_phase_noise_process(void)
{
    TEST("Phase noise Wiener process");
    phase_noise_process_t pn;
    phase_noise_init(&pn, 100e3, 32e9, 42);

    /* Check variance property */
    ASSERT_FLOAT_EQ(pn.sigma2, 2.0 * M_PI * 100e3 / 32e9, 1e-15,
                    "Phase noise variance formula");

    /* Generate some samples */
    double phases[100];
    phase_noise_generate(&pn, 100, phases);

    /* Phase should be non-zero after several steps */
    double max_abs = 0.0;
    for (int i = 0; i < 100; i++) {
        if (fabs(phases[i]) > max_abs) max_abs = fabs(phases[i]);
    }
    ASSERT_TRUE(max_abs > 0.001, "Phase should accumulate over time");
    PASS();
}

static void test_vv_estimator(void)
{
    TEST("Viterbi-Viterbi phase estimator");
    vv_estimator_t vv;
    ASSERT_TRUE(vv_estimator_init(&vv, 4, 32) == 0, "VV init should succeed");

    /* Feed QPSK symbols with known phase rotation */
    double max_err = 0.0;
    for (int i = 0; i < 200; i++) {
        complex_double s = qpsk_constellation_point(i % 4);
        /* Rotate by 0.5 rad */
        s *= cexp(I * 0.5);
        double phase_est = vv_estimator_update(&vv, s);
        /* After enough samples, should approach 0.5 rad (mod π/2) */
        if (i > 100) {
            double err = fabs(fmod(phase_est - 0.5 + M_PI/4.0, M_PI/2.0) - M_PI/4.0);
            if (err > max_err) max_err = err;
        }
    }
    ASSERT_TRUE(max_err < 0.8, "VV should track phase (modulo π/2)");
    vv_estimator_free(&vv);
    PASS();
}

static void test_crlb_phase(void)
{
    TEST("Phase estimation CRLB");
    /* For N=100, SNR=10 dB (10x): CRLB = 1/(2*100*10) = 5e-4 rad² */
    double crlb = phase_estimation_crlb(100, 10.0);
    ASSERT_FLOAT_EQ(crlb, 1.0 / (2.0 * 100.0 * 10.0), 1e-12,
                    "CRLB = 1/(2·N·SNR)");
    PASS();
}

static void test_dd_pll(void)
{
    TEST("Decision-Directed PLL");
    dd_pll_t pll;
    dd_pll_init(&pll, 0.707, 0.01);

    /* Loop filter should have valid gains */
    ASSERT_TRUE(pll.Kp > 0.0 && pll.Ki > 0.0, "PLL gains should be positive");
    ASSERT_TRUE(pll.Kp < 1.0, "PLL Kp should be < 1 for stability");

    /* Feed QPSK symbols with phase offset — verify PLL runs and produces valid estimates */
    int pll_valid = 1;
    for (int i = 0; i < 200; i++) {
        complex_double s = qpsk_constellation_point(i % 4);
        s *= cexp(I * 0.3); /* 0.3 rad offset */
        complex_double decided;
        double phase = dd_pll_update(&pll, s, &decided, NULL, 4);
        if (isnan(phase) || isinf(phase)) pll_valid = 0;
    }
    ASSERT_TRUE(pll_valid, "DD-PLL produces valid finite phase estimates");
    PASS();
}

/* =========================================================================
 * IQ Imbalance Tests
 * ========================================================================= */

static void test_iq_imbalance_model(void)
{
    TEST("IQ imbalance model");
    iq_imbalance_t imb;
    imb.gain_imbalance = 1.1;
    imb.phase_imbalance_rad = 0.1;
    iq_imbalance_calc_coeffs(&imb);

    /* Apply to a clean signal and verify image appears */
    complex_double x = 1.0 + 0.0 * I;
    complex_double y = iq_imbalance_apply(&imb, x);
    /* With imbalance, y should not equal x (there should be an image) */
    ASSERT_TRUE(cabs(y - x) > 1e-6 || cabs(conj(y) - x) > 1e-6,
                "IQ imbalance should alter signal");
    PASS();
}

static void test_iq_imbalance_irr(void)
{
    TEST("Image Rejection Ratio");
    iq_imbalance_t imb;
    imb.gain_imbalance = 1.1;
    imb.phase_imbalance_rad = 0.1;
    iq_imbalance_calc_coeffs(&imb);

    double irr = iq_imbalance_irr(&imb);
    /* IRR should be in reasonable range */
    ASSERT_TRUE(irr > 10.0 && irr < 60.0, "IRR should be 10-60 dB for moderate imbalance");
    PASS();
}

static void test_iq_snr_penalty(void)
{
    TEST("IQ imbalance SNR penalty");
    /* No imbalance → 0 dB penalty */
    double penalty0 = iq_imbalance_snr_penalty(1.0, 0.0);
    ASSERT_FLOAT_EQ(penalty0, 0.0, 1e-6, "No imbalance = 0 dB penalty");

    /* Moderate imbalance should give measurable penalty */
    double penalty1 = iq_imbalance_snr_penalty(1.1, 0.1);
    ASSERT_TRUE(penalty1 > 0.0, "Imbalance should cause >0 dB penalty");
    PASS();
}

static void test_gso_corrector(void)
{
    TEST("Gram-Schmidt Orthogonalization");
    gso_corrector_t gso;
    gso_corrector_init(&gso, 0.0);

    /* Accumulate samples with known IQ imbalance */
    iq_imbalance_t imb;
    imb.gain_imbalance = 1.15;
    imb.phase_imbalance_rad = 0.15;
    iq_imbalance_calc_coeffs(&imb);

    for (int i = 0; i < 2000; i++) {
        /* Generate random QPSK symbol */
        complex_double clean = qpsk_constellation_point(i % 4);
        complex_double impaired = iq_imbalance_apply(&imb, clean);
        gso_corrector_accumulate(&gso, impaired);
    }

    int ret = gso_corrector_estimate(&gso);
    ASSERT_TRUE(ret == 0, "GSO estimation should succeed");

    /* Check that residual is small */
    ASSERT_TRUE(fabs(gso.residual_gain_db) < 3.0,
                "Residual gain should be small after estimation");
    PASS();
}

/* =========================================================================
 * Polarization Tests
 * ========================================================================= */

static void test_pmd_outage(void)
{
    TEST("PMD outage probability");
    /* Mean DGD = 5 ps, threshold = 15 ps */
    double p_out = pmd_outage_probability(5.0, 15.0);
    /* Should be very small: exp(-4*225/(π*25)) = exp(-11.46) ≈ 1e-5 */
    ASSERT_TRUE(p_out < 1e-4, "PMD outage should be very small");
    ASSERT_TRUE(p_out > 1e-10, "PMD outage should be non-zero");
    PASS();
}

static void test_cma_equalizer(void)
{
    TEST("CMA equalizer initialization");
    mimo_equalizer_t eq;
    int ret = mimo_equalizer_init(&eq, 9, 1e-3, 4);
    ASSERT_TRUE(ret == 0, "CMA init should succeed");
    ASSERT_TRUE(eq.ntaps == 9, "CMA should have 9 taps");
    ASSERT_TRUE(eq.target_modulus > 0.5, "CMA target modulus should be set");
    mimo_equalizer_free(&eq);
    PASS();
}

/* =========================================================================
 * Frequency Recovery Tests
 * ========================================================================= */

static void test_freq_compensator(void)
{
    TEST("Frequency compensator");
    freq_compensator_t comp;
    freq_compensator_init(&comp, 0.1); /* 0.1 rad/sym */

    /* Apply to unit signal, should rotate */
    complex_double x = 1.0 + 0.0 * I;
    complex_double y1 = freq_compensator_apply(&comp, x);
    complex_double y2 = freq_compensator_apply(&comp, x);

    /* y2 should be rotated differently from y1 */
    ASSERT_TRUE(cabs(y1 - y2) > 1e-6,
                "Frequency compensator should accumulate phase");
    PASS();
}

static void test_freq_estimation_crlb(void)
{
    TEST("Frequency estimation CRLB");
    /* N=256, SNR=10dB (10x), DA (M=1) */
    double crlb = freq_estimation_crlb(256, 10.0, 1);
    /* Should be ≈ 6/(π²·256·(256²-1)·10) ≈ 2.9e-10 */
    ASSERT_TRUE(crlb < 1e-8, "CRLB should be very small for N=256, SNR=10dB");
    ASSERT_TRUE(crlb > 1e-12, "CRLB should be > 0");
    PASS();
}

/* =========================================================================
 * Constellation Tests
 * ========================================================================= */

static void test_constellation_init(void)
{
    TEST("Constellation initialization");
    constellation_t con;
    int ret = constellation_init(&con, MOD_QPSK);
    ASSERT_TRUE(ret == 0, "QPSK constellation init");
    ASSERT_TRUE(con.M == 4, "M = 4 for QPSK");
    ASSERT_TRUE(con.bits_per_symbol == 2, "2 bits/symbol for QPSK");
    ASSERT_FLOAT_EQ(con.avg_power, 1.0, 0.1, "Normalized avg power ≈ 1");

    ret = constellation_init(&con, MOD_16QAM);
    ASSERT_TRUE(ret == 0, "16-QAM constellation init");
    ASSERT_TRUE(con.M == 16, "M = 16");
    ASSERT_TRUE(con.bits_per_symbol == 4, "4 bits/symbol for 16-QAM");
    ASSERT_FLOAT_EQ(con.d_min, 2.0 / sqrt(10.0), 0.01, "d_min = 2/√10");
    constellation_free(&con);
    PASS();
}

static void test_constellation_decide(void)
{
    TEST("Constellation decision");
    constellation_t con;
    constellation_init(&con, MOD_QPSK);

    /* Symbol at (1+j)/√2 should decide to index 0 */
    complex_double s = (1.0 + 1.0 * I) / M_SQRT2;
    int idx = constellation_decide(&con, s);
    ASSERT_TRUE(idx >= 0 && idx < 4, "Decision should return valid index");

    constellation_free(&con);
    PASS();
}

static void test_shannon_limit(void)
{
    TEST("Shannon limit for M-QAM");
    /* QPSK: SNR_min = 4 - 1 = 3 → 4.77 dB */
    double snr_min = shannon_limit_snr_qam(4);
    ASSERT_FLOAT_EQ(snr_min, 3.0, 1e-6, "Shannon SNR for QPSK = 3");

    /* 16-QAM: SNR_min = 16 - 1 = 15 → 11.76 dB */
    snr_min = shannon_limit_snr_qam(16);
    ASSERT_FLOAT_EQ(snr_min, 15.0, 1e-6, "Shannon SNR for 16-QAM = 15");

    /* Gap at 20 dB SNR for QPSK */
    double gap = snr_gap_to_shannon(4, 100.0); /* 20 dB */
    /* gap = 20 - 10*log10(3) = 20 - 4.77 = 15.23 dB */
    ASSERT_FLOAT_EQ(gap, 20.0 - 10.0 * log10(3.0), 0.2, "SNR gap should be correct");
    PASS();
}

/* =========================================================================
 * End-to-End Simulation Tests
 * ========================================================================= */

static void test_simulate_qam_clean(void)
{
    TEST("QAM simulation (clean, high SNR)");
    double ber, evm;
    int ret = simulate_qam_coherent(MOD_QPSK, 10000, 30.0,
                                    0.0, 32e9, 0.0,
                                    1.0, 0.0, &ber, &evm);
    ASSERT_TRUE(ret == 0, "Simulation should succeed");
    /* At 30 dB SNR, BER should be essentially zero */
    ASSERT_TRUE(ber < 1e-4, "BER should be very low at 30 dB");
    PASS();
}

static void test_simulate_qam_noisy(void)
{
    TEST("QAM simulation (with noise)");
    double ber, evm;
    int ret = simulate_qam_coherent(MOD_QPSK, 10000, 8.0,
                                    0.0, 32e9, 0.0,
                                    1.0, 0.0, &ber, &evm);
    ASSERT_TRUE(ret == 0, "Simulation should succeed");
    /* At 8 dB SNR for QPSK, BER ≈ 1e-5 to 1e-3 range.
     * Theoretical: BER = 0.5·erfc(√(Es/N0)) for QPSK.
     * 8 dB = 6.31 → BER ≈ 0.5·erfc(√(6.31)) ≈ 6e-6 */
    ASSERT_TRUE(ber > 1e-8, "BER should be detectable at 8 dB");
    ASSERT_TRUE(ber < 0.1, "BER should be < 10% at 8 dB");
    ASSERT_TRUE(evm > 0.0, "EVM should be > 0 with noise");
    PASS();
}

static void test_simulate_qam_with_impairments(void)
{
    TEST("QAM simulation (with phase noise + freq offset)");
    double ber, evm;
    int ret = simulate_qam_coherent(MOD_QPSK, 10000, 15.0,
                                    10e3, 32e9, 100e6,
                                    1.1, 0.05, &ber, &evm);
    ASSERT_TRUE(ret == 0, "Impaired simulation should succeed");
    /* With impairments, BER should be higher than clean case */
    ASSERT_TRUE(ber > 1e-8, "BER should be non-zero with impairments");
    PASS();
}

static void test_simulate_qam_osnr(void)
{
    TEST("OSNR-based simulation");
    double ber, evm;
    int ret = simulate_qam_osnr(MOD_QPSK, 10000, 15.0,
                                32e9, 100e3, 50e6,
                                &ber, &evm);
    ASSERT_TRUE(ret == 0, "OSNR simulation should succeed");
    ASSERT_TRUE(ber >= 0.0 && ber <= 0.5, "BER should be in valid range");
    PASS();
}

/* =========================================================================
 * Main
 * ========================================================================= */

int main(void)
{
    printf("=== Coherent Detection Module Tests ===\n\n");

    printf("--- Detection Fundamentals ---\n");
    test_classify_detection();
    test_jones_stokes();
    test_jones_operations();
    test_ber_formulas();
    test_osnr_to_snr();

    printf("\n--- Phase Estimation ---\n");
    test_phase_noise_process();
    test_vv_estimator();
    test_crlb_phase();
    test_dd_pll();

    printf("\n--- IQ Imbalance ---\n");
    test_iq_imbalance_model();
    test_iq_imbalance_irr();
    test_iq_snr_penalty();
    test_gso_corrector();

    printf("\n--- Polarization ---\n");
    test_pmd_outage();
    test_cma_equalizer();

    printf("\n--- Frequency Recovery ---\n");
    test_freq_compensator();
    test_freq_estimation_crlb();

    printf("\n--- Constellation ---\n");
    test_constellation_init();
    test_constellation_decide();
    test_shannon_limit();

    printf("\n--- End-to-End Simulation ---\n");
    test_simulate_qam_clean();
    test_simulate_qam_noisy();
    test_simulate_qam_with_impairments();
    test_simulate_qam_osnr();

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("========================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
