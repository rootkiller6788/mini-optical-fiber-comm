/**
 * test_vlc.c — Assert-based tests for VLC module
 *
 * Tests cover: LED models, channel gain, OOK/PAM/VPPM modulation,
 * OFDM (DCO/ACO), MIMO channel matrix, CSK, line codes.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "vlc_common.h"
#include "vlc_channel.h"
#include "vlc_led.h"
#include "vlc_modulation.h"
#include "vlc_ofdm.h"
#include "vlc_mimo.h"

#define ASSERT_NEAR(a, b, tol) do { \
    double _a = (a), _b = (b); \
    if (fabs(_a - _b) > tol) { \
        fprintf(stderr, "FAIL: %s != %s (%.6e vs %.6e) at %s:%d\n", \
                #a, #b, _a, _b, __FILE__, __LINE__); \
        exit(1); \
    } \
} while(0)

static int test_count = 0;
static int pass_count = 0;
#define TEST(name) do { \
    test_count++; \
    printf("  TEST %d: %s ... ", test_count, name); \
} while(0)
#define PASS() do { pass_count++; printf("PASS\n"); } while(0)

int main(void)
{
    printf("=== VLC Module Tests ===\n\n");

    /* ── L1: Definitions ────────────────────────────────────────── */
    TEST("vlc_lambertian_order");
    {
        double m = vlc_lambertian_order(60.0 * M_PI / 180.0);
        ASSERT_NEAR(m, 1.0, 0.01);
    }
    PASS();

    TEST("vlc_lambertian_radiation");
    {
        double R = vlc_lambertian_radiation(1.0, 0.0);
        ASSERT_NEAR(R, 1.0 / M_PI, 0.001);
    }
    PASS();

    TEST("vlc_wavelength_to_freq");
    {
        double f = vlc_wavelength_to_freq(555.0);
        ASSERT_NEAR(f, 540.0, 10.0);
    }
    PASS();

    TEST("vlc_snr_electrical");
    {
        double snr = vlc_snr_electrical(0.4, 1e-6, 1e-14, 1e-14);
        assert(snr > 0.0);
    }
    PASS();

    TEST("vlc_ber_ook_awgn");
    {
        double ber = vlc_ber_ook_awgn(13.5); /* Q(2.6) ≈ 0.005 */
        assert(ber < 0.01 && ber > 0.0);
    }
    PASS();

    TEST("vlc_q_inv");
    {
        double q = vlc_q_inv(1e-3);
        ASSERT_NEAR(q, 3.09, 0.1);
    }
    PASS();

    /* ── L2: LED Models ─────────────────────────────────────────── */
    TEST("vlc_led_init");
    {
        vlc_tx_t tx;
        vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
        assert(tx.radiant_power > 0.0);
        assert(tx.bandwidth_3db > 0.0);
        assert(tx.wavelength_peak > 0.0);
    }
    PASS();

    TEST("vlc_rx_init");
    {
        vlc_rx_t rx;
        vlc_rx_init(&rx, VLC_RX_PIN_PD);
        assert(rx.responsivity > 0.0);
        assert(rx.active_area > 0.0);
    }
    PASS();

    TEST("vlc_led_mtf");
    {
        double mtf = vlc_led_mtf(3.0e6, 3.0e6);
        ASSERT_NEAR(mtf, 1.0 / sqrt(2.0), 0.001);
    }
    PASS();

    TEST("vlc_led_pi_curve");
    {
        vlc_tx_t tx;
        vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
        double p = vlc_led_pi_curve(&tx, 0.030, 0.005);
        assert(p > 0.0);
    }
    PASS();

    TEST("vlc_led_pi_curve_below_threshold");
    {
        vlc_tx_t tx;
        vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
        double p = vlc_led_pi_curve(&tx, 0.001, 0.005);
        ASSERT_NEAR(p, 0.0, 1e-12);
    }
    PASS();

    TEST("vlc_photopic_efficiency");
    {
        double v = vlc_photopic_efficiency(555.0);
        ASSERT_NEAR(v, 1.0, 0.05);
        double v2 = vlc_photopic_efficiency(700.0);
        assert(v2 < 0.1);
    }
    PASS();

    TEST("vlc_rx_total_noise");
    {
        vlc_rx_t rx;
        vlc_rx_init(&rx, VLC_RX_PIN_PD);
        double s, t;
        double tot = vlc_rx_total_noise(&rx, 1e-6, 1e6, 300.0, &s, &t);
        assert(tot > 0.0);
        assert(s > 0.0);
        assert(t > 0.0);
    }
    PASS();

    /* ── L3: Channel Models ──────────────────────────────────────── */
    TEST("vlc_channel_los_gain");
    {
        vlc_tx_t tx;
        vlc_rx_t rx;
        vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
        vlc_rx_init(&rx, VLC_RX_PIN_PD);
        vlc_pose_t tp = {0.0, 0.0, 3.0, 0.0, 0.0, 0.0};
        vlc_pose_t rp = {0.0, 0.0, 1.0, 0.0, 0.0, 1e-4};
        double H0 = vlc_channel_los_gain(&tx, &rx, &tp, &rp);
        assert(H0 > 0.0);
        assert(H0 < 1.0);
    }
    PASS();

    TEST("vlc_channel_los_gain_out_of_fov");
    {
        vlc_tx_t tx;
        vlc_rx_t rx;
        vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
        vlc_rx_init(&rx, VLC_RX_PIN_PD);
        rx.fov_half_angle = 5.0 * M_PI / 180.0;
        vlc_pose_t tp = {0.0, 0.0, 3.0, 0.0, 0.0, 0.0};
        vlc_pose_t rp = {2.0, 0.0, 1.0, 0.0, 0.0, 1e-4};
        double H0 = vlc_channel_los_gain(&tx, &rx, &tp, &rp);
        ASSERT_NEAR(H0, 0.0, 1e-12);
    }
    PASS();

    TEST("vlc_compute_angles");
    {
        vlc_pose_t tp = {0.0, 0.0, 3.0, 0.0, 0.0, 0.0};
        vlc_pose_t rp = {0.0, 0.0, 1.0, 0.0, 0.0, 0.0};
        double phi, psi, d;
        vlc_compute_angles(&tp, &rp, &phi, &psi, &d);
        ASSERT_NEAR(d, 2.0, 0.01);
        ASSERT_NEAR(phi, 0.0, 0.01);
        ASSERT_NEAR(psi, 0.0, 0.01);
    }
    PASS();

    TEST("vlc_rms_delay_spread");
    {
        vlc_cir_t cir;
        memset(&cir, 0, sizeof(cir));
        cir.num_taps = 3;
        cir.taps[0].power = 0.5; cir.taps[0].delay = 0.0;
        cir.taps[1].power = 0.3; cir.taps[1].delay = 1e-9;
        cir.taps[2].power = 0.2; cir.taps[2].delay = 2e-9;
        double tau = vlc_rms_delay_spread(&cir);
        assert(tau > 0.0);
    }
    PASS();

    /* ── L4: Modulation ──────────────────────────────────────────── */
    TEST("vlc_ook_modulate_demodulate");
    {
        uint8_t in[] = {1,0,1,1,0,0,0,1};
        double sym[8];
        uint8_t out[8];
        vlc_ook_modulate(in, 8, sym, 1.0, 0.1);
        vlc_ook_demodulate(sym, 8, out, 0.5);
        for (int i = 0; i < 8; i++) assert(in[i] == out[i]);
    }
    PASS();

    TEST("vlc_pam_modulate_demodulate");
    {
        uint8_t in[8] = {0,0,0,1,1,0,1,1};
        double sym[4];
        uint8_t out[8];
        vlc_pam_modulate(in, 4, 2, sym, 0.0, 1.0);
        vlc_pam_demodulate(sym, 4, 2, out, 0.0, 1.0);
        for (int i = 0; i < 8; i++) assert(in[i] == out[i]);
    }
    PASS();

    TEST("vlc_manchester_encode_decode");
    {
        uint8_t in[] = {1,0,1,1,0,0,0,1,1,0};
        double chips[20];
        uint8_t out[10];
        vlc_manchester_encode(in, 10, chips);
        vlc_manchester_decode(chips, 20, out);
        for (int i = 0; i < 10; i++) assert(in[i] == out[i]);
    }
    PASS();

    TEST("vlc_vppm_modulate_demodulate");
    {
        uint8_t in[] = {1,0,1,0,1,1,0,0};
        double sym[8 * 10];
        uint8_t out[8];
        vlc_vppm_modulate(in, 8, sym, 0.5, 10, 1.0);
        vlc_vppm_demodulate(sym, 80, out, 8, 10);
        for (int i = 0; i < 8; i++) assert(in[i] == out[i]);
    }
    PASS();

    TEST("vlc_4b6b_encode_decode");
    {
        uint8_t nibbles[] = {0x0,0x1,0x2,0x3,0x4,0x5,0xF,0xE};
        uint8_t codes[8*6];
        uint8_t decoded[8];
        vlc_4b6b_encode(nibbles, 8, codes);
        vlc_4b6b_decode(codes, 48, decoded);
        for (int i = 0; i < 8; i++) assert(nibbles[i] == decoded[i]);
    }
    PASS();

    TEST("vlc_8b10b_encode_decode");
    {
        uint8_t bytes[] = {0x00,0xFF,0x55,0xAA};
        uint8_t codes[4*10];
        uint8_t decoded[4];
        int rd = -1;
        vlc_8b10b_encode(bytes, 4, codes, &rd);
        vlc_8b10b_decode(codes, 40, decoded);
        for (int i = 0; i < 4; i++) assert(bytes[i] == decoded[i]);
    }
    PASS();

    TEST("vlc_prbs7");
    {
        uint8_t seed = 0x01;
        uint8_t bits[127];
        vlc_prbs7_generate(&seed, 127, bits);
        int ones = 0;
        for (int i = 0; i < 127; i++) if (bits[i]) ones++;
        assert(ones >= 55 && ones <= 72); /* roughly balanced */
    }
    PASS();

    /* ── L5: OFDM ────────────────────────────────────────────────── */
    TEST("vlc_qam_map_demap");
    {
        uint8_t bits[] = {0,0,0,1,1,0};
        vlc_complex_t sym = vlc_qam_map(bits, 64);
        uint8_t out[6] = {0};
        vlc_qam_demap(sym, 64, out);
        for (int i = 0; i < 6; i++) assert(bits[i] == out[i]);
    }
    PASS();

    TEST("vlc_ofdm_init");
    {
        vlc_ofdm_config_t ofdm;
        vlc_ofdm_init(&ofdm, 64, 16, 16, 10.0e6);
        assert(ofdm.num_subcarriers == 64);
        assert(ofdm.cp_length == 16);
        assert(ofdm.modulation_order == 16);
        assert(ofdm.sampling_rate > 0.0);
    }
    PASS();

    TEST("vlc_ofdm_map_subcarriers");
    {
        vlc_ofdm_config_t ofdm;
        vlc_ofdm_init(&ofdm, 64, 16, 4, 5.0e6);
        int bps = ofdm.num_data_carriers * 2;
        uint8_t *bits = (uint8_t *)calloc((size_t)bps, sizeof(uint8_t));
        vlc_complex_t *freq = (vlc_complex_t *)calloc(64, sizeof(vlc_complex_t));
        uint8_t seed = 0x13;
        vlc_prbs7_generate(&seed, bps, bits);
        vlc_ofdm_map_subcarriers(&ofdm, bits, bps, freq);
        assert(cabs(freq[0]) < 1e-12);
        assert(cabs(freq[32]) < 1e-12);
        free(bits); free(freq);
    }
    PASS();

    TEST("vlc_ofdm_ifft_fft_roundtrip");
    {
        int N = 64;
        vlc_complex_t *freq_in  = (vlc_complex_t *)calloc((size_t)N, sizeof(vlc_complex_t));
        vlc_complex_t *freq_out = (vlc_complex_t *)calloc((size_t)N, sizeof(vlc_complex_t));
        double        *time_sig  = (double *)calloc((size_t)N, sizeof(double));

        freq_in[1] = 1.0 + 0.0*I;
        freq_in[N-1] = 1.0 + 0.0*I;

        vlc_ofdm_ifft(N, freq_in, time_sig);
        vlc_ofdm_fft(N, time_sig, freq_out);

        ASSERT_NEAR(creal(freq_out[1]), 1.0, 0.01);

        free(freq_in); free(freq_out); free(time_sig);
    }
    PASS();

    TEST("vlc_dco_ofdm_roundtrip");
    {
        vlc_ofdm_config_t ofdm;
        vlc_ofdm_init(&ofdm, 64, 16, 4, 5.0e6);
        int bits_per_sym = ofdm.num_data_carriers * 2;
        int n_bits = bits_per_sym * 2;

        uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
        uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
        uint8_t seed = 0x42;
        vlc_prbs7_generate(&seed, n_bits, tx_bits);

        int sym_len = ofdm.num_subcarriers + ofdm.cp_length;
        double *tx_sig = (double *)calloc((size_t)(sym_len * 4), sizeof(double));

        int n_sym;
        vlc_dco_ofdm_modulate(&ofdm, tx_bits, n_bits, tx_sig, &n_sym);
        assert(n_sym > 0);

        int n_rx_bits;
        vlc_dco_ofdm_demodulate(&ofdm, tx_sig, n_sym * sym_len, rx_bits, &n_rx_bits);
        assert(n_rx_bits > 0);

        long errors = vlc_count_bit_errors(tx_bits, rx_bits, n_rx_bits < n_bits ? n_rx_bits : n_bits);
        assert(errors == 0);

        free(tx_bits); free(rx_bits); free(tx_sig);
    }
    PASS();

    /* ── L6/L8: MIMO ─────────────────────────────────────────────── */
    TEST("vlc_mimo_channel_matrix");
    {
        int n_tx = 2, n_rx = 2;
        vlc_tx_t tx[2]; vlc_rx_t rx[2];
        vlc_pose_t tp[2], rp[2];
        for (int i = 0; i < 2; i++) {
            vlc_led_init(&tx[i], VLC_TX_LED_WHITE_PHOSPHOR);
            vlc_rx_init(&rx[i], VLC_RX_PIN_PD);
            tp[i].x = (i == 0) ? -0.1 : 0.1;
            tp[i].y = 0.0; tp[i].z = 3.0;
            rp[i].x = (i == 0) ? -0.1 : 0.1;
            rp[i].y = 0.0; rp[i].z = 1.0;
        }
        double *H = (double *)calloc(4, sizeof(double));
        vlc_mimo_channel_matrix(tx, tp, rx, rp, n_tx, n_rx, H);
        assert(H[0] > 0.0);  /* link exists */
        free(H);
    }
    PASS();

    TEST("vlc_mimo_condition_number");
    {
        double H[4] = {1.0, 0.2, 0.2, 1.0};
        double kappa = vlc_mimo_condition_number(H, 2, 2);
        assert(kappa >= 1.0);
    }
    PASS();

    TEST("vlc_mimo_capacity");
    {
        double H[4] = {1.0, 0.1, 0.1, 1.0};
        double C = vlc_mimo_capacity(H, 2, 2, 100.0);
        assert(C > 1.0);
    }
    PASS();

    TEST("vlc_csk_define_constellation");
    {
        vlc_csk_point_t cs[4];
        vlc_csk_define_constellation(cs, 4, 1.0);
        for (int i = 0; i < 4; i++) assert(cs[i].intensity > 0.0);
    }
    PASS();

    TEST("vlc_rgb_to_xy");
    {
        double x, y;
        vlc_rgb_to_xy(1.0, 0.0, 0.0, &x, &y);
        assert(x > 0.5);
        assert(y < 0.5);
    }
    PASS();

    /* ── L7: Link Budget ─────────────────────────────────────────── */
    TEST("vlc_room_init");
    {
        vlc_room_t room;
        vlc_room_init(&room, 5.0, 5.0, 3.0, 0.5, 0.8, 0.3);
        assert(room.num_surfaces == 6);
    }
    PASS();

    TEST("vlc_concentrator_gain");
    {
        double g = vlc_concentrator_gain(0.0, 60.0 * M_PI / 180.0, 1.5);
        assert(g > 1.0);
    }
    PASS();

    TEST("vlc_rx_sensitivity");
    {
        vlc_rx_t rx;
        vlc_rx_init(&rx, VLC_RX_PIN_PD);
        double p_sens = vlc_rx_sensitivity(&rx, 1e6, 1e-3, 300.0);
        assert(p_sens > 0.0);
    }
    PASS();

    /* ── Summary ─────────────────────────────────────────────────── */
    printf("\n=== Results: %d/%d tests passed ===\n", pass_count, test_count);
    return (pass_count == test_count) ? 0 : 1;
}
