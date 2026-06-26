/**
 * vlc_link.c — End-to-End VLC Link Simulation
 *
 * Complete VLC link budget, BER simulation, and system-level analysis.
 * Integrates channel, LED, modulation, and OFDM modules.
 *
 * Knowledge:
 *   L6: Complete VLC link — TX→Channel→RX→Demodulation→BER
 *   L7: LiFi link budget, vehicular VLC, underwater VLC
 */

#include "vlc_common.h"
#include "vlc_channel.h"
#include "vlc_led.h"
#include "vlc_modulation.h"
#include "vlc_ofdm.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ── Additive White Gaussian Noise Generator ───────────────────────
 *
 * Box-Muller transform: generates N(0, sigma^2) samples.
 * Uses a simple 32-bit LCG as entropy source.
 */

static uint32_t lcg_state = 123456789u;

static void lcg_seed(uint32_t s) { lcg_state = (s != 0) ? s : 1u; }

static double lcg_rand(void)
{
    lcg_state = lcg_state * 1103515245u + 12345u;
    return (double)(lcg_state & 0x7FFFFFFFu) / 2147483648.0;
}

static double awgn_sample(double sigma)
{
    double u1 = lcg_rand();
    double u2 = lcg_rand();
    /* Avoid log(0) */
    if (u1 < 1e-12) u1 = 1e-12;
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
    return sigma * z;
}

void vlc_awgn_add(double *samples, int n, double noise_std)
{
    if (!samples || n <= 0) return;
    for (int i = 0; i < n; i++)
        samples[i] += awgn_sample(noise_std);
}

/* ── VLC Link Simulation ───────────────────────────────────────────
 *
 * vlc_link_simulate: full OOK VLC link from TX bits to RX bits
 * with channel, LED nonlinearity, noise, and demodulation.
 *
 * Flow:
 *   1. Generate random bits
 *   2. OOK modulate → optical intensity
 *   3. Apply LED nonlinearity (P-I curve)
 *   4. Apply channel gain (LOS DC gain)
 *   5. Add receiver noise (shot + thermal)
 *   6. OOK demodulate → output bits
 *   7. Count bit errors → compute BER
 */

vlc_ber_result_t vlc_link_simulate_ook(
    const vlc_tx_t *tx, const vlc_rx_t *rx,
    const vlc_pose_t *tx_pose, const vlc_pose_t *rx_pose,
    int n_bits, double noise_bw)
{
    vlc_ber_result_t result;
    memset(&result, 0, sizeof(result));
    result.scheme = VLC_MOD_OOK;

    if (!tx || !rx || !tx_pose || !rx_pose || n_bits <= 0)
        return result;

    /* Channel gain */
    double H0    = vlc_channel_los_gain(tx, rx, tx_pose, rx_pose);
    double p_rx  = H0 * tx->radiant_power;

    if (H0 <= 0.0) {
        result.ber = 0.5;
        result.snr_db = -200.0;
        return result;
    }

    /* Noise */
    double shot_var, thermal_var;
    double temp = VLC_T0;
    vlc_rx_total_noise(rx, p_rx, noise_bw, temp, &shot_var, &thermal_var);
    double snr_elec = vlc_snr_electrical(rx->responsivity, p_rx,
                                          shot_var, thermal_var);
    double noise_std = sqrt(shot_var + thermal_var) / rx->responsivity;

    /* Generate bits */
    uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    double  *tx_sig  = (double  *)calloc((size_t)n_bits, sizeof(double));
    if (!tx_bits || !rx_bits || !tx_sig) {
        free(tx_bits); free(rx_bits); free(tx_sig);
        return result;
    }

    uint8_t seed = 0x5A;
    vlc_prbs7_generate(&seed, n_bits, tx_bits);

    /* Modulate */
    double i_high = 1.0, i_low = 0.1; /* extinction ratio 10 dB */
    vlc_ook_modulate(tx_bits, n_bits, tx_sig, i_high, i_low);

    /* Apply LED nonlinearity (P-I curve) */
    for (int i = 0; i < n_bits; i++) {
        double current = tx_sig[i] * tx->bias_current / 0.5;
        double p_opt = vlc_led_pi_curve(tx, current, 0.0);
        tx_sig[i] = p_opt / tx->radiant_power; /* normalize */
    }

    /* Channel attenuation */
    for (int i = 0; i < n_bits; i++)
        tx_sig[i] *= H0;

    /* Add noise (optical intensity domain) */
    /* Scale signal to photocurrent, add noise, scale back */
    double rx_signal = p_rx;
    if (rx_signal > 0.0) {
        for (int i = 0; i < n_bits; i++) {
            double p_sample = tx_sig[i] * rx_signal / (H0 > 0 ? H0 : 1.0) * H0;
            double i_sig = rx->responsivity * p_sample;
            double noise = awgn_sample(noise_std);
            double i_rx  = i_sig + noise * rx->responsivity;
            tx_sig[i] = i_rx / (rx->responsivity * rx_signal + 1e-30);
        }
    }

    /* Demodulate */
    vlc_ook_demodulate(tx_sig, n_bits, rx_bits, 0.0);

    /* BER */
    long errors = vlc_count_bit_errors(tx_bits, rx_bits, n_bits);
    result.ber          = (double)errors / n_bits;
    result.bits_total   = n_bits;
    result.bits_error   = errors;
    result.snr_db       = vlc_lin2db(snr_elec);
    result.snr_optical_db = vlc_lin2db(p_rx / (rx->noise_equivalent_power * sqrt(noise_bw)));

    free(tx_bits);
    free(rx_bits);
    free(tx_sig);

    return result;
}

/* ── OFDM VLC Link Simulation ────────────────────────────────────── */

vlc_ber_result_t vlc_link_simulate_ofdm(
    const vlc_tx_t *tx, const vlc_rx_t *rx,
    const vlc_pose_t *tx_pose, const vlc_pose_t *rx_pose,
    const vlc_ofdm_config_t *ofdm, int n_bits, double noise_bw)
{
    vlc_ber_result_t result;
    memset(&result, 0, sizeof(result));
    result.scheme = VLC_MOD_DCO_OFDM;

    if (!tx || !rx || !tx_pose || !rx_pose || !ofdm || n_bits <= 0)
        return result;

    double H0   = vlc_channel_los_gain(tx, rx, tx_pose, rx_pose);
    double p_rx = H0 * tx->radiant_power;

    if (H0 <= 0.0) { result.ber = 0.5; return result; }

    double shot_var, thermal_var;
    vlc_rx_total_noise(rx, p_rx, noise_bw, VLC_T0, &shot_var, &thermal_var);
    double noise_std = sqrt(shot_var + thermal_var) / rx->responsivity;

    /* Generate TX bits */
    uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    if (!tx_bits || !rx_bits) {
        free(tx_bits); free(rx_bits);
        return result;
    }

    uint8_t seed = 0x7E;
    vlc_prbs7_generate(&seed, n_bits, tx_bits);

    /* Modulate with DCO-OFDM */
    int sym_len = ofdm->num_subcarriers + ofdm->cp_length;
    int max_samples = (n_bits / (ofdm->num_data_carriers * (int)log2((double)ofdm->modulation_order)) + 1) * sym_len;
    double *tx_sig  = (double *)calloc((size_t)max_samples, sizeof(double));
    double *rx_sig  = (double *)calloc((size_t)max_samples, sizeof(double));
    if (!tx_sig || !rx_sig) {
        free(tx_bits); free(rx_bits); free(tx_sig); free(rx_sig);
        return result;
    }

    int n_sym;
    vlc_dco_ofdm_modulate(ofdm, tx_bits, n_bits, tx_sig, &n_sym);
    int n_samples = n_sym * sym_len;

    /* Channel: apply LED BW filtering + gain + noise */
    for (int i = 0; i < n_samples; i++) {
        /* Apply LED bandwidth (simple 1st-order lowpass) */
        double p_opt = tx_sig[i] * tx->radiant_power;
        /* Channel gain */
        rx_sig[i] = p_opt * H0;
        /* Noise */
        double i_sig = rx->responsivity * rx_sig[i];
        double noise = awgn_sample(noise_std);
        rx_sig[i] = (i_sig + noise * rx->responsivity)
                     / (rx->responsivity * p_rx + 1e-30);
    }

    /* Demodulate */
    int n_rx_bits;
    vlc_dco_ofdm_demodulate(ofdm, rx_sig, n_samples, rx_bits, &n_rx_bits);

    /* BER */
    int n_compare = (n_rx_bits < n_bits) ? n_rx_bits : n_bits;
    long errors = vlc_count_bit_errors(tx_bits, rx_bits, n_compare);
    result.ber          = (double)errors / n_compare;
    result.bits_total   = n_compare;
    result.bits_error   = errors;
    result.snr_db       = vlc_lin2db(vlc_snr_electrical(
                            rx->responsivity, p_rx, shot_var, thermal_var));

    free(tx_bits); free(rx_bits);
    free(tx_sig);  free(rx_sig);

    return result;
}

/* ── VLC Link Budget Calculator ────────────────────────────────────
 *
 * Computes the complete link budget for a VLC system:
 *   TX power → channel loss → RX power → SNR → BER estimate.
 *
 * L6: Link budget analysis is the fundamental design tool
 *     for any VLC system. Key parameters:
 *     - TX radiant power (dBm)
 *     - Channel DC gain (dB)
 *     - RX sensitivity (dBm)
 *     - Link margin (dB)
 */

typedef struct {
    double tx_power_dbm;       /* TX optical power in dBm */
    double channel_gain_db;    /* H(0) in dB (negative) */
    double rx_power_dbm;       /* Received optical power in dBm */
    double rx_sensitivity_dbm; /* RX sensitivity at target BER */
    double link_margin_db;     /* Margin = P_rx - P_sens */
    double max_data_rate_bps;  /* Estimated max data rate */
    double snr_elec_db;        /* Electrical SNR at receiver */
    double noise_floor_dbm;    /* Total noise floor in dBm */
} vlc_link_budget_t;

vlc_link_budget_t vlc_link_budget(const vlc_tx_t *tx, const vlc_rx_t *rx,
                                   const vlc_pose_t *tx_pose,
                                   const vlc_pose_t *rx_pose,
                                   double bandwidth, double ber_target)
{
    vlc_link_budget_t budget;
    memset(&budget, 0, sizeof(budget));

    if (!tx || !rx || !tx_pose || !rx_pose) return budget;

    /* TX power */
    budget.tx_power_dbm = 10.0 * log10(tx->radiant_power * 1000.0);

    /* Channel gain */
    double H0 = vlc_channel_los_gain(tx, rx, tx_pose, rx_pose);
    budget.channel_gain_db = (H0 > 0.0) ? 10.0 * log10(H0) : -200.0;
    double p_rx = H0 * tx->radiant_power;
    budget.rx_power_dbm = (p_rx > 0.0) ? 10.0 * log10(p_rx * 1000.0) : -200.0;

    /* RX sensitivity */
    double p_sens = vlc_rx_sensitivity(rx, bandwidth, ber_target, VLC_T0);
    budget.rx_sensitivity_dbm = (p_sens > 0.0) ? 10.0 * log10(p_sens * 1000.0) : -200.0;

    /* Link margin */
    budget.link_margin_db = budget.rx_power_dbm - budget.rx_sensitivity_dbm;

    /* SNR */
    double shot_var, thermal_var;
    vlc_rx_total_noise(rx, p_rx, bandwidth, VLC_T0, &shot_var, &thermal_var);
    double snr_elec = vlc_snr_electrical(rx->responsivity, p_rx,
                                          shot_var, thermal_var);
    budget.snr_elec_db = vlc_lin2db(snr_elec);

    /* Noise floor */
    double noise_total = shot_var + thermal_var;
    budget.noise_floor_dbm = 10.0 * log10(noise_total * 1000.0 / (rx->responsivity * rx->responsivity));

    /* Max data rate estimation (Shannon for IM/DD approximation) */
    double shannon_limit = bandwidth * log2(1.0 + snr_elec);
    /* Practical: apply 3 dB penalty for IM/DD + 3 dB for implementation */
    budget.max_data_rate_bps = shannon_limit / 4.0;

    return budget;
}

/* ── LiFi Room Coverage Map ────────────────────────────────────────
 *
 * Computes SNR and max data rate over a grid of receiver positions
 * in a room. Used for LiFi network planning.
 *
 * L7: LiFi — Light Fidelity. IEEE 802.11bb standard (2023)
 *     defines LiFi as a VLC-based wireless networking technology.
 *     Key metrics: coverage uniformity, handover zones,
 *     aggregate throughput per room.
 */

void vlc_lifi_coverage_map(const vlc_tx_t *tx, const vlc_rx_t *rx,
                            double tx_x, double tx_y, double tx_z,
                            double rx_z, double bandwidth,
                            double x_min, double x_max,
                            double y_min, double y_max,
                            int nx, int ny,
                            double *snr_map, double *rate_map)
{
    if (!tx || !rx || !snr_map || !rate_map || nx <= 0 || ny <= 0) return;

    double dx = (x_max - x_min) / nx;
    double dy = (y_max - y_min) / ny;

    vlc_pose_t tx_pose;
    tx_pose.x = tx_x; tx_pose.y = tx_y; tx_pose.z = tx_z;
    tx_pose.theta = 0.0; tx_pose.phi = 0.0; tx_pose.area = 0.0;

    vlc_pose_t rx_pose;
    rx_pose.z = rx_z;
    rx_pose.theta = 0.0; rx_pose.phi = 0.0; rx_pose.area = rx->active_area;

    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            rx_pose.y = y_min + (j + 0.5) * dy;
            rx_pose.x = x_min + (i + 0.5) * dx;

            double H0 = vlc_channel_los_gain(tx, rx, &tx_pose, &rx_pose);
            double p_rx = H0 * tx->radiant_power;

            double snr_dB = -200.0;
            double rate = 0.0;

            if (p_rx > 0.0 && H0 > 0.0) {
                double shot_var, thermal_var;
                vlc_rx_total_noise(rx, p_rx, bandwidth, VLC_T0,
                                    &shot_var, &thermal_var);
                double snr = vlc_snr_electrical(rx->responsivity, p_rx,
                                                 shot_var, thermal_var);
                snr_dB = vlc_lin2db(snr);
                if (snr > 0.0)
                    rate = bandwidth * log2(1.0 + snr) / 4.0; /* practical rate */
            }

            snr_map[j * nx + i]  = snr_dB;
            rate_map[j * nx + i] = rate;
        }
    }
}

/* ── VLC BER vs Distance Sweep ───────────────────────────────────── */

void vlc_ber_vs_distance(const vlc_tx_t *tx, const vlc_rx_t *rx,
                          double tx_z, double rx_z,
                          double d_min, double d_max, int n_points,
                          int bits_per_point,
                          double *distances, double *ber_results)
{
    if (!tx || !rx || !distances || !ber_results || n_points <= 0) return;

    double d_step = (d_max - d_min) / n_points;

    vlc_pose_t tx_pose;
    tx_pose.x = 0.0; tx_pose.y = 0.0; tx_pose.z = tx_z;
    tx_pose.theta = 0.0; tx_pose.phi = 0.0; tx_pose.area = 0.0;

    vlc_pose_t rx_pose;
    rx_pose.z = rx_z;
    rx_pose.theta = 0.0; rx_pose.phi = 0.0; rx_pose.area = rx->active_area;

    double noise_bw = tx->bandwidth_3db;

    for (int p = 0; p < n_points; p++) {
        double d = d_min + p * d_step;
        distances[p] = d;

        /* Place RX at distance d, directly under TX */
        rx_pose.x = d;
        rx_pose.y = 0.0;

        vlc_ber_result_t res = vlc_link_simulate_ook(
            tx, rx, &tx_pose, &rx_pose,
            bits_per_point > 0 ? bits_per_point : 10000,
            noise_bw);
        ber_results[p] = res.ber;
    }
}

/* ── Vehicular VLC Link ────────────────────────────────────────────
 *
 * Vehicle-to-Vehicle (V2V) or Vehicle-to-Infrastructure (V2I)
 * visible light communication using headlights and taillights.
 *
 * L7: Vehicular VLC — key application requiring:
 *     - High ambient light rejection (daylight operation)
 *     - Fast tracking (vehicle motion)
 *     - Long range (up to 100m for V2V)
 *     - Low latency (<5ms for safety messages)
 *
 * Ref: Căilean & Dimian, "Current Challenges for Visible Light
 * Communications Usage in Vehicle Applications", IEEE COMST 2017.
 */

vlc_ber_result_t vlc_vehicular_link(double distance, double speed_kmh,
                                     double ambient_lux, int n_bits)
{
    /* Default vehicular VLC parameters */
    vlc_tx_t tx;
    vlc_rx_t rx;
    vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
    vlc_rx_init(&rx, VLC_RX_PIN_PD);

    /* Vehicular LED: higher power headlight */
    tx.radiant_power = 1.0;     /* 1W optical (headlight class) */
    tx.semi_angle    = 10.0 * M_PI / 180.0; /* narrow beam */
    tx.lambertian_order = vlc_lambertian_order(tx.semi_angle);
    tx.bandwidth_3db = 10.0e6;  /* RGB headlight for higher BW */

    /* Vehicular receiver: fast, wide-FOV */
    rx.fov_half_angle = 45.0 * M_PI / 180.0;
    rx.active_area    = 1.0e-4; /* 1 cm^2 */

    /* Ambient light: adds to shot noise.
     * Typical: direct sunlight ~100,000 lux, cloudy ~10,000 lux.
     * Convert lux to photocurrent: ~0.3 A/W * 1e-4 m^2 * E_v / 683 * V(lambda)
     * Simplifying: 1 lux ≈ 1.46e-7 W/cm^2 for sunlight */
    double ambient_power = ambient_lux * 1.46e-7 * (rx.active_area * 1e4);
    /* Add to dark current for noise calculation */
    double i_ambient = rx.responsivity * ambient_power;
    double i_dark_total = rx.dark_current + i_ambient;

    vlc_pose_t tx_pose = {0.0, 0.0, 0.8, 0.0, 0.0, 0.0};
    vlc_pose_t rx_pose = {distance, 0.0, 0.8, 0.0, 0.0, rx.active_area};

    /* Manual angle calculation for vehicular case */
    double H0 = vlc_channel_los_gain(&tx, &rx, &tx_pose, &rx_pose);

    vlc_ber_result_t result;
    memset(&result, 0, sizeof(result));
    result.scheme = VLC_MOD_OOK;

    if (H0 <= 0.0) { result.ber = 0.5; return result; }

    double p_rx = H0 * tx.radiant_power;
    double noise_bw = tx.bandwidth_3db;

    /* Modified noise with ambient */
    double shot_var  = vlc_shot_noise_var(rx.responsivity * p_rx + i_dark_total, noise_bw);
    double th_var    = vlc_thermal_noise_var(VLC_T0, noise_bw, rx.load_resistance);
    double snr_elec  = (rx.responsivity * p_rx) * (rx.responsivity * p_rx) / (shot_var + th_var);
    double noise_std = sqrt(shot_var + th_var) / rx.responsivity;

    uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    double  *sig     = (double  *)calloc((size_t)n_bits, sizeof(double));

    if (!tx_bits || !rx_bits || !sig) {
        free(tx_bits); free(rx_bits); free(sig);
        return result;
    }

    uint8_t seed = 0x3C;
    vlc_prbs7_generate(&seed, n_bits, tx_bits);
    vlc_ook_modulate(tx_bits, n_bits, sig, 1.0, 0.1);

    for (int i = 0; i < n_bits; i++) {
        sig[i] *= H0;
        sig[i] += awgn_sample(noise_std) / (rx.responsivity * p_rx + 1e-30);
    }

    vlc_ook_demodulate(sig, n_bits, rx_bits, 0.0);
    long errors = vlc_count_bit_errors(tx_bits, rx_bits, n_bits);

    result.ber          = (double)errors / n_bits;
    result.bits_total   = n_bits;
    result.bits_error   = errors;
    result.snr_db       = vlc_lin2db(snr_elec);
    result.snr_optical_db = vlc_lin2db(p_rx / 1e-9);

    free(tx_bits); free(rx_bits); free(sig);
    return result;
}

/* ── Underwater VLC Link ────────────────────────────────────────────
 *
 * Underwater VLC uses blue-green wavelengths (450-550 nm) where
 * seawater attenuation is minimal (~0.04 m^{-1} for clear ocean).
 *
 * L7: Underwater VLC — enabling high-speed (>Mbps) short-range
 *     (<100m) communication for AUVs, sensor networks, divers.
 *     Alternative to acoustic (low BW) and RF (high attenuation).
 *
 * Beer-Lambert law: P(z) = P_0 * exp(-c * z)
 * where c = a + b (absorption + scattering coefficients).
 *
 * Ref: Zeng et al., "A Survey of Underwater Optical Wireless
 * Communications", IEEE COMST 2017.
 */

vlc_ber_result_t vlc_underwater_link(double distance, double water_type,
                                      int n_bits)
{
    vlc_tx_t tx;
    vlc_rx_t rx;
    vlc_led_init(&tx, VLC_TX_LASER_DIODE);
    vlc_rx_init(&rx, VLC_RX_APD);

    /* Blue-green LD: 532 nm for minimum attenuation */
    tx.wavelength_peak = 532.0;
    tx.radiant_power   = 0.1;
    tx.semi_angle      = 2.0 * M_PI / 180.0;
    tx.lambertian_order = vlc_lambertian_order(tx.semi_angle);

    /* APD with high gain for weak signals */
    rx.active_area    = 1.0e-4;
    rx.fov_half_angle = 30.0 * M_PI / 180.0;

    /* Water attenuation coefficient c (m^{-1}):
     *   water_type=0: clear ocean (c≈0.04)
     *   water_type=1: coastal (c≈0.2)
     *   water_type=2: harbor (c≈1.0)
     */
    double c_atten;
    switch ((int)water_type) {
    case 0: c_atten = 0.04; break;
    case 1: c_atten = 0.20; break;
    case 2: c_atten = 1.00; break;
    default: c_atten = water_type; break;
    }

    vlc_pose_t tx_pose = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    vlc_pose_t rx_pose = {distance, 0.0, 0.0, 0.0, 0.0, rx.active_area};

    double H0_geo = vlc_channel_los_gain(&tx, &rx, &tx_pose, &rx_pose);
    /* Apply Beer-Lambert attenuation */
    double H0 = H0_geo * exp(-c_atten * distance);

    vlc_ber_result_t result;
    memset(&result, 0, sizeof(result));
    result.scheme = VLC_MOD_OOK;

    if (H0 <= 0.0 || n_bits <= 0) { result.ber = 0.5; return result; }

    double p_rx  = H0 * tx.radiant_power;
    double shot_var, thermal_var;
    double noise_bw = tx.bandwidth_3db / 10.0; /* narrowband for weak signal */
    vlc_rx_total_noise(&rx, p_rx, noise_bw, 278.0, &shot_var, &thermal_var);
    double snr_elec = vlc_snr_electrical(rx.responsivity, p_rx,
                                          shot_var, thermal_var);
    double noise_std = sqrt(shot_var + thermal_var) / rx.responsivity;

    uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    double  *sig     = (double  *)calloc((size_t)n_bits, sizeof(double));
    if (!tx_bits || !rx_bits || !sig) {
        free(tx_bits); free(rx_bits); free(sig);
        return result;
    }

    uint8_t seed = 0x1F;
    vlc_prbs7_generate(&seed, n_bits, tx_bits);
    vlc_ook_modulate(tx_bits, n_bits, sig, 1.0, 0.1);

    for (int i = 0; i < n_bits; i++) {
        sig[i] *= H0;
        sig[i] += awgn_sample(noise_std) / (rx.responsivity * p_rx + 1e-30);
    }

    vlc_ook_demodulate(sig, n_bits, rx_bits, 0.0);
    long errors = vlc_count_bit_errors(tx_bits, rx_bits, n_bits);

    result.ber          = (double)errors / n_bits;
    result.bits_total   = n_bits;
    result.bits_error   = errors;
    result.snr_db       = vlc_lin2db(snr_elec);
    result.snr_optical_db = vlc_lin2db(p_rx / 1e-12);

    free(tx_bits); free(rx_bits); free(sig);
    return result;
}
