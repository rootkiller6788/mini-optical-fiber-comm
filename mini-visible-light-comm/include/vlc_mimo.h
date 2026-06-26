/**
 * vlc_mimo.h — MIMO-VLC and Color Shift Keying
 *
 * Multiple-Input Multiple-Output for VLC multiplexing gains,
 * spatial diversity, and Color Shift Keying (CSK).
 *
 * References:
 *   - Fath & Haas, "Performance Comparison of MIMO Techniques for
 *     Optical Wireless Communications in Indoor Environments",
 *     IEEE Trans. Comm. 2013
 *   - IEEE 802.15.7-2018 Section 17.7 (MIMO mode)
 *   - Butala et al., "Performance of Optical Spatial Modulation
 *     and Spatial Multiplexing for Indoor VLC", JLT 2014
 *   - CIE 1931 Standard Colorimetric Observer
 *
 * Knowledge:
 *   L2: MIMO channel, spatial multiplexing
 *   L3: MIMO channel matrix, SVD
 *   L5: SVD precoding, MMSE equalization
 *   L6: MIMO-VLC link
 *   L8: CSK (Color Shift Keying) in IEEE 802.15.7
 */

#ifndef VLC_MIMO_H
#define VLC_MIMO_H

#include "vlc_common.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ── MIMO Channel Matrix ───────────────────────────────────────────── */

/**
 * Compute the MIMO channel matrix H [n_rx x n_tx] for a VLC system.
 *
 * Each element H[i][j] is the LOS DC gain from TX j to RX i.
 * Column-major storage (FORTRAN-style) for LAPACK compatibility.
 *
 * L3: MIMO channel matrix — the mathematical structure underlying
 *     spatial multiplexing in VLC.
 *
 * @param tx_array   array of n_tx transmitters
 * @param tx_poses   array of n_tx transmitter poses
 * @param rx_array   array of n_rx receivers
 * @param rx_poses   array of n_rx receiver poses
 * @param n_tx       number of TX elements
 * @param n_rx       number of RX elements
 * @param H          output channel matrix [n_rx * n_tx], column-major
 */
void vlc_mimo_channel_matrix(const vlc_tx_t *tx_array,
                              const vlc_pose_t *tx_poses,
                              const vlc_rx_t *rx_array,
                              const vlc_pose_t *rx_poses,
                              int n_tx, int n_rx, double *H);

/**
 * Compute condition number of MIMO channel matrix.
 *
 * kappa = sigma_max / sigma_min
 * High kappa (>20 dB) indicates poor spatial multiplexing potential.
 *
 * @param H     channel matrix [n_rx * n_tx]
 * @param n_tx  TX count
 * @param n_rx  RX count
 * @return      condition number
 */
double vlc_mimo_condition_number(const double *H, int n_tx, int n_rx);

/**
 * Compute MIMO channel capacity assuming equal power allocation.
 *
 * C = sum_{i=1}^{r} log2(1 + (rho/r) * sigma_i^2)
 * where sigma_i are singular values of H, r = min(n_tx, n_rx),
 * rho = total SNR.
 *
 * L4: MIMO capacity formula (optical IM/DD variant).
 *
 * @param H        channel matrix [n_rx * n_tx]
 * @param n_tx     TX count
 * @param n_rx     RX count
 * @param snr      total SNR (linear)
 * @return         capacity in bits/s/Hz
 */
double vlc_mimo_capacity(const double *H, int n_tx, int n_rx, double snr);

/* ── SVD Precoding ─────────────────────────────────────────────────── */

/**
 * Compute SVD precoding matrix from channel matrix.
 *
 * H = U * Sigma * V^H
 * Precoding matrix P = V (right singular vectors)
 *
 * @param H        channel matrix [n_rx * n_tx]
 * @param n_tx     TX count
 * @param n_rx     RX count
 * @param P        output precoding matrix [n_tx * n_tx]
 * @param sigma    output singular values [min(n_tx, n_rx)]
 */
void vlc_mimo_svd_precoder(const double *H, int n_tx, int n_rx,
                            double *P, double *sigma);

/**
 * Apply SVD precoding to transmit symbols.
 *
 * x_precoded = P * x_original
 *
 * @param P          precoding matrix [n_tx * n_tx]
 * @param x_in       input symbols [n_tx]
 * @param x_out      precoded output [n_tx]
 * @param n_tx       number of TX
 */
void vlc_mimo_apply_precoder(const double *P, const double *x_in,
                              double *x_out, int n_tx);

/* ── MMSE Equalization ─────────────────────────────────────────────── */

/**
 * Compute MMSE equalizer matrix.
 *
 * W_mmse = (H^H * H + (1/SNR) * I)^{-1} * H^H
 *
 * L5: MMSE equalizer for MIMO — optimal linear receiver trading off
 *     noise enhancement against interference suppression.
 *
 * @param H        channel matrix [n_rx * n_tx]
 * @param n_tx     TX count
 * @param n_rx     RX count
 * @param snr      SNR (linear)
 * @param W        output equalizer matrix [n_tx * n_rx]
 */
void vlc_mimo_mmse_equalizer(const double *H, int n_tx, int n_rx,
                              double snr, double *W);

/**
 * Apply MMSE equalizer to received symbols.
 *
 * x_hat = W * y_received
 *
 * @param W        equalizer matrix [n_tx * n_rx]
 * @param y_in     received symbols [n_rx]
 * @param x_out    estimated symbols [n_tx]
 * @param n_tx     TX count
 * @param n_rx     RX count
 */
void vlc_mimo_apply_equalizer(const double *W, const double *y_in,
                               double *x_out, int n_tx, int n_rx);

/* ── Spatial Modulation ────────────────────────────────────────────── */

/**
 * Optical Spatial Modulation (OSM): maps bits to active TX index
 * and PAM level.
 *
 * One TX is active per symbol period; data is carried by
 * (a) which TX is active, (b) the PAM level.
 *
 * L8: OSM avoids inter-channel interference at low complexity.
 *
 * @param bits_in     input bits
 * @param n_bits      number of bits
 * @param n_tx        number of TX
 * @param M_pam       PAM order
 * @param tx_idxs     output active TX index per symbol
 * @param pam_levels  output PAM level per symbol
 */
void vlc_osm_modulate(const uint8_t *bits_in, int n_bits,
                       int n_tx, int M_pam,
                       int *tx_idxs, double *pam_levels);

/**
 * OSM demodulator: joint detection of active TX and PAM level.
 */
void vlc_osm_demodulate(const double *rx_samples, int n_rx,
                         int n_symbols, int n_tx, int M_pam,
                         const double *H,
                         int *tx_idx_out, double *pam_out);

/* ── Color Shift Keying (CSK) ──────────────────────────────────────── */

/**
 * Define a CSK constellation on the CIE 1931 xy chromaticity diagram.
 *
 * IEEE 802.15.7 defines:
 *   - 4-CSK: 4 color bands
 *   - 8-CSK: 8 color bands
 *   - 16-CSK: 16 color bands
 *
 * L8: CSK — multi-color modulation for higher spectral efficiency
 *     and flicker-free dimming.
 *
 * @param constellation output constellation points
 * @param M             number of points (4, 8, 16)
 * @param intensity     target total intensity
 */
void vlc_csk_define_constellation(vlc_csk_point_t *constellation,
                                   int M, double intensity);

/**
 * CSK modulator: maps bits to a chromaticity point.
 *
 * Uses the nearest CSK symbol in xy chromaticity space.
 *
 * @param bits_in        input bits (log2(M) bits)
 * @param constellation  CSK constellation (M points)
 * @param M              constellation size
 * @param tx_rgb_out     output RGB intensities [R, G, B]
 */
void vlc_csk_modulate(const uint8_t *bits_in,
                       const vlc_csk_point_t *constellation, int M,
                       double *tx_rgb_out);

/**
 * CSK demodulator: minimum-distance in xy space.
 *
 * @param rgb_in         received RGB intensities [R, G, B]
 * @param constellation  CSK constellation
 * @param M              constellation size
 * @param bits_out       output bits
 */
void vlc_csk_demodulate(const double *rgb_in,
                         const vlc_csk_point_t *constellation, int M,
                         uint8_t *bits_out);

/**
 * Convert RGB intensities to CIE 1931 xy chromaticity.
 *
 * x = X / (X + Y + Z), y = Y / (X + Y + Z)
 * where X, Y, Z are computed from RGB via the CIE 1931
 * standard observer color matching functions.
 *
 * @param r,g,b  RGB intensities
 * @param x_out  output x chromaticity
 * @param y_out  output y chromaticity
 */
void vlc_rgb_to_xy(double r, double g, double b, double *x_out, double *y_out);

/**
 * Convert CIE 1931 xy to RGB intensities (for a given white point).
 *
 * @param x, y    chromaticity coordinates
 * @param Y       target luminance
 * @param r,g,b   output RGB intensities
 */
void vlc_xy_to_rgb(double x, double y, double Y,
                    double *r, double *g, double *b);

#ifdef __cplusplus
}
#endif

#endif /* VLC_MIMO_H */
