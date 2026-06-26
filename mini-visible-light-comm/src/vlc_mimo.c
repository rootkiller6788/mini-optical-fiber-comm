/**
 * vlc_mimo.c — MIMO-VLC and Color Shift Keying (CSK)
 *
 * MIMO channel matrix, SVD precoding, MMSE equalization,
 * Optical Spatial Modulation (OSM), and CIE 1931 CSK.
 *
 * References:
 *   - Fath & Haas, IEEE Trans. Comm. 2013
 *   - IEEE 802.15.7-2018 Section 17.7
 *   - Butala et al., JLT 2014
 *
 * Knowledge:
 *   L3: MIMO channel matrix, SVD
 *   L5: SVD precoding, MMSE equalizer
 *   L6: MIMO-VLC link
 *   L8: CSK, OSM
 */

#include "vlc_mimo.h"
#include "vlc_channel.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ── MIMO Channel Matrix ───────────────────────────────────────────
 *
 * H[i][j] = LOS DC gain from TX j to RX i.
 * Column-major storage: H[i + j*n_rx].
 */

void vlc_mimo_channel_matrix(const vlc_tx_t *tx_array,
                              const vlc_pose_t *tx_poses,
                              const vlc_rx_t *rx_array,
                              const vlc_pose_t *rx_poses,
                              int n_tx, int n_rx, double *H)
{
    if (!tx_array || !tx_poses || !rx_array || !rx_poses || !H
        || n_tx <= 0 || n_rx <= 0) return;

    for (int j = 0; j < n_tx; j++) {
        for (int i = 0; i < n_rx; i++) {
            double gain = vlc_channel_los_gain(&tx_array[j], &rx_array[i],
                                                &tx_poses[j], &rx_poses[i]);
            H[i + j * n_rx] = gain;
        }
    }
}

/* ── Condition Number ─────────────────────────────────────────────── */

double vlc_mimo_condition_number(const double *H, int n_tx, int n_rx)
{
    if (!H || n_tx <= 0 || n_rx <= 0) return INFINITY;

    int r = (n_tx < n_rx) ? n_tx : n_rx;
    double *sigma = (double *)calloc((size_t)r, sizeof(double));
    double *P     = (double *)calloc((size_t)(n_tx * n_tx), sizeof(double));
    if (!sigma || !P) { free(sigma); free(P); return INFINITY; }

    vlc_mimo_svd_precoder(H, n_tx, n_rx, P, sigma);

    double s_max = sigma[0];
    double s_min = sigma[r - 1];
    double kappa = (s_min > 1e-12) ? s_max / s_min : INFINITY;

    free(sigma);
    free(P);
    return kappa;
}

/* ── MIMO Capacity ─────────────────────────────────────────────────
 *
 * C = sum_{i=1}^{r} log2(1 + (rho/r) * sigma_i^2)
 *
 * Assumes equal power allocation across spatial streams.
 * For IM/DD VLC: rho is electrical SNR.
 * The optical power constraint may reduce effective capacity.
 */

double vlc_mimo_capacity(const double *H, int n_tx, int n_rx, double snr)
{
    if (!H || n_tx <= 0 || n_rx <= 0) return 0.0;
    if (snr <= 0.0) return 0.0;

    int r = (n_tx < n_rx) ? n_tx : n_rx;
    double *sigma = (double *)calloc((size_t)r, sizeof(double));
    double *P     = (double *)calloc((size_t)(n_tx * n_tx), sizeof(double));
    if (!sigma || !P) { free(sigma); free(P); return 0.0; }

    vlc_mimo_svd_precoder(H, n_tx, n_rx, P, sigma);

    double C = 0.0;
    for (int i = 0; i < r; i++) {
        double snr_i = (snr / r) * (sigma[i] * sigma[i]);
        C += log2(1.0 + snr_i);
    }

    free(sigma);
    free(P);
    return C;
}

/* ── SVD Precoding ─────────────────────────────────────────────────
 *
 * Uses power iteration for largest singular value + deflation
 * for subsequent ones. This is a simplified SVD for MIMO-VLC
 * where the channel matrix is small (2x2 to 8x8).
 *
 * H = U * Sigma * V^T
 * P = V (right singular vectors as columns).
 */

static double vector_norm(const double *v, int n)
{
    double s = 0.0;
    for (int i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

static void matrix_vector_mul(const double *A, const double *x,
                               double *y, int m, int n, int trans)
{
    if (trans) {
        /* y = A^T * x: A is m x n (column-major), x is m, y is n */
        for (int j = 0; j < n; j++) {
            y[j] = 0.0;
            for (int i = 0; i < m; i++)
                y[j] += A[i + j * m] * x[i];
        }
    } else {
        /* y = A * x */
        for (int i = 0; i < m; i++) {
            y[i] = 0.0;
            for (int j = 0; j < n; j++)
                y[i] += A[i + j * m] * x[j];
        }
    }
}

void vlc_mimo_svd_precoder(const double *H, int n_tx, int n_rx,
                            double *P, double *sigma)
{
    if (!H || !P || !sigma || n_tx <= 0 || n_rx <= 0) return;

    int r = (n_tx < n_rx) ? n_tx : n_rx;
    int n_rows = n_rx, n_cols = n_tx;

    /* Allocate deflated H */
    double *H_work = (double *)calloc((size_t)(n_rows * n_cols), sizeof(double));
    if (!H_work) return;
    memcpy(H_work, H, (size_t)(n_rows * n_cols) * sizeof(double));

    for (int s = 0; s < r; s++) {
        /* Power iteration for largest singular vector (right) */
        double *v = (double *)calloc((size_t)n_cols, sizeof(double));
        double *u = (double *)calloc((size_t)n_rows, sizeof(double));
        if (!v || !u) { free(v); free(u); break; }

        /* Initialize v with ones */
        for (int j = 0; j < n_cols; j++) v[j] = 1.0;
        double nv = vector_norm(v, n_cols);
        for (int j = 0; j < n_cols; j++) v[j] /= nv;

        for (int iter = 0; iter < 20; iter++) {
            /* u = H_work * v */
            matrix_vector_mul(H_work, v, u, n_rows, n_cols, 0);
            /* v = H_work^T * u */
            matrix_vector_mul(H_work, u, v, n_rows, n_cols, 1);
            nv = vector_norm(v, n_cols);
            if (nv < 1e-12) break;
            for (int j = 0; j < n_cols; j++) v[j] /= nv;
        }

        /* sigma = ||H_work * v|| */
        matrix_vector_mul(H_work, v, u, n_rows, n_cols, 0);
        double sv = vector_norm(u, n_rows);
        sigma[s] = sv;

        /* Store v as column s of P */
        for (int j = 0; j < n_cols; j++)
            P[j + s * n_cols] = v[j];

        /* Deflate: H_work = H_work - sigma * u * v^T */
        if (sv > 1e-12) {
            for (int j = 0; j < n_cols; j++) {
                for (int i = 0; i < n_rows; i++) {
                    H_work[i + j * n_rows] -= sv * (u[i] / sv) * v[j];
                }
            }
        }

        free(v);
        free(u);
    }

    free(H_work);
}

void vlc_mimo_apply_precoder(const double *P, const double *x_in,
                              double *x_out, int n_tx)
{
    if (!P || !x_in || !x_out || n_tx <= 0) return;
    matrix_vector_mul(P, x_in, x_out, n_tx, n_tx, 0);
}

/* ── MMSE Equalizer ────────────────────────────────────────────────
 *
 * W_mmse = (H^H * H + (1/SNR) * I)^{-1} * H^H
 *
 * Simplified: for 2x2 up to 4x4, use direct matrix inversion.
 * For larger systems, iterative methods would be used.
 */

static int invert_2x2(const double *A, double *Ainv)
{
    double det = A[0]*A[3] - A[1]*A[2];
    if (fabs(det) < 1e-12) return -1;
    Ainv[0] =  A[3] / det;
    Ainv[1] = -A[1] / det;
    Ainv[2] = -A[2] / det;
    Ainv[3] =  A[0] / det;
    return 0;
}

static int invert_nxn(double *A, int n)
{
    if (!A || n <= 0) return -1;
    if (n == 2) return invert_2x2(A, A);

    /* Gauss-Jordan elimination with partial pivoting */
    double *tmp = (double *)calloc((size_t)(n * n), sizeof(double));
    if (!tmp) return -1;

    /* Initialize tmp as identity */
    for (int i = 0; i < n; i++) tmp[i * n + i] = 1.0;

    for (int col = 0; col < n; col++) {
        /* Find pivot */
        int pivot = col;
        double max_val = fabs(A[col * n + col]);
        for (int row = col + 1; row < n; row++) {
            double val = fabs(A[row * n + col]);
            if (val > max_val) { max_val = val; pivot = row; }
        }
        if (max_val < 1e-12) { free(tmp); return -1; }

        /* Swap rows */
        if (pivot != col) {
            for (int j = 0; j < n; j++) {
                double ta = A[col * n + j];
                A[col * n + j] = A[pivot * n + j];
                A[pivot * n + j] = ta;
                double ti = tmp[col * n + j];
                tmp[col * n + j] = tmp[pivot * n + j];
                tmp[pivot * n + j] = ti;
            }
        }

        /* Normalize pivot row */
        double piv_val = A[col * n + col];
        for (int j = 0; j < n; j++) {
            A[col * n + j]   /= piv_val;
            tmp[col * n + j] /= piv_val;
        }

        /* Eliminate other rows */
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double factor = A[row * n + col];
            for (int j = 0; j < n; j++) {
                A[row * n + j]   -= factor * A[col * n + j];
                tmp[row * n + j] -= factor * tmp[col * n + j];
            }
        }
    }

    /* Copy result back */
    memcpy(A, tmp, (size_t)(n * n) * sizeof(double));
    free(tmp);
    return 0;
}

void vlc_mimo_mmse_equalizer(const double *H, int n_tx, int n_rx,
                              double snr, double *W)
{
    if (!H || !W || n_tx <= 0 || n_rx <= 0) return;

    /* Compute H^H * H + (1/SNR) * I */
    double *HHH = (double *)calloc((size_t)(n_tx * n_tx), sizeof(double));
    if (!HHH) return;

    /* HHH = H^T * H (since H is real for VLC) */
    for (int i = 0; i < n_tx; i++) {
        for (int j = 0; j < n_tx; j++) {
            double sum = 0.0;
            for (int k = 0; k < n_rx; k++)
                sum += H[k + i * n_rx] * H[k + j * n_rx];
            HHH[i + j * n_tx] = sum;
        }
    }

    /* Add regularization */
    double reg = (snr > 0.0) ? 1.0 / snr : 0.0;
    for (int i = 0; i < n_tx; i++)
        HHH[i * n_tx + i] += reg;

    /* Invert (HHH) */
    invert_nxn(HHH, n_tx);

    /* W = HHH_inv * H^T */
    for (int i = 0; i < n_tx; i++) {
        for (int k = 0; k < n_rx; k++) {
            double sum = 0.0;
            for (int j = 0; j < n_tx; j++)
                sum += HHH[i + j * n_tx] * H[k + j * n_rx];
            W[i + k * n_tx] = sum;
        }
    }

    free(HHH);
}

void vlc_mimo_apply_equalizer(const double *W, const double *y_in,
                               double *x_out, int n_tx, int n_rx)
{
    if (!W || !y_in || !x_out || n_tx <= 0 || n_rx <= 0) return;
    for (int i = 0; i < n_tx; i++) {
        x_out[i] = 0.0;
        for (int k = 0; k < n_rx; k++)
            x_out[i] += W[i + k * n_tx] * y_in[k];
    }
}

/* ── Optical Spatial Modulation ────────────────────────────────────
 *
 * OSM: active TX index + PAM level carry bits.
 * Only one TX active per symbol → no ICI.
 * Bits per symbol = log2(n_tx) + log2(M_pam).
 */

void vlc_osm_modulate(const uint8_t *bits_in, int n_bits,
                       int n_tx, int M_pam,
                       int *tx_idxs, double *pam_levels)
{
    if (!bits_in || !tx_idxs || !pam_levels || n_bits <= 0
        || n_tx <= 0 || M_pam < 2) return;

    int bits_tx = (int)log2((double)n_tx);
    int bits_pam = (int)log2((double)M_pam);
    int bits_per_sym = bits_tx + bits_pam;
    int n_symbols = n_bits / bits_per_sym;

    for (int s = 0; s < n_symbols; s++) {
        int tx_idx = 0;
        for (int b = 0; b < bits_tx; b++)
            tx_idx = (tx_idx << 1) | (bits_in[s * bits_per_sym + b] ? 1 : 0);
        if (tx_idx >= n_tx) tx_idx = n_tx - 1;
        tx_idxs[s] = tx_idx;

        int pam_val = 0;
        for (int b = 0; b < bits_pam; b++)
            pam_val = (pam_val << 1) | (bits_in[s * bits_per_sym + bits_tx + b] ? 1 : 0);
        if (pam_val >= M_pam) pam_val = M_pam - 1;
        pam_levels[s] = (double)pam_val / (M_pam - 1.0);
    }
}

void vlc_osm_demodulate(const double *rx_samples, int n_rx,
                         int n_symbols, int n_tx, int M_pam,
                         const double *H,
                         int *tx_idx_out, double *pam_out)
{
    if (!rx_samples || !tx_idx_out || !pam_out || !H
        || n_rx <= 0 || n_symbols <= 0) return;

    int bits_tx = (int)log2((double)n_tx);

    for (int s = 0; s < n_symbols; s++) {
        /* Maximum likelihood: find which TX best explains received vector */
        double best_corr = -1.0;
        int best_tx = 0;

        for (int j = 0; j < n_tx; j++) {
            double corr = 0.0;
            for (int i = 0; i < n_rx; i++)
                corr += rx_samples[s * n_rx + i] * H[i + j * n_rx];
            if (corr > best_corr) { best_corr = corr; best_tx = j; }
        }

        tx_idx_out[s] = best_tx;

        /* Estimate PAM level from projection */
        double h_norm = 0.0;
        for (int i = 0; i < n_rx; i++)
            h_norm += H[i + best_tx * n_rx] * H[i + best_tx * n_rx];
        if (h_norm > 1e-12) {
            double proj = 0.0;
            for (int i = 0; i < n_rx; i++)
                proj += rx_samples[s * n_rx + i] * H[i + best_tx * n_rx];
            pam_out[s] = proj / h_norm;
        } else {
            pam_out[s] = 0.0;
        }
    }
}

/* ── Color Shift Keying (CSK) ──────────────────────────────────────
 *
 * IEEE 802.15.7: M-CSK uses CIE 1931 xy chromaticity diagram.
 * Symbols are color points; total intensity is constant.
 * Advantages: flicker-free, supports dimming independent of data.
 */

void vlc_csk_define_constellation(vlc_csk_point_t *constellation,
                                   int M, double intensity)
{
    if (!constellation || M < 2) return;

    /* Generate M points evenly spaced on a circle in xy space
     * centered at the white point (0.33, 0.33). */
    double cx = 0.33, cy = 0.33;
    double radius = 0.15;

    for (int m = 0; m < M; m++) {
        double angle = 2.0 * M_PI * m / M;
        constellation[m].x = cx + radius * cos(angle);
        constellation[m].y = cy + radius * sin(angle);
        constellation[m].intensity = intensity;
    }
}

void vlc_csk_modulate(const uint8_t *bits_in,
                       const vlc_csk_point_t *constellation, int M,
                       double *tx_rgb_out)
{
    if (!bits_in || !constellation || !tx_rgb_out || M < 2) return;

    int bits_per_sym = (int)log2((double)M);
    int sym = 0;
    for (int b = 0; b < bits_per_sym; b++)
        sym = (sym << 1) | (bits_in[b] ? 1 : 0);
    if (sym >= M) sym = M - 1;

    double x = constellation[sym].x;
    double y = constellation[sym].y;
    double Y_total = constellation[sym].intensity;

    vlc_xy_to_rgb(x, y, Y_total, &tx_rgb_out[0], &tx_rgb_out[1], &tx_rgb_out[2]);
}

void vlc_csk_demodulate(const double *rgb_in,
                         const vlc_csk_point_t *constellation, int M,
                         uint8_t *bits_out)
{
    if (!rgb_in || !constellation || !bits_out || M < 2) return;

    double x_rx, y_rx;
    vlc_rgb_to_xy(rgb_in[0], rgb_in[1], rgb_in[2], &x_rx, &y_rx);

    /* Minimum Euclidean distance in xy space */
    double best_dist = INFINITY;
    int best_sym = 0;

    for (int m = 0; m < M; m++) {
        double dx = x_rx - constellation[m].x;
        double dy = y_rx - constellation[m].y;
        double dist = dx * dx + dy * dy;
        if (dist < best_dist) { best_dist = dist; best_sym = m; }
    }

    int bits_per_sym = (int)log2((double)M);
    for (int b = bits_per_sym - 1; b >= 0; b--)
        bits_out[bits_per_sym - 1 - b] = (uint8_t)((best_sym >> b) & 1);
}

/* ── RGB ↔ xy Conversion ───────────────────────────────────────────
 *
 * CIE 1931 standard observer: RGB → XYZ → xy.
 * Using sRGB primaries and D65 white point.
 */

void vlc_rgb_to_xy(double r, double g, double b, double *x_out, double *y_out)
{
    /* sRGB to XYZ (linear, D65) */
    double X = 0.4124564 * r + 0.3575761 * g + 0.1804375 * b;
    double Y = 0.2126729 * r + 0.7151522 * g + 0.0721750 * b;
    double Z = 0.0193339 * r + 0.1191920 * g + 0.9503041 * b;

    double sum = X + Y + Z;
    if (sum <= 0.0) {
        *x_out = 0.33;
        *y_out = 0.33;
        return;
    }
    *x_out = X / sum;
    *y_out = Y / sum;
}

void vlc_xy_to_rgb(double x, double y, double Y,
                    double *r, double *g, double *b)
{
    if (y <= 0.0) {
        *r = *g = *b = 0.0;
        return;
    }

    double X = (x / y) * Y;
    double Z = ((1.0 - x - y) / y) * Y;

    /* XYZ to sRGB linear */
    *r =  3.2404542 * X - 1.5371385 * Y - 0.4985314 * Z;
    *g = -0.9692660 * X + 1.8760108 * Y + 0.0415560 * Z;
    *b =  0.0556434 * X - 0.2040259 * Y + 1.0572252 * Z;

    /* Clamp to valid range */
    if (*r < 0.0) *r = 0.0;
    if (*r > 1.0) *r = 1.0;
    if (*g < 0.0) *g = 0.0;
    if (*g > 1.0) *g = 1.0;
    if (*b < 0.0) *b = 0.0;
    if (*b > 1.0) *b = 1.0;
}
