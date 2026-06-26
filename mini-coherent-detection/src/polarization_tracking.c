/**
 * @file polarization_tracking.c
 * @brief Polarization demultiplexing, tracking, and PMD emulation
 *
 * Implements the key polarization handling functions for coherent receivers:
 *
 *   1. Poincaré sphere rotation ↔ Jones matrix conversion
 *   2. PMD emulation with first-order DGD
 *   3. Constant Modulus Algorithm (CMA) MIMO equalizer
 *   4. End-to-end blind polarization demultiplexing
 *
 * The CMA algorithm is the workhorse of modern coherent receivers because
 * it converges without training sequences ("blind" equalization) by
 * exploiting the constant modulus property of M-PSK and (approximately)
 * higher-order QAM constellations.
 *
 * Reference:
 *   Godard, D. (1980), IEEE Trans. Comm.
 *   Savory, S.J. (2008), Optics Express
 *   Johnson, R. et al. (1998), Proc. IEEE
 *   Kikuchi, K. (2011), Optics Express
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "polarization_tracking.h"
#include "coherent_detection.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* =========================================================================
 * L1: SOP Tracking
 * ========================================================================= */

void sop_tracker_init(sop_tracker_t *tracker)
{
    if (tracker == NULL) return;
    memset(tracker, 0, sizeof(*tracker));
}

void sop_tracker_update(sop_tracker_t *tracker, double s1, double s2, double s3,
                        double dt)
{
    if (tracker == NULL) return;

    /**
     * Compute angular velocity of the State of Polarization (SOP)
     * on the Poincaré sphere.
     *
     * The arc distance between two points on the unit sphere
     * (normalized Stokes vectors) is:
     *   Δθ = arccos(s1·s1' + s2·s2' + s3·s3')
     *
     * The SOP rotation speed is:  ω = Δθ / Δt
     */

    if (tracker->samples_since_update > 0) {
        double dot = tracker->last_s1 * s1 + tracker->last_s2 * s2 +
                     tracker->last_s3 * s3;

        /* Clamp for arccos */
        if (dot > 1.0) dot = 1.0;
        if (dot < -1.0) dot = -1.0;

        double delta_theta = acos(dot);
        if (dt > 0.0) {
            tracker->velocity_sop_rad_per_sec = delta_theta / dt;
        }
    }

    tracker->last_s1 = s1;
    tracker->last_s2 = s2;
    tracker->last_s3 = s3;
    tracker->samples_since_update++;
}

/* =========================================================================
 * L3: Poincaré → Jones Conversion
 * ========================================================================= */

void poincare_to_jones(const poincare_rotation_t *rot,
                       jones_matrix_t *J_out)
{
    if (rot == NULL || J_out == NULL) return;

    /**
     * Convert a Poincaré sphere rotation (axis n̂, angle θ) to
     * the equivalent unitary Jones matrix:
     *
     *   J = cos(θ/2)·I - j·sin(θ/2)·(n̂·σ⃗)
     *
     * where σ⃗ = (σ₁, σ₂, σ₃) are the Pauli spin matrices:
     *
     *   σ₁ = [[0, 1], [1, 0]]   (corresponds to S1: linear 0°/90°)
     *   σ₂ = [[0, -j], [j, 0]]  (corresponds to S2: linear ±45°)
     *   σ₃ = [[1, 0], [0, -1]]  (corresponds to S3: circular)
     *
     * Therefore:
     *   n̂·σ⃗ = n₁·σ₁ + n₂·σ₂ + n₃·σ₃
     *         = [[n₃,      n₁ - j·n₂],
     *            [n₁ + j·n₂, -n₃]]
     *
     * And: J = cos(θ/2)·[[1,0],[0,1]] - j·sin(θ/2)·(
     *            [[n₃,      n₁ - j·n₂],
     *             [n₁ + j·n₂, -n₃]])
     */

    double ct = cos(rot->angle_rad / 2.0);
    double st = sin(rot->angle_rad / 2.0);

    double n1 = rot->axis_s1;
    double n2 = rot->axis_s2;
    double n3 = rot->axis_s3;

    /* J = ct*I - j*st*(n̂·σ⃗)
     *   J_11 = ct - j·st·n₃
     *   J_12 = 0 - j·st·(n₁ - j·n₂) = -j·st·n₁ - st·n₂
     *   J_21 = 0 - j·st·(n₁ + j·n₂) = -j·st·n₁ + st·n₂
     *   J_22 = ct + j·st·n₃
     */

    J_out->jxx = ct - I * st * n3;
    J_out->jxy = -st * n2 - I * st * n1;
    J_out->jyx =  st * n2 - I * st * n1;
    J_out->jyy = ct + I * st * n3;
}

/* =========================================================================
 * L3: PMD Emulation
 * ========================================================================= */

void pmd_apply(const pmd_params_t *pmd,
               double x_in[], double y_in[], size_t n,
               double x_out[], double y_out[], double dt)
{
    /**
     * First-order PMD emulation:
     *
     * The output field is a superposition of the fast and slow PSP
     * components, with the slow component delayed by DGD = Δτ:
     *
     *   E_out(t) = √γ · E_fast(t) · ê_fast + √(1-γ) · E_slow(t-Δτ) · ê_slow
     *
     * where γ is the power splitting ratio (0.5 for equal splitting).
     *
     * For simplicity, we assume equal power splitting (γ = 0.5) and
     * the PSPs expressed in the receiver's X-Y basis.
     */

    if (pmd == NULL || x_in == NULL || y_in == NULL ||
        x_out == NULL || y_out == NULL) return;

    double dgd = pmd->dgd_ps * 1e-12; /* ps to seconds */
    int delay_samples = (int)(dgd / dt + 0.5);

    if (delay_samples < 0) delay_samples = 0;
    if (delay_samples >= (int)n) delay_samples = (int)n - 1;

    /* PSPs in Jones space: fast axis ê_fast, slow axis ê_slow */
    /* ê_fast = [cos(φ/2), sin(φ/2)·exp(j·δ)]^T (arbitrary but orthogonal) */
    double phi = acos(pmd->psps_fast_s3); /* polar angle from S3 */
    double delta = atan2(pmd->psps_fast_s2, pmd->psps_fast_s1); /* azimuth */
    double cp = cos(phi / 2.0);
    double sp = sin(phi / 2.0);

    /* Fast PSP Jones vector */
    complex_double e_fast_x = cp + 0.0 * I;
    complex_double e_fast_y = sp * cexp(I * delta);

    /* Slow PSP Jones vector (orthogonal to fast) */
    complex_double e_slow_x = -sp * cexp(-I * delta);
    complex_double e_slow_y = cp + 0.0 * I;

    double gamma = 0.5; /* Equal power splitting */

    for (size_t i = 0; i < n; i++) {
        /* Input Jones vector */
        complex_double E_in_x = x_in[i] + 0.0 * I;
        complex_double E_in_y = y_in[i] + 0.0 * I;

        /* Project onto fast PSP */
        complex_double E_fast = conj(e_fast_x) * E_in_x + conj(e_fast_y) * E_in_y;

        /* Apply DGD: delay slow component */
        complex_double E_slow_delayed = 0.0 + 0.0 * I;
        if (i >= (size_t)delay_samples) {
            size_t delay_idx = i - delay_samples;
            complex_double E_slow_old_x = x_in[delay_idx] + 0.0 * I;
            complex_double E_slow_old_y = y_in[delay_idx] + 0.0 * I;
            E_slow_delayed = conj(e_slow_x) * E_slow_old_x +
                             conj(e_slow_y) * E_slow_old_y;
        }

        /* Superpose: E_out = √γ·E_fast·ê_fast + √(1-γ)·E_slow_delayed·ê_slow */
        complex_double E_out_x = sqrt(gamma) * E_fast * e_fast_x +
                                 sqrt(1.0 - gamma) * E_slow_delayed * e_slow_x;
        complex_double E_out_y = sqrt(gamma) * E_fast * e_fast_y +
                                 sqrt(1.0 - gamma) * E_slow_delayed * e_slow_y;

        x_out[i] = creal(E_out_x);
        y_out[i] = creal(E_out_y);
    }
}

/* =========================================================================
 * L4: PMD Outage Probability
 * ========================================================================= */

double pmd_outage_probability(double mean_dgd_ps, double threshold_ps)
{
    /**
     * PMD outage probability from the Maxwellian DGD distribution.
     *
     * The instantaneous DGD follows a Maxwellian distribution with
     * mean ⟨Δτ⟩:
     *
     *   f(Δτ) = (32/π²) · (Δτ²/⟨Δτ⟩³) · exp(-4Δτ²/(π⟨Δτ⟩²))
     *
     * The outage probability (DGD > threshold) is:
     *
     *   P_out = exp(-4 · Δτ_th² / (π · ⟨Δτ⟩²))
     *
     * This is derived from the complementary CDF of the Maxwell
     * distribution with scale parameter σ = ⟨Δτ⟩/√(π/2).
     *
     * Typical system requirement: P_out < 10⁻⁵ over lifetime.
     * With ⟨Δτ⟩ = 0.1·T_s (10% of symbol period), the outage
     * probability is negligible for thresholds > 0.3·T_s.
     */

    if (mean_dgd_ps <= 0.0) return 0.0;

    double arg = -4.0 * threshold_ps * threshold_ps /
                 (M_PI * mean_dgd_ps * mean_dgd_ps);

    return exp(arg);
}

/* =========================================================================
 * L5: CMA MIMO Equalizer
 * ========================================================================= */

static complex_double cma_target_modulus(int M)
{
    /**
     * CMA target modulus R:
     *
     *   R = E{|s|⁴} / E{|s|²}
     *
     * For normalized constellations with E{|s|²} = 1:
     *   - QPSK (M=4):  |s|² = 1 → R = 1
     *   - 16-QAM:       |s| ∈ {0.2, 1.0, 1.8}/normalized → R ≈ 1.32
     *   - 64-QAM:       R ≈ 1.38
     *
     * Approximate R for square QAM:
     */
    if (M <= 4) return 1.0 + 0.0 * I;

    double d = sqrt(3.0 / (2.0 * (M - 1.0)));
    int side = (int)sqrt((double)M);

    double sum_pow4 = 0.0, sum_pow2 = 0.0;
    for (int i = 0; i < side; i++) {
        for (int q = 0; q < side; q++) {
            double I_val = (2.0 * i - side + 1.0) * d;
            double Q_val = (2.0 * q - side + 1.0) * d;
            double power = I_val * I_val + Q_val * Q_val;
            sum_pow2 += power;
            sum_pow4 += power * power;
        }
    }

    return (sum_pow4 / sum_pow2) + 0.0 * I;
}

int mimo_equalizer_init(mimo_equalizer_t *eq, size_t ntaps,
                        double mu, int M)
{
    if (eq == NULL || ntaps == 0) return -1;

    eq->ntaps = ntaps;
    eq->mu = mu;
    eq->target_modulus = creal(cma_target_modulus(M));
    eq->iteration = 0;

    /* Allocate tap arrays */
    eq->hxx = (complex_double *)calloc(ntaps, sizeof(complex_double));
    eq->hxy = (complex_double *)calloc(ntaps, sizeof(complex_double));
    eq->hyx = (complex_double *)calloc(ntaps, sizeof(complex_double));
    eq->hyy = (complex_double *)calloc(ntaps, sizeof(complex_double));

    /* Allocate delay lines */
    eq->x_delay = (complex_double *)calloc(ntaps, sizeof(complex_double));
    eq->y_delay = (complex_double *)calloc(ntaps, sizeof(complex_double));

    if (!eq->hxx || !eq->hxy || !eq->hyx || !eq->hyy ||
        !eq->x_delay || !eq->y_delay) {
        mimo_equalizer_free(eq);
        return -1;
    }

    /* Center-tap initialization:
     *   hxx[center] = 1, hyy[center] = 1  (diagonal identity)
     *   hxy[center] = 0, hyx[center] = 0  (zero crosstalk)
     * This assumes the channel is approximately diagonal at startup.
     */
    size_t center = ntaps / 2;
    eq->hxx[center] = 1.0 + 0.0 * I;
    eq->hyy[center] = 1.0 + 0.0 * I;

    /* Ensure other taps are zero (calloc already did this) */

    eq->delay_write = 0;

    return 0;
}

void mimo_equalizer_free(mimo_equalizer_t *eq)
{
    if (eq == NULL) return;

    free(eq->hxx); free(eq->hxy);
    free(eq->hyx); free(eq->hyy);
    free(eq->x_delay); free(eq->y_delay);

    memset(eq, 0, sizeof(*eq));
}

void mimo_equalizer_process(mimo_equalizer_t *eq,
                            complex_double x_in, complex_double y_in,
                            complex_double *x_out, complex_double *y_out)
{
    if (eq == NULL) return;

    /**
     * CMA butterfly equalizer:
     *
     *   x_eq[k] = Σ_i (hxx[i]·x_in[k-i] + hxy[i]·y_in[k-i])
     *   y_eq[k] = Σ_i (hyx[i]·x_in[k-i] + hyy[i]·y_in[k-i])
     *
     * CMA error for each polarization:
     *   ε_x = |x_eq|² - R
     *   ε_y = |y_eq|² - R
     *
     * Tap update (stochastic gradient descent):
     *   hxx[i] ← hxx[i] - μ·ε_x·x_eq·conj(x_in[k-i])
     *   hxy[i] ← hxy[i] - μ·ε_x·x_eq·conj(y_in[k-i])
     *   hyx[i] ← hyx[i] - μ·ε_y·y_eq·conj(x_in[k-i])
     *   hyy[i] ← hyy[i] - μ·ε_y·y_eq·conj(y_in[k-i])
     */

    /* Update delay lines (circular buffer) */
    eq->x_delay[eq->delay_write] = x_in;
    eq->y_delay[eq->delay_write] = y_in;

    /* FIR filtering: x_eq */
    complex_double x_eq_val = 0.0 + 0.0 * I;
    complex_double y_eq_val = 0.0 + 0.0 * I;

    for (size_t i = 0; i < eq->ntaps; i++) {
        size_t delay_idx = (eq->delay_write + eq->ntaps - i) % eq->ntaps;
        x_eq_val += eq->hxx[i] * eq->x_delay[delay_idx] +
                    eq->hxy[i] * eq->y_delay[delay_idx];
        y_eq_val += eq->hyx[i] * eq->x_delay[delay_idx] +
                    eq->hyy[i] * eq->y_delay[delay_idx];
    }

    /* CMA error */
    double R = eq->target_modulus;
    double err_x = (creal(x_eq_val) * creal(x_eq_val) +
                    cimag(x_eq_val) * cimag(x_eq_val)) - R;
    double err_y = (creal(y_eq_val) * creal(y_eq_val) +
                    cimag(y_eq_val) * cimag(y_eq_val)) - R;

    /* Tap adaptation */
    for (size_t i = 0; i < eq->ntaps; i++) {
        size_t delay_idx = (eq->delay_write + eq->ntaps - i) % eq->ntaps;

        complex_double x_dly = conj(eq->x_delay[delay_idx]);
        complex_double y_dly = conj(eq->y_delay[delay_idx]);

        eq->hxx[i] -= eq->mu * err_x * x_eq_val * x_dly;
        eq->hxy[i] -= eq->mu * err_x * x_eq_val * y_dly;
        eq->hyx[i] -= eq->mu * err_y * y_eq_val * x_dly;
        eq->hyy[i] -= eq->mu * err_y * y_eq_val * y_dly;
    }

    /* Advance write pointer */
    eq->delay_write = (eq->delay_write + 1) % eq->ntaps;
    eq->iteration++;

    if (x_out != NULL) *x_out = x_eq_val;
    if (y_out != NULL) *y_out = y_eq_val;
}

void mimo_equalizer_process_block(mimo_equalizer_t *eq,
                                  const complex_double *x_in,
                                  const complex_double *y_in,
                                  size_t n,
                                  complex_double *x_out,
                                  complex_double *y_out)
{
    if (eq == NULL || x_in == NULL || y_in == NULL ||
        x_out == NULL || y_out == NULL) return;

    for (size_t i = 0; i < n; i++) {
        mimo_equalizer_process(eq, x_in[i], y_in[i], &x_out[i], &y_out[i]);
    }
}

double mimo_equalizer_mse(const mimo_equalizer_t *eq,
                          const complex_double *x_eq,
                          const complex_double *y_eq,
                          size_t n,
                          const complex_double *constel, int M)
{
    if (eq == NULL || x_eq == NULL || y_eq == NULL || constel == NULL)
        return -1.0;

    double sum_dist = 0.0;

    for (size_t i = 0; i < n; i++) {
        /* Find nearest constellation point for x_eq */
        double best_x = INFINITY;
        for (int m = 0; m < M; m++) {
            complex_double diff = x_eq[i] - constel[m];
            double d = creal(diff) * creal(diff) + cimag(diff) * cimag(diff);
            if (d < best_x) best_x = d;
        }

        /* Find nearest for y_eq */
        double best_y = INFINITY;
        for (int m = 0; m < M; m++) {
            complex_double diff = y_eq[i] - constel[m];
            double d = creal(diff) * creal(diff) + cimag(diff) * cimag(diff);
            if (d < best_y) best_y = d;
        }

        sum_dist += (best_x + best_y) / 2.0;
    }

    return sum_dist / (double)n;
}

/* =========================================================================
 * L6: Blind Polarization Demultiplexing
 * ========================================================================= */

int polarization_demux_blind(const complex_double *x_raw,
                             const complex_double *y_raw,
                             size_t n, int M, size_t ntaps,
                             complex_double *x_demux,
                             complex_double *y_demux,
                             int *converged)
{
    /**
     * End-to-end blind polarization demultiplexing using CMA.
     *
     * Algorithm:
     *   1. Initialize a 2×2 MIMO CMA equalizer with identity center taps
     *   2. Process all samples sequentially, updating taps via CMA
     *   3. Monitor convergence by checking if CMA error has stabilized
     *   4. Output the equalized symbols
     *
     * Convergence criterion:
     *   After processing all samples, check if the residual CMA error
     *   is below a threshold, indicating that the equalizer has converged
     *   to separate the two polarization channels.
     *
     * Note: CMA has inherent singularities — it can lock onto either
     * polarization channel in either output. This is resolved by the
     * subsequent DSP stages (frame synchronization).
     */

    if (x_raw == NULL || y_raw == NULL || x_demux == NULL || y_demux == NULL)
        return -1;

    mimo_equalizer_t eq;
    if (mimo_equalizer_init(&eq, ntaps, 1e-3, M) != 0) return -1;

    /* Process all samples */
    mimo_equalizer_process_block(&eq, x_raw, y_raw, n, x_demux, y_demux);

    /* Check convergence: look at MSE in last quarter of samples */
    size_t check_start = n > 1000 ? n - 1000 : n / 2;
    size_t check_len = n - check_start;

    /* Generate constellation for MSE calculation */
    complex_double *constellation = (complex_double *)calloc(M,
                                                sizeof(complex_double));
    if (constellation == NULL) {
        mimo_equalizer_free(&eq);
        return -1;
    }

    double d = (M <= 4) ? (1.0 / M_SQRT2) : sqrt(3.0 / (2.0 * (M - 1.0)));
    if (M == 4) {
        constellation[0] = ( 1.0 + 1.0 * I) * d * M_SQRT2;
        constellation[1] = (-1.0 + 1.0 * I) * d * M_SQRT2;
        constellation[2] = (-1.0 - 1.0 * I) * d * M_SQRT2;
        constellation[3] = ( 1.0 - 1.0 * I) * d * M_SQRT2;
    } else {
        int side = (int)sqrt((double)M);
        for (int m = 0; m < M; m++) {
            int i_idx = m % side, q_idx = m / side;
            double I_v = (2.0 * i_idx - side + 1.0) * d;
            double Q_v = (2.0 * q_idx - side + 1.0) * d;
            constellation[m] = I_v + Q_v * I;
        }
    }

    double mse = mimo_equalizer_mse(&eq, x_demux + check_start,
                                    y_demux + check_start,
                                    check_len, constellation, M);

    free(constellation);

    /* Convergence: MSE < 2× minimum distance squared
     * For d_min² ≈ 4d² (between adjacent constellation points),
     * a reasonable threshold is d_min²/2
     */
    double dmin2 = 4.0 * d * d;
    *converged = (mse < dmin2 && mse > 0.0) ? 1 : 0;

    mimo_equalizer_free(&eq);
    return 0;
}
