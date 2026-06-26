/**
 * @file photonic_transfer.c
 * @brief Transfer Matrix Method (TMM) and S-parameter implementations (L3, L4)
 *
 * Implements: 2x2 S-matrix cascade (Redheffer star product),
 * thin-film transfer matrix, Fresnel coefficients, Bragg grating
 * spectral response via TMM, Kramers-Kronig relations,
 * and N-port S-matrix operations.
 *
 * Reference: "Thin-Film Optical Filters" - Macleod (2010)
 *            "Photonics" - Yariv & Yeh (2007)
 *            "Fiber Bragg Gratings" - Kashyap (2010)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_transfer.h"

/* ==========================================================================
 * 2x2 S-Matrix Operations
 * ========================================================================== */

photonic_smatrix_2x2_t photonic_smatrix_identity(void) {
    photonic_smatrix_2x2_t S;
    S.S11 = 0.0 + 0.0*I;
    S.S12 = 1.0 + 0.0*I;
    S.S21 = 1.0 + 0.0*I;
    S.S22 = 0.0 + 0.0*I;
    return S;
}

photonic_smatrix_2x2_t photonic_smatrix_waveguide(double neff, double L, double lambda) {
    photonic_smatrix_2x2_t S = photonic_smatrix_identity();
    double beta = photonic_beta_from_neff(neff, lambda);
    double complex phase = cexp(I * beta * L);
    S.S21 = phase;
    S.S12 = phase;
    return S;
}

photonic_smatrix_2x2_t photonic_smatrix_lossy_waveguide(
    double neff, double alpha, double L, double lambda) {
    photonic_smatrix_2x2_t S;
    double beta = photonic_beta_from_neff(neff, lambda);
    double complex propagation = cexp(I * beta * L - alpha * L / 2.0);
    S.S11 = 0.0 + 0.0*I;
    S.S12 = propagation;
    S.S21 = propagation;
    S.S22 = 0.0 + 0.0*I;
    return S;
}

photonic_smatrix_2x2_t photonic_smatrix_partial_reflector(
    double complex r, double complex t, double phase_offset) {
    photonic_smatrix_2x2_t S;
    double complex phase = cexp(I * phase_offset);
    S.S11 = r;
    S.S12 = t;
    S.S21 = t;
    S.S22 = r * phase;
    return S;
}

photonic_smatrix_2x2_t photonic_smatrix_cascade(
    photonic_smatrix_2x2_t SA, photonic_smatrix_2x2_t SB) {
    photonic_smatrix_2x2_t S;
    /* Redheffer star product: S_AB = SA (*) SB */
    double complex denom = 1.0 - SA.S22 * SB.S11;
    if (cabs(denom) < 1e-30) {
        /* Fabry-Perot resonance condition; use limit */
        S.S11 = 1.0 + 0.0*I;
        S.S12 = 0.0 + 0.0*I;
        S.S21 = 0.0 + 0.0*I;
        S.S22 = 1.0 + 0.0*I;
        return S;
    }
    S.S11 = SA.S11 + SA.S12 * SB.S11 * SA.S21 / denom;
    S.S21 = SB.S21 * SA.S21 / denom;
    S.S12 = SA.S12 * SB.S12 / denom;
    S.S22 = SB.S22 + SB.S21 * SA.S22 * SB.S12 / denom;
    return S;
}

void photonic_smatrix_power_coefficients(photonic_smatrix_2x2_t S,
                                          double *T, double *R) {
    *T = creal(S.S21 * conj(S.S21));
    *R = creal(S.S11 * conj(S.S11));
}

/* ==========================================================================
 * 2x2 Transfer Matrix (Thin Film)
 * ========================================================================== */

photonic_tmatrix_2x2_t photonic_tmatrix_thin_film(
    double n, double d, double lambda, double theta, photonic_polarization_t pol) {
    photonic_tmatrix_2x2_t M;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double cos_theta = cos(theta);
    /* Phase thickness */
    double delta = k0 * n * d * cos_theta;
    /* Admittance: eta_TE = n*cos_theta, eta_TM = n/cos_theta */
    double eta;
    if (pol == PHOTONIC_POL_TE) {
        eta = n * cos_theta;
    } else {
        eta = n / cos_theta;
    }
    double complex i_over_eta = I / eta;
    double complex i_eta = I * eta;
    M.m11 = cos(delta) + 0.0*I;
    M.m12 = i_over_eta * sin(delta);
    M.m21 = i_eta * sin(delta);
    M.m22 = cos(delta) + 0.0*I;
    return M;
}

photonic_tmatrix_2x2_t photonic_tmatrix_multiply(
    photonic_tmatrix_2x2_t MA, photonic_tmatrix_2x2_t MB) {
    photonic_tmatrix_2x2_t M;
    M.m11 = MA.m11 * MB.m11 + MA.m12 * MB.m21;
    M.m12 = MA.m11 * MB.m12 + MA.m12 * MB.m22;
    M.m21 = MA.m21 * MB.m11 + MA.m22 * MB.m21;
    M.m22 = MA.m21 * MB.m12 + MA.m22 * MB.m22;
    return M;
}

/* Admittance helper */
static double photonic_admittance(double n, double theta, photonic_polarization_t pol) {
    if (pol == PHOTONIC_POL_TE) return n * cos(theta);
    return n / cos(theta);
}

void photonic_tmatrix_rt(photonic_tmatrix_2x2_t M,
                          double n_in, double n_out,
                          double theta_in, photonic_polarization_t pol,
                          double *R, double *T) {
    double eta_in = photonic_admittance(n_in, theta_in, pol);
    double theta_out = asin(n_in * sin(theta_in) / n_out);
    double eta_out = photonic_admittance(n_out, theta_out, pol);
    /* r = (eta_in*(m11+m12*eta_out) - (m21+m22*eta_out)) /
     *     (eta_in*(m11+m12*eta_out) + (m21+m22*eta_out)) */
    double complex num = eta_in * (M.m11 + M.m12 * eta_out) - (M.m21 + M.m22 * eta_out);
    double complex denom = eta_in * (M.m11 + M.m12 * eta_out) + (M.m21 + M.m22 * eta_out);
    *R = creal(num * conj(num)) / creal(denom * conj(denom));
    /* T = 4*eta_in*eta_out / |denom|^2 */
    *T = 4.0 * eta_in * eta_out / creal(denom * conj(denom));
}

void photonic_tmatrix_phase(photonic_tmatrix_2x2_t M,
                             double n_in, double n_out,
                             double theta_in, photonic_polarization_t pol,
                             double *phi_r, double *phi_t) {
    double eta_in = photonic_admittance(n_in, theta_in, pol);
    double theta_out = asin(n_in * sin(theta_in) / n_out);
    double eta_out = photonic_admittance(n_out, theta_out, pol);
    double complex num = eta_in * (M.m11 + M.m12 * eta_out) - (M.m21 + M.m22 * eta_out);
    double complex denom = eta_in * (M.m11 + M.m12 * eta_out) + (M.m21 + M.m22 * eta_out);
    *phi_r = atan2(cimag(num), creal(num));
    double complex t_num = 2.0 * eta_in;
    *phi_t = atan2(cimag(t_num / denom), creal(t_num / denom));
}

void photonic_tmatrix_spectrum(photonic_tmatrix_2x2_t *layers, int n_layers,
                                double n_in, double n_out,
                                double theta_in, photonic_polarization_t pol,
                                double lambda_start, double lambda_end, int n_points,
                                double *lambda_out, double *R, double *T) {
    for (int i = 0; i < n_points; i++) {
        lambda_out[i] = lambda_start + (lambda_end - lambda_start) * i / (n_points - 1);
        /* We'd recompute layers for each lambda; here we use static layers */
        photonic_tmatrix_2x2_t M_total = layers[0];
        for (int j = 1; j < n_layers; j++) {
            M_total = photonic_tmatrix_multiply(M_total, layers[j]);
        }
        photonic_tmatrix_rt(M_total, n_in, n_out, theta_in, pol, &R[i], &T[i]);
    }
}

/* ==========================================================================
 * Fresnel Coefficients
 * ========================================================================== */

void photonic_fresnel_coefficients(double n1, double n2, double theta_i,
                                    photonic_polarization_t pol,
                                    double complex *r, double complex *t) {
    double sin_t = n1 * sin(theta_i) / n2;
    if (sin_t > 1.0) {
        /* Total internal reflection */
        if (pol == PHOTONIC_POL_TE) {
            double cos_i = cos(theta_i);
            double gamma = sqrt(sin_t*sin_t - 1.0);
            *r = (n1*cos_i - I*n2*gamma) / (n1*cos_i + I*n2*gamma);
            *t = (2.0*n1*cos_i) / (n1*cos_i + I*n2*gamma);
        } else {
            double cos_i = cos(theta_i);
            double gamma = sqrt(sin_t*sin_t - 1.0);
            *r = (n2*cos_i - I*n1*gamma) / (n2*cos_i + I*n1*gamma);
            *t = (2.0*n1*cos_i) / (n2*cos_i + I*n1*gamma);
        }
        return;
    }
    double cos_t = sqrt(1.0 - sin_t * sin_t);
    double cos_i = cos(theta_i);
    if (pol == PHOTONIC_POL_TE) {
        *r = (n1*cos_i - n2*cos_t) / (n1*cos_i + n2*cos_t);
        *t = (2.0*n1*cos_i) / (n1*cos_i + n2*cos_t);
    } else {
        *r = (n2*cos_i - n1*cos_t) / (n2*cos_i + n1*cos_t);
        *t = (2.0*n1*cos_i) / (n2*cos_i + n1*cos_t);
    }
}

/* ==========================================================================
 * Bragg Grating TMM
 * ========================================================================== */

photonic_bragg_grating_t photonic_bragg_grating_design(
    double lambda_B, double n_eff, double kappa_target, double L) {
    photonic_bragg_grating_t grating;
    memset(&grating, 0, sizeof(grating));
    grating.bragg_wavelength_nm = lambda_B * 1e9;
    grating.n_eff = n_eff;
    grating.n_g = n_eff * 1.1;
    grating.kappa_per_cm = kappa_target * 0.01;
    grating.length_um = L * 1e6;
    grating.period_nm = lambda_B * 1e9 / (2.0 * n_eff);
    grating.n_periods = (int)(L / (grating.period_nm * 1e-9));
    grating.order = 1;
    grating.index_modulation = lambda_B * kappa_target / PHOTONIC_PI;
    return grating;
}

void photonic_bragg_grating_response(photonic_bragg_grating_t *grating,
                                      double lambda,
                                      double *R, double *T,
                                      double *phi_r, double *group_delay) {
    double L = grating->length_um * 1e-6;
    double period = grating->period_nm * 1e-9;
    double kappa = grating->kappa_per_cm * 100.0;
    double n_eff = grating->n_eff;
    double beta = photonic_beta_from_neff(n_eff, lambda);
    double beta_B = PHOTONIC_PI / period;
    double delta = beta - beta_B;
    double S_sq = kappa*kappa - delta*delta;
    double complex r_num, r_den;

    if (S_sq > 0.0) {
        double S = sqrt(S_sq);
        r_num = -I * kappa * sinh(S * L);
        r_den = delta * sinh(S * L) + I * S * cosh(S * L);
    } else if (S_sq < 0.0) {
        double S = sqrt(-S_sq);
        r_num = -I * kappa * sin(S * L);
        r_den = delta * sin(S * L) + I * S * cos(S * L);
    } else {
        r_num = -I * kappa * L;
        r_den = 1.0 + I * delta * L;
    }
    double complex r = r_num / r_den;
    *R = creal(r * conj(r));
    *R = (*R > 1.0) ? 1.0 : (*R < 0.0) ? 0.0 : *R;
    *T = 1.0 - *R;
    *phi_r = atan2(cimag(r), creal(r));

    /* Group delay: tau_g = n_g*L/c0 for uniform grating at Bragg (approximation)
     * The full analytic expression: tau_g = d(phi_r)/domega
     * For a uniform grating, tau_g ~ n_g*L/c0 * tanh(kappa*L)/(kappa*L) */
    *group_delay = grating->n_g * L / PHOTONIC_C0;
    if (kappa * L > 1e-6) {
        *group_delay *= tanh(kappa * L) / (kappa * L);
    }
}

void photonic_bragg_grating_apodized_response(
    photonic_bragg_grating_t *grating, double lambda,
    double apodization_sigma, double *R, double *T) {
    /* Simplified Gaussian apodization: effective kappa reduced */
    double kappa_eff = grating->kappa_per_cm * 100.0 * exp(-apodization_sigma * apodization_sigma);
    double n_periods = grating->n_periods;
    double L = n_periods * grating->period_nm * 1e-9;
    double delta = photonic_beta_from_neff(grating->n_eff, lambda)
                   - PHOTONIC_PI / (grating->period_nm * 1e-9);
    double S_sq = kappa_eff*kappa_eff - delta*delta;
    double complex r;
    if (S_sq > 0.0) {
        double S = sqrt(S_sq);
        r = -I*kappa_eff*sinh(S*L) / (delta*sinh(S*L)+I*S*cosh(S*L));
    } else if (S_sq < 0.0) {
        double S = sqrt(-S_sq);
        r = -I*kappa_eff*sin(S*L) / (delta*sin(S*L)+I*S*cos(S*L));
    } else {
        r = -I*kappa_eff*L/(1.0+I*delta*L);
    }
    *R = creal(r*conj(r));
    *R = (*R > 1.0) ? 1.0 : *R;
    *T = 1.0 - *R;
}

/* ==========================================================================
 * Kramers-Kronig Relations
 * ========================================================================== */

double photonic_kramers_kronig_n(double omega, double *omega_grid,
                                  double *kappa_grid, int n_points) {
    double n_contrib = 0.0;
    for (int i = 0; i < n_points - 1; i++) {
        double w_mid = 0.5 * (omega_grid[i] + omega_grid[i+1]);
        double dw = omega_grid[i+1] - omega_grid[i];
        if (fabs(w_mid - omega) < 1e-10) continue;
        double k_mid = 0.5 * (kappa_grid[i] + kappa_grid[i+1]);
        /* Cauchy principal value integral via trapezoidal rule */
        n_contrib += w_mid * k_mid / (w_mid*w_mid - omega*omega) * dw;
    }
    return 1.0 + (2.0 / PHOTONIC_PI) * n_contrib;
}

double photonic_kramers_kronig_validate(double *omega_grid, double *n_grid,
                                         double *kappa_grid, int n_points) {
    double rms_error = 0.0;
    int count = 0;
    for (int i = 0; i < n_points; i++) {
        double n_kk = photonic_kramers_kronig_n(omega_grid[i], omega_grid, kappa_grid, n_points);
        double diff = n_grid[i] - n_kk;
        rms_error += diff * diff;
        count++;
    }
    return sqrt(rms_error / count);
}

/* ==========================================================================
 * N-port S-Matrix
 * ========================================================================== */

photonic_smatrix_n_t *photonic_smatrix_n_alloc(int n_ports) {
    photonic_smatrix_n_t *S = malloc(sizeof(photonic_smatrix_n_t));
    if (!S) return NULL;
    S->n_ports = n_ports;
    S->data = calloc(n_ports * n_ports, sizeof(double complex));
    if (!S->data) { free(S); return NULL; }
    return S;
}

void photonic_smatrix_n_free(photonic_smatrix_n_t *S) {
    if (!S) return;
    free(S->data);
    free(S);
}

void photonic_smatrix_n_set(photonic_smatrix_n_t *S, int i, int j, double complex val) {
    if (!S || i < 0 || i >= S->n_ports || j < 0 || j >= S->n_ports) return;
    S->data[i * S->n_ports + j] = val;
}

double complex photonic_smatrix_n_get(photonic_smatrix_n_t *S, int i, int j) {
    if (!S || i < 0 || i >= S->n_ports || j < 0 || j >= S->n_ports) return 0.0;
    return S->data[i * S->n_ports + j];
}

double photonic_smatrix_n_unitarity_check(photonic_smatrix_n_t *S) {
    if (!S) return INFINITY;
    int N = S->n_ports;
    double max_dev = 0.0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            double complex sum = (i == j) ? -1.0 : 0.0;
            for (int k = 0; k < N; k++) {
                sum += S->data[i*N + k] * conj(S->data[j*N + k]);
            }
            double dev = cabs(sum);
            if (dev > max_dev) max_dev = dev;
        }
    }
    return max_dev;
}

int photonic_smatrix_n_is_reciprocal(photonic_smatrix_n_t *S) {
    if (!S) return 0;
    int N = S->n_ports;
    for (int i = 0; i < N; i++) {
        for (int j = i+1; j < N; j++) {
            if (cabs(S->data[i*N + j] - S->data[j*N + i]) > 1e-12) return 0;
        }
    }
    return 1;
}

void photonic_smatrix_n_apply(photonic_smatrix_n_t *S,
                               double complex *a_in, double complex *b_out) {
    if (!S || !a_in || !b_out) return;
    int N = S->n_ports;
    for (int i = 0; i < N; i++) {
        b_out[i] = 0.0;
        for (int j = 0; j < N; j++) {
            b_out[i] += S->data[i*N + j] * a_in[j];
        }
    }
}

photonic_smatrix_n_t *photonic_smatrix_n_ideal_splitter(int n_ports) {
    photonic_smatrix_n_t *S = photonic_smatrix_n_alloc(n_ports);
    if (!S) return NULL;
    double complex coeff = 1.0 / sqrt((double)n_ports);
    for (int i = 0; i < n_ports; i++) {
        for (int j = 0; j < n_ports; j++) {
            /* Uniform star coupler: all elements equal magnitude */
            double phase = 2.0 * PHOTONIC_PI * (i*j) / n_ports;
            S->data[i*n_ports + j] = coeff * cexp(I * phase);
        }
    }
    return S;
}

void photonic_smatrix_n_cascade_2port(photonic_smatrix_n_t *S_net,
                                       int port_i, int port_j,
                                       photonic_smatrix_2x2_t S2) {
    if (!S_net || port_i < 0 || port_i >= S_net->n_ports
        || port_j < 0 || port_j >= S_net->n_ports) return;
    /* Simplified 2-port embedding: replace diagonal block with cascaded 2-port */
    double complex Sii = photonic_smatrix_n_get(S_net, port_i, port_i);
    double complex Sjj = photonic_smatrix_n_get(S_net, port_j, port_j);
    double complex denom = 1.0 - Sii * S2.S11;
    if (cabs(denom) < 1e-30) return;
    /* Update the 2x2 sub-block of the N-port matrix */
    photonic_smatrix_n_set(S_net, port_i, port_i,
        S2.S11 + S2.S12 * Sii * S2.S21 / denom);
    photonic_smatrix_n_set(S_net, port_j, port_j,
        S2.S22 + S2.S21 * Sjj * S2.S12 / denom);
    photonic_smatrix_n_set(S_net, port_i, port_j, S2.S12 / sqrt(denom));
    photonic_smatrix_n_set(S_net, port_j, port_i, S2.S21 / sqrt(denom));
}
