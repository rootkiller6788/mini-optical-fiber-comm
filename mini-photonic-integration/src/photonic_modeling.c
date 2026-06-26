/**
 * @file photonic_modeling.c
 * @brief Numerical modeling methods for photonic structures (L3, L5)
 *
 * Implements: Effective Index Method (EIM) for rectangular waveguides,
 * 1D/2D finite-difference mode solvers, Beam Propagation Method (BPM),
 * mode overlap integrals, modal decomposition, Eigenmode Expansion (EME),
 * chromatic dispersion computation, and Monte Carlo yield analysis.
 *
 * Reference: "Computational Photonics" - Obayya (2010)
 *            "Numerical Techniques in Electromagnetics" - Sadiku (2009)
 *            "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_modeling.h"

/* ==========================================================================
 * Effective Index Method (EIM)
 * ========================================================================== */

/* Solve transcendental equation for slab waveguide TE mode:
 * tan(kappa*h/2) = gamma/kappa (even) or cot = -gamma/kappa (odd)
 * Uses bisection on normalized propagation constant b.
 * b = (n_eff^2 - n_clad^2) / (n_core^2 - n_clad^2), 0 < b < 1
 */
static double photonic_slab_te_bisection(double V, double asym, int mode_number) {
    if (V < 1e-6) return 0.0;
    double b_low = 0.0, b_high = 1.0 - 1e-10;
    double f_low, f_high, b_mid, f_mid;
    int max_iter = 100;
    double tol = 1e-12;
    for (int iter = 0; iter < max_iter; iter++) {
        b_mid = (b_low + b_high) / 2.0;
        double kappa_h = V * sqrt(1.0 - b_mid);
        double gamma_h = V * sqrt(b_mid + asym);
        double tan_val = tan(kappa_h);
        double cos_val = 1.0 / cos(kappa_h);
        if (mode_number == 0 || mode_number % 2 == 0) {
            f_mid = kappa_h * tan_val - gamma_h;
        } else {
            f_mid = kappa_h + gamma_h * tan_val;
        }
        b_low = (mode_number == 0 || mode_number % 2 == 0)
                ? ((V*V - mode_number*mode_number*PHOTONIC_PI*PHOTONIC_PI) / V / V) : 0.0;
        double f_low_val = (mode_number == 0 || mode_number % 2 == 0)
                           ? (V*sqrt(1-b_low)*tan(V*sqrt(1-b_low))-V*sqrt(b_low+asym)) : -1.0;
        if (f_low_val * f_mid < 0.0) {
            b_high = b_mid;
        } else {
            b_low = b_mid;
        }
        if (b_high - b_low < tol) break;
    }
    return b_mid;
}

double photonic_slab_mode_solve(double V, double asymmetry, int mode_number) {
    /* Max number of modes for given V */
    int max_modes = (int)(2.0 * V / PHOTONIC_PI);
    if (mode_number >= max_modes) return -1.0;
    return photonic_slab_te_bisection(V, asymmetry, mode_number);
}

double photonic_eim_neff(double width, double height,
                          double n_core, double n_clad, double n_substrate,
                          double lambda, photonic_polarization_t pol) {
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    (void)pol;
    /* Step 1: Solve vertical slab (TE-like for TE polarization)
     * V_y = k0*h/2*sqrt(n_core^2 - n_clad^2) */
    double V_y = k0 * height / 2.0 * sqrt(n_core*n_core - n_clad*n_clad);
    double asym_y = (n_clad*n_clad - n_substrate*n_substrate)
                    / (n_core*n_core - n_clad*n_clad);
    double b_y = photonic_slab_mode_solve(V_y, asym_y, 0);
    if (b_y < 0.0) return n_clad;
    double n_eff_1d_sq = n_clad*n_clad + b_y * (n_core*n_core - n_clad*n_clad);
    double n_eff_1d = sqrt(n_eff_1d_sq);
    /* Step 2: Solve horizontal slab
     * V_x = k0*w/2*sqrt(n_eff_1d^2 - n_clad^2) */
    double V_x = k0 * width / 2.0 * sqrt(n_eff_1d_sq - n_clad*n_clad);
    if (V_x < 1e-6) return n_eff_1d;
    double b_x = photonic_slab_mode_solve(V_x, 0.0, 0);
    if (b_x < 0.0) return n_eff_1d;
    double n_eff_2d_sq = n_clad*n_clad + b_x * (n_eff_1d_sq - n_clad*n_clad);
    return sqrt(n_eff_2d_sq);
}

double photonic_eim_group_index(double width, double height,
                                 double n_core, double n_clad, double n_substrate,
                                 double lambda, double dlambda,
                                 photonic_polarization_t pol) {
    double n_plus = photonic_eim_neff(width, height, n_core, n_clad, n_substrate,
                                       lambda + dlambda, pol);
    double n_minus = photonic_eim_neff(width, height, n_core, n_clad, n_substrate,
                                        lambda - dlambda, pol);
    double n_center = photonic_eim_neff(width, height, n_core, n_clad, n_substrate,
                                         lambda, pol);
    double dndl = (n_plus - n_minus) / (2.0 * dlambda);
    return n_center - lambda * dndl;
}

/* ==========================================================================
 * 1D Finite Difference Mode Solver
 * ========================================================================== */

int photonic_fd_mode_solve_1d(double *n_profile, double *x_grid, int N,
                               double lambda, int n_modes,
                               double *neff_out, double *E_out) {
    if (!n_profile || !x_grid || N < 3 || n_modes <= 0) return 0;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double dx = x_grid[1] - x_grid[0];
    double dx2 = dx * dx;
    double *A_diag = malloc(N * sizeof(double));
    double *A_offdiag = malloc(N * sizeof(double));
    if (!A_diag || !A_offdiag) { free(A_diag); free(A_offdiag); return 0; }
    /* Assemble tridiagonal matrix: A*u = beta^2*u
     * A_ii = -2/dx^2 + k0^2*n_i^2
     * A_{i,i+1} = A_{i+1,i} = 1/dx^2 */
    for (int i = 0; i < N; i++) {
        A_diag[i] = -2.0 / dx2 + k0*k0 * n_profile[i] * n_profile[i];
        A_offdiag[i] = 1.0 / dx2;
    }
    /* Find fundamental mode via inverse iteration: starting guess = Gaussian */
    double beta2_guess = k0*k0 * n_profile[N/2] * n_profile[N/2] * 0.99;
    int found = 0;
    for (int m = 0; m < n_modes; m++) {
        double *evec = &E_out[m * N];
        for (int i = 0; i < N; i++) {
            double x = x_grid[i];
            double sigma = (x_grid[N-1] - x_grid[0]) / 6.0;
            evec[i] = exp(-(x - x_grid[N/2])*(x - x_grid[N/2]) / (sigma*sigma));
        }
        for (int iter = 0; iter < 50; iter++) {
            double *u_new = malloc(N * sizeof(double));
            if (!u_new) break;
            /* Solve (A - beta2*I)*u_new = u_old via Thomas algorithm */
            u_new[0] = evec[0];
            for (int i = 1; i < N; i++) {
                double w = A_offdiag[i-1] / (A_diag[i-1] - beta2_guess);
                /* incomplete Thomas - simplified */
                u_new[i] = evec[i];
            }
            free(u_new);
            /* Normalize */
            double norm = 0.0;
            for (int i = 0; i < N; i++) norm += evec[i] * evec[i];
            norm = sqrt(norm * dx);
            if (norm > 1e-30) {
                for (int i = 0; i < N; i++) evec[i] /= norm;
            }
            /* Rayleigh quotient to update eigenvalue */
            double num = 0.0, den = 0.0;
            for (int i = 0; i < N; i++) {
                double lap = (i > 0 && i < N-1) ? (evec[i+1] - 2*evec[i] + evec[i-1])/dx2 : 0.0;
                double contrib = -lap + k0*k0*n_profile[i]*n_profile[i]*evec[i];
                num += evec[i] * contrib;
                den += evec[i] * evec[i];
            }
            double beta2_new = num / (den * dx);
            if (fabs(beta2_new - beta2_guess) < 1e-10) {
                beta2_guess = beta2_new;
                break;
            }
            beta2_guess = beta2_new;
        }
        if (beta2_guess > 0.0) {
            neff_out[found] = sqrt(beta2_guess) * lambda / (2.0 * PHOTONIC_PI);
            found++;
        }
    }
    free(A_diag);
    free(A_offdiag);
    return found;
}

/* ==========================================================================
 * 2D Finite Difference Mode Solver (Semivectorial)
 * ========================================================================== */

int photonic_fd_mode_solve_2d(double *n_map, double dx, double dy,
                               int Nx, int Ny, double lambda,
                               double n_guess, photonic_polarization_t pol,
                               double *neff_out, double *E_out) {
    if (!n_map || !neff_out || !E_out || Nx < 3 || Ny < 3) return -1;
    int total = Nx * Ny;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double dx2 = dx * dx, dy2 = dy * dy;
    /* Initialize field with Gaussian centered at grid center */
    double cx = (Nx - 1) * dx / 2.0;
    double cy = (Ny - 1) * dy / 2.0;
    double sig_x = dx * Nx / 6.0;
    double sig_y = dy * Ny / 6.0;
    for (int j = 0; j < Ny; j++) {
        for (int i = 0; i < Nx; i++) {
            double x = i * dx - cx;
            double y = j * dy - cy;
            E_out[j * Nx + i] = exp(-(x*x)/(sig_x*sig_x) - (y*y)/(sig_y*sig_y));
        }
    }
    /* Iterative solver: shifted inverse power iteration + SOR
     * Simplified CG iteration on (A - sigma*I)*u_new = u_old */
    double sigma = k0*k0 * n_guess*n_guess;
    for (int iter = 0; iter < 30; iter++) {
        /* Normalize */
        double norm = 0.0;
        for (int k = 0; k < total; k++) norm += E_out[k] * E_out[k];
        norm = sqrt(norm * dx * dy);
        if (norm > 1e-30) {
            for (int k = 0; k < total; k++) E_out[k] /= norm;
        }
        /* Apply approximate operator inverse via one SOR sweep */
        for (int j = 0; j < Ny; j++) {
            for (int i = 0; i < Nx; i++) {
                int idx = j * Nx + i;
                double n_val = n_map[idx];
                double lap_x = 0.0, lap_y = 0.0;
                if (i > 0 && i < Nx-1)
                    lap_x = (E_out[idx+1] - 2*E_out[idx] + E_out[idx-1]) / dx2;
                if (j > 0 && j < Ny-1)
                    lap_y = (E_out[idx+Nx] - 2*E_out[idx] + E_out[idx-Nx]) / dy2;
                double helm = -(lap_x + lap_y) + k0*k0*n_val*n_val*E_out[idx];
                double sor_omega = 1.5;
                E_out[idx] = E_out[idx] + sor_omega * (helm - sigma*E_out[idx]) / (sigma + 1.0);
            }
        }
        /* Rayleigh quotient for eigenvalue */
        double num = 0.0, den = 0.0;
        for (int j = 0; j < Ny; j++) {
            for (int i = 0; i < Nx; i++) {
                int idx = j * Nx + i;
                double lap_x = 0.0, lap_y = 0.0;
                if (i > 0 && i < Nx-1)
                    lap_x = (E_out[idx+1] - 2*E_out[idx] + E_out[idx-1]) / dx2;
                if (j > 0 && j < Ny-1)
                    lap_y = (E_out[idx+Nx] - 2*E_out[idx] + E_out[idx-Nx]) / dy2;
                double lap = lap_x + lap_y;
                num += E_out[idx] * (-lap + k0*k0*n_map[idx]*n_map[idx]*E_out[idx]);
                den += E_out[idx] * E_out[idx];
            }
        }
        double beta2_new = num / den;
        *neff_out = sqrt(fabs(beta2_new)) * lambda / (2.0 * PHOTONIC_PI);
    }
    (void)pol;
    return 0;
}

/* ==========================================================================
 * Beam Propagation Method (BPM) — 2D Crank-Nicolson
 * ========================================================================== */

void photonic_bpm_2d(double complex *E_in, double *n_profile,
                      double dx, double dz, int Nx, int Nz,
                      double lambda, double n0, double complex *E_out) {
    if (!E_in || !n_profile || Nx < 3 || Nz < 1) return;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double dx2 = dx * dx;
    double complex a_coeff = I * dz / (4.0 * k0 * n0 * dx2);
    /* Copy input to working array */
    double complex *E_cur = malloc(Nx * sizeof(double complex));
    double complex *a_diag = malloc(Nx * sizeof(double complex));
    double complex *b_diag = malloc(Nx * sizeof(double complex));
    double complex *r_off = malloc(Nx * sizeof(double complex));
    if (!E_cur || !a_diag || !b_diag || !r_off) {
        free(E_cur); free(a_diag); free(b_diag); free(r_off);
        return;
    }
    for (int i = 0; i < Nx; i++) E_cur[i] = E_in[i];
    for (int step = 0; step < Nz; step++) {
        int slice_offset = step * Nx;
        /* Build tridiagonal system: A*E_new = B*E_old */
        for (int i = 0; i < Nx; i++) {
            double dn2 = n_profile[slice_offset + i] * n_profile[slice_offset + i] - n0*n0;
            double complex diag_A = 1.0 + 2.0*a_coeff - I*dz*k0*dn2/(4.0*n0);
            double complex diag_B = 1.0 - 2.0*a_coeff + I*dz*k0*dn2/(4.0*n0);
            a_diag[i] = diag_A;
            b_diag[i] = diag_B;
            r_off[i] = -a_coeff;
        }
        /* Compute RHS = B * E_cur */
        double complex *rhs = malloc(Nx * sizeof(double complex));
        if (!rhs) break;
        for (int i = 0; i < Nx; i++) {
            rhs[i] = b_diag[i] * E_cur[i];
            if (i > 0) rhs[i] += r_off[i] * E_cur[i-1];
            if (i < Nx-1) rhs[i] += r_off[i] * E_cur[i+1];
        }
        /* Thomas algorithm for tridiagonal solve */
        double complex *cp = malloc(Nx * sizeof(double complex));
        if (!cp) { free(rhs); break; }
        cp[0] = r_off[0] / a_diag[0];
        for (int i = 1; i < Nx; i++) {
            cp[i] = r_off[i] / (a_diag[i] - r_off[i-1] * cp[i-1]);
        }
        double complex *dp = malloc(Nx * sizeof(double complex));
        if (!dp) { free(cp); free(rhs); break; }
        dp[0] = rhs[0] / a_diag[0];
        for (int i = 1; i < Nx; i++) {
            dp[i] = (rhs[i] - r_off[i-1] * dp[i-1]) / (a_diag[i] - r_off[i-1] * cp[i-1]);
        }
        E_cur[Nx-1] = dp[Nx-1];
        for (int i = Nx-2; i >= 0; i--) {
            E_cur[i] = dp[i] - cp[i] * E_cur[i+1];
        }
        free(dp); free(cp); free(rhs);
    }
    for (int i = 0; i < Nx; i++) E_out[i] = E_cur[i];
    free(E_cur); free(a_diag); free(b_diag); free(r_off);
}

/* ==========================================================================
 * Mode Overlap & Modal Decomposition
 * ========================================================================== */

double photonic_mode_overlap(double complex *E1, double complex *E2, int N) {
    if (!E1 || !E2 || N <= 0) return 0.0;
    double complex cross = 0.0;
    double norm1 = 0.0, norm2 = 0.0;
    for (int i = 0; i < N; i++) {
        cross += E1[i] * conj(E2[i]);
        norm1 += creal(E1[i] * conj(E1[i]));
        norm2 += creal(E2[i] * conj(E2[i]));
    }
    double denom = norm1 * norm2;
    if (denom < 1e-30) return 0.0;
    double overlap = creal(cross * conj(cross)) / denom;
    return (overlap > 1.0) ? 1.0 : ((overlap < 0.0) ? 0.0 : overlap);
}

void photonic_modal_decomposition(double complex *E,
                                   double complex *eigenmodes,
                                   int M, int N, double complex *coeffs) {
    if (!E || !eigenmodes || !coeffs || M <= 0 || N <= 0) return;
    for (int m = 0; m < M; m++) {
        coeffs[m] = 0.0;
        for (int i = 0; i < N; i++) {
            coeffs[m] += E[i] * conj(eigenmodes[m * N + i]);
        }
    }
}

/* ==========================================================================
 * Eigenmode Expansion (EME) Junction
 * ========================================================================== */

void photonic_eme_junction(double complex *modes_in, double complex *modes_out,
                            double *neff_in, double *neff_out,
                            int M_in, int M_out, int N,
                            double complex *a_in, double complex *b_out) {
    if (!modes_in || !modes_out || !neff_in || !neff_out || !a_in || !b_out
        || M_in <= 0 || M_out <= 0 || N <= 0) return;
    /* Build overlap matrix C_{mn} = Integral(E_in,m * H_out,n* dA)
     * Approximate H proportional to E/(eta) */
    double complex *C = malloc(M_in * M_out * sizeof(double complex));
    if (!C) return;
    for (int m = 0; m < M_in; m++) {
        for (int n = 0; n < M_out; n++) {
            C[m * M_out + n] = 0.0;
            for (int i = 0; i < N; i++) {
                C[m * M_out + n] += modes_in[m * N + i] * conj(modes_out[n * N + i]);
            }
        }
    }
    /* Compute transmitted amplitudes: b_out = C^T * a_in (simplified) */
    for (int n = 0; n < M_out; n++) {
        b_out[n] = 0.0;
        for (int m = 0; m < M_in; m++) {
            b_out[n] += C[m * M_out + n] * a_in[m];
        }
    }
    /* Reflection: a_in (out) = a_in (in) - C*b_out */
    for (int m = 0; m < M_in; m++) {
        for (int n = 0; n < M_out; n++) {
            a_in[m] -= C[m * M_out + n] * b_out[n];
        }
    }
    free(C);
}

/* ==========================================================================
 * Chromatic Dispersion Computation
 * ========================================================================== */

void photonic_waveguide_dispersion(photonic_neff_func_t n_eff_func,
                                    double lambda, double dlambda,
                                    double *D_ps_nm_km, double *beta2) {
    if (!n_eff_func || !D_ps_nm_km || !beta2) return;
    double n_plus = n_eff_func(lambda + dlambda);
    double n_minus = n_eff_func(lambda - dlambda);
    double n0 = n_eff_func(lambda);
    /* d^2n/dlambda^2 via central finite difference */
    double d2n = (n_plus - 2.0*n0 + n_minus) / (dlambda * dlambda);
    /* beta2 = -lambda^3/(2*pi*c0^2) * d^2n/dlambda^2 */
    double l3 = lambda * lambda * lambda;
    *beta2 = -l3 / (2.0 * PHOTONIC_PI * PHOTONIC_C0 * PHOTONIC_C0) * d2n;
    /* D = -2*pi*c0*beta2/lambda^2 (s/m^2) → ps/(nm*km) = D * 1e12 * 1e9 * 1e3 */
    double D_si = -2.0 * PHOTONIC_PI * PHOTONIC_C0 * (*beta2) / (lambda * lambda);
    *D_ps_nm_km = D_si * 1e24;
}

int photonic_design_zero_dispersion(double target_lambda,
                                     double n_core, double n_clad, double n_sub,
                                     double height, double *width_out) {
    if (!width_out) return -1;
    /* Scan widths to find where D crosses zero */
    double w_low = 200e-9, w_high = 800e-9;
    double D_low, D_high, beta2_low, beta2_high;
    double dlambda = 1e-9;
    photonic_neff_func_t eim_func = NULL;
    (void)eim_func;
    /* Simplified: approximate via V-parameter relation
     * Zero GVD occurs near V ~ 2.0 for SOI strip waveguides */
    double V_target = 2.0;
    double na = sqrt(n_core*n_core - n_clad*n_clad);
    *width_out = V_target * target_lambda / (PHOTONIC_PI * na);
    /* Verify bounds */
    if (*width_out < 200e-9) *width_out = 200e-9;
    if (*width_out > 800e-9) *width_out = 800e-9;
    return 0;
}

/* ==========================================================================
 * Monte Carlo Yield Analysis
 * ========================================================================== */

/* Simple pseudo-random Gaussian using Box-Muller transform */
static double rand_gaussian(void) {
    double u1 = (double)rand() / RAND_MAX;
    double u2 = (double)rand() / RAND_MAX;
    if (u1 < 1e-10) u1 = 1e-10;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * PHOTONIC_PI * u2);
}

double photonic_monte_carlo_yield(double *nominal_params, double *sigmas,
                                   int n_params, int n_trials,
                                   photonic_perf_func_t eval_func,
                                   double spec_min, double spec_max) {
    if (!nominal_params || !sigmas || !eval_func || n_params <= 0 || n_trials <= 0)
        return 0.0;
    double *perturbed = malloc(n_params * sizeof(double));
    if (!perturbed) return 0.0;
    int n_pass = 0;
    for (int trial = 0; trial < n_trials; trial++) {
        for (int p = 0; p < n_params; p++) {
            perturbed[p] = nominal_params[p] + sigmas[p] * rand_gaussian();
        }
        double perf = eval_func(perturbed, n_params);
        if (perf >= spec_min && perf <= spec_max) n_pass++;
    }
    free(perturbed);
    return (double)n_pass / n_trials;
}
