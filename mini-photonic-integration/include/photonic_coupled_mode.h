/**
 * @file photonic_coupled_mode.h
 * @brief Coupled Mode Theory for photonic integration (L3, L4, L5)
 *
 * Coupled Mode Theory (CMT) describes energy exchange between optical modes
 * in perturbed waveguides. Foundational for directional couplers,
 * Bragg gratings, ring resonators, and mode converters.
 *
 * Reference: "Waves and Fields in Optoelectronics" - Haus (1984)
 *            "Photonics" - Yariv & Yeh (2007), Chapters 12-13
 *
 * Course Alignment: MIT 6.630, Stanford EE247, Berkeley EE117, Caltech
 */

#ifndef PHOTONIC_COUPLED_MODE_H
#define PHOTONIC_COUPLED_MODE_H

#include <stdint.h>
#include <math.h>
#include <complex.h>
#include "photonic_defs.h"

/* ==========================================================================
 * L4: Coupled Mode Equations (CME) — Fundamental Law
 * ========================================================================== */

/**
 * @brief State of a two-waveguide coupled mode system.
 * Coupled mode equations:
 *   dA1/dz = +i*kappa_12*A2*exp(-i*Delta_beta*z)
 *   dA2/dz = +i*kappa_21*A1*exp(+i*Delta_beta*z)
 *
 * For lossless, phase-matched (Delta_beta=0), kappa_12=kappa_21=kappa:
 *   A1(z) = A1(0)*cos(kappa*z) + i*A2(0)*sin(kappa*z)
 *   A2(z) = i*A1(0)*sin(kappa*z) + A2(0)*cos(kappa*z)
 *
 * Complete transfer after L_c = pi/(2*kappa) (coupling length).
 */
typedef struct {
    double complex A1, A2;
} photonic_cmt_state_t;

/**
 * @brief Propagate coupled mode equations over distance dz.
 * Analytic solution - no numerical integration needed. O(1) complexity.
 */
void photonic_cmt_propagate(photonic_cmt_state_t *state,
                             double kappa, double delta_beta, double dz);

/** Propagate over full length L, returns final state */
photonic_cmt_state_t photonic_cmt_propagate_total(
    double complex A1_0, double complex A2_0,
    double kappa, double delta_beta, double L);

/* ==========================================================================
 * L4: Coupling Coefficient Calculation (Overlap Integral)
 * ========================================================================== */

/**
 * @brief Calculate coupling coefficient between two identical parallel
 * waveguides using Gaussian mode overlap integral.
 *
 * kappa = (omega*eps0/4)*Integral[(n_core^2 - n_clad^2)*E1·E2 dA]
 *
 * Gaussian approximation for weakly coupled identical waveguides:
 *   kappa = (2*Delta_n^2/beta) * exp(-gap/d)
 *   d = lambda/(2*pi*sqrt(n_eff^2 - n_clad^2)) = decay length in cladding
 *
 * @param gap      Edge-to-edge gap (m)
 * @param n_core   Core index
 * @param n_clad   Clad index
 * @param n_eff    Effective index of isolated mode
 * @param wg_width Waveguide width (m)
 * @param lambda   Free-space wavelength (m)
 * @return         Coupling coefficient kappa (1/m)
 */
double photonic_cmt_coupling_coefficient(double gap, double n_core, double n_clad,
                                          double n_eff, double wg_width, double lambda);

/**
 * @brief Coupling coefficient from supermode effective indices.
 * kappa = pi*(n_even - n_odd)/lambda  (exact relation, no approximation)
 */
double photonic_cmt_kappa_from_supermodes(double n_even, double n_odd, double lambda);

/* ==========================================================================
 * L5: N-Waveguide Coupled Mode Arrays
 * ========================================================================== */

/**
 * @brief N-waveguide CMT array for waveguide arrays and OPA beam steering.
 *
 * dA_i/dz = i*beta_i*A_i + i*Sum_{j!=i} kappa_{ij}*A_j
 *
 * Analytic eigenvalues for N identical, nearest-neighbor:
 *   lambda_m = beta + 2*kappa*cos(m*pi/(N+1)), m=1..N
 *
 * Eigenvectors (discrete sine transform):
 *   v_m[n] = sin(n*m*pi/(N+1)), n=1..N
 *
 * Optical analogy: discrete diffraction / photonic Bloch oscillations.
 */
typedef struct {
    int n_waveguides;
    double *beta;
    double *kappa;
    double complex *amplitudes;
} photonic_cmt_array_t;

photonic_cmt_array_t *photonic_cmt_array_alloc(int n_wgs, double beta0, double kappa0);
void photonic_cmt_array_free(photonic_cmt_array_t *arr);
void photonic_cmt_array_propagate(photonic_cmt_array_t *arr, double dz);

/**
 * @brief Discrete diffraction pattern after length L.
 * P_n(L) = |J_{n-n0}(2*kappa*L)|^2  (Bessel function solution)
 *
 * This is the discrete version of the Talbot effect.
 * Used to understand light spreading in waveguide arrays for
 * optical phased arrays (OPA) in LiDAR applications.
 */
void photonic_cmt_array_diffraction(photonic_cmt_array_t *arr, double L, double *power);

/* ==========================================================================
 * L3: Supermode Analysis
 * ========================================================================== */

/**
 * @brief Compute supermodes of two-waveguide coupler.
 *
 * Even (symmetric) and odd (antisymmetric) supermodes.
 * Beat length: L_beat = lambda/(n_even - n_odd) = pi/kappa = 2*L_c
 *
 * @param wg     Isolated waveguide parameters
 * @param gap    Waveguide gap (m)
 * @param lambda Wavelength (m)
 * @param n_even Output: even supermode index
 * @param n_odd  Output: odd supermode index
 * @param kappa  Output: coupling coefficient from supermode splitting
 */
void photonic_cmt_supermode_analysis(photonic_waveguide_t *wg, double gap,
                                      double lambda,
                                      double *n_even, double *n_odd,
                                      double *kappa);

/* ==========================================================================
 * L5: PT-Symmetric Coupled Mode Theory (Gain/Loss)
 * ========================================================================== */

/**
 * @brief Propagate CME with loss/gain (non-Hermitian photonics).
 *
 * dA1/dz = (i*beta_1 - alpha_1/2)*A1 + i*kappa*A2
 * dA2/dz = (i*beta_2 - alpha_2/2)*A2 + i*kappa*A1
 *
 * PT-symmetry: alpha_1 = +g, alpha_2 = -g (balanced gain/loss).
 * PT phase transition at g = kappa (eigenvalues become complex).
 * Below threshold: oscillatory power exchange (like Hermitian case).
 * Above threshold: exponential growth in one waveguide.
 *
 * @param state     Current amplitudes (updated in place)
 * @param kappa     Coupling coefficient (1/m)
 * @param alpha1    Loss/gain WG1 (1/m, + = loss, - = gain)
 * @param alpha2    Loss/gain WG2 (1/m)
 * @param delta_beta Phase mismatch (1/m)
 * @param dz        Step distance (m)
 *
 * Complexity: O(1) — analytic step
 */
void photonic_cmt_propagate_lossy(photonic_cmt_state_t *state,
                                   double kappa, double alpha1, double alpha2,
                                   double delta_beta, double dz);

/* ==========================================================================
 * L5: Contra-Directional Coupling (Bragg Gratings / DFB)
 * ========================================================================== */

/**
 * @brief Coupled mode equations for contra-directional coupling.
 *
 * Forward (+) and backward (-) waves in a periodic structure:
 *   dA+/dz = +i*kappa*exp(-i*2*Delta_beta*z)*A-
 *   dA-/dz = -i*kappa*exp(+i*2*Delta_beta*z)*A+
 *
 * Delta_beta = beta - pi/Lambda  (detuning from Bragg condition)
 *
 * Uniform grating reflectivity:
 *   R = |kappa*sinh(S*L) / (Delta_beta*sinh(S*L) + i*S*cosh(S*L))|^2
 *   S = sqrt(kappa^2 - Delta_beta^2)
 *
 * Peak reflectivity (Delta_beta=0): R_max = tanh^2(kappa*L)
 * 3dB bandwidth: Delta_lambda ~ lambda_B^2*sqrt(kappa^2+(pi/L)^2)/(pi*n_g)
 *
 * @param A_plus_in   Forward wave at z=0
 * @param kappa       Contra-directional coupling (1/m)
 * @param delta_beta  Phase detuning (1/m)
 * @param L           Grating length (m)
 * @param A_plus_out  Forward at z=L (transmitted)
 * @param A_minus_out Backward at z=0 (reflected)
 *
 * Complexity: O(1) — analytic solution
 */
void photonic_cmt_contra_directional(double complex A_plus_in,
                                      double kappa, double delta_beta, double L,
                                      double complex *A_plus_out,
                                      double complex *A_minus_out);

/** Compute Bragg grating reflectivity spectrum over wavelength range */
void photonic_cmt_bragg_spectrum(double kappa, double L, double n_eff, double n_g,
                                  double lambda_B, double lambda_start,
                                  double lambda_end, int n_points,
                                  double *lambda_out, double *R);

#endif /* PHOTONIC_COUPLED_MODE_H */
