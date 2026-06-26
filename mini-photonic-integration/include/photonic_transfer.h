/**
 * @file photonic_transfer.h
 * @brief Transfer matrix method (TMM) and scattering parameters (L3, L4)
 *
 * Implements the mathematical framework for cascaded photonic structures.
 * The Transfer Matrix Method (TMM) enables analysis of multi-layer thin-film
 * stacks, Bragg gratings, and cascaded photonic components.
 *
 * Reference: "Thin-Film Optical Filters" - Macleod (2010)
 *            "Photonics" - Yariv & Yeh (2007), Chapter 6
 *            "Fiber Bragg Gratings" - Kashyap (2010)
 *
 * Course Alignment:
 *   MIT 6.630 - EM Waves: S-parameters
 *   Stanford EE247 - Optical Communications
 *   Berkeley EE117 - Fresnel equations
 *   ETH 227-0455 - EM Waves & Optics
 */

#ifndef PHOTONIC_TRANSFER_H
#define PHOTONIC_TRANSFER_H

#include <stdint.h>
#include <math.h>
#include <complex.h>
#include "photonic_defs.h"

/* ==========================================================================
 * L3: Complex Optical Fields and Jones Vectors
 * ========================================================================== */

/** Jones vector: captures both polarization components of optical field */
typedef struct {
    double complex Ex;
    double complex Ey;
} photonic_jones_vector_t;

/** Intensity: I = |Ex|^2 + |Ey|^2 (W/m^2) */
static inline double photonic_jones_intensity(photonic_jones_vector_t jv) {
    return creal(jv.Ex * conj(jv.Ex)) + creal(jv.Ey * conj(jv.Ey));
}

/** Normalize Jones vector to unit intensity */
photonic_jones_vector_t photonic_jones_normalize(photonic_jones_vector_t jv);

/** Stokes parameters from Jones vector: S0=I, S1=|Ex|^2-|Ey|^2, S2=2Re(Ex*Ey*), S3=2Im(Ex*Ey*) */
void photonic_jones_to_stokes(photonic_jones_vector_t jv,
                               double *S0, double *S1, double *S2, double *S3);

/** Degree of polarization: DOP = sqrt(S1^2+S2^2+S3^2)/S0 (0..1) */
double photonic_degree_of_polarization(double S0, double S1, double S2, double S3);

/* ==========================================================================
 * L3: 2x2 Scattering Matrix (S-parameters) for Optical 2-Port
 * ========================================================================== */

/**
 * @brief Optical 2-port scattering matrix.
 *
 * [b1]   [S11  S12] [a1]
 * [b2] = [S21  S22] [a2]
 *
 * a_i = incoming, b_i = outgoing wave amplitude at port i.
 * Lossless condition: |S11|^2 + |S21|^2 = 1
 * Reciprocal condition: S12 = S21
 */
typedef struct {
    double complex S11, S12, S21, S22;
} photonic_smatrix_2x2_t;

/** Identity S-matrix: perfect transmission, no reflection */
photonic_smatrix_2x2_t photonic_smatrix_identity(void);

/** S-matrix for waveguide section: S21 = exp(i*beta*L) */
photonic_smatrix_2x2_t photonic_smatrix_waveguide(double neff, double L, double lambda);

/** S-matrix for partial reflector: |r|^2+|t|^2=1 */
photonic_smatrix_2x2_t photonic_smatrix_partial_reflector(
    double complex r, double complex t, double phase_offset);

/**
 * @brief Cascade two S-matrices (Redheffer star product).
 * S_AB = SA (*) SB
 *
 * S11_AB = S11_A + S12_A*S11_B*S21_A/(1 - S22_A*S11_B)
 * S21_AB = S21_B*S21_A/(1 - S22_A*S11_B)
 * S12_AB = S12_A*S12_B/(1 - S22_A*S11_B)
 * S22_AB = S22_B + S21_B*S22_A*S12_B/(1 - S22_A*S11_B)
 *
 * This is the fundamental operation for cascaded photonic analysis.
 * Handles Fabry-Perot etalons: infinite roundtrips summed analytically.
 */
photonic_smatrix_2x2_t photonic_smatrix_cascade(
    photonic_smatrix_2x2_t SA, photonic_smatrix_2x2_t SB);

/** Extract power transmission T=|S21|^2, reflection R=|S11|^2 */
void photonic_smatrix_power_coefficients(photonic_smatrix_2x2_t S,
                                          double *T, double *R);

/** S-matrix for a lossy waveguide: adds attenuation alpha (1/m) */
photonic_smatrix_2x2_t photonic_smatrix_lossy_waveguide(
    double neff, double alpha, double L, double lambda);

/* ==========================================================================
 * L3: 2x2 Transfer Matrix (Characteristic Matrix)
 * ========================================================================== */

/**
 * @brief Optical transfer matrix for a thin-film layer.
 *
 * M = [ cos(delta),    (i/eta)*sin(delta) ]
 *     [ i*eta*sin(delta), cos(delta)      ]
 *
 * delta = 2*pi*n*d*cos(theta)/lambda  (phase thickness)
 * eta_TE = n*cos(theta), eta_TM = n/cos(theta)
 */
typedef struct {
    double complex m11, m12, m21, m22;
} photonic_tmatrix_2x2_t;

/** Create transfer matrix for a single dielectric thin film layer */
photonic_tmatrix_2x2_t photonic_tmatrix_thin_film(
    double n, double d, double lambda, double theta, photonic_polarization_t pol);

/** Multiply: M = MA * MB */
photonic_tmatrix_2x2_t photonic_tmatrix_multiply(
    photonic_tmatrix_2x2_t MA, photonic_tmatrix_2x2_t MB);

/**
 * @brief Reflectance and transmittance from transfer matrix.
 *
 * R = |(eta_in*(m11 + m12*eta_out) - (m21 + m22*eta_out)) /
 *      (eta_in*(m11 + m12*eta_out) + (m21 + m22*eta_out))|^2
 * T = (4*eta_in*eta_out) /
 *     |eta_in*(m11 + m12*eta_out) + (m21 + m22*eta_out)|^2
 */
void photonic_tmatrix_rt(photonic_tmatrix_2x2_t M,
                          double n_in, double n_out,
                          double theta_in, photonic_polarization_t pol,
                          double *R, double *T);

/** Reflection and transmission phase */
void photonic_tmatrix_phase(photonic_tmatrix_2x2_t M,
                             double n_in, double n_out,
                             double theta_in, photonic_polarization_t pol,
                             double *phi_r, double *phi_t);

/** Compute spectral response over wavelength range for multilayer stack */
void photonic_tmatrix_spectrum(photonic_tmatrix_2x2_t *layers, int n_layers,
                                double n_in, double n_out,
                                double theta_in, photonic_polarization_t pol,
                                double lambda_start, double lambda_end, int n_points,
                                double *lambda_out, double *R, double *T);

/* ==========================================================================
 * L3: Bragg Grating Analysis via TMM
 * ========================================================================== */

/**
 * @brief Bragg grating descriptor.
 *
 * Bragg wavelength: lambda_B = 2 * n_eff * Lambda
 * Coupled-mode peak reflectivity: R_max = tanh^2(kappa * L)
 * 3dB bandwidth: Delta_lambda ~ lambda_B^2 * kappa / (pi * n_g)
 */
typedef struct {
    double period_nm;
    double length_um;
    double kappa_per_cm;
    double bragg_wavelength_nm;
    double n_eff, n_g;
    double index_modulation;
    int n_periods;
    int order;
} photonic_bragg_grating_t;

/** Compute Bragg grating spectral response via TMM */
void photonic_bragg_grating_response(photonic_bragg_grating_t *grating,
                                      double lambda,
                                      double *R, double *T,
                                      double *phi_r, double *group_delay);

/** Design a uniform Bragg grating for target wavelength and reflectivity */
photonic_bragg_grating_t photonic_bragg_grating_design(
    double lambda_B, double n_eff, double kappa_target, double L);

/** Apodized grating: Gaussian apodization profile reduces sidelobes */
void photonic_bragg_grating_apodized_response(
    photonic_bragg_grating_t *grating, double lambda,
    double apodization_sigma, double *R, double *T);

/* ==========================================================================
 * L4: Kramers-Kronig Relations (Causality)
 * ========================================================================== */

/**
 * @brief Kramers-Kronig: n(omega)-1 = (2/pi)*P*Integral[omega'*kappa(omega')/(omega'^2-omega^2)]domega'
 * Causality requires real and imaginary parts of susceptibility are Hilbert transforms.
 */
double photonic_kramers_kronig_n(double omega, double *omega_grid,
                                  double *kappa_grid, int n_points);

/** Validate material data against Kramers-Kronig consistency */
double photonic_kramers_kronig_validate(double *omega_grid, double *n_grid,
                                         double *kappa_grid, int n_points);

/* ==========================================================================
 * L3: Fresnel Equations for Planar Dielectric Interfaces
 * ========================================================================== */

/**
 * @brief Fresnel reflection and transmission coefficients.
 *
 * TE: r_TE = (n1*cos_i - n2*cos_t)/(n1*cos_i + n2*cos_t)
 * TM: r_TM = (n2*cos_i - n1*cos_t)/(n2*cos_i + n1*cos_t)
 *
 * Brewster angle (TM): theta_B = atan(n2/n1), r_TM=0
 * Critical angle (n1>n2): theta_c = asin(n2/n1)
 */
void photonic_fresnel_coefficients(double n1, double n2, double theta_i,
                                    photonic_polarization_t pol,
                                    double complex *r, double complex *t);

/** Brewster angle (rad): r_TM = 0 */
static inline double photonic_brewster_angle(double n1, double n2) {
    return atan(n2 / n1);
}

/* ==========================================================================
 * L3: N-port Scattering Matrix
 * ========================================================================== */

/** N-port S-matrix for arbitrary photonic circuits */
typedef struct {
    int n_ports;
    double complex *data;  /* row-major: S[i][j] = data[i*n_ports + j] */
} photonic_smatrix_n_t;

photonic_smatrix_n_t *photonic_smatrix_n_alloc(int n_ports);
void photonic_smatrix_n_free(photonic_smatrix_n_t *S);
void photonic_smatrix_n_set(photonic_smatrix_n_t *S, int i, int j, double complex val);
double complex photonic_smatrix_n_get(photonic_smatrix_n_t *S, int i, int j);
double photonic_smatrix_n_unitarity_check(photonic_smatrix_n_t *S);
int photonic_smatrix_n_is_reciprocal(photonic_smatrix_n_t *S);
void photonic_smatrix_n_apply(photonic_smatrix_n_t *S,
                               double complex *a_in, double complex *b_out);
photonic_smatrix_n_t *photonic_smatrix_n_ideal_splitter(int n_ports);

/** Cascade an N-port S-matrix with a 2-port S-matrix on specified ports */
void photonic_smatrix_n_cascade_2port(photonic_smatrix_n_t *S_net,
                                       int port_i, int port_j,
                                       photonic_smatrix_2x2_t S2);

#endif /* PHOTONIC_TRANSFER_H */
