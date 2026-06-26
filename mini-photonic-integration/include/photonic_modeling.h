/**
 * @file photonic_modeling.h
 * @brief Numerical modeling methods for photonic structures (L3, L5)
 *
 * Provides computational methods for photonic device modeling:
 * Effective Index Method (EIM), Finite Difference Mode Solver,
 * Beam Propagation Method (BPM), and Eigenmode Expansion (EME).
 *
 * Reference: "Computational Photonics" - Obayya (2010)
 *            "Numerical Techniques in Electromagnetics" - Sadiku (2009)
 *            "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 *
 * Course Alignment:
 *   MIT 6.630 - EM Waves: Numerical methods
 *   Stanford EE247 - Optical Communications: Mode solvers
 *   Berkeley EE117 - EM: Computational electromagnetics
 */

#ifndef PHOTONIC_MODELING_H
#define PHOTONIC_MODELING_H

#include <stdint.h>
#include <math.h>
#include <complex.h>
#include "photonic_defs.h"

/* ==========================================================================
 * L5: Effective Index Method (EIM) — Waveguide Mode Solver
 * ========================================================================== */

/**
 * @brief Solve for effective index of a rectangular waveguide using EIM.
 *
 * The Effective Index Method reduces a 2D cross-section problem to two
 * 1D slab waveguide problems:
 *
 * Step 1 (vertical): Solve slab of thickness h between top clad and BOX.
 *   tan(k_y*h/2) = gamma_y/k_y  (symmetric, TE-like)
 *   where k_y = sqrt(k0^2*n_core^2 - beta_y^2)
 *         gamma_y = sqrt(beta_y^2 - k0^2*n_clad^2)
 *
 * Step 2 (horizontal): Solve slab of width w with n_eff_1D as core.
 *   Same transcendental equation along x-direction.
 *
 * This gives n_eff for the fully confined 2D mode.
 *
 * @param width         Waveguide width (m)
 * @param height        Waveguide height (m)
 * @param n_core        Core index
 * @param n_clad        Top cladding index
 * @param n_substrate   Substrate/BOX index
 * @param lambda        Free-space wavelength (m)
 * @param pol           TE or TM polarization
 * @return              Effective index n_eff
 *
 * Complexity: O(1) — two 1D slab transcendental solves
 */
double photonic_eim_neff(double width, double height,
                          double n_core, double n_clad, double n_substrate,
                          double lambda, photonic_polarization_t pol);

/**
 * @brief Solve transcendental eigenvalue equation for slab waveguide mode.
 *
 * For TE mode in symmetric slab:
 *   tan(kappa*h/2) = gamma/kappa  (even modes)
 *   cot(kappa*h/2) = -gamma/kappa (odd modes)
 *
 * where kappa = sqrt(k0^2*n_core^2 - beta^2)
 *       gamma = sqrt(beta^2 - k0^2*n_clad^2)
 *
 * Solved via bisection or Newton-Raphson on the normalized frequency V.
 *
 * @param V            Normalized frequency V = k0*h/2*sqrt(n_core^2 - n_clad^2)
 * @param asymmetry    0 for symmetric, >0 for asymmetric cladding
 * @param mode_number  0=fundamental, 1, 2, ...
 * @return             Normalized propagation constant b = (neff^2-n_clad^2)/(n_core^2-n_clad^2)
 *
 * Complexity: O(log(1/eps)) — bisection to given tolerance
 */
double photonic_slab_mode_solve(double V, double asymmetry, int mode_number);

/**
 * @brief Compute group index from EIM wavelength sweep.
 * n_g = n_eff - lambda * dn_eff/dlambda
 * Uses finite difference on EIM n_eff(lambda).
 *
 * @param width, height, n_core, n_clad, n_substrate  Waveguide parameters
 * @param lambda    Center wavelength (m)
 * @param dlambda   Wavelength step for finite difference (m)
 * @param pol       Polarization
 * @return          Group index n_g
 */
double photonic_eim_group_index(double width, double height,
                                 double n_core, double n_clad, double n_substrate,
                                 double lambda, double dlambda,
                                 photonic_polarization_t pol);

/* ==========================================================================
 * L5: 1D Finite Difference Mode Solver
 * ========================================================================== */

/**
 * @brief 1D finite-difference mode solver for slab waveguide.
 *
 * Discretizes the Helmholtz equation:
 *   d^2E/dx^2 + (k0^2*n(x)^2 - beta^2)*E = 0
 *
 * Using central finite difference on grid of N points:
 *   (E_{i+1} - 2*E_i + E_{i-1})/dx^2 + (k0^2*n_i^2)*E_i = beta^2*E_i
 *
 * This forms a tridiagonal eigenvalue problem:
 *   A*E = beta^2*E
 *
 * Solved via inverse iteration or LAPACK-style tridiagonal eigenvalue.
 * For simple cases, uses analytic guided-mode dispersion.
 *
 * @param n_profile    Refractive index at each grid point (N elements)
 * @param x_grid       x-coordinates of grid points (N elements)
 * @param N            Number of grid points
 * @param lambda       Free-space wavelength (m)
 * @param n_modes      Number of modes to find
 * @param neff_out     Output effective indices (n_modes elements)
 * @param E_out        Output E-field profiles (n_modes x N, row-major)
 * @return             Number of modes actually found
 *
 * Complexity: O(N*n_modes) per mode via inverse iteration
 */
int photonic_fd_mode_solve_1d(double *n_profile, double *x_grid, int N,
                               double lambda, int n_modes,
                               double *neff_out, double *E_out);

/* ==========================================================================
 * L5: 2D Finite Difference Mode Solver
 * ========================================================================== */

/**
 * @brief 2D finite-difference mode solver for channel waveguides.
 *
 * Semivectorial Helmholtz equation for quasi-TE mode (E_x dominant):
 *   d/dx[1/n^2*d(n^2*E_x)/dx] + d^2E_x/dy^2 + k0^2*n^2*E_x = beta^2*E_x
 *
 * Discretized on Nx x Ny grid with Dirichlet (E=0 at boundary)
 * or transparent boundary conditions (TBC).
 *
 * The resulting sparse matrix A of size (Nx*Ny)x(Nx*Ny) is banded
 * with 5 diagonal bands (pentadiagonal). Solved via iterative method
 * (shifted inverse power iteration with conjugate gradient).
 *
 * @param n_map       2D index distribution (Ny rows, Nx cols, row-major)
 * @param dx, dy      Grid spacings (m)
 * @param Nx, Ny       Grid dimensions
 * @param lambda       Wavelength (m)
 * @param n_guess     Initial guess for effective index
 * @param pol         Quasi-TE or quasi-TM
 * @param neff_out    Output: computed effective index
 * @param E_out       Output: E-field (Ny x Nx, row-major)
 * @return            0 on success, error code otherwise
 *
 * Complexity: O(Nx*Ny*iterations) ~ O(Nx*Ny*log(1/eps))
 */
int photonic_fd_mode_solve_2d(double *n_map, double dx, double dy,
                               int Nx, int Ny, double lambda,
                               double n_guess, photonic_polarization_t pol,
                               double *neff_out, double *E_out);

/* ==========================================================================
 * L5: Beam Propagation Method (BPM)
 * ========================================================================== */

/**
 * @brief 2D Beam Propagation Method (BPM) using Crank-Nicolson FD scheme.
 *
 * Starting from the scalar Helmholtz equation with slowly-varying envelope
 * approximation (paraxial), the BPM propagates an optical field step-by-step:
 *
 *   2i*k0*n0*dE/dz = d^2E/dx^2 + k0^2*(n(x,z)^2 - n0^2)*E
 *
 * Crank-Nicolson discretization:
 *   [1 + i*dz*H/2]*E(z+dz) = [1 - i*dz*H/2]*E(z)
 *
 * where H = -(1/(2*k0*n0))*d^2/dx^2 - (k0/(2*n0))*(n^2 - n0^2)
 *
 * The tridiagonal system is solved at each step with O(Nx) per step.
 * Total: O(Nx*Nz) for full propagation.
 *
 * @param E_in         Input field (Nx elements)
 * @param n_profile    Index distribution (Nx x Nz, row-major, Nz slices)
 * @param dx, dz       Grid spacings (m)
 * @param Nx           Transverse grid points
 * @param Nz           Propagation steps
 * @param lambda       Wavelength (m)
 * @param n0           Reference index (background)
 * @param E_out        Output field at z=final (Nx elements), can alias E_in
 *
 * Complexity: O(Nx*Nz) — tridiagonal solve per z-step
 */
void photonic_bpm_2d(double complex *E_in, double *n_profile,
                      double dx, double dz, int Nx, int Nz,
                      double lambda, double n0, double complex *E_out);

/* ==========================================================================
 * L3: Modal Decomposition & Overlap Integrals
 * ========================================================================== */

/**
 * @brief Compute mode overlap integral between two field distributions.
 *
 * overlap = |Integral(E1* · E2 dA)|^2 / (Integral(|E1|^2 dA) * Integral(|E2|^2 dA))
 *
 * Used for:
 *   - Coupling efficiency between fiber and waveguide modes
 *   - Excitation coefficient for BPM launches
 *   - Modal crosstalk in multimode waveguides
 *
 * @param E1, E2    Field arrays (N elements each)
 * @param N         Number of points
 * @return          Overlap integral (0..1, 1 = perfect match)
 *
 * Complexity: O(N)
 */
double photonic_mode_overlap(double complex *E1, double complex *E2, int N);

/**
 * @brief Decompose field into superposition of eigenmodes.
 *
 * Given a set of orthonormal eigenmodes {phi_m}, compute coefficients:
 *   c_m = Integral(E * phi_m* dA)
 *
 * Then E = Sum_m c_m * phi_m (modal expansion).
 *
 * @param E             Input field (N points)
 * @param eigenmodes    Mode profiles (M x N, row-major)
 * @param M             Number of eigenmodes
 * @param N             Number of spatial points
 * @param coeffs        Output expansion coefficients (M elements)
 *
 * Complexity: O(M*N)
 */
void photonic_modal_decomposition(double complex *E,
                                   double complex *eigenmodes,
                                   int M, int N, double complex *coeffs);

/* ==========================================================================
 * L3: Eigenmode Expansion (EME) Method
 * ========================================================================== */

/**
 * @brief Propagate field through a waveguide junction using EME.
 *
 * At an interface between two waveguide cross-sections, the field is
 * expanded in the eigenmodes of each section:
 *
 * E_in  = Sum_m a_m * E_m(z<0)    (incident + reflected)
 * E_out = Sum_n b_n * E_n(z>0)    (transmitted)
 *
 * Boundary conditions (continuity of tangential E and H) give
 * a scattering matrix relating {a_in, b_out} to {a_out, b_in}.
 *
 * The overlap matrix C_{mn} = Integral(E_m·H_n* dA) couples the modes.
 *
 * @param modes_in     Eigenmodes of input waveguide (M_in x N)
 * @param modes_out    Eigenmodes of output waveguide (M_out x N)
 * @param neff_in      Effective indices of input modes
 * @param neff_out     Effective indices of output modes
 * @param M_in, M_out  Number of modes
 * @param N            Spatial points
 * @param a_in         Input: excitation amplitudes, Output: reflected
 * @param b_out        Output: transmitted amplitudes
 *
 * Complexity: O(M_in * M_out * N) — overlap matrix computation
 */
void photonic_eme_junction(double complex *modes_in, double complex *modes_out,
                            double *neff_in, double *neff_out,
                            int M_in, int M_out, int N,
                            double complex *a_in, double complex *b_out);

/* ==========================================================================
 * L3: Dispersion Engineering
 * ========================================================================== */

/**
 * @brief Compute chromatic dispersion of a waveguide.
 *
 * D = -lambda/c0 * d^2n_eff/dlambda^2  [s/m^2]
 * or in practical units: D [ps/(nm*km)] = -2*pi*c0*beta2/lambda^2 * 1e12
 *
 * Computed via numerical differentiation of n_eff(lambda).
 *
 * @param n_eff_func    Function pointer: n_eff(lambda)
 * @param lambda        Center wavelength (m)
 * @param dlambda       Wavelength step (m)
 * @param D_ps_nm_km    Output: dispersion parameter (ps/nm/km)
 * @param beta2         Output: GVD parameter beta2 (s^2/m)
 *
 * Complexity: O(1) — 3-point finite difference
 */
typedef double (*photonic_neff_func_t)(double lambda);
void photonic_waveguide_dispersion(photonic_neff_func_t n_eff_func,
                                    double lambda, double dlambda,
                                    double *D_ps_nm_km, double *beta2);

/**
 * @brief Design waveguide geometry to achieve zero dispersion at target lambda.
 * Uses EIM-based n_eff(lambda) and numerical root finding on D(lambda)=0.
 *
 * @param target_lambda  Target zero-dispersion wavelength (m)
 * @param n_core         Core index
 * @param n_clad         Cladding index
 * @param n_sub          Substrate index
 * @param height         Fixed waveguide height (m)
 * @param width_out      Output: width for zero dispersion (m)
 * @return               0 on success
 */
int photonic_design_zero_dispersion(double target_lambda,
                                     double n_core, double n_clad, double n_sub,
                                     double height, double *width_out);

/* ==========================================================================
 * L5: Monte Carlo Yield Analysis for PIC Fabrication
 * ========================================================================== */

/**
 * @brief Monte Carlo yield analysis: estimate device yield under fabrication
 * variations (width, height, etch depth, sidewall angle).
 *
 * For each trial, perturb device parameters by Gaussian random variables
 * with given standard deviations, compute performance metric, and count
 * trials within specification.
 *
 * Yield = N_pass / N_total
 *
 * @param nominal_params  Nominal device parameters
 * @param sigmas          Standard deviations for each parameter
 * @param n_params        Number of varying parameters
 * @param n_trials        Number of Monte Carlo trials
 * @param eval_func       Function that returns performance metric
 * @param spec_min        Minimum acceptable performance
 * @param spec_max        Maximum acceptable performance
 * @return                Estimated yield (0..1)
 *
 * Complexity: O(n_trials * eval_cost)
 */
typedef double (*photonic_perf_func_t)(double *params, int n_params);
double photonic_monte_carlo_yield(double *nominal_params, double *sigmas,
                                   int n_params, int n_trials,
                                   photonic_perf_func_t eval_func,
                                   double spec_min, double spec_max);

#endif /* PHOTONIC_MODELING_H */
