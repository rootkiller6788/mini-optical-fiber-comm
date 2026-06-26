/**
 * fiber_propagation.h — Optical Pulse Propagation API
 *
 * Core implementation of the Nonlinear Schrödinger Equation (NLSE)
 * solved via the Symmetric Split-Step Fourier Method (SSFM).
 *
 * Reference: Agrawal, "Nonlinear Fiber Optics" (6th Ed, 2019), Ch. 2-4
 *
 * L3 (Math Structures): NLSE in time and frequency domain
 * L4 (Fundamental Laws): Maxwell → Wave equation → NLSE derivation
 * L5 (Algorithms/Methods): SSFM with adaptive step size
 * L6 (Canonical Problems): Soliton propagation, pulse broadening, SPM
 */

#ifndef FIBER_PROPAGATION_H
#define FIBER_PROPAGATION_H

#include "fiber_types.h"

/*---------------------------------------------------------------------------
 * Initialization and Cleanup
 *---------------------------------------------------------------------------*/

/** Initialize an optical signal with given parameters */
OpticalSignal *optical_signal_alloc(int N, double T_span);
void optical_signal_free(OpticalSignal *sig);

/** Initialize a Gaussian pulse: A(0,t) = sqrt(P0) * exp(-t^2/(2*T0^2)) */
void optical_signal_set_gaussian(OpticalSignal *sig, double peak_power_mW,
                                  double fwhm_ps, double chirp,
                                  double center_wavelength_nm);

/** Set a super-Gaussian pulse: A(0,t) = sqrt(P0) * exp(-(t^2/(2*T0^2))^m) */
void optical_signal_set_supergaussian(OpticalSignal *sig, double peak_power_mW,
                                       double T0_ps, int m_order,
                                       double center_wavelength_nm);

/** Set a sech pulse (fundamental soliton shape): A(0,t) = sqrt(P0)*sech(t/T0) */
void optical_signal_set_sech(OpticalSignal *sig, double peak_power_mW,
                              double T0_ps, double center_wavelength_nm);

/** Allocate and configure NLSE simulation context */
NLSEContext *nlse_context_alloc(double alpha_db_per_km, double D_ps_nm_km,
                                 double S_slope, double gamma_per_W_km,
                                 double length_km, double step_km);

void nlse_context_free(NLSEContext *ctx);

/** Set Raman parameters for the NLSE context */
void nlse_context_set_raman(NLSEContext *ctx, double T_R_fs);

/** Set self-steepening */
void nlse_context_set_steepening(NLSEContext *ctx, int enable);

/*---------------------------------------------------------------------------
 * FFT Workspace Management
 *---------------------------------------------------------------------------*/

/**
 * Allocate FFT workspace for SSFM.
 * Creates internal FFT plans and precomputes linear half-step operators.
 */
FFTWorkspace *fft_workspace_alloc(int N, double dt);

void fft_workspace_free(FFTWorkspace *ws);

/** Precompute the linear dispersive half-step operator D(ω, Δz) */
int fft_workspace_precompute_dispersion(FFTWorkspace *ws,
                                         double beta2, double beta3,
                                         double alpha, double dz);

/*---------------------------------------------------------------------------
 * Core Propagation: Symmetric Split-Step Fourier Method
 *---------------------------------------------------------------------------*/

/**
 * Propagate optical signal through fiber using SSFM.
 *
 * Algorithm (symmetric split-step):
 *   For each step Δz:
 *     1. A(z, t) → FFT → Ã(z, ω)
 *     2. Ã_mid = Ã(z, ω) · exp[ D̂(ω)·Δz/2 ]   ← linear half-step
 *     3. A_mid = IFFT( Ã_mid )
 *     4. A_tmp = A_mid · exp[ i·γ·|A_mid|^2·Δz ] ← nonlinear step
 *     5. Ã_tmp = FFT( A_tmp )
 *     6. Ã(z+Δz, ω) = Ã_tmp · exp[ D̂(ω)·Δz/2 ]  ← linear half-step
 *     7. A(z+Δz, t) = IFFT( Ã(z+Δz, ω) )
 *
 * Where D̂(ω) = i·β2·ω^2/2 + i·β3·ω^3/6 - α/2
 *
 * Complexity: O(N·log N) per step (FFT-dominated)
 *
 * @param ctx   NLSE simulation context
 * @param sig   Input/output optical signal (modified in-place)
 * @param ws    FFT workspace
 * @return 0 on success, -1 on error
 */
int nlse_propagate(NLSEContext *ctx, OpticalSignal *sig, FFTWorkspace *ws);

/**
 * Propagate with adaptive step size based on local nonlinear phase.
 *
 * Δz_max = φ_NL_max / (γ · P_peak)
 * where φ_NL_max ≈ 0.05 rad (default accuracy criterion)
 */
int nlse_propagate_adaptive(NLSEContext *ctx, OpticalSignal *sig,
                             FFTWorkspace *ws, double phi_max);

/**
 * Compute the linear dispersive operator in frequency domain.
 *
 * D̂(ω) = exp[ (i·β2·ω^2/2 + i·β3·ω^3/6 - α/2) · L ]
 */
void compute_dispersive_operator(ComplexField *D_op, int N,
                                  const ComplexField *omega,
                                  double beta2, double beta3,
                                  double alpha, double length);

/**
 * Apply nonlinear phase shift in time domain.
 *
 * φ_NL(z, t) = γ · |A(z,t)|^2 · Δz
 */
void apply_kerr_nonlinearity(ComplexField *A, int N,
                              double gamma, double dz);

/**
 * Apply Raman self-frequency shift effect.
 *
 * FR(t) = (1 - f_R)·δ(t) + f_R·h_R(t)
 * where h_R(t) is the Raman response function.
 */
void apply_raman_effect(ComplexField *A, int N,
                         double gamma, double T_R, double dt, double dz);

/*---------------------------------------------------------------------------
 * Pulse Characterization
 *---------------------------------------------------------------------------*/

/** Compute pulse energy E = ∫|A(t)|^2 dt [pJ] */
double pulse_energy(const OpticalSignal *sig);

/** Compute full-width at half-maximum (FWHM) [ps] */
double pulse_fwhm(const OpticalSignal *sig);

/** Compute root-mean-square (RMS) width [ps] */
double pulse_rms_width(const OpticalSignal *sig);

/** Compute time-bandwidth product */
double time_bandwidth_product(const OpticalSignal *sig,
                               const OpticalSpectrum *spec);

/** Compute chirp parameter from instantaneous frequency */
double pulse_chirp_estimate(const OpticalSignal *sig);

/** Compute peak-to-average power ratio [dB] */
double pulse_papr_db(const OpticalSignal *sig);

/** Compute the autocorrelation of the pulse intensity */
void pulse_autocorrelation(const OpticalSignal *sig,
                            double *acf, int N_lag);

/*---------------------------------------------------------------------------
 * Spectral Analysis
 *---------------------------------------------------------------------------*/

/** Compute optical spectrum via FFT */
OpticalSpectrum *optical_spectrum_compute(const OpticalSignal *sig,
                                           FFTWorkspace *ws);

void optical_spectrum_free(OpticalSpectrum *spec);

/** Compute power spectral density from spectrum */
void psd_from_spectrum(const OpticalSpectrum *spec, double *psd);

/** Compute optical bandwidth at -3 dB, -10 dB, -20 dB levels */
void optical_bandwidth(const OpticalSpectrum *spec,
                        double *bw_3dB, double *bw_10dB, double *bw_20dB);

/** Find spectral peak and its frequency offset */
double spectral_peak_offset(const OpticalSpectrum *spec);

/*---------------------------------------------------------------------------
 * L4: Soliton Properties
 *---------------------------------------------------------------------------*/

/**
 * Compute fundamental soliton order N.
 *
 * N^2 = γ·P0·T0^2 / |β2|
 *
 * N = 1: Fundamental soliton (shape-preserving)
 * N > 1: Higher-order soliton (periodic evolution)
 */
double soliton_order(double gamma, double peak_power,
                     double T0, double beta2);

/**
 * Compute soliton period: z0 = π·T0^2 / (2·|β2|)
 */
double soliton_period(double T0, double beta2);

/**
 * Compute the peak power required for Nth-order soliton at given T0.
 */
double soliton_peak_power(int N, double gamma, double T0, double beta2);

/*---------------------------------------------------------------------------
 * L5: Dispersion Compensation
 *---------------------------------------------------------------------------*/

/**
 * Compute dispersion map parameters.
 *
 * DCF (Dispersion Compensating Fiber) has D ≈ -100 ps/(nm·km),
 * compensated length: L_DCF = -L_SMF · D_SMF / D_DCF
 */
double dcf_length_for_compensation(double L_smf, double D_smf,
                                    double D_dcf);

/**
 * Compute residual dispersion after compensation.
 */
double residual_dispersion(double L_smf, double D_smf,
                            double L_dcf, double D_dcf,
                            double S_smf, double S_dcf,
                            double lambda, double lambda_zero);

/**
 * Compute dispersion slope compensation condition.
 *
 * Complete slope compensation: L_SMF·S_SMF = -L_DCF·S_DCF
 */
double slope_compensation_ratio(double S_smf, double S_dcf);

#endif /* FIBER_PROPAGATION_H */
