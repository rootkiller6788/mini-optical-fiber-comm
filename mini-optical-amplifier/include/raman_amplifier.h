/**
 * @file raman_amplifier.h
 * @brief Stimulated Raman Scattering (SRS) fiber amplifier modeling
 *
 * References:
 *   - Agrawal, "Nonlinear Fiber Optics", 6th ed. (2019), Ch. 8
 *   - Islam, "Raman Amplifiers for Telecommunications", IEEE JSTQE, 2002
 *   - Bromage, "Raman Amplification for Fiber Communications Systems",
 *     J. Lightwave Technol., vol. 22, no. 1, pp. 79-93, 2004
 *
 * Knowledge coverage:
 *   L1 - Raman gain coefficient, Raman shift, effective area
 *   L2 - Distributed vs. lumped Raman amplification
 *   L3 - Coupled nonlinear differential equations for Raman
 *   L5 - Numerical solution of coupled ODEs (RK4 with back-pumping)
 *   L6 - Raman amplifier design, pump depletion, gain ripple
 *   L7 - Broadband Raman amplifiers for DWDM, multi-pump schemes
 */

#ifndef RAMAN_AMPLIFIER_H
#define RAMAN_AMPLIFIER_H

#include "optical_amplifier.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L1: Raman Amplifier Parameters
 *
 * Knowledge: Raman amplification arises from Stimulated Raman Scattering
 * (SRS) in silica fibers. Key parameters:
 *   - g_R: Raman gain coefficient (~1e-13 m/W for silica)
 *   - Delta_nu_R: Raman frequency shift (~13.2 THz for silica)
 *   - A_eff: Effective area of the fiber
 *   - The effective Raman gain is g_R / A_eff
 *===========================================================================*/

/* Raman frequency shift for silica fiber: ~13.2 THz */
#define RAMAN_SHIFT_SILICA_THZ  13.2

/* Peak Raman gain coefficient for silica (m/W) */
#define RAMAN_GAIN_COEFF_SILICA 6.4e-14

/* Typical effective area for SMF-28 (m^2) */
#define SMF28_A_EFF             80.0e-12

/*===========================================================================
 * L1: Raman Gain Spectrum Model
 *
 * Knowledge: The Raman gain spectrum in silica is broad (~40 THz),
 * peaking at 13.2 THz shift. The spectrum can be modeled as a sum
 * of Lorentzians or a measured lookup table. Multi-pump schemes
 * combine shifted spectra to achieve broad, flat gain.
 *===========================================================================*/

typedef struct {
    double pump_wavelength;       /* Pump wavelength (m) */
    double pump_frequency;        /* Pump frequency (Hz) */
    double pump_power_w;          /* Pump power (W) */
    double raman_shift_thz;       /* Peak Raman frequency shift (THz) */
    double peak_gain_coeff;       /* Peak g_R (m/W) */
    double gain_fwhm_thz;         /* FWHM of Raman gain spectrum (THz) */
    double a_eff;                 /* Effective area (m^2) */
    double fiber_length;          /* Fiber length (m) */
    double fiber_loss_db_per_km;  /* Fiber loss at pump (dB/km) */
    double fiber_loss_signal_db_per_km; /* Fiber loss at signal (dB/km) */
    OAPumpDirection pump_dir;     /* Pump direction */
    int    counter_pump;          /* 1 = dual-order counter-pumping */
    double rayleigh_backscatter;  /* Rayleigh backscatter coefficient (m^-1) */
} RamanAmplifierParams;

/*===========================================================================
 * L2: Coupled Raman Propagation State
 *
 * Knowledge: The Raman amplification process is modeled by coupled
 * differential equations for pump and signal powers along the fiber:
 *
 * dPs/dz = (g_R / A_eff) * Pp * Ps - alpha_s * Ps           (forward pump)
 * dPp/dz = -(nu_p/nu_s) * (g_R / A_eff) * Pp * Ps - alpha_p * Pp
 *
 * For multi-pump, multi-signal scenarios, the equations couple all
 * frequency components through the Raman gain spectrum.
 *===========================================================================*/

#define RAMAN_MAX_PUMPS   4
#define RAMAN_MAX_SIGNALS 16
#define RAMAN_MAX_Z       300

typedef struct {
    /* Spatial grid */
    int      nz;
    double   dz;
    double*  z;

    /* Pump fields */
    int      n_pumps;
    double   pump_lambda[RAMAN_MAX_PUMPS];
    double   pump_freq[RAMAN_MAX_PUMPS];
    double   pump_power[RAMAN_MAX_PUMPS][RAMAN_MAX_Z];    /* Each pump at each z */

    /* Signal fields */
    int      n_signals;
    double   signal_lambda[RAMAN_MAX_SIGNALS];
    double   signal_freq[RAMAN_MAX_SIGNALS];
    double   signal_power[RAMAN_MAX_SIGNALS][RAMAN_MAX_Z]; /* Each signal at each z */

    /* ASE (forward and backward) */
    int      n_ase;
    double   ase_lambda[RAMAN_MAX_SIGNALS];
    double   ase_freq[RAMAN_MAX_SIGNALS];
    double   ase_fwd[RAMAN_MAX_SIGNALS][RAMAN_MAX_Z];
    double   ase_bwd[RAMAN_MAX_SIGNALS][RAMAN_MAX_Z];

    /* Raman gain matrix: g_R[i][j] = gain at signal_i from pump_j (m/W) */
    double   gain_matrix[RAMAN_MAX_SIGNALS][RAMAN_MAX_PUMPS];
    /* Pump-pump interaction: gain_matrix_pp[i][j] (m/W) */
    double   gain_matrix_pp[RAMAN_MAX_PUMPS][RAMAN_MAX_PUMPS];

    /* Physical parameters */
    double   a_eff;
    double   fiber_loss_pump[RAMAN_MAX_PUMPS];
    double   fiber_loss_signal[RAMAN_MAX_SIGNALS];
    double   rayleigh_backscatter;

    /* Temperature for spontaneous Raman (ASE from Raman) */
    double   temperature_k;
    double   delta_freq_per_ase_slot;  /* ASE frequency slot width (Hz) */

} RamanCoupledState;

/*===========================================================================
 * L1: Raman Simulation Result
 *===========================================================================*/

typedef struct {
    double total_gain_db;
    double total_gain_linear;
    double net_gain_db;           /* On-off gain minus fiber loss */
    double on_off_gain_db;        /* On-off Raman gain */
    double noise_figure_effective_db;
    double output_signal_power_dbm;
    double residual_pump_mw;
    double pump_depletion_percent;
    double double_rayleigh_crosstalk_db;
    double gain_flatness_db;
    int    converged;
    int    iterations;
} RamanResult;

/*===========================================================================
 * L5: Raman Amplifier API
 *===========================================================================*/

/*
 * Initialize Raman amplifier parameters for a typical
 * distributed Raman amplifier in SMF-28 fiber.
 * Pump at 1455 nm, signal at 1550 nm, 80 km span.
 */
void raman_params_init_smf80(RamanAmplifierParams* rp);

/*
 * Initialize Raman amplifier parameters for discrete (lumped) Raman
 * amplifier using DCF (Dispersion Compensating Fiber).
 * DCF has smaller A_eff, thus higher Raman gain efficiency.
 */
void raman_params_init_dcf(RamanAmplifierParams* rp);

/*
 * Allocate and initialize a coupled Raman state.
 * nz = number of spatial points
 * n_pumps = number of pump wavelengths
 * n_signals = number of signal channels
 * n_ase = number of ASE frequency bins
 */
int raman_coupled_init(RamanCoupledState* rs,
    int nz, int n_pumps, int n_signals, int n_ase);

/*
 * Free memory associated with a coupled Raman state.
 */
void raman_coupled_free(RamanCoupledState* rs);

/*
 * Compute Raman gain coefficient for a given frequency shift.
 * Uses the simplified Raman response model:
 * g_R(delta_nu) = g_R_peak * (delta_nu / delta_nu_peak)
 *               * exp(-((delta_nu - delta_nu_peak)/FWHM)^2 * 2.77)
 *
 * More accurate models use the full measured Raman gain spectrum
 * (see Stolen et al., J. Opt. Soc. Am. B, 1984).
 */
double raman_gain_coefficient(double freq_shift_thz,
    double peak_gain, double peak_shift_thz,
    double fwhm_thz);

/*
 * Build the Raman gain matrix for multi-pump systems.
 * For each signal-pump pair, compute g_R(f_s - f_p) based on
 * frequency separation.
 *
 * Knowledge: L7 - Multi-pump Raman amplification for wideband gain.
 * Pumps at different wavelengths create overlapping gain spectra.
 */
void raman_build_gain_matrix(RamanCoupledState* rs,
    double peak_gain, double peak_shift_thz, double fwhm_thz);

/*
 * Compute the Raman ODE right-hand side at a single z-point.
 *
 * dPs(k)/dz = sum_j g_R(k,j) * Pp(j) * Ps(k) / A_eff
 *           - alpha_s(k) * Ps(k)
 *           + sum_{i<k} g_R(i,k) * Ps(i) * Ps(k) / A_eff   (SRS tilt)
 *           - sum_{k<j} (nu_k/nu_j) * g_R(k,j) * Ps(k) * Ps(j) / A_eff
 *
 * dPp(j)/dz = -/+ sum_k (nu_p(j)/nu_s(k)) * g_R(k,j) * Pp(j) * Ps(k) / A_eff
 *           -/+ alpha_p(j) * Pp(j)
 *           +/+ sum_{i>j} g_R(i,j) * Pp(i) * Pp(j) / A_eff   (pump-pump Raman)
 *           -/+ sum_{i<j} (nu_p(j)/nu_p(i))*g_R(j,i)*Pp(j)*Pp(i)/A_eff
 *
 * Note: (+ for forward propagation, - for backward)
 */
void raman_coupled_derivatives(double z,
    const double* y, double* dydz, int ny,
    const RamanCoupledState* rs);

/*
 * Single RK4 step for Raman coupled equations.
 */
int raman_rk4_step(double* y, int ny, double z, double dz,
    void (*f)(double, const double*, double*, int, const RamanCoupledState*),
    const RamanCoupledState* rs);

/*
 * Integrate the coupled Raman equations.
 * Handles forward and backward pumping via shooting method.
 */
int raman_solve(RamanCoupledState* rs, int max_iter, double tol);

/*
 * Compute double Rayleigh backscattering (DRBS) crosstalk.
 * DRBS = R * G^2 * integral of [P_ase_backward / P_signal] dz
 * where R is the Rayleigh backscatter capture fraction.
 *
 * Knowledge: L6 - DRS is a key noise source in distributed Raman
 * amplifiers that limits the maximum usable gain.
 */
double raman_double_rayleigh_crosstalk(const RamanCoupledState* rs,
    int signal_idx);

/*
 * Compute effective noise figure of a distributed Raman amplifier.
 * NF_eff = NF_lumped + alpha_s * L_span / G_Raman
 *
 * Knowledge: L6 - The distributed nature of Raman amplification
 * results in a lower effective NF compared to lumped amplifiers,
 * because the signal never drops to very low power levels.
 */
double raman_effective_noise_figure(double gain_net_db,
    double span_loss_db, double lumped_nf_db);

/*
 * Complete Raman amplifier simulation.
 */
int raman_simulate(const RamanAmplifierParams* rp,
    const OAOperPoint* op, RamanResult* result);

/*
 * Design multi-pump Raman amplifier for flat gain over a wavelength range.
 * Uses iterative optimization to determine pump wavelengths and powers.
 *
 * Knowledge: L7 - Multi-pump Raman design for DWDM systems.
 * Typically 4-8 pumps to cover C+L band (1530-1625 nm).
 */
int raman_design_flat_gain(const RamanAmplifierParams* rp,
    const double* signal_wavelengths_nm, int n_signals,
    int n_pumps, double* pump_wavelengths_nm,
    double* pump_powers_mw, double target_gain_db,
    double* achieved_flatness_db);

/*
 * Compute Raman gain efficiency: gamma_R = g_R / A_eff [1/(W*m)]
 */
double raman_gain_efficiency(double g_R, double A_eff);

/*
 * Compute on-off Raman gain for a single pump, single signal case.
 * G_on_off(dB) = 4.34 * g_R * P_pump * L_eff / A_eff
 * where L_eff = (1 - exp(-alpha_p*L)) / alpha_p is effective length.
 *
 * This is the analytic solution when pump depletion is negligible.
 */
double raman_on_off_gain_db_analytic(
    double g_R, double P_pump_W, double A_eff,
    double alpha_p, double fiber_length);

/*
 * Effective length of a fiber considering loss:
 * L_eff = (1 - exp(-alpha * L)) / alpha
 */
double raman_effective_length(double alpha_per_m, double L);

#ifdef __cplusplus
}
#endif

#endif /* RAMAN_AMPLIFIER_H */
