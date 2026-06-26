/**
 * @file edfa.h
 * @brief Erbium-Doped Fiber Amplifier (EDFA) modeling
 *
 * References:
 *   - Giles & Desurvire, J. Lightwave Technol., vol. 9, no. 2, 1991
 *   - Desurvire, "Erbium-Doped Fiber Amplifiers", Wiley, 1994
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed., Ch. 6
 *
 * Knowledge coverage:
 *   L2 - EDFA architecture: forward/backward/bidirectional pumping
 *   L3 - Giles model: coupled ODEs for pump, signal, ASE
 *   L5 - Runge-Kutta 4th order solver for propagation equations
 *   L6 - EDFA gain vs. pump power, gain saturation
 */

#ifndef EDFA_H
#define EDFA_H

#include "optical_amplifier.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L2: EDFA Configuration
 *===========================================================================*/

typedef enum {
    EDFA_STAGE_SINGLE = 0,
    EDFA_STAGE_DUAL,
    EDFA_STAGE_TRIPLE
} EDFAStageCount;

typedef enum {
    EDFA_PUMP_980NM = 0,
    EDFA_PUMP_1480NM = 1,
    EDFA_PUMP_BOTH = 2
} EDFAPumpWavelength;

/*===========================================================================
 * L1: EDFA-Specific Parameter Structure
 *
 * Knowledge: The key EDFA design parameters include:
 *   - Er3+ concentration (typically 100-1000 ppm-wt)
 *   - Fiber length (typically 5-50 m)
 *   - Numerical aperture, core radius
 *   - Co-dopants (Al, Ge, P) for gain spectrum shaping
 *===========================================================================*/

typedef struct {
    OAMaterialParams material;
    double fiber_length;
    double er_concentration_ppm;
    double er_concentration_m3;
    double num_aperture;
    double core_diameter_um;
    double cutoff_wavelength;
    double splice_loss_input_db;
    double splice_loss_output_db;
    double isolator_loss_db;
    double wdm_coupler_loss_db;
    double gain_flattening_filter_loss_db;
    EDFAPumpWavelength pump_type;
    EDFAStageCount   num_stages;
    int    has_gain_flattening_filter;
    int    has_mid_stage_access;
} EDFAParams;

/*===========================================================================
 * L2: Giles Model Propagation Variables
 *
 * Knowledge: The Giles model tracks four optical fields:
 *   1. P_pump^+(z) [W] - Forward pump power
 *   2. P_pump^-(z) [W] - Backward pump power
 *   3. P_signal(z, lambda_k) [W] - Signal power per channel
 *   4. P_ase^+/-(z, lambda_k) [W] - Forward/backward ASE per frequency slot
 *
 * Population densities:
 *   N1(z) [m^-3] - Ground state (4I_15/2) population
 *   N2(z) [m^-3] - Metastable state (4I_13/2) population
 *   N_t = N1 + N2 (total Er3+ density)
 *===========================================================================*/

#define EDFA_MAX_CHANNELS     16
#define EDFA_MAX_ASE_SLOTS    32
#define EDFA_MAX_Z_POINTS     300

typedef struct {
    /* Spatial grid */
    int     nz;
    double  dz;
    double* z;            /* Position array [m] */

    /* Pump fields */
    double* Pp_fwd;       /* Forward pump power [W] at each z */
    double* Pp_bwd;       /* Backward pump power [W] at each z */

    /* Signal: nch channels at nz positions */
    int     nch;
    double  signal_lambda[EDFA_MAX_CHANNELS];
    double  signal_power[EDFA_MAX_CHANNELS][EDFA_MAX_Z_POINTS];

    /* ASE: n_ase spectral slots, forward and backward */
    int     n_ase;
    double  ase_lambda[EDFA_MAX_ASE_SLOTS];
    double  ase_fwd[EDFA_MAX_ASE_SLOTS][EDFA_MAX_Z_POINTS];
    double  ase_bwd[EDFA_MAX_ASE_SLOTS][EDFA_MAX_Z_POINTS];

    /* Population inversion */
    double* N1;           /* Ground state population [m^-3] */
    double* N2;           /* Excited state population [m^-3] */
    double  N_total;      /* Total Er3+ density [m^-3] */

    /* Cross-sections at signal and pump wavelengths */
    double sig_abs_s[EDFA_MAX_CHANNELS];
    double sig_ems_s[EDFA_MAX_CHANNELS];
    double sig_abs_p;
    double sig_ems_p;

    /* Overlap factors */
    double Gamma_s;
    double Gamma_p;

    /* Physical constants */
    double alpha_bg;      /* Background loss [m^-1] */
    double tau;           /* Upper state lifetime [s] */
    double A_eff;         /* Effective area [m^2] */

} EDFAGilesState;

/*===========================================================================
 * L1: EDFA Simulation Result
 *===========================================================================*/

typedef struct {
    double total_gain_db;
    double total_gain_linear;
    double noise_figure_db;
    double noise_figure_linear;
    double output_signal_power_dbm;
    double output_signal_power_w;
    double total_ase_power_dbm;
    double total_ase_power_w;
    double residual_pump_mw;
    double power_conversion_efficiency;
    double osnr_01nm_db;
    double avg_inversion;
    double gain_flatness_db;
    int    converged;
    int    iterations;
} EDFAResult;

/*===========================================================================
 * L5: EDFA API
 *===========================================================================*/

/*
 * Initialize EDFA parameters with typical values for a C-band booster
 * amplifier: 20 dB gain, 20 dBm output, 980 nm pumping, 15 m EDF length.
 */
void edfa_params_init_booster(EDFAParams* ep);

/*
 * Initialize EDFA parameters for a low-noise pre-amplifier:
 * 30 dB gain, low NF (< 5 dB), 980 nm pumping, optimized length.
 */
void edfa_params_init_preamp(EDFAParams* ep);

/*
 * Initialize EDFA parameters for an in-line amplifier:
 * moderate gain (15-20 dB), optimized for cascaded operation.
 */
void edfa_params_init_inline(EDFAParams* ep);

/*
 * Allocate and initialize a Giles model state.
 * Returns 0 on success, -1 on failure.
 */
int edfa_giles_init(EDFAGilesState* gs, const EDFAParams* ep,
    int nz, int nch, int n_ase);

/*
 * Free memory associated with a Giles model state.
 */
void edfa_giles_free(EDFAGilesState* gs);

/*===========================================================================
 * L3: Rate Equation -- Two-Level Model
 *
 * For 980 nm pumping of EDFA (3-level system simplified to effective
 * 2-level due to fast non-radiative decay from 4I_11/2 to 4I_13/2):
 *
 * dN2/dt = (sigma_abs_p * Gamma_p * Pp / (h*nu_p*A_eff)) * N1
 *        + sum_k (sigma_abs_s(k)*Gamma_s*Ps(k)/(h*nu_s(k)*A_eff)) * N1
 *        - sum_k (sigma_ems_s(k)*Gamma_s*Ps(k)/(h*nu_s(k)*A_eff)) * N2
 *        - N2 / tau
 *        - C_up * N2^2
 *
 * N1 = N_t - N2
 *===========================================================================*/

/*
 * Compute steady-state N2 from local optical powers (no upconversion).
 * N2/N_t = [W_p + sum(W_abs_s(k))] / [W_p + sum(W_abs_s(k)+W_ems_s(k))
 *                                      + 1/tau]
 * where W_* = sigma_* * Gamma_* * P_* / (h*nu_* * A_eff)
 *
 * Returns N2/N_t (population inversion fraction, 0 to 1).
 */
double edfa_steady_state_inversion(
    double Pp, double pump_freq,
    const double* Ps, const double* sig_freq, int nch,
    double sig_abs_p, double sig_ems_p,
    const double* sig_abs_s, const double* sig_ems_s,
    double Gamma_p, double Gamma_s, double A_eff,
    double tau, double N_total);

/*
 * Compute steady-state inversion including cooperative upconversion.
 * Solves quadratic: C_up * N2^2 + (1/tau + W_tot) * N2 - W_abs_tot * N_t = 0
 */
double edfa_steady_state_inversion_upc(
    double Pp, double pump_freq,
    const double* Ps, const double* sig_freq, int nch,
    double sig_abs_p, double sig_ems_p,
    const double* sig_abs_s, const double* sig_ems_s,
    double Gamma_p, double Gamma_s, double A_eff,
    double tau, double N_total, double C_up);

/*===========================================================================
 * L5: Giles Model Propagation -- ODE Right-Hand Side
 *
 * The Giles propagation equations:
 *
 * dPp^+/dz = +/- Gamma_p * (sigma_ems_p * N2 - sigma_abs_p * N1) * Pp^+
 *            -/+ alpha_bg * Pp^+
 *
 * dPs(k)/dz = (sigma_ems_s(k) * N2 - sigma_abs_s(k) * N1) * Gamma_s * Ps(k)
 *             - alpha_bg * Ps(k)
 *
 * dPase^+(k)/dz = (sigma_ems_s(k)*N2 - sigma_abs_s(k)*N1)*Gamma_s * Pase^+(k)
 *               + 2 * sigma_ems_s(k) * N2 * Gamma_s * h*nu_s(k) * Delta_nu
 *               - alpha_bg * Pase^+(k)
 *
 * dPase^-(k)/dz = -(sigma_ems_s(k)*N2 - sigma_abs_s(k)*N1)*Gamma_s * Pase^-(k)
 *               - 2 * sigma_ems_s(k) * N2 * Gamma_s * h*nu_s(k) * Delta_nu
 *               + alpha_bg * Pase^-(k)
 *
 * The factor 2 accounts for two polarization modes of ASE.
 *===========================================================================*/

/*
 * Compute the derivatives at a single z-point for the Giles model.
 * dpdz[0] = dPp_fwd/dz (if forward pump)
 * dpdz[1] = dPp_bwd/dz (if backward pump)
 * dpdz[2..2+nch-1] = dPs(k)/dz for each signal channel
 * dpdz[2+nch..] = dPase(k)/dz for forward ASE, then backward ASE
 */
void edfa_giles_derivatives(double z,
    const double* y, double* dydz, int ny,
    const EDFAGilesState* gs);

/*
 * Compute the gain/loss coefficient g*(z) = Gamma_s*(sigma_ems*N2-sigma_abs*N1)
 * at position z for a given wavelength.
 */
double edfa_gain_coefficient_at_z(const EDFAGilesState* gs,
    double z, double sigma_abs, double sigma_ems);

/*===========================================================================
 * L5: Runge-Kutta 4th Order Solver
 *
 * Classic RK4 method applied to the Giles propagation equations.
 * For two-point boundary value problems (backward pump), a shooting
 * method is used.
 *===========================================================================*/

/*
 * Single RK4 step: y_{n+1} = y_n + (h/6)*(k1 + 2*k2 + 2*k3 + k4)
 * Returns the number of steps taken (usually 1).
 */
int edfa_rk4_step(double* y, int ny, double z, double dz,
    void (*f)(double, const double*, double*, int, const EDFAGilesState*),
    const EDFAGilesState* gs);

/*
 * Forward integration of the Giles model from z=0 to z=L.
 * Integrates forward pump and signal (forward propagating).
 * Returns 0 on success.
 */
int edfa_giles_integrate_forward(EDFAGilesState* gs);

/*
 * Shooting method for two-point boundary value problem.
 * Pump at z=0 (forward) and/or z=L (backward).
 * Signal at z=0, ASE generated bidirectionally.
 * Uses iterative adjustment of backward fields at z=L.
 *
 * Returns 0 if converged within max_iter, -1 otherwise.
 */
int edfa_giles_shooting_solve(EDFAGilesState* gs,
    int max_iter, double tolerance);

/*===========================================================================
 * L6: Complete EDFA Simulation
 *===========================================================================*/

/*
 * Simulate a complete EDFA given input parameters.
 * This function sets up the Giles state, runs the shooting solver,
 * and computes all output metrics (gain, NF, ASE, OSNR, etc.).
 *
 * Returns 0 on success.
 */
int edfa_simulate(const EDFAParams* ep, const OAOperPoint* op,
    EDFAResult* result);

/*
 * Compute noise figure from the Giles solution using:
 * NF(z) = (P_ase^+(z) / (h*nu*Delta_nu)) / G(z) + 1/G(z)
 * where G(z) is the signal gain from 0 to z.
 */
double edfa_noise_figure_from_ase(const EDFAGilesState* gs,
    int signal_channel, double delta_nu);

/*
 * Compute gain spectrum: G(lambda) for a range of wavelengths.
 * This evaluates gain across n_lambda points by solving the
 * steady-state inversion and propagating a probe signal.
 */
int edfa_gain_spectrum(const EDFAParams* ep, const OAOperPoint* op,
    const double* probe_wavelengths, int n_lambda,
    double* gain_spectrum_db);

/*
 * Compute saturation curve: G(P_in) for given pump power.
 * Evaluates gain for a range of input powers from P_min to P_max.
 */
int edfa_saturation_curve(const EDFAParams* ep, double pump_mw,
    double p_in_min_dbm, double p_in_max_dbm, int n_points,
    double* p_in_dbm, double* gain_db, double* p_out_dbm);

/*
 * Optimize fiber length for maximum gain or minimum NF
 * given fixed pump power and input signal.
 * criterion: 0 = max gain, 1 = min NF, 2 = max PCE
 */
double edfa_optimize_length(const EDFAParams* ep, const OAOperPoint* op,
    double l_min, double l_max, double l_step, int criterion);

/*
 * Compute transient gain response to a step change in input power.
 * dN2/dt = -N2/tau - (sigma_ems*Gamma_s*Ps/(h*nu*A_eff))*N2
 *          + (sigma_abs_p*Gamma_p*Pp/(h*nu_p*A_eff))*(N_t - N2)
 * Returns the gain at time t after the step.
 */
double edfa_transient_gain(const EDFAParams* ep,
    double Pp, double Ps_initial, double Ps_final,
    double t, double* N2_t);

#ifdef __cplusplus
}
#endif

#endif /* EDFA_H */
