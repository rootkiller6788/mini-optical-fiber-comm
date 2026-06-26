/**
 * @file soa.h
 * @brief Semiconductor Optical Amplifier (SOA) modeling
 *
 * References:
 *   - Agrawal & Dutta, "Semiconductor Lasers", 2nd ed., 1993
 *   - Connelly, "Semiconductor Optical Amplifiers", 2002
 *   - Agrawal & Olsson, "Self-Phase Modulation and Spectral Broadening
 *     of Optical Pulses in Semiconductor Laser Amplifiers",
 *     IEEE J. Quantum Electron., vol. 25, no. 11, pp. 2297-2306, 1989
 *
 * Knowledge coverage:
 *   L1 - SOA structures: traveling-wave, Fabry-Perot, gain-clamped
 *   L2 - Carrier density rate equation, material gain
 *   L3 - Coupled carrier-photon rate equations
 *   L5 - SOA gain saturation, pattern effects, wavelength conversion
 *   L6 - XGM and XPM wavelength conversion in SOA
 *   L8 - SOA nonlinearities: FWM, SPM, XPM
 */

#ifndef SOA_H
#define SOA_H

#include "optical_amplifier.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L1: SOA Structure Types
 *===========================================================================*/

typedef enum {
    SOA_TYPE_TW = 0,      /* Traveling-wave SOA (AR-coated facets) */
    SOA_TYPE_FP,           /* Fabry-Perot SOA (residual reflectivity) */
    SOA_TYPE_GC,           /* Gain-clamped SOA (DFB/DBR grating) */
    SOA_TYPE_SLA           /* Semiconductor Laser Amplifier (generic) */
} SOAType;

/*===========================================================================
 * L1: SOA Parameter Structure
 *
 * Knowledge: SOA parameters include:
 *   - Active region dimensions (length, width, thickness)
 *   - Confinement factor (Gamma), typically 0.2-0.5
 *   - Differential gain coefficient a (m^2)
 *   - Transparency carrier density N0 (m^-3)
 *   - Facet reflectivities (R1, R2)
 *   - Linewidth enhancement factor alpha_H (Henry factor)
 *===========================================================================*/

typedef struct {
    /* Geometry */
    double length;               /* Active region length (m) */
    double width;                /* Active region width (m) */
    double thickness;            /* Active region thickness (m) */
    double confinement_factor;   /* Optical confinement factor Gamma */

    /* Material gain parameters */
    double differential_gain;    /* a = dg/dN (m^2) */
    double transparency_carrier_density; /* N0 (m^-3) */
    double nonlinear_gain_coeff; /* epsilon = dg/dS (m^3) - gain compression */
    double carrier_lifetime;     /* tau_c (s) - spontaneous carrier lifetime */
    double bimolecular_recomb_coeff; /* B (m^3/s) */
    double auger_recomb_coeff;   /* C (m^6/s) */

    /* Facets */
    double facet_reflectivity_1; /* R1 (input facet) */
    double facet_reflectivity_2; /* R2 (output facet) */
    double internal_loss;        /* alpha_int (m^-1) - waveguide loss */

    /* Spectral */
    double peak_wavelength;      /* lambda_peak (m) */
    double gain_bandwidth_3db;   /* Delta lambda (m) */

    /* Linewidth enhancement factor (Henry factor) */
    double alpha_henry;

    /* Operating conditions */
    double injection_current_ma; /* Bias current (mA) */
    double injection_current_a;  /* Bias current (A) */
    double transparency_current_ma; /* I0 (mA) - current for N = N0 */
    double temperature_k;

    SOAType type;
} SOAParams;

/*===========================================================================
 * L2: SOA Carrier and Gain Dynamics
 *
 * Knowledge: The carrier density N(t) in the SOA active region is
 * governed by the rate equation:
 *
 * dN/dt = I/(q*V_act) - R(N) - (Gamma*a*(N-N0)/(h*nu*A_c))*P
 *
 * where:
 *   I = injection current [A]
 *   V_act = active volume = L * W * d [m^3]
 *   R(N) = N/tau_c + B*N^2 + C*N^3 (recombination rate)
 *   P = optical power [W]
 *   A_c = cross-sectional area = W * d [m^2]
 *
 * Material gain: g_m(N) = a * (N - N0) / (1 + epsilon * S)
 * where S = P / (h*nu * v_g * A_c) is photon density.
 *===========================================================================*/

typedef struct {
    double carrier_density;      /* N (m^-3) */
    double carrier_density_0;    /* N at transparency (m^-3) */
    double photon_density;       /* S (m^-3) */
    double material_gain;        /* g_m (m^-1) */
    double modal_gain;           /* Gamma * g_m - alpha_int (m^-1) */
    double phase_change;         /* Delta phi due to carrier change (rad) */
    double chirp_hz;             /* Frequency chirp (Hz) */
} SOACarrierState;

/*===========================================================================
 * L2: SOA Simulation State
 *===========================================================================*/

#define SOA_MAX_Z  100
#define SOA_MAX_SIGNALS 8

typedef struct {
    SOAParams params;

    /* Spatial grid */
    int     nz;
    double  dz;
    double* z;

    /* Carrier density along the device */
    double* N_z;              /* N(z) [m^-3] */

    /* Optical fields */
    int     n_signals;
    double  signal_lambda[SOA_MAX_SIGNALS];
    double  signal_freq[SOA_MAX_SIGNALS];
    double  Ps_fwd[SOA_MAX_SIGNALS][SOA_MAX_Z];  /* Forward signal power */
    double  Ps_bwd[SOA_MAX_SIGNALS][SOA_MAX_Z];  /* Backward signal power */

    /* ASE */
    double  Pase_fwd[SOA_MAX_Z];   /* Total forward ASE */
    double  Pase_bwd[SOA_MAX_Z];   /* Total backward ASE */

    /* Phase */
    double  phase_fwd[SOA_MAX_SIGNALS][SOA_MAX_Z];
    double  phase_bwd[SOA_MAX_SIGNALS][SOA_MAX_Z];

    /* Internal values */
    double  active_volume;
    double  cross_section_area;

} SOAState;

/*===========================================================================
 * L1: SOA Simulation Result
 *===========================================================================*/

typedef struct {
    double fiber_to_fiber_gain_db;
    double chip_gain_db;
    double noise_figure_db;
    double output_power_dbm;
    double output_power_w;
    double saturation_output_power_3db_db;  /* Output power at which G=G0/2 */
    double saturation_input_power_3db_db;
    double ase_power_dbm;
    double osnr_01nm_db;
    double carrier_lifetime_effective_s;
    double phase_shift_rad;         /* Phase shift due to gain saturation */
    double chirp_hz;                /* Frequency chirp */
    int    converged;
} SOAResult;

/*===========================================================================
 * L5: SOA API
 *===========================================================================*/

/*
 * Initialize SOA parameters for a typical 1550 nm traveling-wave
 * InGaAsP/InP SOA: 1.5 mm cavity, 22 dB small-signal gain,
 * +13 dBm saturation output power.
 */
void soa_params_init_1550nm_tw(SOAParams* sp);

/*
 * Initialize SOA parameters for a 1310 nm SOA.
 */
void soa_params_init_1310nm_tw(SOAParams* sp);

/*
 * Allocate and initialize SOA simulation state.
 */
int soa_state_init(SOAState* ss, const SOAParams* sp,
    int nz, int n_signals);
void soa_state_free(SOAState* ss);

/*
 * Compute carrier recombination rate R(N).
 * R(N) = A_nr * N + B * N^2 + C * N^3
 * where A_nr = 1/tau_c (non-radiative), B (bimolecular), C (Auger).
 */
double soa_recombination_rate(double N, double A_nr, double B, double C);

/*
 * Compute material gain for given carrier density and photon density.
 * g_m = a * (N - N0) / (1 + epsilon * S)
 */
double soa_material_gain(double N, double S,
    double a, double N0, double epsilon);

/*
 * Compute steady-state carrier density at a given position.
 * Solves: I/(q*V) - R(N) - sum_k (Gamma*a*(N-N0)*P(k))/(h*nu(k)*A_c) = 0
 */
double soa_steady_state_carrier(const SOAParams* sp,
    double total_optical_power, double signal_wavelength);

/*
 * Compute SOA gain in the unsaturated (small-signal) regime.
 * G_ss = exp((Gamma * a * (N - N0) - alpha_int) * L)
 * where N is the carrier density at the given current without
 * stimulated emission.
 */
double soa_small_signal_gain_linear(const SOAParams* sp);

/*
 * Compute SOA gain considering saturation.
 * Using the analytic solution for a traveling-wave SOA:
 * dP/dz = (Gamma * g_m - alpha_int) * P
 *
 * For a simple model, the saturated gain G satisfies:
 * G = G0 * exp(-(G-1)*P_in / P_sat)
 * where P_sat = h*nu*A_c / (Gamma * a * tau_c)
 *
 * This transcendental equation is solved iteratively.
 */
double soa_saturated_gain_linear(const SOAParams* sp,
    double p_in_w, double signal_wavelength);

/*
 * Compute SOA noise figure.
 * NF = 2 * n_sp * chi
 * where n_sp = N / (N - N0) (population inversion factor)
 * chi = excess noise factor from facet reflectivities
 * For TW-SOA: chi ? 1, NF ? 6-8 dB (higher than EDFA).
 */
double soa_noise_figure(const SOAParams* sp, double carrier_density);

/*
 * Compute the 3-dB saturation output power.
 * P_sat^out = (h*nu*A_c/(Gamma*a*tau_c)) * ln(2) * G_0/(G_0-2)
 */
double soa_saturation_output_power_3db(const SOAParams* sp);

/*
 * Propagate optical fields through the SOA using position-dependent
 * carrier density and gain. Solves the coupled carrier-photon
 * equations iteratively.
 *
 * Knowledge: L6 - SOA gain dynamics including carrier depletion
 * along the device, which causes pattern-dependent gain in
 * high-speed systems.
 */
int soa_propagate(SOAState* ss, int max_iter, double tol);

/*
 * Complete SOA simulation.
 */
int soa_simulate(const SOAParams* sp, const OAOperPoint* op,
    SOAResult* result);

/*
 * Compute SOA carrier recovery time after gain saturation.
 * tau_eff = tau_c / (1 + P/P_sat)
 *
 * Knowledge: L6 - Pattern effects: slow carrier recovery (100-400 ps)
 * causes intersymbol interference at high bit rates (>10 Gb/s).
 */
double soa_carrier_recovery_time(const SOAParams* sp,
    double optical_power, double signal_wavelength);

/*
 * Cross-gain modulation (XGM) wavelength conversion in SOA.
 * A strong pump (CW signal at lambda_pump) modulates the carrier
 * density, which imprints the data on a CW probe at lambda_probe.
 *
 * Returns the converted signal power at the probe wavelength.
 *
 * Knowledge: L6 - XGM wavelength conversion, one of the key
 * all-optical signal processing functions of SOAs.
 */
int soa_xgm_wavelength_conversion(const SOAParams* sp,
    double pump_wavelength, double probe_wavelength,
    double pump_power_w, double probe_power_w,
    double* converted_power_w);

/*
 * Four-wave mixing (FWM) efficiency in SOA.
 * eta_FWM = P_FWM_out / (P_pump^2 * P_probe_in * G^3)
 *
 * Knowledge: L8 - FWM in SOA enables ultrafast wavelength conversion
 * and optical signal processing beyond the carrier recovery limit.
 */
double soa_fwm_efficiency(const SOAParams* sp,
    double pump_wavelength, double probe_wavelength,
    double pump_power_w);

/*
 * Compute chirp parameter (frequency shift) due to carrier density
 * modulation via the linewidth enhancement factor alpha_H:
 * Delta_nu(t) = (alpha_H / (4*pi)) * d(ln G(t))/dt
 */
double soa_chirp_from_gain(double alpha_henry, double dG_dt, double G);

#ifdef __cplusplus
}
#endif

#endif /* SOA_H */
