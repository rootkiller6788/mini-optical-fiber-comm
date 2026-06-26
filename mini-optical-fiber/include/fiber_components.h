/**
 * fiber_components.h — Optical Communication Component Models
 *
 * Models for:
 *   - Laser diode (rate equations)
 *   - Mach-Zehnder modulator
 *   - Photodetector (PIN and APD)
 *   - EDFA (Giles model)
 *   - Optical filters
 *   - Passive components (couplers, splitters, circulators)
 *
 * Reference: Agrawal "Fiber-Optic Communication Systems" (5th Ed, 2021), Ch. 3-5
 *            Coldren et al., "Diode Lasers and Photonic Integrated Circuits"
 *
 * L1 (Definitions): Component specs and performance metrics
 * L2 (Core Concepts): Rate equations, electro-optic modulation, photodetection
 * L6 (Canonical Problems): MZM transfer function, EDFA gain saturation
 */

#ifndef FIBER_COMPONENTS_H
#define FIBER_COMPONENTS_H

#include "fiber_types.h"

/* ========================================================================
 * LASER DIODE
 * ======================================================================== */

/** Rate equation model for semiconductor laser */
typedef struct {
    double N;               /**< Carrier density [cm^(-3)] */
    double S;               /**< Photon density [cm^(-3)] */
    double N_tr;            /**< Transparency carrier density */
    double N_th;            /**< Threshold carrier density */
    double tau_N;           /**< Carrier lifetime [ns] */
    double tau_p;           /**< Photon lifetime [ps] */
    double v_g;             /**< Group velocity [cm/s] */
    double Gamma;           /**< Confinement factor */
    double g0;              /**< Differential gain [cm^3/s] */
    double beta_sp;         /**< Spontaneous emission factor */
    double V_active;        /**< Active region volume [cm^3] */
} LaserRateEq;

/** Solve steady-state laser rate equations for given injection current */
int laser_steady_state(const LaserRateEq *params, double I_mA,
                        double *N_out, double *S_out);

/**
 * Compute laser output power from photon density.
 *
 * P_out = η_d·(h·ν)·(V_active·S/Γ)·v_g·α_m
 * where η_d is differential quantum efficiency.
 */
double laser_output_power(const LaserRateEq *params, double S,
                           double wavelength_nm, double eta_d);

/** Compute laser threshold current */
double laser_threshold_current(const LaserRateEq *params);

/** Compute laser RIN spectrum: RIN(f) */
double laser_rin_spectrum(const LaserRateEq *params, double freq_GHz,
                           double I_mA);

/** Compute laser frequency chirp under modulation
 *  Δν = (α_H/4π) · d(ln P)/dt  (Henry's linewidth enhancement formula) */
double laser_frequency_chirp(double alpha_H, double dP_dt_mW_ns,
                              double P_mW);

/** Compute Schawlow-Townes linewidth: Δν = (π·h·ν·(Δν_c)^2)/P_out */
double schawlow_townes_linewidth(double freq_THz, double cavity_bw_MHz,
                                  double P_out_mW);

/* ========================================================================
 * MACH-ZEHNDER MODULATOR
 * ======================================================================== */

/**
 * MZM transfer function (push-pull configuration).
 *
 * P_out / P_in = cos^2( π·V(t) / (2·V_π) )
 *
 * For chirp parameter α, the output field is:
 *   E_out = E_in · cos(π·V/(2V_π)) · exp(i·π·V·α/(2V_π))
 */
double mzm_intensity_transfer(double V_applied, double V_pi, double V_bias);

/** MZM output field (complex, including chirp) */
ComplexField mzm_field_transfer(const ComplexField E_in,
                                 double V_applied, double V_pi,
                                 double V_bias, double alpha_chirp);

/** Compute extinction ratio from MZM bias imbalance */
double mzm_extinction_ratio(double V_bias, double V_pi);

/** Compute MZM induced chirp factor */
double mzm_chirp_parameter(double V_pi_arm1, double V_pi_arm2);

/** Design MZM bias points: quad, null, peak */
double mzm_bias_quadrature(double V_pi);
double mzm_bias_null(double V_pi);
double mzm_bias_peak(double V_pi);

/** IQ modulator: combine two MZMs in quadrature */
ComplexField iq_modulator_output(const ComplexField E_in,
                                  double V_I, double V_Q,
                                  double V_pi, double V_bias);

/* ========================================================================
 * PHOTODETECTOR
 * ======================================================================== */

/**
 * Photocurrent: I_ph = R · P_in
 * where R = η·q/(h·ν) [A/W], η is quantum efficiency
 */
double photocurrent(double optical_power_mW, double responsivity_AW);

/** PIN photodetector SNR considering shot noise and thermal noise */
double pin_snr(double optical_power_mW, double responsivity_AW,
                double bandwidth_GHz, double thermal_noise_pA_per_sqrtHz,
                double temperature_K);

/** APD photodetector SNR considering multiplication noise */
double apd_snr(double optical_power_mW, double responsivity_AW,
                double M_gain, double k_eff,
                double bandwidth_GHz, double thermal_noise_pA_per_sqrtHz,
                double temperature_K);

/** Compute APD optimal gain for maximal SNR */
double apd_optimal_gain(double k_eff, double thermal_noise_pA_per_sqrtHz,
                         double optical_power_mW, double bandwidth_GHz,
                         double responsivity_AW, double e_charge);

/** Shot noise variance: σ_shot^2 = 2·q·I_ph·Δf */
double shot_noise_variance(double photocurrent_A, double bandwidth_GHz);

/** Thermal noise variance: σ_th^2 = 4·k_B·T·Δf / R_L */
double thermal_noise_variance(double temperature_K, double bandwidth_GHz,
                               double load_resistance_ohm);

/** Beat noise between signal and LO (coherent detection):
 *  I_sig = 2R·sqrt(P_sig·P_LO)·cos(Δω·t + Δφ) */
double coherent_beat_current(double P_sig_mW, double P_LO_mW,
                              double responsivity_AW);

/** Compute responsivity from quantum efficiency */
double responsivity_from_qe(double quantum_efficiency, double wavelength_nm);

/** Quantum efficiency from responsivity */
double qe_from_responsivity(double responsivity_AW, double wavelength_nm);

/* ========================================================================
 * EDFA (Erbium-Doped Fiber Amplifier)
 * ======================================================================== */

/**
 * Giles EDFA model.
 *
 * Gain G(λ) = exp( g(λ)·L )
 * g(λ) = Γ_s(λ)·[ σ_e(λ)·N2 - σ_a(λ)·N1 ]
 *
 * Saturation: G = G0 · exp( -(G-1)·P_in / (G·P_sat) )
 */
double edfa_gain_saturated(double G0_linear, double P_in_mW,
                            double P_sat_mW);

/** EDFA gain in dB */
double edfa_gain_db_saturated(double G0_db, double P_in_dBm,
                               double P_sat_dBm);

/** Compute ASE noise power from EDFA */
double edfa_ase_power(double G_linear, double n_sp, double h,
                       double nu_THz, double bandwidth_GHz);

/** ASE noise power in dBm */
double edfa_ase_power_dbm(double G_db, double n_sp,
                            double wavelength_nm, double bandwidth_nm);

/** Compute EDFA noise figure from n_sp: NF = 2·n_sp (high gain limit) */
double edfa_noise_figure(double n_sp);

/** Compute n_sp from noise figure: n_sp = NF/2 */
double edfa_n_sp(double noise_figure_db);

/** Compute OSNR after N amplifiers */
double osnr_after_N_amplifiers(double P_sig_dBm, double NF_db, double N_span,
                                 double h, double nu_THz, double bw_nm);

/** Compute optimal EDFA gain per span for max OSNR */
double edfa_optimal_span_gain(double span_loss_dB, double NF_db,
                               double P_sig_max_dBm);

/**
 * EDFA spectral gain shape (Giles parameters).
 *
 * Approximate gain tilt in C-band: typically 0.5-1.0 dB change
 * across 1530-1565 nm band.
 */
typedef struct {
    double *wavelengths_nm;
    double *gain_cross_section;   /**< σ_e(λ) [m^2] */
    double *absorption_cross_section; /**< σ_a(λ) [m^2] */
    int N_points;
    double gain_tilt_db;          /**< Gain tilt across band [dB] */
    double peak_wavelength_nm;
} EDFASpectrum;

/** Initialize EDFA spectrum with standard Giles parameters */
void edfa_spectrum_init(EDFASpectrum *spec, double *wl_nm, int N);

/** Compute gain at specific wavelength */
double edfa_gain_at_wavelength(const EDFASpectrum *spec, double wl_nm,
                                double N2, double N_total,
                                double Gamma_s, double L_m);

/* ========================================================================
 * OPTICAL FILTERS
 * ======================================================================== */

/**
 * Optical filter transfer function.
 *
 * Gaussian:    H(f) = exp( -ln(2)·((f-f0)/Δf)^(2m) )
 * Super-Gaussian order m controls roll-off steepness
 */
double optical_filter_transfer(double freq_GHz, double center_GHz,
                                double bw_3dB_GHz, double order_m);

/** Apply optical filter to spectrum (in-place) */
void optical_filter_apply(OpticalSpectrum *spec, double center_freq_THz,
                           double bw_3dB_GHz, double order_m);

/** Fiber Bragg Grating (FBG) reflection spectrum */
double fbg_reflectivity(double wavelength_nm, double bragg_wavelength_nm,
                         double delta_n, double grating_length_mm,
                         int N_periods);

/** FBG bandwidth estimate */
double fbg_bandwidth(double bragg_wavelength_nm, double delta_n,
                      int N_periods);

/** Arrayed Waveguide Grating (AWG) channel transfer */
double awg_channel_transfer(double freq_GHz, int channel_num,
                             double channel_spacing_GHz,
                             double bw_per_channel_GHz);

/** AWG free spectral range */
double awg_fsr(double channel_spacing_GHz, int N_channels);

/** Insertion loss of optical filter */
double filter_insertion_loss(double P_in_mW, double P_out_mW);

/* ========================================================================
 * PASSIVE COMPONENTS
 * ======================================================================== */

/** 3 dB coupler (50/50 splitter) */
void coupler_3dB(ComplexField E1_in, ComplexField E2_in,
                  ComplexField *E1_out, ComplexField *E2_out);

/** Directional coupler with arbitrary coupling ratio κ */
void directional_coupler(ComplexField E1_in, ComplexField E2_in,
                          double kappa, /**< Power coupling ratio */
                          ComplexField *E1_out, ComplexField *E2_out);

/** Optical circulator (3-port): 1→2, 2→3, 3→1 */
void optical_circulator(ComplexField E1, ComplexField E2, ComplexField E3,
                         ComplexField *E_out1, ComplexField *E_out2,
                         ComplexField *E_out3, double insertion_loss_dB);

/** Variable optical attenuator (VOA) */
double voa_transfer(double attenuation_dB, ComplexField E_in,
                     ComplexField *E_out);

#endif /* FIBER_COMPONENTS_H */
