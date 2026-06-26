#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* ==================================================================
 * Advanced Detector Analysis
 * L3: Noise statistics, sensitivity analysis
 * L4: Shot noise limit, thermal noise limit
 * L5: APD optimization, gain selection
 * L6: Receiver sensitivity, BER vs power
 * L8: Optimal avalanche gain, excess noise trade-off
 * ================================================================== */

/* L3: Dark current density J_dark = I_dark / A */
double osd_pin_dark_current_density(const osd_pin_detector_t *pin, double A_cm2) {
        if (!pin || pin->active_diameter_um <= 0.0) return 0.0;
    double area;
        area = M_PI * (pin->active_diameter_um * 1e-4 / 2.0) *
               (pin->active_diameter_um * 1e-4 / 2.0);
        return pin->dark_current_na * 1e-9 / area;
}

/* L3: Wavelength-dependent responsivity R = eta*q*lambda/(h*c) */
double osd_pin_responsivity_wavelength(const osd_pin_detector_t *pin, double wl_nm) {
        if (!pin || wl_nm <= 0.0) return 0.0;
        return pin->quantum_efficiency * 1.602176634e-19 * wl_nm * 1e-9
               / (6.62607015e-34 * 2.99792458e8);
}

/* L3: Signal photocurrent I_sig = R * P_opt */
double osd_pin_signal_current(const osd_pin_detector_t *pin, double P_opt_w) {
        if (!pin) return 0.0;
        return pin->responsivity_a_w * P_opt_w;
}

/* L3: RMS noise current sqrt(2q*(I_ph+I_d)*BW + 4kT*BW/R_L) */
double osd_pin_rms_noise_current(const osd_pin_detector_t *pin, double BW_Hz, double T_K) {
        double I_ph, I_d, shot, therm;
        if (!pin || pin->load_resistance_ohm <= 0.0 || BW_Hz <= 0.0) return 0.0;
        I_ph = pin->responsivity_a_w * 1e-6;
        I_d = pin->dark_current_na * 1e-9;
        shot = 2.0 * 1.602176634e-19 * (I_ph + I_d) * BW_Hz;
        therm = 4.0 * 1.380649e-23 * T_K * BW_Hz / pin->load_resistance_ohm;
        return sqrt(shot + therm);
}

/* L3: Signal-to-noise ratio for PIN receiver */
double osd_pin_snr(const osd_pin_detector_t *pin, double P_opt_w, double BW_Hz, double T_K) {
        double I_sig, I_noise;
        if (!pin || BW_Hz <= 0.0) return 0.0;
        I_sig = pin->responsivity_a_w * P_opt_w;
        I_noise = osd_pin_rms_noise_current(pin, BW_Hz, T_K);
        if (I_noise <= 0.0) return 1e6;
        return (I_sig * I_sig) / (I_noise * I_noise);
}

/* L3: Receiver sensitivity for target BER (PIN) */
double osd_pin_sensitivity_ber(const osd_pin_detector_t *pin, double BW_Hz, double T_K, double BER_target) {
        double Q, I_noise, P_min;
        if (!pin || pin->responsivity_a_w <= 0.0 || BW_Hz <= 0.0) return -99.0;
        I_noise = osd_pin_rms_noise_current(pin, BW_Hz, T_K);
        Q = osd_q_from_ber(BER_target);
        P_min = Q * I_noise / pin->responsivity_a_w;
        return 10.0 * log10(P_min * 1e3);
}

/* L4: Shot-noise-limited SNR (ideal PIN) */
double osd_pin_shot_noise_limit_snr(const osd_pin_detector_t *pin, double P_opt_w, double BW_Hz) {
        double I_ph, shot_psd, snr;
        if (!pin || BW_Hz <= 0.0) return 100.0;
        I_ph = pin->responsivity_a_w * P_opt_w;
        shot_psd = 2.0 * 1.602176634e-19 * I_ph;
        snr = (I_ph * I_ph) / (shot_psd * BW_Hz);
        return 10.0 * log10(snr);
}

/* L4: Thermal-noise-limited SNR */
double osd_pin_thermal_noise_limit_snr(const osd_pin_detector_t *pin, double P_opt_w, double BW_Hz, double T_K) {
        double I_ph, therm_psd, snr;
        if (!pin || pin->load_resistance_ohm <= 0.0 || BW_Hz <= 0.0) return 100.0;
        I_ph = pin->responsivity_a_w * P_opt_w;
        therm_psd = 4.0 * 1.380649e-23 * T_K / pin->load_resistance_ohm;
        snr = (I_ph * I_ph) / (therm_psd * BW_Hz);
        return 10.0 * log10(snr);
}

/* L3: APD total RMS noise current including excess noise */
double osd_apd_noise_current(const osd_apd_t *apd, double P_opt_w, double BW_Hz, double T_K) {
        double I_ph_primary, I_dark_bulk, I_dark_surf;
        double shot_apd, shot_surf, therm, total_var;
        if (!apd || apd->load_resistance_ohm <= 0.0 || BW_Hz <= 0.0) return 0.0;
        I_ph_primary = apd->responsivity_m1_a_w * P_opt_w;
        I_dark_bulk = apd->dark_current_bulk_na * 1e-9;
        I_dark_surf = apd->dark_current_surface_na * 1e-9;
        shot_apd = 2.0 * 1.602176634e-19 * (I_ph_primary + I_dark_bulk)
                 * apd->gain_m * apd->gain_m * apd->excess_noise_factor * BW_Hz;
        shot_surf = 2.0 * 1.602176634e-19 * I_dark_surf * BW_Hz;
        therm = 4.0 * 1.380649e-23 * T_K * BW_Hz / apd->load_resistance_ohm;
        total_var = shot_apd + shot_surf + therm;
        return sqrt(total_var);
}

/* L3: APD signal-to-noise ratio */
double osd_apd_snr(const osd_apd_t *apd, double P_opt_w, double BW_Hz, double T_K) {
        double I_sig, I_noise;
        if (!apd) return 0.0;
        I_sig = apd->responsivity_m1_a_w * apd->gain_m * P_opt_w;
        I_noise = osd_apd_noise_current(apd, P_opt_w, BW_Hz, T_K);
        if (I_noise <= 0.0) return 1e6;
        return (I_sig * I_sig) / (I_noise * I_noise);
}

/* L3: APD SNR in dB */
double osd_apd_snr_db(const osd_apd_t *apd, double P_opt_w, double BW_Hz, double T_K) {
        double snr_lin = osd_apd_snr(apd, P_opt_w, BW_Hz, T_K);
        if (snr_lin <= 0.0) return -99.0;
        return 10.0 * log10(snr_lin);
}

/* L5: APD receiver sensitivity for target BER */
double osd_apd_sensitivity_ber(const osd_apd_t *apd, double BW_Hz, double T_K, double BER_target) {
        double Q, M, R1, I_noise_apd, P_min;
        if (!apd || apd->responsivity_m1_a_w <= 0.0) return -99.0;
        Q = osd_q_from_ber(BER_target);
        M = apd->gain_m;
        R1 = apd->responsivity_m1_a_w;
        double I_dark_total = apd->dark_current_total_na * 1e-9;
        I_noise_apd = osd_apd_noise_current(apd, 1e-6, BW_Hz, T_K);
        P_min = Q * I_noise_apd / (R1 * M);
        return 10.0 * log10(P_min * 1e3);
}

/* L6: Temperature-dependent APD gain */
double osd_apd_gain_temperature(const osd_apd_t *apd, double Tc) {
        if (!apd) return 1.0;
        return apd->gain_m * (1.0 + apd->temp_coeff_gain_percent / 100.0 * (Tc - 25.0));
}

/* L6: Temperature-dependent breakdown voltage */
double osd_apd_breakdown_temperature(const osd_apd_t *apd, double Tc) {
        if (!apd) return 60.0;
        return apd->breakdown_voltage_v + apd->temp_coeff_br_v_per_c * (Tc - 25.0);
}

/* L8: Si ionization coefficient ratio k = alpha/beta vs field */
double osd_apd_ionization_coefficient_ratio_si(const osd_apd_t *apd, double E_field_V_per_cm) {
        if (E_field_V_per_cm <= 0.0) return 0.02;
        return 0.02 * exp(-3.0e5 / E_field_V_per_cm);
}

/* L3: Wavelength-dependent quantum efficiency */
double osd_detector_quantum_efficiency_wavelength(double wl_nm, double Eg_eV) {
        double hc_over_q = 1240.0;
        if (wl_nm <= 0.0) return 0.0;
        if (hc_over_q / wl_nm < Eg_eV) return 0.0;
        return 0.90 * (1.0 - exp(-3.0));
}

/* L2: Long-wavelength cutoff lambda_c = hc/Eg */
double osd_detector_cutoff_wavelength(double Eg_eV) {
        if (Eg_eV <= 0.0) return 2000.0;
        return 1240.0 / Eg_eV;
}

/* L2: Optical absorption coefficient alpha vs wavelength */
double osd_detector_absorption_coefficient(double wl_nm, double Eg_eV) {
        double hnu = 1240.0 / wl_nm;
        if (hnu <= Eg_eV) return 0.0;
        return 1.0e4 * sqrt(hnu - Eg_eV);
}

/* L2: 1/e absorption depth = 1/alpha */
double osd_detector_absorption_depth(double wl_nm, double Eg_eV) {
        double alpha = osd_detector_absorption_coefficient(wl_nm, Eg_eV);
        if (alpha <= 0.0) return 1e6;
        return 1.0 / alpha;
}

/* L2: Carrier diffusion time across absorption region */
double osd_detector_diffusion_time(double W_um, double D_cm2_s) {
        if (D_cm2_s <= 0.0) return 1e6;
        return (W_um * 1e-4) * (W_um * 1e-4) / (2.0 * D_cm2_s);
}

/* L2: Carrier drift time in depletion region */
double osd_detector_drift_time(double W_um, double vsat_cm_s) {
        if (vsat_cm_s <= 0.0) return 1e6;
        return (W_um * 1e-4) / vsat_cm_s;
}
