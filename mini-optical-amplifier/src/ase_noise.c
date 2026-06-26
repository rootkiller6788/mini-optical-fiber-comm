/**
 * @file ase_noise.c
 * @brief ASE noise models, beat noise analysis, OSNR, BER estimation
 * Ref: Olsson, JLT 1989; Desurvire "EDFA" 1994 Ch.2,6; Agrawal Ch.6.2
 * Knowledge: L1(ASE PSD), L2(beat noise), L4(quantum NF limit),
 *   L5(NF measurement), L6(ASE accumulation), L7(OSNR/BER)
 */

#include "ase_noise.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int ase_spectrum_init(ASESpectrum* spec,
    double freq_min, double freq_max, int num_points) {
    int i;
    if (!spec || num_points < 2 || freq_min >= freq_max) return -1;
    memset(spec, 0, sizeof(ASESpectrum));
    spec->num_points = num_points;
    spec->freq_min = freq_min;
    spec->freq_max = freq_max;
    spec->freq_step = (freq_max - freq_min) / (double)(num_points - 1);
    spec->frequencies = (double*)malloc((size_t)num_points * sizeof(double));
    spec->wavelengths = (double*)malloc((size_t)num_points * sizeof(double));
    spec->ase_psd_per_pol = (double*)malloc((size_t)num_points * sizeof(double));
    spec->ase_total_psd = (double*)malloc((size_t)num_points * sizeof(double));
    spec->gain_spectrum_linear = (double*)malloc((size_t)num_points * sizeof(double));
    if (!spec->frequencies || !spec->wavelengths || !spec->ase_psd_per_pol
        || !spec->ase_total_psd || !spec->gain_spectrum_linear) {
        ase_spectrum_free(spec); return -1;
    }
    for (i = 0; i < num_points; i++) {
        spec->frequencies[i] = freq_min + i * spec->freq_step;
        spec->wavelengths[i] = OA_C_LIGHT / spec->frequencies[i];
        spec->ase_psd_per_pol[i] = 0.0;
        spec->ase_total_psd[i] = 0.0;
        spec->gain_spectrum_linear[i] = 1.0;
    }
    spec->two_polarizations = 1;
    return 0;
}

void ase_spectrum_free(ASESpectrum* spec) {
    if (!spec) return;
    free(spec->frequencies); spec->frequencies = NULL;
    free(spec->wavelengths); spec->wavelengths = NULL;
    free(spec->ase_psd_per_pol); spec->ase_psd_per_pol = NULL;
    free(spec->ase_total_psd); spec->ase_total_psd = NULL;
    free(spec->gain_spectrum_linear); spec->gain_spectrum_linear = NULL;
    spec->num_points = 0;
}

double ase_psd_per_polarization(double n_sp, double freq_hz,
    double gain_linear) {
    if (n_sp < 1.0) n_sp = 1.0;
    return n_sp * OA_H_PLANCK * freq_hz * (gain_linear - 1.0);
}

double ase_total_power(const ASESpectrum* spec) {
    int i;
    double total = 0.0;
    if (!spec || spec->num_points < 2) return 0.0;
    for (i = 0; i < spec->num_points - 1; i++) {
        double avg_psd = (spec->ase_total_psd[i] + spec->ase_total_psd[i + 1]) / 2.0;
        double df = spec->frequencies[i + 1] - spec->frequencies[i];
        total += avg_psd * df;
    }
    return total;
}

double ase_ase_beat_noise_var(double responsivity,
    double ase_psd, double optical_bw_hz, double electrical_bw_hz) {
    return 4.0 * responsivity * responsivity * ase_psd * ase_psd
        * optical_bw_hz * electrical_bw_hz;
}

double sig_ase_beat_noise_var(double responsivity,
    double gain_linear, double signal_power_w,
    double ase_psd, double electrical_bw_hz) {
    return 4.0 * responsivity * responsivity * gain_linear
        * signal_power_w * ase_psd * electrical_bw_hz;
}

double shot_noise_var(double responsivity,
    double gain_linear, double signal_power_w,
    double ase_total_power, double electrical_bw_hz) {
    double I = responsivity * (gain_linear * signal_power_w + ase_total_power);
    return 2.0 * OA_E_CHARGE * I * electrical_bw_hz;
}

double thermal_noise_var(double temperature_k,
    double electrical_bw_hz, double load_resistance) {
    if (load_resistance <= 0.0) return 0.0;
    return 4.0 * OA_K_BOLTZMANN * temperature_k * electrical_bw_hz
        / load_resistance;
}

void ase_beat_noise_analysis(ASEBeatNoise* bn,
    double responsivity, double gain_linear,
    double signal_power_w, double ase_psd,
    double optical_bw_hz, double electrical_bw_hz,
    double temperature_k, double load_resistance) {
    if (!bn) return;
    memset(bn, 0, sizeof(ASEBeatNoise));
    bn->responsivity = responsivity;
    bn->optical_filter_bw_hz = optical_bw_hz;
    bn->electrical_filter_bw_hz = electrical_bw_hz;
    bn->signal_ase_beat_var = sig_ase_beat_noise_var(responsivity,
        gain_linear, signal_power_w, ase_psd, electrical_bw_hz);
    bn->ase_ase_beat_var = ase_ase_beat_noise_var(responsivity,
        ase_psd, optical_bw_hz, electrical_bw_hz);
    bn->shot_noise_var = shot_noise_var(responsivity,
        gain_linear, signal_power_w,
        ase_psd * optical_bw_hz, electrical_bw_hz);
    bn->thermal_noise_var = thermal_noise_var(temperature_k,
        electrical_bw_hz, load_resistance);
    bn->total_noise_var = bn->signal_ase_beat_var + bn->ase_ase_beat_var
        + bn->shot_noise_var + bn->thermal_noise_var;
    {
        double I_sig = responsivity * gain_linear * signal_power_w;
        bn->electrical_snr = (bn->total_noise_var > 0.0)
            ? (I_sig * I_sig) / bn->total_noise_var : 0.0;
    }
    bn->optical_snr_01nm_db = oa_linear_to_db(
        oa_compute_osnr(signal_power_w, gain_linear,
            ase_psd / (OA_H_PLANCK * OA_FREQ_1550NM * (gain_linear - 1.0 + 1e-20)),
            OA_FREQ_1550NM, OA_OSNR_REF_BW_HZ));
}

double ase_noise_figure_optical(double ase_power_w,
    double gain_linear, double freq_hz, double optical_bw_hz) {
    double h_nu, term1, term2;
    if (gain_linear < 1.0 || optical_bw_hz <= 0.0) return 100.0;
    h_nu = OA_H_PLANCK * freq_hz;
    term1 = ase_power_w / (h_nu * (gain_linear - 1.0) * optical_bw_hz);
    term2 = 1.0 / gain_linear;
    return term1 + term2;
}

double ase_noise_figure_electrical(double sig_ase_noise_var,
    double responsivity, double gain_linear,
    double signal_power_w, double electrical_bw_hz) {
    double denom;
    if (gain_linear <= 1.0 || responsivity <= 0.0 || electrical_bw_hz <= 0.0
        || signal_power_w <= 0.0) return 100.0;
    denom = 2.0 * OA_E_CHARGE * responsivity * gain_linear
        * signal_power_w * electrical_bw_hz * (gain_linear - 1.0);
    return (denom > 0.0) ? sig_ase_noise_var / denom : 100.0;
}

void osnr_measure_init(OSNRMeasurement* om,
    double signal_power_w, double ase_power_in_ref_bw,
    double signal_wavelength, double ref_bw_hz) {
    if (!om) return;
    memset(om, 0, sizeof(OSNRMeasurement));
    om->signal_power_w = signal_power_w;
    om->ase_power_in_ref_bw = ase_power_in_ref_bw;
    om->signal_wavelength = signal_wavelength;
    om->ref_bandwidth_hz = (ref_bw_hz > 0.0) ? ref_bw_hz : OA_OSNR_REF_BW_HZ;
    om->ref_bandwidth_nm = om->ref_bandwidth_hz * signal_wavelength
        * signal_wavelength / OA_C_LIGHT;
    om->osnr_linear = (ase_power_in_ref_bw > 0.0)
        ? signal_power_w / ase_power_in_ref_bw : 1e10;
    om->osnr_db = 10.0 * log10(om->osnr_linear);
}

double osnr_cascaded(const double* osnr_linear, int num_amplifiers) {
    int i;
    double inv_sum = 0.0;
    if (!osnr_linear || num_amplifiers <= 0) return 0.0;
    for (i = 0; i < num_amplifiers; i++) {
        if (osnr_linear[i] > 0.0) inv_sum += 1.0 / osnr_linear[i];
    }
    return (inv_sum > 0.0) ? 1.0 / inv_sum : 0.0;
}

static double my_erfc(double x) {
    /* Abramowitz & Stegun 7.1.26 approximation for erfc */
    double t, p, a1, a2, a3, a4, a5;
    if (x < 0.0) return 2.0 - my_erfc(-x);
    p = 0.3275911;
    a1 = 0.254829592; a2 = -0.284496736;
    a3 = 1.421413741; a4 = -1.453152027; a5 = 1.061405429;
    t = 1.0 / (1.0 + p * x);
    return (a1*t + a2*t*t + a3*t*t*t + a4*t*t*t*t + a5*t*t*t*t*t)
        * exp(-x * x);
}

double ber_from_osnr_ook(double osnr_linear,
    double ref_bw_hz, double electrical_bw_hz) {
    double Q;
    if (osnr_linear <= 0.0) return 0.5;
    if (ref_bw_hz <= 0.0) ref_bw_hz = OA_OSNR_REF_BW_HZ;
    Q = sqrt(osnr_linear * ref_bw_hz / (2.0 * electrical_bw_hz));
    return 0.5 * my_erfc(Q / sqrt(2.0));
}

double osnr_required_for_ber(double target_ber,
    double ref_bw_hz, double electrical_bw_hz) {
    double Q_req;
    if (target_ber <= 0.0 || target_ber >= 0.5) return 100.0;
    /* Approximate inverse erfc: Q ~ sqrt(2)*erfc_inv(2*BER) */
    if (target_ber > 1e-3) Q_req = 3.0;
    else if (target_ber > 1e-6) Q_req = 4.75;
    else if (target_ber > 1e-9) Q_req = 6.0;
    else if (target_ber > 1e-12) Q_req = 7.0;
    else Q_req = 8.0;
    if (ref_bw_hz <= 0.0) ref_bw_hz = OA_OSNR_REF_BW_HZ;
    return Q_req * Q_req * electrical_bw_hz / ref_bw_hz;
}

double q_factor_from_osnr(double osnr_linear,
    double ref_bw_hz, double electrical_bw_hz) {
    if (osnr_linear <= 0.0) return 0.0;
    if (ref_bw_hz <= 0.0) ref_bw_hz = OA_OSNR_REF_BW_HZ;
    return sqrt(osnr_linear * ref_bw_hz / electrical_bw_hz);
}

double pdg_penalty_db(double pdg_linear) {
    if (pdg_linear <= 0.0 || pdg_linear >= 1.0) return 0.0;
    return 10.0 * log10((1.0 + pdg_linear) / (1.0 - pdg_linear));
}
