#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L8: Neural network-based nonlinearity compensation potential gain */
double osd_nn_nlc_gain_dB(double launch_power_dBm, double optimal_launch_dBm) {
    /* Machine learning for fiber nonlinearity compensation */
    /* Gain compared to digital back-propagation (DBP) */
    /* Most beneficial at high launch powers where nonlinearity dominates */
    double delta_P=launch_power_dBm-optimal_launch_dBm;
    return 0.5*delta_P*delta_P/10;
}

/* L9: Quantum dot laser: sub-threshold linewidth vs QW laser */
double osd_qdot_linewidth_improvement(double QW_linewidth_MHz) {
    /* Quantum dot lasers have near-zero linewidth enhancement factor */
    /* alpha_H ~ 0.5-1 for QD vs 3-5 for QW lasers */
    /* Linewidth reduction: (1+alpha_QD^2)/(1+alpha_QW^2) ~ 10-50x */
    double alpha_QW=4,alpha_QD=0.8;
    return QW_linewidth_MHz*(1+alpha_QD*alpha_QD)/(1+alpha_QW*alpha_QW);
}

/* L9: Integrated photonics: micro-ring weight bank for matrix multiplication */
double osd_mrr_weight_bank_power_W(int N_inputs, int N_outputs, double power_per_ring_mW) {
    /* Photonic tensor cores using WDM + MRR weight banks */
    /* NxN matrix-vector multiplication in O(1) time */
    /* Power scales as O(N^2) for weight bank ring count */
    return N_inputs*N_outputs*power_per_ring_mW*1e-3;
}

/* L9: Thin-film lithium niobate (TFLN) modulator bandwidth potential */
double osd_tfln_modulator_bandwidth_GHz(double electrode_length_um) {
    /* TFLN: >100 GHz bandwidth demonstrated for MZI modulators */
    /* Voltage-length product V_pi*L < 2 V*cm achievable */
    /* Enables 200+ GBd operation for next-gen coherent transceivers */
    if(electrode_length_um<=0)return 50;
    return 200*1000/electrode_length_um;
}

/* L9: Plasmonic modulator: femtojoule-per-bit efficiency estimate */
double osd_plasmonic_modulator_energy_fJ_per_bit(double Vpi_V, double C_fF) {
    /* Plasmonic modulators: E = C*V^2/4 for NRZ switching */
    /* Ultra-compact (~10 um) enables sub-fJ/bit operation */
    /* Bandwidth > 500 GHz demonstrated (THz regime) */
    double E_J=0.25*C_fF*1e-15*Vpi_V*Vpi_V;
    return E_J*1e15;
}

