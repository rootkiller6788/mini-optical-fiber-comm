#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L5: Junction temperature from ambient and power dissipation */
double osd_junction_temperature_C(double T_ambient_C, double P_diss_W, double Rth_K_per_W) {
    return T_ambient_C+P_diss_W*Rth_K_per_W;
}

/* L5: TEC cooling capacity (Peltier effect) */
double osd_tec_cooling_capacity_W(double I_A, double alpha_V_per_K, double T_cold_K, double R_ohm, double Kth_W_per_K, double dT_K) {
    double Qc=alpha_V_per_K*T_cold_K*I_A-0.5*I_A*I_A*R_ohm-Kth_W_per_K*dT_K; return Qc>0?Qc:0;
}

/* L5: TEC coefficient of performance (COP) */
double osd_tec_cop(double Qc_W, double P_elec_W) {
    if(P_elec_W<=0)return 0; return Qc_W/P_elec_W;
}

/* L5: Laser wavelength thermal drift compensation lookup */
double osd_thermal_wavelength_compensation_mA(double delta_lambda_nm, double tuning_coeff_nm_per_mA) {
    if(tuning_coeff_nm_per_mA<=0)return 0; return delta_lambda_nm/tuning_coeff_nm_per_mA;
}

/* L6: Thermal crosstalk between adjacent lasers in array */
double osd_thermal_crosstalk_C(double P_diss_W, double Rth_shared_K_per_W) {
    return P_diss_W*Rth_shared_K_per_W;
}

/* L6: Heatsink thermal resistance from geometry (flat plate) */
double osd_heatsink_thermal_resistance_K_per_W(double area_cm2, double h_conv_W_per_m2K) {
    if(h_conv_W_per_m2K<=0||area_cm2<=0)return 100;
    return 1/(h_conv_W_per_m2K*area_cm2*1e-4);
}

/* L6: Fan cooling: convective coefficient vs airflow */
double osd_fan_convection_coeff_W_per_m2K(double airflow_m_per_s) {
    if(airflow_m_per_s<=0)return 5; return 10.45*airflow_m_per_s+10*sqrt(airflow_m_per_s);
}

/* L7: SFP+ module operating case temperature range */
int osd_sfp_plus_temp_check(double Tc_C) {
    return (Tc_C>=-5&&Tc_C<=70)?1:0;
}

/* L7: Industrial temperature range transceiver check (-40 to 85C) */
int osd_industrial_temp_check(double Tc_C) {
    return (Tc_C>=-40&&Tc_C<=85)?1:0;
}

