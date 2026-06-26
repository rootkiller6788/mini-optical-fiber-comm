
#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

void osd_link_budget_init(osd_link_budget_t*b){
    if(!b)return;memset(b,0,sizeof(*b));
    b->fiber_attenuation_db_km=0.2;b->fiber_dispersion_ps_nm_km=17;
    b->connector_loss_db=1;b->splice_loss_db=0.5;b->aging_margin_db=3;b->repair_margin_db=1;
    b->total_passive_loss_db=b->connector_loss_db+b->splice_loss_db+b->splitter_loss_db;
    b->link_feasible=0;
}

double osd_link_total_loss(const osd_link_budget_t*b){
    if(!b)return 0;
    return b->fiber_length_km*b->fiber_attenuation_db_km+b->total_passive_loss_db;
}
double osd_received_power(const osd_link_budget_t*b){
    if(!b)return-99;
    return b->tx_power_dbm-osd_link_total_loss(b);
}
double osd_link_total_penalty(const osd_link_budget_t*b){
    if(!b)return 0;
    return b->dispersion_penalty_db+b->extinction_penalty_db+b->modal_noise_penalty_db+
           b->chirp_penalty_db+b->isi_penalty_db+b->crosstalk_penalty_db+
           b->aging_margin_db+b->repair_margin_db;
}
double osd_link_power_margin(const osd_link_budget_t*b){
    if(!b)return-99;
    double Prx=osd_received_power(b);
    return Prx-b->rx_sensitivity_dbm-osd_link_total_penalty(b);
}
int osd_link_is_feasible(const osd_link_budget_t*b){
    if(!b)return 0;
    return osd_link_power_margin(b)>0?1:0;
}
double osd_system_rise_time(double tx,double tf,double rx){
    return sqrt(tx*tx+tf*tf+rx*rx);
}
double osd_max_bitrate_nrz(double tsys){
    return tsys>0?0.7/tsys*1e3:0;
}
double osd_fiber_dispersion_broadening(double D,double L,double dl){
    return fabs(D)*L*dl;
}
double osd_pmd_broadening(double Dpmd,double L){
    return Dpmd*sqrt(L);
}

void osd_transceiver_init(osd_transceiver_t*x){
    if(!x)return;memset(x,0,sizeof(*x));
    x->vcc_v=3.3;x->temperature_c=35;x->tx_enable=0;x->tx_fault=0;x->rx_los=0;
    x->tx_eye_mask_margin_db=3;x->rx_sensitivity_target_dbm=-18;
    x->power_consumption_w=1.5;x->tx_power_w=0.8;x->rx_power_w=0.7;
    x->is_tunable=0;x->channel_count=1;x->channel_spacing_ghz=100;
}

double osd_transceiver_power(const osd_transceiver_t*x){
    if(!x)return 0;
    return x->power_consumption_w;
}

int osd_transceiver_link_check(const osd_transceiver_t*x,const osd_link_budget_t*b){
    if(!x||!b)return 0;
    return osd_link_is_feasible(b);
}

double osd_transceiver_ber_estimate(const osd_transceiver_t*x){
    if(!x)return 1;
    return x->modulation.ber;
}

double osd_apc_bias_current(double Ptgt,double Rmon,double Cratio){
    if(Rmon<=0||Cratio<=0)return 0;
    return Ptgt*1e-3/(Rmon*Cratio)*1e3;
}

double osd_temp_compensated_bias(double I25,double Tc,double T0){
    if(T0<=0)T0=60;
    return I25*exp((Tc-25)/T0);
}
