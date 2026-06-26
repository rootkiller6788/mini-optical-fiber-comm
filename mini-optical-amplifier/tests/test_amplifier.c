/** @file test_amplifier.c - Assert-based tests for optical amplifier library */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include "../include/optical_amplifier.h"
#include "../include/edfa.h"
#include "../include/raman_amplifier.h"
#include "../include/soa.h"
#include "../include/ase_noise.h"
#include "../include/amplifier_chain.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define NEAR(a,b,t) assert(fabs((a)-(b))<(t))
#define GT(a,b) assert((a)>(b))

int pass=0, fail=0;
#define T(name) do{int pf=fail;test_##name();if(fail==pf){printf("  %-35s PASSED\n",#name);pass++;}}while(0)

/* L1: Definitions */
static void test_constants(void){ double e=OA_H_PLANCK*OA_C_LIGHT/1550e-9; NEAR(e,1.28e-19,1e-21); }
static void test_conv(void){ NEAR(oa_linear_to_db(2.0),3.01,0.01); NEAR(oa_db_to_linear(3.01),2.0,0.01); }
static void test_freq_wl(void){ double f=oa_wavelength_to_freq(1550e-9); NEAR(f,1.934e14,1e11); NEAR(oa_freq_to_wavelength(f),1550e-9,1e-12); }
static void test_photon(void){ NEAR(oa_photon_energy(1550e-9),1.28e-19,1e-21); }
static void test_types(void){ double a,b,c,d,e,f; oa_wavelength_range(OA_TYPE_EDFA,&a,&b); GT(b,a); oa_typical_gain_range(OA_TYPE_EDFA,&c,&d); GT(d,0); oa_typical_nf_range(OA_TYPE_EDFA,&e,&f); GT(f,e); }

/* L2: Core Concepts */
static void test_material(void){ OAMaterialParams m; oa_material_edfa_standard(&m); GT(m.sigma_abs_peak,0); GT(m.tau_radiative,0); assert(oa_validate_material_params(&m)); }
static void test_material_var(void){ OAMaterialParams m; oa_material_edfa_al_silica(&m); oa_material_edfa_tellurite(&m); oa_material_soa_ingaasp(&m); oa_material_raman_silica(&m); }
static void test_gain_def(void){ double G=oa_gain_linear(0.001,0.1); NEAR(G,100,1e-8); NEAR(oa_linear_to_db(G),20,0.1); }
static void test_ss_gain(void){ OAMaterialParams m; oa_material_edfa_standard(&m); double G=oa_small_signal_gain_linear_approx(&m,10,1); GT(G,1); }
static void test_sat_pow(void){ OAMaterialParams m; oa_material_edfa_standard(&m); double A=M_PI*m.core_radius*m.core_radius; double P=oa_saturation_power_calc(&m,OA_C_LIGHT/1550e-9,A); GT(P,0); }
static void test_regime(void){ assert(oa_determine_regime(0.0001,0.01)==OA_REGIME_SMALL_SIGNAL); assert(oa_determine_regime(0.01,0.01)==OA_REGIME_SATURATED); assert(oa_determine_regime(1,0.01)==OA_REGIME_DEEP_SATURATION); }
static void test_pce_fn(void){ NEAR(oa_pce(0.001,0.1,0.2),0.495,0.01); }

/* L4: Fundamental Laws */
static void test_mccumber(void){ OAMaterialParams m; oa_material_edfa_standard(&m); double s=oa_mccumber_ems_cs(5.5e-25,1550e-9,m.mccumber_epsilon,295); GT(s,0); }
static void test_einstein(void){ NEAR(oa_einstein_a_coeff(10e-3),100,1e-8); }
static void test_qnf(void){ NEAR(oa_quantum_nf_linear(1.0),2.0,1e-8); NEAR(oa_linear_to_db(oa_quantum_nf_linear(1.0)),OA_NF_QUANTUM_LIMIT_DB,0.01); NEAR(oa_quantum_nf_linear(0.5),2.0,1e-8); }
static void test_osnr_fn(void){ double o=oa_compute_osnr(0.001,100,1.0,OA_FREQ_1550NM,OA_OSNR_REF_BW_HZ); GT(o,0); }

/* L5: Algorithms */
static void test_edfa_booster(void){ EDFAParams e; edfa_params_init_booster(&e); GT(e.fiber_length,0); assert(e.pump_type==EDFA_PUMP_980NM); edfa_params_init_preamp(&e); edfa_params_init_inline(&e); assert(e.has_gain_flattening_filter); }
static void test_inversion(void){ double Ps[1]={0.001},sf[1]={OA_C_LIGHT/1550e-9},sa[1]={5.5e-25},se[1]={5.0e-25}; double A=M_PI*2e-6*2e-6; double n2=edfa_steady_state_inversion(0.1,OA_C_LIGHT/980e-9,Ps,sf,1,2e-25,0,sa,se,0.75,0.65,A,10e-3,5e24); GT(n2,0); assert(n2<1.0); }
static void test_upc(void){ double Ps[1]={0.001},sf[1]={OA_C_LIGHT/1550e-9},sa[1]={5.5e-25},se[1]={5.0e-25}; double A=M_PI*2e-6*2e-6; double n2=edfa_steady_state_inversion_upc(0.1,OA_C_LIGHT/980e-9,Ps,sf,1,2e-25,0,sa,se,0.75,0.65,A,10e-3,5e24,5e-24); GT(n2,0); assert(n2<1.0); double n2l=edfa_steady_state_inversion_upc(0.1,OA_C_LIGHT/980e-9,Ps,sf,1,2e-25,0,sa,se,0.75,0.65,A,10e-3,5e24,0); double n2r=edfa_steady_state_inversion(0.1,OA_C_LIGHT/980e-9,Ps,sf,1,2e-25,0,sa,se,0.75,0.65,A,10e-3,5e24); NEAR(n2l,n2r,1e-12); }
static void test_giles(void){ EDFAParams e; EDFAGilesState g; edfa_params_init_booster(&e); assert(edfa_giles_init(&g,&e,100,1,20)==0); NEAR(g.dz,e.fiber_length/99.0,1e-6); edfa_giles_free(&g); assert(g.nz==0); }
static void test_edfa_sim(void){ EDFAParams e; OAOperPoint o; EDFAResult r; edfa_params_init_booster(&e); memset(&o,0,sizeof(o)); o.input_power_w=0.00001; o.signal_wavelength=1550e-9; o.pump_power_w=0.2; o.pump_wavelength=980e-9; o.temperature_k=OA_T0; o.pump_dir=OA_PUMP_FORWARD; o.num_channels=1; assert(edfa_simulate(&e,&o,&r)==0); GT(r.total_gain_db,0); GT(r.avg_inversion,0); assert(r.avg_inversion<1.0); }
static void test_gain_spec(void){ EDFAParams e; OAOperPoint o; double wl[5],gdb[5]; int i; edfa_params_init_booster(&e); memset(&o,0,sizeof(o)); o.input_power_w=0.00001; o.signal_wavelength=1550e-9; o.pump_power_w=0.2; o.pump_wavelength=980e-9; o.temperature_k=OA_T0; for(i=0;i<5;i++)wl[i]=1530e-9+i*10e-9; assert(edfa_gain_spectrum(&e,&o,wl,5,gdb)==0); for(i=0;i<5;i++)GT(gdb[i],-100); }
static void test_sat_curve(void){ EDFAParams e; double pin[10],gdb[10],pout[10]; edfa_params_init_booster(&e); assert(edfa_saturation_curve(&e,200,-30,10,10,pin,gdb,pout)==0); GT(gdb[0],gdb[9]); }
static void test_opt_len(void){ EDFAParams e; OAOperPoint o; edfa_params_init_booster(&e); memset(&o,0,sizeof(o)); o.input_power_w=0.00001; o.signal_wavelength=1550e-9; o.pump_power_w=0.2; o.pump_wavelength=980e-9; o.temperature_k=OA_T0; double L=edfa_optimize_length(&e,&o,1,20,1,0); GT(L,0); assert(L<30); }
static void test_transient(void){ EDFAParams e; double N2; edfa_params_init_booster(&e); double G=edfa_transient_gain(&e,0.2,0.001,0.0001,0,&N2); GT(G,1); }

/* L6: Canonical Problems */
static void test_raman_p(void){ RamanAmplifierParams r; raman_params_init_smf80(&r); NEAR(r.pump_wavelength,1455e-9,1e-12); GT(r.pump_power_w,0); }
static void test_raman_g(void){ double g=raman_gain_coefficient(13.2,6.4e-14,13.2,7.0); NEAR(g,6.4e-14,1e-15); }
static void test_raman_gain(void){ double a=0.25/(4.343*1000); double G=raman_on_off_gain_db_analytic(6.4e-14,0.5,SMF28_A_EFF,a,80e3); GT(G,0); assert(G<35); }
static void test_raman_leff(void){ double L=raman_effective_length(0.25/4343.0,80e3); GT(L,0); assert(L<80e3); }
static void test_soa_p(void){ SOAParams s; soa_params_init_1550nm_tw(&s); GT(s.differential_gain,0); GT(s.transparency_carrier_density,0); GT(s.carrier_lifetime,0); soa_params_init_1310nm_tw(&s); NEAR(s.peak_wavelength,1310e-9,1e-9); }
static void test_soa_rec(void){ double R=soa_recombination_rate(1e24,3.33e9,1e-16,3e-41); GT(R,0); }
static void test_soa_mg(void){ double g=soa_material_gain(2e24,0,2.5e-20,1e24,1e-23); GT(g,0); }
static void test_soa_g(void){ SOAParams s; soa_params_init_1550nm_tw(&s); GT(soa_small_signal_gain_linear(&s),1); GT(soa_saturation_output_power_3db(&s),0); GT(soa_carrier_recovery_time(&s,0.01,1550e-9),0); }
static void test_ase_psd_fn(void){ GT(ase_psd_per_polarization(1.0,OA_FREQ_1550NM,100),0); }
static void test_beat(void){ ASEBeatNoise b; ase_beat_noise_analysis(&b,1.0,100,0.001,1e-16,1.25e10,1e9,300,50); GT(b.signal_ase_beat_var,0); GT(b.total_noise_var,0); }
static void test_nf_opt(void){ double nf=ase_noise_figure_optical(1e-6,100,OA_FREQ_1550NM,1.25e10); GT(nf,0); assert(nf<20); }
static void test_osnr_m(void){ OSNRMeasurement om; osnr_measure_init(&om,0.001,1e-7,1550e-9,OA_OSNR_REF_BW_HZ); NEAR(om.osnr_linear,10000,100); }
static void test_osnr_casc(void){ double os[3]={1000,500,200}; double c=osnr_cascaded(os,3); GT(c,0); assert(c<200); }
static void test_ber(void){ double b=ber_from_osnr_ook(100,OA_OSNR_REF_BW_HZ,10e9); assert(b<1e-3); }
static void test_q(void){ GT(q_factor_from_osnr(100,OA_OSNR_REF_BW_HZ,10e9),1); }
static void test_req_osnr(void){ GT(osnr_required_for_ber(1e-12,OA_OSNR_REF_BW_HZ,10e9),0); }
static void test_pdg(void){ GT(pdg_penalty_db(0.1),0); }
static void test_cs_spec(void){ OACrossSectionSpectrum s; assert(oa_cs_spectrum_init(&s,1500e-9,1600e-9,100)==0); NEAR(s.wavelengths[0],1500e-9,1e-12); NEAR(s.wavelengths[99],1600e-9,1e-12); oa_cs_fill_lorentzian(&s,1530,5.5e-25,20,0); NEAR(oa_cs_lookup(&s,1530e-9),5.5e-25,1e-26); oa_cs_spectrum_free(&s); }

/* L7: Applications */
static void test_chain_init_fn(void){ OAChain c; oa_chain_init_uniform(&c,10,80,0.22); assert(oa_chain_validate(&c)); assert(c.num_spans==10); NEAR(c.total_length_km,800,1); }
static void test_chain_power(void){ OAChain c; double t[11]; oa_chain_init_uniform(&c,10,80,0.22); oa_chain_set_amplifiers(&c,OA_TYPE_EDFA,18,0); assert(oa_chain_power_evolution(&c,0,t)==0); NEAR(t[10],t[0],5); }
static void test_chain_osnr_fn(void){ OAChain c; oa_chain_init_uniform(&c,10,80,0.22); oa_chain_set_amplifiers(&c,OA_TYPE_EDFA,18,0); GT(oa_chain_osnr_cascade(&c,0),0); }
static void test_chain_ripple_fn(void){ NEAR(oa_chain_gain_ripple_accumulation(0.5,10),5.0,1e-8); }
static void test_chain_trans(void){ double rt; double e=oa_chain_transient_excursion_db(80,40,3,10,&rt); GT(e,0); GT(rt,0); }
static void test_chain_opt(void){ GT(oa_chain_optimum_num_spans(1000,120,60,50000,100),0); }
static void test_raman_sim_fn(void){ RamanAmplifierParams rp; OAOperPoint op; RamanResult rr; raman_params_init_smf80(&rp); memset(&op,0,sizeof(op)); op.input_power_w=0.001; op.signal_wavelength=1550e-9; op.pump_power_w=0.5; assert(raman_simulate(&rp,&op,&rr)==0); GT(rr.on_off_gain_db,0); }
static void test_soa_sim_fn(void){ SOAParams sp; OAOperPoint op; SOAResult sr; soa_params_init_1550nm_tw(&sp); sp.injection_current_a=0.5; sp.injection_current_ma=500; sp.transparency_carrier_density=0.5e24; memset(&op,0,sizeof(op)); op.input_power_w=0.00001; op.signal_wavelength=1550e-9; assert(soa_simulate(&sp,&op,&sr)==0); GT(sr.chip_gain_db,0); }

int main(void) {
    printf("=== Optical Amplifier Tests ===\n");
    printf("L1 Definitions:\n"); T(constants); T(conv); T(freq_wl); T(photon); T(types);
    printf("L2 Core Concepts:\n"); T(material); T(material_var); T(gain_def); T(ss_gain); T(sat_pow); T(regime); T(pce_fn);
    printf("L4 Fundamental Laws:\n"); T(mccumber); T(einstein); T(qnf); T(osnr_fn);
    printf("L5 Algorithms:\n"); T(edfa_booster); T(inversion); T(upc); T(giles); T(edfa_sim); T(gain_spec); T(sat_curve); T(opt_len); T(transient);
    printf("L6 Canonical Problems:\n"); T(raman_p); T(raman_g); T(raman_gain); T(raman_leff); T(soa_p); T(soa_rec); T(soa_mg); T(soa_g); T(ase_psd_fn); T(beat); T(nf_opt); T(osnr_m); T(osnr_casc); T(ber); T(q); T(req_osnr); T(pdg); T(cs_spec);
    printf("L7 Applications:\n"); T(chain_init_fn); T(chain_power); T(chain_osnr_fn); T(chain_ripple_fn); T(chain_trans); T(chain_opt); T(raman_sim_fn); T(soa_sim_fn);
    printf("===============================\n");
    printf("%d passed, %d failed\n",pass,fail);
    return fail>0?1:0;
}
