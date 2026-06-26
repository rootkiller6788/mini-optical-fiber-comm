#include "optical_source_detector.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

int main(void) {
    puts("mini-optical-source-detector test suite");
    double E = osd_planck_einstein_energy_ev(1550.0);
    assert(E > 0.7 && E < 0.9);
    double R = osd_responsivity(0.9, 1550.0);
    assert(R > 0.9 && R < 1.2);
    double am = osd_laser_mirror_loss(0.03, 0.32, 0.32);
    assert(am > 30.0 && am < 50.0);
    double er = osd_extinction_ratio_db(1.0, 0.1);
    assert(fabs(er - 10.0) < 0.1);
    double Q = osd_q_factor(1.0, 0.0, 0.1, 0.1);
    assert(Q > 4.0 && Q < 6.0);
    double Q7 = osd_q_from_ber(1e-12);
    assert(fabs(Q7 - 7.03) < 0.2);
    double M = osd_apd_gain_miller(54.0, 60.0, 3.5);
    assert(M > 2.0 && M < 50.0);
    double Fnoise = osd_apd_excess_noise(10.0, 0.03);
    assert(Fnoise > 1.0 && Fnoise < 5.0);
    osd_laser_diode_t laser; memset(&laser,0,sizeof(laser));
    assert(0==osd_laser_init(&laser,OSD_SOURCE_LD_DFB,1550.0));
    assert(laser.threshold_current_ma>1.0);
    osd_pin_detector_t pin; memset(&pin,0,sizeof(pin));
    assert(0==osd_pin_init(&pin,OSD_DETECTOR_PIN_INGAAS,1550.0));
    assert(pin.responsivity_a_w>0.8);
    osd_noise_model_t noise; memset(&noise,0,sizeof(noise));
    osd_noise_model_init(&noise,1e-6,1.0,5e-9,10.0,3.0,10e9,50.0,300.0);
    assert(noise.rms_noise_current_a>0.0);
    double tsys=osd_system_rise_time(20.0,50.0,30.0);
    double mbr=osd_max_bitrate_nrz(tsys); (void)mbr;
    puts("ALL TESTS PASSED");
    return 0;
}
