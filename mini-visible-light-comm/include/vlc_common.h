/**
 * vlc_common.h — Visible Light Communication: Common Types & Constants
 *
 * Core data structures, physical constants, and math utilities for VLC.
 *
 * References:
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed (2021)
 *   - Ghassemlooy et al., "Optical Wireless Communications" (2019)
 *   - IEEE 802.15.7-2018 Short-Range Optical Wireless Communications
 *   - Kahn & Barry, "Wireless Infrared Communications", Proc. IEEE (1997)
 *
 * Knowledge: L1 (definitions), L2 (IM/DD), L3 (math structures)
 */

#ifndef VLC_COMMON_H
#define VLC_COMMON_H

#include <stddef.h>
#include <stdint.h>
#define _USE_MATH_DEFINES
#include <complex.h>
#include <math.h>

/* Ensure M_PI, M_PI_2, M_SQRT2 defined (C11 strict mode) */
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2  1.57079632679489661923
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ── Physical Constants ────────────────────────────────────────────── */
#define VLC_C         299792458.0
#define VLC_H         6.62607015e-34
#define VLC_Q         1.602176634e-19
#define VLC_KB        1.380649e-23
#define VLC_T0        300.0

#define VLC_FREQ_RED       400.0
#define VLC_FREQ_VIOLET    789.0
#define VLC_FREQ_GREEN     540.0
#define VLC_WAVELENGTH_MIN  380.0
#define VLC_WAVELENGTH_MAX  780.0

/* ── Enumerations ──────────────────────────────────────────────────── */

/** VLC transmitter type */
typedef enum {
    VLC_TX_LED_WHITE_PHOSPHOR = 0,
    VLC_TX_LED_RGB           = 1,
    VLC_TX_LED_MICRO         = 2,
    VLC_TX_LASER_DIODE       = 3,
    VLC_TX_OLED              = 4,
    VLC_TX_QUANTUM_DOT       = 5,
    VLC_TX_COUNT             = 6
} vlc_tx_type_t;

/** VLC receiver type */
typedef enum {
    VLC_RX_PIN_PD   = 0,
    VLC_RX_APD      = 1,
    VLC_RX_CCD      = 2,
    VLC_RX_SPAD     = 3,
    VLC_RX_COUNT    = 4
} vlc_rx_type_t;

/** VLC modulation scheme per IEEE 802.15.7-2018 */
typedef enum {
    VLC_MOD_OOK       = 0,
    VLC_MOD_VPPM      = 1,
    VLC_MOD_PAM       = 2,
    VLC_MOD_DCO_OFDM  = 3,
    VLC_MOD_ACO_OFDM  = 4,
    VLC_MOD_CSK       = 5,
    VLC_MOD_PWM       = 6,
    VLC_MOD_COUNT     = 7
} vlc_mod_scheme_t;

/* ── Core Data Structures ──────────────────────────────────────────── */

/** 3D pose with orientation for VLC transceivers (L1: spatial modeling) */
typedef struct {
    double x, y, z;
    double theta, phi;
    double area;
} vlc_pose_t;

/** Radiometric power descriptor */
typedef struct {
    double radiant_flux_w;
    double luminous_flux_lm;
    double photopic_factor;
    double wavelength_nm;
} vlc_power_t;

/** VLC receiver parameters (L1: responsivity, NEP, noise) */
typedef struct {
    vlc_rx_type_t type;
    double responsivity;
    double active_area;
    double capacitance;
    double dark_current;
    double noise_equivalent_power;
    double load_resistance;
    double transimpedance_gain;
    double fov_half_angle;
    double optical_filter_gain;
    double refractive_index;
} vlc_rx_t;

/** VLC transmitter / LED parameters */
typedef struct {
    vlc_tx_type_t type;
    double radiant_power;
    double semi_angle;
    double lambertian_order;
    double bandwidth_3db;
    double carrier_lifetime;
    double bias_current;
    double slope_efficiency;
    double nonlinear_k2;
    double nonlinear_k3;
    double wavelength_peak;
    double fwhm;
} vlc_tx_t;

/** LOS channel descriptor (L2: IM/DD channel) */
typedef struct {
    double dc_gain;
    double path_loss_db;
    double distance;
    double irradiance_angle;
    double incidence_angle;
    double rms_delay_spread;
    double coherence_bw;
    int    is_los;
    int    num_reflections;
} vlc_channel_t;

/** Complex sample for OFDM (L3) */
typedef double complex vlc_complex_t;

/** Time-domain VLC symbol */
typedef struct {
    double        amplitude;
    double        time;
    vlc_complex_t iq;
} vlc_symbol_t;

/** BER measurement result */
typedef struct {
    double ber;
    double snr_db;
    double snr_optical_db;
    long   bits_total;
    long   bits_error;
    double evm_percent;
    vlc_mod_scheme_t scheme;
} vlc_ber_result_t;

/** OFDM configuration for VLC */
typedef struct {
    int    num_subcarriers;
    int    num_data_carriers;
    int    num_pilot_carriers;
    int    cp_length;
    double subcarrier_spacing;
    double sampling_rate;
    double dc_bias;
    double clipping_level;
    int    modulation_order;
    int    hermite_symmetry;
} vlc_ofdm_config_t;

/** MIMO-VLC configuration */
typedef struct {
    int    num_tx;
    int    num_rx;
    double spacing_tx;
    double spacing_rx;
    int    use_svd_precoding;
    int    use_mmse_equalizer;
} vlc_mimo_config_t;

/** CSK chromaticity point (CIE 1931 xy) */
typedef struct {
    double x, y;
    double intensity;
} vlc_csk_point_t;

/* ── Inline Math Utilities ─────────────────────────────────────────── */

/** Lambertian order m = -ln(2)/ln(cos(Phi_1/2)). L3: radiation pattern. */
static inline double vlc_lambertian_order(double semi_angle)
{
    if (semi_angle <= 0.0 || semi_angle >= M_PI_2) return 1.0;
    return -log(2.0) / log(cos(semi_angle));
}

/** Lambertian radiation intensity: R(phi) = [(m+1)/(2pi)] cos^m(phi). */
static inline double vlc_lambertian_radiation(double m, double phi)
{
    if (fabs(phi) >= M_PI_2) return 0.0;
    return ((m + 1.0) / (2.0 * M_PI)) * pow(cos(phi), m);
}

/** Wavelength (nm) -> frequency (THz). */
static inline double vlc_wavelength_to_freq(double lambda_nm)
{
    if (lambda_nm <= 0.0) return 0.0;
    return VLC_C / (lambda_nm * 1e-9) * 1e-12;
}

/** Frequency (THz) -> wavelength (nm). */
static inline double vlc_freq_to_wavelength(double freq_thz)
{
    if (freq_thz <= 0.0) return 0.0;
    return VLC_C / (freq_thz * 1e12) * 1e9;
}

/** Photon energy E = hc/lambda. */
static inline double vlc_photon_energy(double wavelength_nm)
{
    return VLC_H * VLC_C / (wavelength_nm * 1e-9);
}

/** Shot noise variance: sigma^2 = 2 q I B. */
static inline double vlc_shot_noise_var(double current, double bandwidth)
{
    return 2.0 * VLC_Q * current * bandwidth;
}

/** Thermal noise variance: sigma^2 = 4 k_B T B / R_L. */
static inline double vlc_thermal_noise_var(double T, double B, double R)
{
    if (R <= 0.0) return 0.0;
    return 4.0 * VLC_KB * T * B / R;
}

/** Electrical SNR for IM/DD: SNR = (R*P_r)^2 / (sigma_shot^2 + sigma_thermal^2). */
static inline double vlc_snr_electrical(double R, double Pr,
                                         double shot_var, double thermal_var)
{
    double sig = R * Pr;
    double noise = shot_var + thermal_var;
    if (noise <= 0.0) return INFINITY;
    return (sig * sig) / noise;
}

/** BER for unipolar OOK with AWGN: BER = Q(sqrt(SNR_elec/2)). */
static inline double vlc_ber_ook_awgn(double snr_elec)
{
    if (snr_elec <= 0.0) return 0.5;
    double x = sqrt(snr_elec / 2.0);
    return 0.5 * erfc(x / M_SQRT2);
}

/* ── L4: Fundamental Laws ──────────────────────────────────────────── */

/**
 * LOS channel DC gain (Friis optical).
 * H(0) = (m+1)*A / (2*pi*d^2) * cos^m(phi) * T_s(psi) * g(psi) * cos(psi)
 * for 0 <= psi <= psi_c; 0 otherwise.
 *
 * Ref: Kahn & Barry (1997), Eq. 8.
 */
static inline double vlc_los_dc_gain(double m, double A, double d,
                                      double phi, double psi, double Ts,
                                      double g, double psi_c)
{
    if (d <= 0.0) return 0.0;
    if (fabs(phi) >= M_PI_2 || psi > psi_c) return 0.0;
    double cos_m_phi = pow(cos(phi), m);
    if (cos_m_phi <= 0.0) return 0.0;
    return (m + 1.0) * A / (2.0 * M_PI * d * d) * cos_m_phi * Ts * g * cos(psi);
}

/** Received optical power (LOS): P_r = H(0) * P_t. */
static inline double vlc_received_power_los(double H0, double Pt)
{
    return H0 * Pt;
}

/** Standard Q-function: Q(x) = 0.5 erfc(x/sqrt(2)). */
static inline double vlc_q_function(double x)
{
    return 0.5 * erfc(x / M_SQRT2);
}

/** Inverse Q-function approximation (Abramowitz & Stegun 26.2.23). */
static inline double vlc_q_inv(double y)
{
    if (y <= 0.0) return 10.0;
    if (y >= 1.0) return -10.0;
    if (y >= 0.5) {
        double t = sqrt(-2.0 * log(1.0 - y));
        return -(t - (2.515517 + 0.802853*t + 0.010328*t*t)
                / (1.0 + 1.432788*t + 0.189269*t*t + 0.001308*t*t*t));
    } else {
        double t = sqrt(-2.0 * log(y));
        return t - (2.515517 + 0.802853*t + 0.010328*t*t)
               / (1.0 + 1.432788*t + 0.189269*t*t + 0.001308*t*t*t);
    }
}

/** Euclidean distance 3D. */
static inline double vlc_distance_3d(double x1, double y1, double z1,
                                      double x2, double y2, double z2)
{
    double dx = x1 - x2, dy = y1 - y2, dz = z1 - z2;
    return sqrt(dx*dx + dy*dy + dz*dz);
}

/** Clamp to [lo, hi]. */
static inline double vlc_clamp(double val, double lo, double hi)
{
    if (val < lo) return lo;
    if (val > hi) return hi;
    return val;
}

/** sinc(x) = sin(pi*x)/(pi*x). */
static inline double vlc_sinc(double x)
{
    if (fabs(x) < 1e-12) return 1.0;
    return sin(M_PI * x) / (M_PI * x);
}

/** dB -> linear. */
static inline double vlc_db2lin(double db) { return pow(10.0, db / 10.0); }

/** Linear -> dB. */
static inline double vlc_lin2db(double lin)
{
    if (lin <= 0.0) return -200.0;
    return 10.0 * log10(lin);
}

#ifdef __cplusplus
}
#endif

#endif /* VLC_COMMON_H */
