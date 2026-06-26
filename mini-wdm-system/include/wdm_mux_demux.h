/**
 * wdm_mux_demux.h — WDM Multiplexer/Demultiplexer Models (L2, L3, L5)
 *
 * Implements spectral transfer functions for WDM mux/demux devices:
 * Gaussian and flat-top passband models, crosstalk matrices,
 * interleaver spectral response, and channel power equalization.
 *
 * The mux/demux is the core wavelength-selective element in WDM systems.
 * Its spectral response determines insertion loss, crosstalk, and
 * passband flatness — all critical for system performance.
 *
 * References:
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8.2
 *   - Madsen & Zhao, "Optical Filter Design and Analysis" (1999)
 *   - ITU-T G.671, "Transmission characteristics of optical components"
 */

#ifndef WDM_MUX_DEMUX_H
#define WDM_MUX_DEMUX_H

#include "wdm_types.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Passband Spectral Models (L2)
 * ========================================================================= */

/**
 * Compute Gaussian passband transmission at a given frequency offset.
 *
 * T(f) = T_peak - IL * exp( -(f - f0)^2 / (2 * σ^2) )
 * where σ = BW_3dB / (2 * sqrt(2*ln(2)))
 *
 * This models a simple thin-film filter or AWG channel passband.
 *
 * @param freq_offset_ghz  Frequency offset from channel center (GHz)
 * @param bw_3db_ghz       3-dB bandwidth (GHz)
 * @param insertion_loss_db Peak insertion loss (dB)
 * @return Transmission in dB (negative for loss)
 */
double wdm_gaussian_passband(double freq_offset_ghz,
                              double bw_3db_ghz,
                              double insertion_loss_db);

/**
 * Compute super-Gaussian (flat-top) passband transmission.
 *
 * T(f) = T_peak - IL * exp( -((f - f0)^2 / (2*σ^2))^m )
 * where m > 1 produces a flatter top and steeper roll-off.
 *
 * Used for modern AWG and WSS designs with flattened passbands.
 * Higher order m gives better uniformity but increased insertion loss.
 *
 * @param freq_offset_ghz  Frequency offset from center (GHz)
 * @param bw_3db_ghz       3-dB bandwidth (GHz)
 * @param order            Super-Gaussian order m (>1 = flatter)
 * @param insertion_loss_db Peak insertion loss (dB)
 * @return Transmission in dB
 */
double wdm_supergaussian_passband(double freq_offset_ghz,
                                   double bw_3db_ghz,
                                   int order,
                                   double insertion_loss_db);

/**
 * Compute raised-cosine passband transmission.
 *
 * T(f) = 0                                for |f-f0| > (1+β)B/2
 * T(f) = -IL * 0.5*(1 - sin(π(|f-f0|-B/2)/(βB))) for (1-β)B/2 ≤ |f-f0| ≤ (1+β)B/2
 * T(f) = -IL                               for |f-f0| < (1-β)B/2
 *
 * where B is the symbol rate bandwidth and β is the roll-off factor.
 *
 * @param freq_offset_ghz  Frequency offset from center (GHz)
 * @param bandwidth_ghz    Symbol rate bandwidth B (GHz)
 * @param rolloff          Roll-off factor β (0..1)
 * @param insertion_loss_db Peak insertion loss (dB)
 * @return Transmission in dB
 */
double wdm_raised_cosine_passband(double freq_offset_ghz,
                                   double bandwidth_ghz,
                                   double rolloff,
                                   double insertion_loss_db);

/**
 * Compute the integrated passband power (effective loss) over a
 * given frequency range.
 *
 * Effective Loss = -10*log10( ∫ T_linear(f) df / B_ref )
 *
 * @param passband_func   Passband shape callback (returns dB)
 * @param center_ghz      Center frequency (GHz)
 * @param bw_half_ghz     Integration half-width (GHz)
 * @param n_samples       Number of integration samples
 * @return Effective integrated loss (dB)
 */
double wdm_integrated_passband_loss(
    double (*passband_func)(double, double, int, double),
    double center_ghz, double bw_half_ghz, int n_samples);

/* =========================================================================
 * Crosstalk Matrix (L2)
 * ========================================================================= */

/**
 * Compute the crosstalk matrix for an N-channel mux/demux.
 *
 * C[i][j] = power received at port i when channel j is launched.
 * Diagonal C[i][i] = insertion loss for channel i.
 * Off-diagonal C[i][j] = crosstalk from channel j into port i.
 *
 * @param params          Mux/Demux device parameters
 * @param channels        Array of channel center frequencies
 * @param num_channels    Number of channels
 * @param crosstalk_db    [out] NxN crosstalk matrix (dB units)
 *                         Positive = signal, negative = leakage
 * @return WDM_OK or error code
 */
int wdm_crosstalk_matrix(const mux_demux_params_t *params,
                          const double *channels_ghz,
                          int num_channels,
                          double *crosstalk_db);

/**
 * Compute adjacent channel isolation from crosstalk matrix.
 *
 * Adjacent isolation = min( C[i][i] - C[i][i+1], C[i][i] - C[i][i-1] )
 *
 * @param crosstalk_db   NxN crosstalk matrix in dB
 * @param num_channels   Number of channels
 * @param channel        Channel index to evaluate (0..num_channels-1)
 * @return Adjacent channel isolation (dB), positive value
 */
double wdm_adjacent_isolation(const double *crosstalk_db,
                               int num_channels, int channel);

/**
 * Compute total crosstalk power from all other channels into a target channel.
 *
 * Total Crosstalk (linear) = Σ_{j≠i} 10^(C[i][j]/10)
 *
 * @param crosstalk_db   NxN crosstalk matrix in dB
 * @param num_channels   Number of channels
 * @param target_channel Target channel index
 * @return Total integrated crosstalk (dB relative to signal)
 */
double wdm_total_crosstalk(const double *crosstalk_db,
                            int num_channels, int target_channel);

/* =========================================================================
 * Mux/Demux Device Analysis (L2, L5)
 * ========================================================================= */

/**
 * Compute the 3-dB bandwidth from a measured/simulated spectral response.
 *
 * Finds the frequency range where transmission drops to -3 dB from peak.
 *
 * @param freq_ghz       Frequency array (GHz)
 * @param transmission_db Transmission array (dB)
 * @param n_points       Number of frequency points
 * @param bw_3db_ghz     [out] 3-dB bandwidth (GHz)
 * @param center_ghz     [out] Center frequency at peak (GHz)
 * @return WDM_OK on success
 */
int wdm_measure_3db_bandwidth(const double *freq_ghz,
                               const double *transmission_db,
                               int n_points,
                               double *bw_3db_ghz,
                               double *center_ghz);

/**
 * Compute passband ripple from a spectral response.
 *
 * Ripple = max(T) - min(T) within the specified passband window (e.g., ±bw/4).
 *
 * @param freq_ghz       Frequency array (GHz)
 * @param transmission_db Transmission array (dB)
 * @param n_points       Number of frequency points
 * @param window_ghz     Half-width of passband evaluation window
 * @return Passband ripple in dB (peak-to-peak)
 */
double wdm_passband_ripple(const double *freq_ghz,
                            const double *transmission_db,
                            int n_points,
                            double window_ghz);

/* =========================================================================
 * Channel Power Equalization (L5)
 * ========================================================================= */

/**
 * Compute per-channel attenuation needed to equalize all channel powers.
 *
 * Given an array of received channel powers (after Mux/Demux and amplifiers),
 * compute the attenuation each channel needs to reach the minimum power.
 *
 * @param channel_powers_dbm  Array of channel powers (dBm)
 * @param num_channels        Number of channels
 * @param equalization_db     [out] Per-channel required attenuation (dB, >=0)
 * @return Maximum power difference before equalization (dB)
 */
double wdm_equalize_channel_powers(const double *channel_powers_dbm,
                                    int num_channels,
                                    double *equalization_db);

/**
 * Compute the optical signal-to-noise ratio penalty due to
 * non-uniform channel powers (worst channel vs average).
 *
 * Penalty = OSNR_cost(worst_channel) in dB.
 * Channels significantly below average suffer higher OSNR penalty.
 *
 * @param channel_powers_dbm  Channel powers (dBm)
 * @param num_channels        Number of channels
 * @return OSNR penalty for the worst channel (dB)
 */
double wdm_power_equalization_osnr_penalty(const double *channel_powers_dbm,
                                            int num_channels);

/* =========================================================================
 * Optical Interleaver (L2, L6)
 * ========================================================================= */

/**
 * Compute interleaver output for two interleaved channel sets.
 *
 * An optical interleaver separates a WDM signal into odd and even
 * channel sets, doubling the effective channel spacing for each arm.
 *
 * Interleaver transfer function (Michelson Gires-Tournois):
 * T_odd/even(f) = 0.5 * (1 ± cos(2π * f / FSR_interleaver))
 *
 * @param freq_ghz        Input frequency (GHz)
 * @param fsr_ghz         Free spectral range of interleaver (GHz)
 * @param phase_offset_deg Phase offset (degrees)
 * @param t_odd_db        [out] Transmission of odd port (dB)
 * @param t_even_db       [out] Transmission of even port (dB)
 */
void wdm_interleaver_response(double freq_ghz,
                               double fsr_ghz,
                               double phase_offset_deg,
                               double *t_odd_db,
                               double *t_even_db);

/* =========================================================================
 * Device Parameter Validation (L1)
 * ========================================================================= */

/**
 * Validate mux/demux parameters for physical consistency.
 *
 * Checks: positive spacing, reasonable insertion loss (<20 dB),
 * isolation > IL, positive bandwidth, etc.
 *
 * @param params  Device parameters
 * @return true if parameters are physically plausible
 */
bool wdm_validate_mux_params(const mux_demux_params_t *params);

#ifdef __cplusplus
}
#endif

#endif /* WDM_MUX_DEMUX_H */
