/**
 * wdm_mux_demux.c — WDM Multiplexer/Demultiplexer Implementation (L2, L3, L5)
 *
 * Implements passband spectral models (Gaussian, super-Gaussian, raised-cosine),
 * crosstalk matrix computation, channel power equalization, and optical
 * interleaver response functions.
 *
 * Each function implements an independent physical model used in WDM
 * component specification and system design.
 *
 * References:
 *   - Madsen & Zhao, "Optical Filter Design and Analysis" (1999)
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8.2
 *   - ITU-T G.671, "Transmission characteristics of optical components"
 */

#include "wdm_mux_demux.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>

/* =========================================================================
 * Passband Spectral Models (L2)
 * ========================================================================= */

double wdm_gaussian_passband(double freq_offset_ghz,
                              double bw_3db_ghz,
                              double insertion_loss_db)
{
    /* T_dB(f) = -IL + 10*log10(exp(-(f-f0)^2 / (2*sigma^2)))
     *
     * where sigma = BW_3dB / (2 * sqrt(2*ln(2)))
     * This is the standard Gaussian filter model.
     *
     * At center (f=f0): T = -IL
     * At f = f0 +/- BW/2: T = -IL - 3 dB (since exp(-ln2) = 0.5)
     *
     * The 3-dB bandwidth BW relates to sigma by:
     *   exp(-(BW/2)^2/(2*sigma^2)) = 0.5
     *   -> (BW/2)^2/(2*sigma^2) = ln(2)
     *   -> sigma = BW / (2*sqrt(2*ln(2)))
     */

    if (bw_3db_ghz <= 0.0) return -100.0; /* Degenerate — no passband */

    double sigma = bw_3db_ghz / (2.0 * sqrt(2.0 * log(2.0)));
    double exponent = -(freq_offset_ghz * freq_offset_ghz) / (2.0 * sigma * sigma);
    double shape_linear = exp(exponent);

    return -insertion_loss_db + 10.0 * log10(shape_linear);
}

double wdm_supergaussian_passband(double freq_offset_ghz,
                                   double bw_3db_ghz,
                                   int order,
                                   double insertion_loss_db)
{
    /* T_dB(f) = -IL + 10*log10(exp(-(|f-f0|^2/(2*sigma^2))^m))
     *
     * where m = order (>1 for flat-top).
     *
     * For m=1: recovers Gaussian.
     * For m=2: moderate flat-top.
     * For m=3-4: commercial AWG flat-top (better than 0.5 dB ripple).
     *
     * The 3-dB sigma solves: exp(-((BW/2)^2/(2*sigma^2))^m) = 0.5
     * -> sigma = BW / (2 * sqrt(2 * (ln(2))^(1/m)))
     */

    if (bw_3db_ghz <= 0.0) return -100.0;
    if (order < 1) order = 1;

    double sigma_3db = bw_3db_ghz / (2.0 * sqrt(2.0 * pow(log(2.0), 1.0 / order)));
    double norm_freq = (freq_offset_ghz * freq_offset_ghz) / (2.0 * sigma_3db * sigma_3db);
    double exponent = pow(norm_freq, (double)order);
    double shape_linear = exp(-exponent);

    return -insertion_loss_db + 10.0 * log10(shape_linear);
}

double wdm_raised_cosine_passband(double freq_offset_ghz,
                                   double bandwidth_ghz,
                                   double rolloff,
                                   double insertion_loss_db)
{
    /* Raised-cosine filter: T(f) =
     *   1                           for |Δf| < B*(1-β)/2
     *   0.5*(1 + cos(π*(|Δf|-B*(1-β)/2)/(β*B)))  for B*(1-β)/2 ≤ |Δf| ≤ B*(1+β)/2
     *   0                           for |Δf| > B*(1+β)/2
     *
     * where B = bandwidth_ghz, β = rolloff (0..1).
     *
     * This is the frequency-domain raised-cosine shape, commonly used
     * for Nyquist WDM systems where inter-symbol interference (ISI)
     * must be minimized.
     *
     * Unlike the Gaussian, this filter has exactly zero inter-channel
     * interference at the channel spacing if spacing = B*(1+β).
     */

    double abs_offset = fabs(freq_offset_ghz);

    if (rolloff < 0.0) rolloff = 0.0;
    if (rolloff > 1.0) rolloff = 1.0;

    double half_bw = bandwidth_ghz / 2.0;
    double transition_start = half_bw * (1.0 - rolloff);
    double transition_end   = half_bw * (1.0 + rolloff);

    if (abs_offset < transition_start) {
        /* Passband — flat response */
        return -insertion_loss_db;
    } else if (abs_offset > transition_end) {
        /* Stopband — no transmission */
        return -100.0;
    } else {
        /* Transition region — raised-cosine roll-off */
        double arg = M_PI * (abs_offset - transition_start)
                     / (rolloff * bandwidth_ghz);
        double t_linear = 0.5 * (1.0 + cos(arg));
        double t_db = -insertion_loss_db + 10.0 * log10(t_linear);
        return (t_db < -100.0) ? -100.0 : t_db;
    }
}

double wdm_integrated_passband_loss(
    double (*passband_func)(double, double, int, double),
    double center_ghz, double bw_half_ghz, int n_samples)
{
    /* Numerically integrate the passband function to find
     * the effective loss over a given frequency window.
     *
     * Effective loss = -10*log10( (1/B_ref) * ∫ 10^(T(f)/10) df )
     *
     * Uses trapezoidal integration with n_samples points.
     *
     * This accounts for the fact that the "insertion loss at center"
     * underestimates the real loss for non-flat passbands — the
     * integrated power over the full channel bandwidth matters.
     */

    if (!passband_func || n_samples < 2 || bw_half_ghz <= 0.0) return 100.0;

    double df = 2.0 * bw_half_ghz / (double)(n_samples - 1);
    double integral = 0.0;

    for (int i = 0; i < n_samples; i++) {
        double f = center_ghz - bw_half_ghz + i * df;
        double offset = f - center_ghz;
        double t_db = passband_func(offset, bw_half_ghz * 2.0, 1, 0.0);
        double t_linear = pow(10.0, t_db / 10.0);

        double weight = (i == 0 || i == n_samples - 1) ? 0.5 : 1.0;
        integral += weight * t_linear * df;
    }

    /* Effective loss relative to an ideal rectangular filter
     * of width 2*bw_half_ghz with unity transmission. */
    double ref_power = 2.0 * bw_half_ghz; /* ideal power */
    if (integral <= 0.0) return 100.0;
    return -10.0 * log10(integral / ref_power);
}

/* =========================================================================
 * Crosstalk Matrix (L2)
 * ========================================================================= */

int wdm_crosstalk_matrix(const mux_demux_params_t *params,
                          const double *channels_ghz,
                          int num_channels,
                          double *crosstalk_db)
{
    /* Build the N×N crosstalk matrix.
     * C[i][j] = power at output port i when input is at channel j.
     *
     * Diagonal: insertion loss for matched channel.
     * Off-diagonal: leakage from channel j into port i (negative dB).
     *
     * For a Gaussian-based mux/demux:
     *   C[i][j] = T_Gaussian(f_j - f_i)  for i ≠ j
     *   C[i][i] = -insertion_loss_db
     *
     * The passband width determines how much adjacent channels leak.
     */

    if (!params || !channels_ghz || !crosstalk_db) return WDM_ERR_NULL_PTR;
    if (num_channels < 1 || num_channels > params->num_ports)
        return WDM_ERR_INVALID_PARAM;

    double spacing = params->channel_spacing_ghz;
    double bw_3db = params->passband_3db_ghz;

    for (int i = 0; i < num_channels; i++) {
        for (int j = 0; j < num_channels; j++) {
            int idx = i * num_channels + j;
            if (i == j) {
                /* On-channel: insertion loss */
                crosstalk_db[idx] = -params->insertion_loss_db;
            } else {
                /* Off-channel: crosstalk = -IL - isolation * attenuation_factor
                 *
                 * attenuation_factor = exp(-(offset/spacing)^2 / (2*sigma_norm^2))
                 * where sigma_norm controls how fast isolation improves with distance.
                 *
                 * At adjacent channel (offset=spacing): atten ~ 1 → XT ≈ -(IL+isolation)
                 * At far offset: atten → 0 → XT ≈ -(IL+isolation+rolloff)
                 */
                double offset_ghz = channels_ghz[j] - channels_ghz[i];
                double offset_norm = fabs(offset_ghz) / spacing;
                /* Gaussian decay of coupling with distance */
                double sigma_norm = bw_3db / (spacing * sqrt(2.0 * log(2.0)));
                if (sigma_norm <= 0.0) sigma_norm = 0.3;
                double coupling = exp(-0.5 * offset_norm * offset_norm
                                      / (sigma_norm * sigma_norm));

                double base_isolation = params->isolation_db;
                double extra_atten = params->nonadj_isolation_db - params->isolation_db;
                if (extra_atten < 0.0) extra_atten = 10.0;

                crosstalk_db[idx] = -(params->insertion_loss_db + base_isolation
                                      + extra_atten * (1.0 - coupling));
                /* Clamp to reasonable floor */
                if (crosstalk_db[idx] < -80.0) crosstalk_db[idx] = -80.0;
            }
        }
    }

    return WDM_OK;
}

double wdm_adjacent_isolation(const double *crosstalk_db,
                               int num_channels, int channel)
{
    /* Adjacent channel isolation:
     * For a given channel i, find the minimum of:
     *   C[i][i] - C[i][i-1]  (lower adjacent)
     *   C[i][i] - C[i][i+1]  (upper adjacent)
     *
     * This represents how well the demux separates channel i from its
     * immediate neighbors. Higher is better.
     */

    if (!crosstalk_db || num_channels < 2) return -1.0;
    if (channel < 0 || channel >= num_channels) return -1.0;

    double diag = crosstalk_db[channel * num_channels + channel];
    double iso_lower = 100.0, iso_upper = 100.0;

    if (channel > 0) {
        double leak = crosstalk_db[channel * num_channels + (channel - 1)];
        iso_lower = diag - leak; /* diag is negative (loss), leak more negative */
    }
    if (channel < num_channels - 1) {
        double leak = crosstalk_db[channel * num_channels + (channel + 1)];
        iso_upper = diag - leak;
    }

    return (iso_lower < iso_upper) ? iso_lower : iso_upper;
}

double wdm_total_crosstalk(const double *crosstalk_db,
                            int num_channels, int target_channel)
{
    /* Total crosstalk = sum of all off-diagonal leakage powers
     * at target port, expressed in dB relative to signal.
     *
     * P_crosstalk_linear = Σ_{j≠i} 10^(C[i][j]/10)
     * Total XT_dB = 10*log10(P_crosstalk_linear / 10^(C[i][i]/10))
     *              = 10*log10(Σ_{j≠i} 10^((C[i][j]-C[i][i])/10))
     */

    if (!crosstalk_db || num_channels < 2) return -100.0;
    if (target_channel < 0 || target_channel >= num_channels) return -100.0;

    double diag = crosstalk_db[target_channel * num_channels + target_channel];
    double sum_linear = 0.0;

    for (int j = 0; j < num_channels; j++) {
        if (j == target_channel) continue;
        double delta_db = crosstalk_db[target_channel * num_channels + j] - diag;
        sum_linear += pow(10.0, delta_db / 10.0);
    }

    if (sum_linear <= 0.0) return -100.0;
    return 10.0 * log10(sum_linear);
}

/* =========================================================================
 * Mux/Demux Device Analysis (L2, L5)
 * ========================================================================= */

int wdm_measure_3db_bandwidth(const double *freq_ghz,
                               const double *transmission_db,
                               int n_points,
                               double *bw_3db_ghz,
                               double *center_ghz)
{
    /* Find the 3-dB bandwidth from spectral data.
     *
     * Algorithm:
     * 1. Find peak transmission and its frequency (center)
     * 2. Walk outward from peak until transmission drops 3 dB
     * 3. BW = f_upper - f_lower
     *
     * Uses linear interpolation for fractional-frequency accuracy.
     */

    if (!freq_ghz || !transmission_db || !bw_3db_ghz || !center_ghz)
        return WDM_ERR_NULL_PTR;
    if (n_points < 3) return WDM_ERR_INVALID_PARAM;

    /* Find peak */
    double peak_t_db = transmission_db[0];
    int peak_idx = 0;
    for (int i = 1; i < n_points; i++) {
        if (transmission_db[i] > peak_t_db) {
            peak_t_db = transmission_db[i];
            peak_idx = i;
        }
    }
    *center_ghz = freq_ghz[peak_idx];

    double t_3db = peak_t_db - 3.0;

    /* Walk left from peak */
    double f_lower = freq_ghz[0];
    for (int i = peak_idx; i > 0; i--) {
        if (transmission_db[i] >= t_3db && transmission_db[i-1] < t_3db) {
            /* Interpolate */
            double frac = (t_3db - transmission_db[i-1])
                        / (transmission_db[i] - transmission_db[i-1]);
            f_lower = freq_ghz[i-1] + frac * (freq_ghz[i] - freq_ghz[i-1]);
            break;
        }
    }

    /* Walk right from peak */
    double f_upper = freq_ghz[n_points-1];
    for (int i = peak_idx; i < n_points - 1; i++) {
        if (transmission_db[i] >= t_3db && transmission_db[i+1] < t_3db) {
            double frac = (t_3db - transmission_db[i])
                        / (transmission_db[i+1] - transmission_db[i]);
            f_upper = freq_ghz[i] + frac * (freq_ghz[i+1] - freq_ghz[i]);
            break;
        }
    }

    *bw_3db_ghz = f_upper - f_lower;
    if (*bw_3db_ghz < 0.0) *bw_3db_ghz = 0.0;
    return WDM_OK;
}

double wdm_passband_ripple(const double *freq_ghz,
                            const double *transmission_db,
                            int n_points,
                            double window_ghz)
{
    /* Compute passband ripple within a window around center frequency.
     *
     * Ripple (dB) = max(T) - min(T) within window.
     *
     * The window is typically ±25% of the channel spacing or
     * ±50% of the nominal passband.
     */

    if (!freq_ghz || !transmission_db || n_points < 2) return 0.0;

    /* First find the peak to determine the center */
    double peak_t = transmission_db[0];
    int peak_idx = 0;
    for (int i = 1; i < n_points; i++) {
        if (transmission_db[i] > peak_t) {
            peak_t = transmission_db[i];
            peak_idx = i;
        }
    }

    double center_f = freq_ghz[peak_idx];
    double t_max = -1e9, t_min = 1e9;
    int count_in_window = 0;

    for (int i = 0; i < n_points; i++) {
        if (fabs(freq_ghz[i] - center_f) <= window_ghz) {
            if (transmission_db[i] > t_max) t_max = transmission_db[i];
            if (transmission_db[i] < t_min) t_min = transmission_db[i];
            count_in_window++;
        }
    }

    if (count_in_window < 2) return 0.0;
    return t_max - t_min;
}

/* =========================================================================
 * Channel Power Equalization (L5)
 * ========================================================================= */

double wdm_equalize_channel_powers(const double *channel_powers_dbm,
                                    int num_channels,
                                    double *equalization_db)
{
    /* Equalize channel powers to the level of the weakest channel.
     *
     * For each channel i:
     *   atten_i = P_i - P_min  (dB to attenuate)
     *
     * This ensures all channels have equal power for uniform
     * OSNR and BER performance.
     *
     * Returns the maximum power imbalance (dB).
     */

    if (!channel_powers_dbm || !equalization_db || num_channels < 1)
        return 0.0;

    double p_min = channel_powers_dbm[0];
    double p_max = channel_powers_dbm[0];

    for (int i = 1; i < num_channels; i++) {
        if (channel_powers_dbm[i] < p_min) p_min = channel_powers_dbm[i];
        if (channel_powers_dbm[i] > p_max) p_max = channel_powers_dbm[i];
    }

    for (int i = 0; i < num_channels; i++) {
        equalization_db[i] = channel_powers_dbm[i] - p_min;
        if (equalization_db[i] < 0.0) equalization_db[i] = 0.0;
    }

    return p_max - p_min;
}

double wdm_power_equalization_osnr_penalty(const double *channel_powers_dbm,
                                            int num_channels)
{
    /* OSNR penalty for non-uniform channel powers.
     *
     * The weakest channel suffers the worst OSNR. The penalty
     * relative to the mean power is:
     *
     * Penalty (dB) = P_mean_dBm - P_min_dBm
     *
     * This represents the additional OSNR needed to compensate
     * for the power imbalance.
     */

    if (!channel_powers_dbm || num_channels < 1) return 0.0;

    double p_min = channel_powers_dbm[0];
    double sum_linear = 0.0;

    for (int i = 0; i < num_channels; i++) {
        if (channel_powers_dbm[i] < p_min) p_min = channel_powers_dbm[i];
        sum_linear += pow(10.0, channel_powers_dbm[i] / 10.0);
    }

    double p_mean_db = 10.0 * log10(sum_linear / num_channels);
    return p_mean_db - p_min;
}

/* =========================================================================
 * Optical Interleaver (L2, L6)
 * ========================================================================= */

void wdm_interleaver_response(double freq_ghz,
                               double fsr_ghz,
                               double phase_offset_deg,
                               double *t_odd_db,
                               double *t_even_db)
{
    /* Optical interleaver based on Michelson interferometer
     * with Gires-Tournois etalons.
     *
     * Transfer functions:
     *   T_odd(f)  = cos²(π * f / FSR + φ/2)
     *   T_even(f) = sin²(π * f / FSR + φ/2)
     *
     * Both ports are complementary: T_odd + T_even = 1 (lossless).
     *
     * The FSR (free spectral range) determines the periodicity:
     * one output port passes every other ITU channel.
     *
     * Phase offset φ allows fine-tuning of the channel alignment.
     *
     * Reference: Cao et al., "Interleaver Technology", J. Lightwave
     * Tech., 2004.
     */

    if (!t_odd_db || !t_even_db) return;
    if (fsr_ghz <= 0.0) {
        *t_odd_db = -3.0;
        *t_even_db = -3.0;
        return;
    }

    double phase_rad = phase_offset_deg * M_PI / 180.0;
    double arg = M_PI * freq_ghz / fsr_ghz + phase_rad / 2.0;

    double t_odd_linear = cos(arg) * cos(arg);
    double t_even_linear = sin(arg) * sin(arg);

    /* Convert to dB, with floor at -60 dB */
    *t_odd_db = 10.0 * log10(t_odd_linear > 1e-6 ? t_odd_linear : 1e-6);
    *t_even_db = 10.0 * log10(t_even_linear > 1e-6 ? t_even_linear : 1e-6);
}

/* =========================================================================
 * Device Parameter Validation (L1)
 * ========================================================================= */

bool wdm_validate_mux_params(const mux_demux_params_t *params)
{
    /* Validate physical plausibility of mux/demux parameters.
     *
     * Checks:
     *   - Positive number of ports
     *   - Insertion loss between 0 and 20 dB
     *   - Channel spacing > 0
     *   - Isolation > insertion loss
     *   - 3dB bandwidth < channel spacing (to avoid excessive crosstalk)
     *   - Ripple < insertion loss
     *   - PDL < 5 dB (typically < 0.5 dB)
     */

    if (!params) return false;
    if (params->num_ports < 1) return false;
    if (params->insertion_loss_db < 0.0 || params->insertion_loss_db > 20.0)
        return false;
    if (params->channel_spacing_ghz <= 0.0) return false;
    if (params->passband_3db_ghz <= 0.0) return false;
    if (params->passband_3db_ghz >= params->channel_spacing_ghz)
        return false; /* Excessive overlap */
    if (params->isolation_db < params->insertion_loss_db)
        return false; /* Isolation must exceed IL */
    if (params->ripple_db < 0.0 || params->ripple_db > params->insertion_loss_db)
        return false;
    if (params->pdl_db < 0.0 || params->pdl_db > 5.0) return false;

    return true;
}
