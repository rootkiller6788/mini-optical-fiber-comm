/**
 * wdm_link_budget.c — WDM Link Budget and Transmission Performance (L3, L4, L6)
 *
 * Implements the complete end-to-end link budget for WDM systems:
 * power budget, OSNR computation (single and multi-span), BER/Q-factor
 * estimation, nonlinear penalty, dispersion penalty, four-wave mixing
 * analysis, and maximum reach calculation.
 *
 * All formulas follow standard ITU-T and industry references:
 *
 * Key relationships:
 *   OSNR (dB) = P_tx(dBm) - NF(dB) - 10*log10(N) - α*L(dB) + 58
 *   Q ≈ √(OSNR_linear * B_ref / B_elec)
 *   BER = 0.5 * erfc(Q/√2)
 *
 * References:
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8-10
 *   - ITU-T G.Sup39, "Optical system design and engineering considerations"
 *   - ITU-T G.692, "Optical interfaces for multichannel systems"
 *   - Kaminow, Li, Willner (eds.), "Optical Fiber Telecommunications VIA/B" (2013)
 */

#include "wdm_link_budget.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <assert.h>

/* =========================================================================
 * Helper: erfc approximation (L3)
 * ========================================================================= */

/**
 * Compute the complementary error function erfc(x).
 *
 * Uses the Horner-form rational approximation from
 * Cody (1969) and Abramowitz & Stegun 7.1.26,
 * with relative error < 1.2e-7 for all x.
 */
static double wdm_erfc_approx(double x)
{
    /* For x < 0, use erfc(-x) = 2 - erfc(x), but we only need x >= 0 */
    if (x < 0) return 2.0 - wdm_erfc_approx(-x);

    /* Constants for approximation */
    const double p = 0.3275911;
    const double a1 = 0.254829592;
    const double a2 = -0.284496736;
    const double a3 = 1.421413741;
    const double a4 = -1.453152027;
    const double a5 = 1.061405429;

    double t = 1.0 / (1.0 + p * x);
    double poly = ((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t;
    return poly * exp(-x * x);
}

/**
 * Inverse complementary error function erfc⁻¹(y).
 *
 * Uses a combined approach:
 *   - For moderate y: rational Winitzki approximation as initial guess
 *   - For small y (< 1e-6): asymptotic expansion as initial guess
 *   - Followed by 2 Newton-Raphson refinement steps
 *
 * Accuracy: better than 0.0001 for y ∈ [1e-15, 1.999].
 */
static double wdm_erfcinv_approx(double y)
{
    if (y >= 2.0) return -100.0;
    if (y <= 0.0) return 100.0;

    double x;

    if (y > 1.0) {
        /* y in (1, 2) — use symmetry */
        x = -wdm_erfcinv_approx(2.0 - y);
        return x;
    }

    /* Initial guess: blend between Winitzki and asymptotic */
    if (y > 1e-6) {
        /* Moderate region — Winitzki approximation */
        double t = y * (2.0 - y) / 2.0;
        if (t <= 0.0) return 0.0;
        x = sqrt(-2.0 / M_PI * log(t));
    } else {
        /* Asymptotic region: erfc(x) ~ exp(-x^2)/(x*sqrt(pi))
         * Solve iteratively: x = sqrt(-ln(y*sqrt(pi))) as first guess */
        x = sqrt(-log(y * 1.7724538509)); /* sqrt(pi) = 1.77245 */
        /* Refine: x = sqrt(-ln(y * x * sqrt(pi))) */
        x = sqrt(-log(y * x * 1.7724538509 + 1e-300));
    }

    /* Two Newton-Raphson iterations */
    for (int iter = 0; iter < 2; iter++) {
        double erfc_x = wdm_erfc_approx(x);
        double deriv = -1.1283791670955126 * exp(-x * x); /* -2/sqrt(pi) * exp(-x^2) */
        if (fabs(deriv) < 1e-30) break;
        x = x - (erfc_x - y) / deriv;
    }

    return x;
}

/* =========================================================================
 * Power Budget (L3, L6)
 * ========================================================================= */

double wdm_total_passive_loss(double fiber_length_km,
                               double attenuation_db_km,
                               int num_splices, double splice_loss_db,
                               int num_connectors, double connector_loss_db,
                               double mux_loss_db, double demux_loss_db)
{
    /* Total passive (unamplified) loss in a WDM link.
     *
     * Total Loss = fiber_loss + splice_losses + connector_losses
     *            + mux_loss + demux_loss
     *
     * Fiber loss: α * L  (dB)
     *   α = attenuation_db_km (typically 0.2 dB/km @ 1550 nm, C-band)
     *   L = fiber_length_km
     *
     * Splice loss: typically 0.05-0.1 dB/splice (fusion splice)
     * Connector loss: typically 0.3-0.5 dB/connector pair
     * Mux/Demux loss: typically 3-8 dB each
     *
     * Example: 80 km link, 0.22 dB/km, 3 splices @ 0.1 dB,
     *          2 connectors @ 0.3 dB, 6 dB mux, 6 dB demux
     *          → Total = 17.6 + 0.3 + 0.6 + 6 + 6 = 30.5 dB
     */

    double fiber_loss = fiber_length_km * attenuation_db_km;
    double splice_loss_total = (double)num_splices * splice_loss_db;
    double connector_loss_total = (double)num_connectors * connector_loss_db;

    return fiber_loss + splice_loss_total + connector_loss_total
           + mux_loss_db + demux_loss_db;
}

double wdm_required_amplifier_gain(double span_length_km,
                                    double attenuation_db_km)
{
    /* For transparently amplified spans, the amplifier gain must
     * exactly compensate the span loss:
     *
     * G (dB) = α * L_span (dB)
     *
     * This maintains constant signal power after each span
     * (power per channel P_ch is the same at the input of
     * each amplifier).
     *
     * Typical: 80 km span @ 0.22 dB/km → G = 17.6 dB
     */

    return span_length_km * attenuation_db_km;
}

double wdm_received_power(double tx_power_dbm,
                           int num_spans,
                           double span_loss_db,
                           double amp_gain_db,
                           double mux_loss_db,
                           double demux_loss_db)
{
    /* Received power per channel after N amplified spans.
     *
     * P_rx(dBm) = P_tx(dBm) - mux_loss - N*span_loss
     *            + N*amp_gain - demux_loss
     *
     * For transparent amplification (amp_gain = span_loss):
     * P_rx(dBm) = P_tx(dBm) - mux_loss - demux_loss
     *
     * The amplifiers perfectly compensate the fiber loss, so the
     * net loss is only from the mux/demux.
     *
     * Note: This ignores gain saturation and power transients.
     */

    return tx_power_dbm - mux_loss_db
           - num_spans * span_loss_db
           + num_spans * amp_gain_db
           - demux_loss_db;
}

/* =========================================================================
 * OSNR Computation (L3, L4)
 * ========================================================================= */

double wdm_ase_noise_power(double gain_linear, double noise_figure_db,
                            double center_freq_hz, double ref_bw_hz)
{
    /* ASE noise power from a single optical amplifier.
     *
     * P_ASE = 2 * n_sp * h * ν * (G - 1) * B_ref
     *
     * where:
     *   n_sp = spontaneous emission factor
     *   NF(dB) = 10*log10(2*n_sp * (G-1)/G + 1/G)
     *
     * For high gain (G >> 1):
     *   NF(dB) ≈ 10*log10(2*n_sp)
     *   n_sp ≈ 10^(NF/10) / 2
     *
     * The factor 2 accounts for two orthogonal polarization modes.
     * h = 6.62607e-34 J·s (Planck constant)
     * ν = center_freq_hz (Hz)
     * B_ref = reference bandwidth (Hz), typically 12.5 GHz = 0.1 nm
     *
     * Example: G=100 (20 dB), NF=5 dB, ν=193.4 THz, B_ref=12.5 GHz
     *   n_sp = 10^0.5 / 2 = 3.16/2 = 1.58
     *   P_ASE = 2 * 1.58 * 6.63e-34 * 1.934e14 * 99 * 1.25e10
     *         ≈ 2 * 1.58 * 1.28e-19 * 99 * 1.25e10
     *         ≈ 5.03e-8 W ≈ -43 dBm
     */

    if (gain_linear <= 0.0 || center_freq_hz <= 0.0) return 0.0;

    double nf_linear = pow(10.0, noise_figure_db / 10.0);
    double n_sp;

    if (gain_linear > 10.0) {
        /* High-gain approximation */
        n_sp = nf_linear / 2.0;
    } else {
        /* Exact: NF = 2*n_sp*(G-1)/G + 1/G */
        n_sp = (nf_linear - 1.0 / gain_linear) * gain_linear
               / (2.0 * (gain_linear - 1.0));
        if (gain_linear <= 1.00001) {
            n_sp = nf_linear / 2.0;
        }
    }
    if (n_sp < 1.0) n_sp = 1.0; /* quantum limit */

    return 2.0 * n_sp * WDM_H_PLANCK * center_freq_hz
           * (gain_linear - 1.0) * ref_bw_hz;
}

double wdm_osnr_multi_span(double tx_power_dbm,
                            int num_spans,
                            double span_loss_db,
                            double noise_figure_db,
                            double center_wl_nm,
                            double ref_bw_ghz)
{
    /* End-to-end OSNR for a multi-span link with identical amplifiers.
     *
     * The classic "58 rule" for OSNR estimation:
     *
     * OSNR(dB) = 58 + P_tx(dBm) - NF(dB) - 10*log10(N) - α*L_span(dB)
     *
     * Derivation:
     *   58 ≈ -10*log10(h * ν * B_ref)  [h*ν*B_ref in dBm]
     *
     * At λ = 1550 nm (ν = 193.4 THz), B_ref = 12.5 GHz:
     *   h*ν = 6.626e-34 * 1.934e14 = 1.28e-19 J
     *   h*ν*B_ref = 1.28e-19 * 12.5e9 = 1.60e-9 W
     *   10*log10(1.60e-9) = -88.0 dB  → in dBm: -58.0 dBm
     *   So: 10*log10(h*ν*B_ref * 1e3) = -58.0
     *   → -10*log10(h*ν*B_ref) = 58  (in dB, additive to P_tx in dBm)
     *
     * More precise formula:
     *   OSNR(dB) = P_tx(dBm) - 10*log10(N) - 10*log10(h*ν*B_ref*1e3)
     *            - NF(dB) - α*L_span(dB)
     *
     * @param tx_power_dbm    Per-channel launch power (dBm)
     * @param num_spans       Number of amplified spans
     * @param span_loss_db    Fiber loss per span (dB)
     * @param noise_figure_db Amplifier noise figure (dB)
     * @param center_wl_nm    Signal wavelength (nm)
     * @param ref_bw_ghz      OSNR reference bandwidth (GHz), typically 12.5
     * @return OSNR (dB / ref_bw)
     */

    if (num_spans <= 0 || center_wl_nm <= 0.0 || ref_bw_ghz <= 0.0)
        return 0.0;

    /* Photon energy: h * c / λ */
    double freq_hz = WDM_C0 / (center_wl_nm * 1e-9);
    double h_nu = WDM_H_PLANCK * freq_hz; /* Joules */
    double noise_in_ref_bw_mw = h_nu * ref_bw_ghz * 1e9 * 1e3; /* mW */
    double noise_floor_dbm = 10.0 * log10(noise_in_ref_bw_mw);
    /* This is the noise power (dBm) in the ref BW for n_sp=1, G>>1 */

    /* OSNR = P_tx / (N * P_ASE_per_span)
     * P_ASE_per_span = 2*n_sp * h*ν * (G-1) * B_ref
     *                ≈ 2*n_sp * h*ν * G * B_ref  (G >> 1)
     *                ≈ nf_linear * h*ν * G * B_ref  (since 2*n_sp ≈ nf_linear)
     *
     * In dB: P_ASE_per_span(dBm) = NF(dB) + 10*log10(h*ν*B_ref*mW)
     *                             + G(dB)
     */

    double nf_linear = pow(10.0, noise_figure_db / 10.0);

    /* ASE per span (dBm) */
    double p_ase_per_span_dbm = noise_floor_dbm
                                + 10.0 * log10(nf_linear)
                                + span_loss_db;

    /* Total ASE from N spans */
    double p_ase_total_mw = num_spans * pow(10.0, p_ase_per_span_dbm / 10.0);
    double p_sig_mw = pow(10.0, tx_power_dbm / 10.0);

    if (p_ase_total_mw <= 0.0) return 100.0;

    double osnr_linear = p_sig_mw / p_ase_total_mw;
    return 10.0 * log10(osnr_linear);
}

double wdm_osnr_from_powers(double signal_power_dbm, double ase_power_dbm)
{
    /* Direct OSNR from signal and noise powers.
     *
     * OSNR(dB) = P_sig(dBm) - P_ASE(dBm)  (when both in same ref BW)
     */

    return signal_power_dbm - ase_power_dbm;
}

double wdm_required_osnr(double ber_target, int modulation_format,
                          double symbol_rate_ghz, double ref_bw_ghz)
{
    /* Compute the required OSNR for a given BER target.
     *
     * OOK (On-Off Keying, direct detection):
     *   Q = √2 * erfc⁻¹(2*BER)
     *   SNR_per_bit = Q² / 2
     *   OSNR_req(dB) = 10*log10(Q²/2 * R_b / B_ref)
     *
     * DPSK:
     *   ~3 dB better than OOK (Q_dpsk = Q_ook / √2)
     *
     * QPSK (coherent detection):
     *   BER = 0.5*erfc(Q/√2) per symbol, same as OOK
     *   But 2 bits/symbol → same OSNR as OOK at same bit rate
     *
     * 16-QAM (coherent, Gray coding):
     *   BER ≈ 3/8 * erfc(√(Q²/10)) (approximate)
     *   ~7 dB worse than QPSK for same BER
     */

    if (ber_target <= 0.0 || ber_target >= 0.5) return 100.0;
    if (symbol_rate_ghz <= 0.0 || ref_bw_ghz <= 0.0) return 100.0;

    double Q_req;

    switch (modulation_format) {
        case 0: /* OOK */
            Q_req = M_SQRT2 * wdm_erfcinv_approx(2.0 * ber_target);
            break;
        case 1: /* DPSK — ~3 dB advantage over OOK */
            Q_req = wdm_erfcinv_approx(2.0 * ber_target);
            break;
        case 2: /* QPSK — same as OOK at symbol level */
            Q_req = M_SQRT2 * wdm_erfcinv_approx(2.0 * ber_target);
            break;
        case 3: /* 16-QAM — approximate */
            Q_req = M_SQRT2 * wdm_erfcinv_approx(2.0 * ber_target);
            /* Account for higher SNR requirement: ~4 dB penalty
             * relative to QPSK at BER=1e-3 */
            Q_req *= 2.5; /* ~8 dB in SNR, ~4 dB in OSNR */
            break;
        default:
            Q_req = M_SQRT2 * wdm_erfcinv_approx(2.0 * ber_target);
            break;
    }

    /* SNR per bit = Q² / 2 (for OOK, approximately) */
    double snr_per_bit = Q_req * Q_req / 2.0;

    /* OSNR needed: OSNR = SNR_per_bit * (bit_rate / B_ref)
     * Bit rate ≈ symbol_rate for OOK, 2*symbol_rate for QPSK */
    double bit_rate_ghz = symbol_rate_ghz;
    if (modulation_format == 2 || modulation_format == 1) {
        bit_rate_ghz = symbol_rate_ghz * 2.0; /* QPSK: 2 bits/symbol */
    } else if (modulation_format == 3) {
        bit_rate_ghz = symbol_rate_ghz * 4.0; /* 16-QAM: 4 bits/symbol */
    }

    double osnr_linear = snr_per_bit * bit_rate_ghz / ref_bw_ghz;
    return 10.0 * log10(osnr_linear > 0.0 ? osnr_linear : 1e-15);
}

/* =========================================================================
 * BER and Q-Factor (L3, L4)
 * ========================================================================= */

double wdm_q_factor_from_osnr(double osnr_db, double ref_bw_ghz,
                               double electrical_bw_ghz)
{
    /* Convert OSNR to Q-factor for OOK with ASE-limited detection.
     *
     * For an optically pre-amplified receiver, the dominant noise
     * is signal-ASE beat noise:
     *
     * Q² ≈ 2 * OSNR_linear * B_ref / B_elec
     *
     * where OSNR_linear = 10^(osnr_db/10).
     *
     * Derivation:
     *   Signal current: I_sig = R * P_sig (R = responsivity)
     *   Signal-ASE beat noise: σ²_sig-ase = R² * 2*P_sig*P_ase/B_ref*B_elec
     *   ASE-ASE beat noise: σ²_ase-ase = negligible for high OSNR
     *   Thermal noise: σ²_th = negligible for amplified systems
     *
     *   Q = I_sig / (σ_total₁ + σ_total₀) ≈ I_sig / (2*σ_total)
     *     = R*P_sig / (2 * R * √(2*P_sig*P_ase*B_elec/B_ref))
     *     = √P_sig * √(B_ref/(2*P_ase*B_elec))
     *     = √(OSNR_linear * B_ref / (2*B_elec))
     *
     *   Q² = OSNR_linear * B_ref / (2*B_elec)
     *
     * Actually with balanced detection: Q² = 4*OSNR_linear*B_ref/B_elec
     * Standard formula (conservative): Q² ≈ 2*OSNR_linear*B_ref/B_elec
     */

    if (electrical_bw_ghz <= 0.0 || ref_bw_ghz <= 0.0) return 0.0;

    double osnr_linear = pow(10.0, osnr_db / 10.0);
    double q_sq = 2.0 * osnr_linear * ref_bw_ghz / electrical_bw_ghz;
    return sqrt(q_sq > 0.0 ? q_sq : 0.0);
}

double wdm_ber_from_q_factor(double q_factor)
{
    /* Compute BER from Q-factor.
     *
     * BER = 0.5 * erfc(Q / √2)
     *
     * This assumes Gaussian noise statistics and optimal
     * decision threshold (at the midpoint between 0 and 1 levels).
     *
     * Typical values:
     *   Q = 6.0 → BER ≈ 1.0e-9
     *   Q = 7.0 → BER ≈ 1.3e-12
     *   Q = 8.0 → BER ≈ 6.2e-16
     *
     * Reference: Agrawal (2021), Section 4.5.1
     */

    if (q_factor <= 0.0) return 0.5;
    return 0.5 * wdm_erfc_approx(q_factor / M_SQRT2);
}

double wdm_q_factor_from_ber(double ber)
{
    /* Compute Q-factor from BER (inverse of above).
     *
     * Q = √2 * erfc⁻¹(2*BER)
     */

    if (ber <= 0.0) return 100.0;
    if (ber >= 0.5) return 0.0;
    return M_SQRT2 * wdm_erfcinv_approx(2.0 * ber);
}

/* =========================================================================
 * Nonlinear Penalties (L3, L6, L8)
 * ========================================================================= */

double wdm_nonlinear_penalty(double tx_power_dbm,
                              int num_spans,
                              double span_length_km,
                              double alpha_db_km,
                              double gamma_w_km,
                              double a_eff_um2)
{
    /* Nonlinear penalty from Kerr effect in optical fiber.
     *
     * The nonlinear phase shift accumulated over N spans:
     *
     *   φ_NL = γ * P_peak * L_eff * N
     *
     * where:
     *   γ = 2π * n₂ / (λ * A_eff)  — nonlinear coefficient (1/W·km)
     *   L_eff = (1 - exp(-α*L)) / α  — effective length
     *   α is the attenuation in Np/km (α_dB/km / 4.343)
     *
     * The penalty in dB is approximately:
     *   Penalty ≈ a * φ_NL² for φ_NL < φ_threshold
     *
     * where a ≈ 0.1 dB/rad² and φ_threshold ≈ 1 rad.
     *
     * For γ given as input, we use it directly.
     * If γ is not provided (gamma_w_km ≈ 0), compute from n₂ and A_eff:
     *   n₂ (silica) ≈ 2.6e-20 m²/W
     *   A_eff (SMF) ≈ 80 μm²
     *   γ = 2π * n₂ / (λ * A_eff) ≈ 2π*2.6e-20/(1.55e-6*80e-12) ≈ 1.32 W⁻¹km⁻¹
     */

    if (num_spans <= 0 || span_length_km <= 0.0) return 0.0;

    /* Convert dB/km to Np/km: α_linear = α_dB / 4.34294482 */
    double alpha_lin = alpha_db_km / 4.34294482;

    /* Effective length per span */
    double L_eff;
    if (alpha_lin * span_length_km < 1e-6) {
        L_eff = span_length_km; /* short span — negligible loss */
    } else {
        L_eff = (1.0 - exp(-alpha_lin * span_length_km)) / alpha_lin;
    }

    /* Use provided γ or estimate from standard fiber parameters */
    double gamma = gamma_w_km;
    if (gamma <= 0.0 && a_eff_um2 > 0.0) {
        /* Typical silica nonlinear refractive index n₂ = 2.6e-20 m²/W */
        double n2 = 2.6e-20;
        double lambda_m = 1.55e-6;
        double a_eff_m2 = a_eff_um2 * 1e-12;
        gamma = 2.0 * M_PI * n2 / (lambda_m * a_eff_m2) * 1e-3;
        /* multiply by 1e-3 to convert (W·m)⁻¹ to (W·km)⁻¹ */
    }
    if (gamma <= 0.0) gamma = 1.3; /* default SMF */

    /* Peak power (linear, W) from dBm */
    double p_tx_w = pow(10.0, (tx_power_dbm - 30.0) / 10.0);

    /* Nonlinear phase shift */
    double phi_nl = gamma * p_tx_w * L_eff * num_spans;

    /* Penalty: approximately 10*log10(1 + (φ_NL/1.0)²) dB
     * This is a simplified model. More accurate models use
     * the Nonlinear-Schrödinger equation (NLSE) simulation. */
    double phi_threshold = 1.0;
    double penalty_linear = 1.0 + (phi_nl / phi_threshold) * (phi_nl / phi_threshold);
    return 10.0 * log10(penalty_linear > 1.0 ? penalty_linear : 1.0);
}

double wdm_fwm_penalty(double tx_power_dbm,
                        int num_channels,
                        double channel_spacing_ghz,
                        double span_length_km,
                        double attenuation_db_km,
                        double dispersion_ps_nm_km,
                        double center_wl_nm,
                        double a_eff_um2,
                        double n2_m2_W)
{
    /* Four-Wave Mixing (FWM) penalty for DWDM systems.
     *
     * FWM generates new frequencies at f_ijk = f_i + f_j - f_k
     * (where i,j ≠ k), causing inter-channel crosstalk.
     *
     * The FWM efficiency η depends on the phase mismatch:
     *
     *   η = α²/(α² + Δβ²) * [1 + 4·exp(-αL)·sin²(ΔβL/2)/(1-exp(-αL))²]
     *
     * Phase mismatch:
     *   Δβ = 2π·λ²/c · D · (f_i - f_k)(f_j - f_k)
     *      = 2π·c/λ² · D · (Δλ_i·Δλ_j)
     *
     * where D is the chromatic dispersion parameter.
     *
     * FWM power at f_ijk (relative to signal):
     *   P_ijk ∝ (γ·P·L_eff)² · η / 9
     *
     * The penalty is the sum over all FWM terms falling into
     * each channel:
     *   Penalty ≈ 10*log10(1 + Σ P_ijk/P_sig)
     *
     * This computes an approximate penalty based on the
     * dominant nearest-neighbor FWM interactions.
     */

    if (num_channels < 3 || channel_spacing_ghz <= 0.0) return 0.0;

    /* Gamma computation */
    double lambda_m = center_wl_nm * 1e-9;
    double a_eff_m2 = a_eff_um2 * 1e-12;
    double n2 = (n2_m2_W > 0.0) ? n2_m2_W : 2.6e-20;
    double gamma = 2.0 * M_PI * n2 / (lambda_m * a_eff_m2) * 1e-3;

    double p_tx_w = pow(10.0, (tx_power_dbm - 30.0) / 10.0);
    double alpha_lin = attenuation_db_km / 4.34294482;
    double L_eff = (1.0 - exp(-alpha_lin * span_length_km)) / alpha_lin;

    /* Phase mismatch for adjacent channels:
     * Δβ = 2π·λ²/c · D · (Δf)²  for equally spaced channels i, i+d, i+2d
     *
     * D (ps/nm·km) → D (s/m²): D_ps * 1e-3
     * Δf (GHz) → Δf (Hz): Δf_ghz * 1e9
     * Δβ (1/m) = 2π * λ²/c * D * Δf²
     */
    double D_s_m2 = dispersion_ps_nm_km * 1e-3; /* ps/nm·km → s/m² */
    double df_hz = channel_spacing_ghz * 1e9;
    double delta_beta = 2.0 * M_PI * lambda_m * lambda_m / WDM_C0
                        * D_s_m2 * df_hz * df_hz;
    if (delta_beta < 0) delta_beta = fabs(delta_beta);

    double alpha_sq = alpha_lin * alpha_lin;
    double delta_beta_sq = delta_beta * delta_beta;

    /* FWM efficiency */
    double alpha_L = alpha_lin * span_length_km;
    double exp_neg_alpha_L = exp(-alpha_L);
    double sin_half_beta_L = sin(delta_beta * span_length_km / 2.0);
    double denom_part = (1.0 - exp_neg_alpha_L);
    double eta;

    if (denom_part < 1e-10) {
        eta = 1.0; /* no loss — maximum FWM */
    } else {
        eta = alpha_sq / (alpha_sq + delta_beta_sq)
              * (1.0 + 4.0 * exp_neg_alpha_L
                 * sin_half_beta_L * sin_half_beta_L
                 / (denom_part * denom_part));
    }

    /* FWM power relative to signal (single dominant term):
     * P_fwm/P_sig ≈ (γ * P * L_eff)² * η / 9
     * For each channel, sum over ~num_channels/2 FWM terms.
     * Approximate: penalty ∝ num_channels * (γPL_eff)² * η */
    double fwm_power_ratio = (gamma * p_tx_w * L_eff)
                              * (gamma * p_tx_w * L_eff)
                              * eta / 9.0;
    /* Number of FWM terms overlapping each channel */
    double num_fwm_terms = (double)(num_channels - 1) / 2.0;
    double total_fwm_ratio = fwm_power_ratio * num_fwm_terms;

    if (total_fwm_ratio <= 0.0) return 0.0;
    return 10.0 * log10(1.0 + total_fwm_ratio);
}

double wdm_dispersion_penalty(double residual_dispersion_ps_nm,
                               double spectral_width_nm,
                               double bit_rate_gbps)
{
    /* Dispersion penalty from pulse broadening.
     *
     * The dispersion-induced pulse broadening:
     *   Δτ (ps) = D_residual (ps/nm) * Δλ (nm)
     *
     * where D_residual is the uncompensated dispersion and
     * Δλ is the optical spectral width.
     *
     * The penalty depends on how much the pulse spreads
     * relative to the bit period:
     *   Penalty(dB) ≈ 5 * (Δτ / T_bit)²
     *
     * where T_bit = 1 / bit_rate is the bit period.
     *
     * For example: D_residual=500 ps/nm, Δλ=0.1 nm, R=10 Gbps
     *   Δτ = 500 * 0.1 = 50 ps
     *   T_bit = 1/10e9 = 100 ps
     *   Penalty = 5 * (50/100)² = 5 * 0.25 = 1.25 dB
     *
     * This simplified model assumes Gaussian pulse shape and
     * ignores nonlinear-dispersion interaction.
     */

    if (bit_rate_gbps <= 0.0) return 0.0;

    double delta_tau_ps = fabs(residual_dispersion_ps_nm) * spectral_width_nm;
    double T_bit_ps = 1.0 / (bit_rate_gbps * 1e9) * 1e12; /* convert s to ps */

    if (T_bit_ps <= 0.0) return 0.0;

    double spread_ratio = delta_tau_ps / T_bit_ps;
    if (spread_ratio < 0.01) return 0.0;

    return 5.0 * spread_ratio * spread_ratio;
}

double wdm_srs_tilt(double total_power_dbm,
                     int num_channels,
                     double channel_spacing_ghz,
                     double span_length_km,
                     double attenuation_db_km,
                     double a_eff_um2)
{
    (void)channel_spacing_ghz; /* spacing used in full Raman gain spectrum model */
    /* Stimulated Raman Scattering (SRS) power tilt.
     *
     * SRS transfers power from shorter-wavelength channels to
     * longer-wavelength channels, creating a tilt in the channel
     * power spectrum:
     *
     * Tilt(dB) ≈ 4.34 * (g_R * P_total * L_eff) / (2 * A_eff) * N_ch
     *
     * where:
     *   g_R = Raman gain coefficient (~6e-14 m/W for silica)
     *   P_total = total WDM power (linear)
     *   L_eff = effective length
     *   A_eff = effective area
     *   N_ch = number of channels contributing to the tilt
     *
     * Reference: Chraplyvy, "Limitations on Lightwave Communications
     * Imposed by Optical-Fiber Nonlinearities", JLT 1990.
     */

    if (num_channels < 2 || a_eff_um2 <= 0.0) return 0.0;

    double g_R = 6.0e-14; /* m/W, Raman gain coefficient for silica */
    double P_total_W = pow(10.0, (total_power_dbm - 30.0) / 10.0);
    double A_eff_m2 = a_eff_um2 * 1e-12;
    double alpha_lin = attenuation_db_km / 4.34294482;
    double L_eff = (1.0 - exp(-alpha_lin * span_length_km)) / alpha_lin;

    /* Tilt: approximate — power transferred from shortest to longest
     * wavelength. A more detailed model would consider the Raman gain
     * spectrum, but this gives a first-order estimate. */
    double tilt_linear = g_R * P_total_W * L_eff * (num_channels - 1)
                         / (2.0 * A_eff_m2);
    return 4.34294482 * tilt_linear; /* convert neper to dB */
}

/* =========================================================================
 * Maximum Reach & Feasibility (L6)
 * ========================================================================= */

double wdm_maximum_reach(double tx_power_dbm,
                          double noise_figure_db,
                          double attenuation_db_km,
                          double span_length_km,
                          double required_osnr_db,
                          double center_wl_nm,
                          double ref_bw_ghz)
{
    /* Maximum reachable distance for given system parameters.
     *
     * From the OSNR formula:
     *   OSNR(dB) = 58 + P_tx(dBm) - NF(dB) - 10*log10(N) - α*L_span(dB)
     *
     * Set OSNR = required_osnr_db and solve for N:
     *   10*log10(N) = 58 + P_tx - NF - α*L_span - required_osnr
     *   N = 10^((58 + P_tx - NF - α*L_span - required_osnr) / 10)
     *
     * Total length:
     *   L_total = N * L_span
     */

    if (required_osnr_db <= 0.0 || span_length_km <= 0.0
        || attenuation_db_km <= 0.0)
        return 0.0;

    double span_loss_db = attenuation_db_km * span_length_km;

    /* 58 rule constant: -10*log10(h*ν*B_ref*1e3)
     * More precise at given wavelength */
    double freq_hz = WDM_C0 / (center_wl_nm * 1e-9);
    double h_nu_B_mw = WDM_H_PLANCK * freq_hz * ref_bw_ghz * 1e9 * 1e3;
    double const_term = -10.0 * log10(h_nu_B_mw);

    double exponent = (const_term + tx_power_dbm - noise_figure_db
                       - span_loss_db - required_osnr_db) / 10.0;
    double N = pow(10.0, exponent);
    if (N < 1.0) N = 1.0;
    if (N > 10000.0) N = 10000.0; /* practical upper bound */

    return N * span_length_km;
}

int wdm_compute_link_budget(const wdm_system_config_t *config,
                             wdm_link_budget_t *budget)
{
    /* Complete link budget computation for a WDM system.
     *
     * Integrates all sub-calculations:
     *   1. Span loss
     *   2. Amplifier gain required
     *   3. Total loss and gain
     *   4. Received power
     *   5. OSNR
     *   6. Q-factor and BER
     *   7. Power margin
     *   8. Maximum reach
     */

    if (!config || !budget) return WDM_ERR_NULL_PTR;

    memset(budget, 0, sizeof(wdm_link_budget_t));

    double span_loss_db = config->span_length_km * config->fiber_loss_db_per_km;
    double amp_gain_db = config->amplifier_gain_db;
    if (amp_gain_db <= 0.0) {
        amp_gain_db = span_loss_db; /* transparent amplification */
    }

    /* Total loss and gain */
    budget->total_loss_db = config->num_spans * span_loss_db;
    budget->total_gain_db = config->num_spans * amp_gain_db;

    /* Received power */
    budget->received_power_dbm = wdm_received_power(
        config->max_power_per_ch_dbm,
        config->num_spans, span_loss_db, amp_gain_db,
        3.0, 3.0); /* nominal 3 dB each for mux/demux */

    /* OSNR */
    budget->osnr_db = wdm_osnr_multi_span(
        config->max_power_per_ch_dbm,
        config->num_spans,
        span_loss_db,
        config->amplifier_nf_db,
        1550.0, /* nominal C-band */
        12.5);  /* standard 0.1 nm ref BW */

    /* Q-factor and BER */
    double elec_bw_ghz = config->bit_rate_gbps * 0.75; /* 0.75× bit rate */
    budget->q_factor_db = 20.0 * log10(
        wdm_q_factor_from_osnr(budget->osnr_db, 12.5, elec_bw_ghz));
    budget->ber_estimate = wdm_ber_from_q_factor(
        wdm_q_factor_from_osnr(budget->osnr_db, 12.5, elec_bw_ghz));

    /* Power margin */
    budget->power_margin_db = budget->received_power_dbm
                              - config->min_recv_power_dbm;

    /* Maximum reach */
    double req_osnr = wdm_required_osnr(1e-12, 0, config->bit_rate_gbps, 12.5);
    budget->max_reach_km = wdm_maximum_reach(
        config->max_power_per_ch_dbm,
        config->amplifier_nf_db,
        config->fiber_loss_db_per_km,
        config->span_length_km,
        req_osnr,
        1550.0, 12.5);

    /* Feasibility check */
    budget->feasible = (budget->received_power_dbm >= config->min_recv_power_dbm)
                        && (budget->osnr_db >= req_osnr);

    return WDM_OK;
}

bool wdm_link_is_feasible(const wdm_link_budget_t *budget,
                           double min_osnr_db)
{
    /* Check if the computed link budget meets requirements.
     *
     * Feasibility criteria:
     *   1. OSNR ≥ minimum required OSNR
     *   2. Received power ≥ receiver sensitivity (implicit in budget->feasible)
     *   3. Power margin ≥ 0
     */

    if (!budget) return false;
    return budget->feasible
           && budget->osnr_db >= min_osnr_db
           && budget->power_margin_db >= 0.0;
}
