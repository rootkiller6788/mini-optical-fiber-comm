/**
 * @file amplifier_chain.h
 * @brief Cascaded optical amplifier chain modeling for DWDM systems
 *
 * References:
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 7
 *   - Zyskind et al., "Optically Amplified Systems", Chapter in
 *     "Optical Fiber Telecommunications IV-A", 2002
 *   - ITU-T G.692: "Optical interfaces for multichannel systems with
 *     optical amplifiers"
 *
 * Knowledge coverage:
 *   L2 - Span design, power budget, OSNR evolution
 *   L6 - Amplifier chain optimization, gain equalization
 *   L7 - DWDM system design with amplifier chains
 *   L7 - Submarine cable amplifier chain design
 *   L8 - Nonlinearity management, dispersion map + amplification
 */

#ifndef AMPLIFIER_CHAIN_H
#define AMPLIFIER_CHAIN_H

#include "optical_amplifier.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L1: Amplifier Span Definition
 *
 * Knowledge: An amplified span consists of a transmission fiber
 * followed by an optical amplifier to compensate the fiber loss.
 * Typical span lengths: 80-120 km for terrestrial, 45-80 km for
 * submarine systems.
 *===========================================================================*/

typedef struct {
    double fiber_length_km;
    double fiber_loss_db_per_km;
    double fiber_loss_total_db;
    double fiber_dispersion_ps_nm_km;  /* Chromatic dispersion (ps/nm/km) */
    double fiber_dispersion_total_ps_nm;
    double fiber_nonlinear_coeff;      /* gamma (1/W/km) */
    double fiber_a_eff_um2;
    double connector_loss_db;
    double splice_loss_db;
    double margin_db;                  /* Margin for aging, repairs, etc. */
} OASpanParams;

/*===========================================================================
 * L2: Amplifier Node in Chain
 *===========================================================================*/

typedef enum {
    OA_NODE_BOOSTER = 0,    /* Post-transmitter booster */
    OA_NODE_INLINE,          /* In-line amplifier between spans */
    OA_NODE_PREAMP,          /* Pre-receiver amplifier */
    OA_NODE_INLINE_DUAL      /* Dual-stage in-line with DCM access */
} OANodeRole;

typedef struct {
    OAAmplifierType amp_type;
    OANodeRole      role;
    OAGainModel     gain_model;
    OANoiseModel    noise_model;
    double set_gain_db;          /* Target gain (dB) */
    double set_output_power_dbm; /* Target output power per channel (dBm) */
    double actual_gain_db;
    double actual_output_power_dbm;
    double nf_contribution_db;
    double ase_power_dbm;        /* ASE power in ref BW at output */
    double osnr_at_output_01nm_db;
    int    has_dcm;              /* Has dispersion compensation module */
    double dcm_loss_db;
} OAChainNode;

/*===========================================================================
 * L1: Complete Amplifier Chain
 *===========================================================================*/

#define OA_CHAIN_MAX_SPANS  50
#define OA_CHAIN_MAX_NODES  51  /* N spans + 1 booster */

typedef struct {
    /* Configuration */
    int            num_spans;
    int            num_nodes;
    double         total_length_km;
    double         total_loss_db;

    /* Spans */
    OASpanParams   spans[OA_CHAIN_MAX_SPANS];

    /* Amplifier nodes (booster + inline + preamp) */
    OAChainNode    nodes[OA_CHAIN_MAX_NODES];

    /* Signal parameters */
    int            num_channels;
    double         channel_power_launch_dbm;  /* Per-channel launch power */
    double         wavelength_start_nm;
    double         wavelength_end_nm;
    double         channel_spacing_ghz;

    /* System parameters */
    double         bit_rate_gbps;
    double         modulation_format_factor;  /* Relative OSNR sensitivity */

} OAChain;

/*===========================================================================
 * L1: Chain Simulation Result
 *===========================================================================*/

typedef struct {
    double end_to_end_gain_db;
    double end_to_end_loss_db;
    double net_gain_db;           /* Total gain - total loss */
    double final_osnr_01nm_db;
    double final_osnr_linear;
    double worst_channel_osnr_db;
    double best_channel_osnr_db;
    double osnr_flatness_db;
    double total_ase_power_dbm;
    double nonlinear_penalty_db;
    double system_margin_db;
    double max_reach_km;          /* Maximum reach for target OSNR */
    int    osnr_limited;          /* 1 = OSNR limited, 0 = nonlinear limited */
} OAChainResult;

/*===========================================================================
 * L5: Amplifier Chain API
 *===========================================================================*/

/*
 * Initialize a chain with uniform spans.
 * num_spans: number of amplifier spans.
 * span_length_km: length of each span.
 * fiber_loss_db_per_km: fiber attenuation coefficient.
 */
void oa_chain_init_uniform(OAChain* chain,
    int num_spans, double span_length_km,
    double fiber_loss_db_per_km);

/*
 * Initialize a chain with custom span lengths.
 * span_lengths_km: array of span lengths.
 */
void oa_chain_init_custom(OAChain* chain,
    int num_spans, const double* span_lengths_km,
    double fiber_loss_db_per_km);

/*
 * Set the amplifier parameters for all nodes in the chain.
 * amp_type: amplifier type for all nodes.
 * gain_mode: 0 = fixed gain, 1 = fixed output power.
 */
void oa_chain_set_amplifiers(OAChain* chain,
    OAAmplifierType amp_type, double gain_db,
    int gain_mode);

/*
 * Set per-node amplifier parameters for gain equalization.
 * gains_db: array of target gains for each node.
 */
void oa_chain_set_amplifiers_per_node(OAChain* chain,
    OAAmplifierType amp_type,
    const double* gains_db, int num_nodes);

/*
 * Compute the evolution of signal power through the chain.
 * P_out(i) = P_in(i-1) - span_loss(i) + amp_gain(i)
 */
int oa_chain_power_evolution(const OAChain* chain,
    double launch_power_dbm, double* power_trace_dbm);

/*
 * Compute OSNR evolution through the amplifier chain using
 * the formula:
 *
 * OSNR_final^-1 = sum_i [NF_i * h * nu * Delta_nu_ref / (P_launch * T_i)]
 *
 * where NF_i is the noise figure of amplifier i,
 * T_i is the transmission of span i (T_i = 10^(-span_loss/10)),
 * P_launch is the per-channel launch power.
 *
 * Knowledge: L6 - OSNR cascade formula for amplifier chains.
 * Reference: Giles & Desurvire, JLT 1991, Eq. 36-38.
 *
 * Returns OSNR in dB at the receiver (0.1 nm ref BW).
 */
double oa_chain_osnr_cascade(const OAChain* chain,
    double launch_power_dbm_per_channel);

/*
 * Compute the optimal per-channel launch power that maximizes
 * OSNR margin considering both ASE noise and fiber nonlinearities
 * (Kerr effect: SPM, XPM).
 *
 * The nonlinear penalty is modeled as:
 * NLP(dB) = kappa * P_launch^2 * N_spans * L_eff^2 / A_eff^2
 *
 * Optimal P_launch balances ASE accumulation against nonlinearity.
 *
 * Knowledge: L8 - Launch power optimization is critical for
 * maximizing capacity in nonlinear fiber transmission.
 * Returns: optimal P_launch (dBm per channel).
 */
double oa_chain_optimal_launch_power(const OAChain* chain,
    double nonlinear_coeff_per_km_per_w,
    double* optimal_osnr_db);

/*
 * Compute the maximum reachable distance for a target OSNR.
 * Performs a bisection search on the number of spans.
 *
 * Knowledge: L6 - Reach estimation is a fundamental system
 * design problem for long-haul optical networks.
 */
double oa_chain_maximum_reach(const OAChain* chain,
    double target_osnr_db, double launch_power_dbm);

/*
 * Compute the system margin:
 * Margin = OSNR_received - OSNR_required
 *
 * OSNR_required depends on modulation format, bit rate,
 * FEC overhead, and target BER.
 */
double oa_chain_system_margin(const OAChain* chain,
    double launch_power_dbm, double required_osnr_db);

/*
 * Compute gain equalization error across WDM channels.
 * Returns the peak-to-peak gain ripple in dB.
 *
 * Knowledge: L6 - Gain flatness is critical for cascaded
 * amplifiers because gain ripple accumulates as N * Delta_G
 * across the chain.
 */
double oa_chain_gain_ripple_accumulation(
    double per_amp_ripple_db, int num_amplifiers);

/*
 * Compute the transient gain response of a chain to
 * channel add/drop events.
 *
 * When channels are added or dropped, the surviving channels
 * experience gain transients due to the slow EDFA dynamics.
 * The peak power excursion depends on the number of channels
 * dropped, amplifier saturation depth, and pump power margin.
 *
 * Knowledge: L8 - Gain transients in amplifier chains can cause
 * BER bursts. Fast gain control (pump modulation, gain clamping)
 * is needed for reconfigurable optical networks.
 *
 * @param num_channels_before: channels before event
 * @param num_channels_after: channels after event
 * @param saturation_depth_db: (G0 - G_operating) in dB
 * @param tau_edfa_ms: EDFA upper state lifetime (ms)
 * @param chain_response_time_ms: time for chain to settle (ms)
 * @return peak power excursion (dB)
 */
double oa_chain_transient_excursion_db(
    int num_channels_before, int num_channels_after,
    double saturation_depth_db, double tau_edfa_ms,
    double* chain_response_time_ms);

/*
 * Compute the optimum number of spans for minimizing
 * cost per bit given:
 *   - fixed total distance
 *   - cost per amplifier
 *   - cost per fiber km
 *
 * Knowledge: L7 - Techno-economic optimization of optical networks.
 */
int oa_chain_optimum_num_spans(double total_distance_km,
    double max_span_length_km, double min_span_length_km,
    double cost_per_amp, double cost_per_fiber_km);

/*
 * Print chain configuration summary.
 */
void oa_chain_print_summary(const OAChain* chain);

/*
 * Validate chain configuration.
 */
int oa_chain_validate(const OAChain* chain);

#ifdef __cplusplus
}
#endif

#endif /* AMPLIFIER_CHAIN_H */
