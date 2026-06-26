/**
 * wdm_types.h — WDM System Core Type Definitions (L1 Definitions)
 *
 * Defines the fundamental data structures for Wavelength Division Multiplexing
 * systems: wavelength grids (ITU-T G.694.1 DWDM, G.694.2 CWDM), channel
 * descriptors, system configuration parameters, and OSNR definitions.
 *
 * References:
 *   - ITU-T G.694.1: Spectral grids for WDM applications — DWDM frequency grid
 *   - ITU-T G.694.2: Spectral grids for WDM applications — CWDM wavelength grid
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8
 *   - Keiser, "Optical Fiber Communications", 5th ed. (2021), Ch. 11
 */

#ifndef WDM_TYPES_H
#define WDM_TYPES_H

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * WDM System Classification (L1)
 * ========================================================================= */

/** WDM system type based on channel spacing */
typedef enum {
    WDM_TYPE_CWDM = 0,   /**< Coarse WDM: 20 nm spacing (ITU-T G.694.2) */
    WDM_TYPE_DWDM = 1,   /**< Dense WDM: 100/50/25/12.5 GHz (ITU-T G.694.1) */
    WDM_TYPE_MWDM = 2,   /**< Metropolitan WDM: intermediate spacing */
    WDM_TYPE_FLEX = 3    /**< Flex-grid WDM: variable bandwidth (ITU-T G.694.1 Annex A) */
} wdm_type_t;

/** DWDM channel spacing in GHz (ITU-T G.694.1) */
typedef enum {
    DWDM_SPACING_100  = 100,   /**< 100 GHz, ~0.8 nm @ 1550 nm */
    DWDM_SPACING_50   = 50,    /**< 50 GHz, ~0.4 nm @ 1550 nm */
    DWDM_SPACING_25   = 25,    /**< 25 GHz, ~0.2 nm @ 1550 nm */
    DWDM_SPACING_12_5 = 12,    /**< 12.5 GHz, ~0.1 nm @ 1550 nm (use 12 for integer) */
    DWDM_SPACING_FLEX = 0      /**< Flex grid: 6.25 GHz granularity */
} dwdm_spacing_t;

/** DWDM frequency band */
typedef enum {
    DWDM_BAND_O = 0,     /**< Original band: 1260–1360 nm */
    DWDM_BAND_E = 1,     /**< Extended band: 1360–1460 nm */
    DWDM_BAND_S = 2,     /**< Short band: 1460–1530 nm */
    DWDM_BAND_C = 3,     /**< Conventional band: 1530–1565 nm */
    DWDM_BAND_L = 4,     /**< Long band: 1565–1625 nm */
    DWDM_BAND_U = 5      /**< Ultra-long band: 1625–1675 nm */
} dwdm_band_t;

/** CWDM channel grid (ITU-T G.694.2 defines 18 channels from 1271 to 1611 nm) */
typedef enum {
    CWDM_NOMINAL_1271 = 0,  CWDM_NOMINAL_1291 = 1,  CWDM_NOMINAL_1311 = 2,
    CWDM_NOMINAL_1331 = 3,  CWDM_NOMINAL_1351 = 4,  CWDM_NOMINAL_1371 = 5,
    CWDM_NOMINAL_1391 = 6,  CWDM_NOMINAL_1411 = 7,  CWDM_NOMINAL_1431 = 8,
    CWDM_NOMINAL_1451 = 9,  CWDM_NOMINAL_1471 = 10, CWDM_NOMINAL_1491 = 11,
    CWDM_NOMINAL_1511 = 12, CWDM_NOMINAL_1531 = 13, CWDM_NOMINAL_1551 = 14,
    CWDM_NOMINAL_1571 = 15, CWDM_NOMINAL_1591 = 16, CWDM_NOMINAL_1611 = 17,
    CWDM_NUM_CHANNELS = 18
} cwdm_channel_id_t;

/* =========================================================================
 * Wavelength/Frequency Conversion Constants (L1)
 * ========================================================================= */

/** Speed of light in vacuum (m/s) */
#define WDM_C0        2.99792458e8

/** ITU-T anchor frequency for DWDM grid: 193.10 THz (1552.52 nm) */
#define WDM_ANCHOR_FREQ_THZ  193.10

/** CWDM nominal wavelengths in nm (ITU-T G.694.2) */
extern const double CWDM_WAVELENGTHS_NM[18];

/* =========================================================================
 * Channel Descriptor (L1)
 * ========================================================================= */

/**
 * WDM channel descriptor — represents a single wavelength channel.
 *
 * Each channel is characterized by its center frequency (or wavelength),
 * channel number, and bandwidth. DWDM channels reference the ITU-T grid;
 * CWDM channels use the nominal wavelengths defined in G.694.2.
 */
typedef struct {
    int      channel_num;      /**< Channel number (ITU-T grid index) */
    double   center_freq_thz;  /**< Center frequency in THz */
    double   center_wl_nm;     /**< Center wavelength in nm */
    double   channel_bw_ghz;   /**< Channel bandwidth in GHz */
    double   optical_power_dbm;/**< Launch optical power per channel (dBm) */
    bool     active;           /**< Whether this channel is in use */
    char     label[16];        /**< Human-readable label (e.g., "C21") */
} wdm_channel_t;

/**
 * WDM channel group — a contiguous set of channels.
 */
typedef struct {
    wdm_channel_t *channels;   /**< Array of channel descriptors */
    int            num_channels;/**< Number of channels in the group */
    wdm_type_t     type;       /**< CWDM or DWDM */
    dwdm_band_t    band;       /**< Optical band (for DWDM) */
    double         spacing_ghz;/**< Channel spacing in GHz */
    double         start_freq_thz; /**< Lowest channel center frequency */
    double         end_freq_thz;   /**< Highest channel center frequency */
} wdm_channel_group_t;

/* =========================================================================
 * Mux/Demux Parameters (L1)
 * ========================================================================= */

/** Multiplexer/Demultiplexer technology */
typedef enum {
    MUX_TECH_TFF = 0,     /**< Thin-Film Filter */
    MUX_TECH_AWG = 1,     /**< Arrayed Waveguide Grating */
    MUX_TECH_FBG = 2,     /**< Fiber Bragg Grating */
    MUX_TECH_INTERLEAVER = 3, /**< Optical Interleaver */
    MUX_TECH_WSS   = 4    /**< Wavelength Selective Switch */
} mux_technology_t;

/** Mux/Demux passband shape model */
typedef enum {
    PASSBAND_GAUSSIAN = 0,       /**< Gaussian passband */
    PASSBAND_SUPER_GAUSSIAN = 1, /**< Super-Gaussian (flat-top) */
    PASSBAND_RAISED_COSINE = 2,  /**< Raised-cosine roll-off */
    PASSBAND_MEASURED = 3        /**< User-provided spectral data */
} passband_shape_t;

/** Mux/Demux device parameters */
typedef struct {
    mux_technology_t  tech;          /**< Technology type */
    passband_shape_t  shape;         /**< Passband model */
    int               num_ports;     /**< Number of ports (channels) */
    double            channel_spacing_ghz; /**< Center-to-center spacing */
    double            insertion_loss_db;   /**< Insertion loss per channel (dB) */
    double            ripple_db;           /**< Passband ripple (dB peak-to-peak) */
    double            isolation_db;        /**< Adjacent channel isolation (dB) */
    double            nonadj_isolation_db; /**< Non-adjacent channel isolation (dB) */
    double            pdl_db;              /**< Polarization-dependent loss (dB) */
    double            pmd_ps;              /**< Polarization mode dispersion (ps) */
    double            return_loss_db;      /**< Return loss (dB) */
    double            passband_3db_ghz;    /**< 3-dB passband width (GHz) */
    double            passband_1db_ghz;    /**< 1-dB passband width (GHz) */
    double            temp_coeff_pm_per_c; /**< Temperature coefficient (pm/°C) */
} mux_demux_params_t;

/* =========================================================================
 * Optical Signal-to-Noise Ratio (L1)
 * ========================================================================= */

/**
 * OSNR measurement context — optical signal-to-noise ratio.
 *
 * OSNR is the fundamental quality metric for optically amplified WDM systems.
 * Defined as the ratio of signal power to noise power in a reference
 * bandwidth (usually 0.1 nm ≈ 12.5 GHz @ 1550 nm).
 */
typedef struct {
    double   signal_power_dbm;   /**< Signal power (dBm) */
    double   noise_power_dbm;    /**< Noise power in reference BW (dBm) */
    double   osnr_db;            /**< OSNR (dB/0.1nm) */
    double   ref_bw_nm;          /**< Reference bandwidth (nm), typically 0.1 */
    double   ref_bw_ghz;         /**< Reference bandwidth (GHz) */
    double   center_wl_nm;       /**< Measurement center wavelength */
    bool     ase_limited;        /**< Whether system is ASE-noise limited */
} osnr_measurement_t;

/* =========================================================================
 * WDM System Configuration (L1)
 * ========================================================================= */

/** WDM system link configuration */
typedef struct {
    wdm_type_t        system_type;          /**< CWDM, DWDM, Flex */
    int               total_channels;       /**< Total WDM channels in system */
    double            channel_spacing_ghz;  /**< Channel spacing */
    double            bit_rate_gbps;        /**< Per-channel data rate (Gbps) */
    double            fiber_length_km;      /**< Total fiber length (km) */
    int               num_spans;            /**< Number of amplified spans */
    double            span_length_km;       /**< Length per span (km) */
    double            fiber_loss_db_per_km; /**< Fiber attenuation (dB/km) */
    double            dispersion_ps_nm_km;  /**< Chromatic dispersion (ps/nm·km) */
    double            nonlinear_coeff_w_km; /**< Nonlinear coefficient (1/W·km) */
    double            amplifier_nf_db;      /**< Amplifier noise figure (dB) */
    double            amplifier_gain_db;    /**< Amplifier gain per span (dB) */
    double            system_margin_db;     /**< System power margin (dB) */
    double            max_power_per_ch_dbm; /**< Max launch power per ch (dBm) */
    double            min_recv_power_dbm;   /**< Receiver sensitivity (dBm) */
} wdm_system_config_t;

/** WDM link budget result */
typedef struct {
    double   total_loss_db;        /**< Total end-to-end loss (dB) */
    double   total_gain_db;        /**< Total amplifier gain (dB) */
    double   received_power_dbm;   /**< Received power per channel (dBm) */
    double   osnr_db;              /**< End-to-end OSNR (dB/0.1nm) */
    double   ber_estimate;         /**< Estimated BER */
    double   q_factor_db;          /**< Q-factor (dB) */
    double   power_margin_db;      /**< Remaining power margin (dB) */
    double   max_reach_km;         /**< Maximum reachable distance (km) */
    bool     feasible;             /**< Whether link budget closes */
} wdm_link_budget_t;

/* =========================================================================
 * WDM Network Topology (L1)
 * ========================================================================= */

/** Network topology type for WDM systems */
typedef enum {
    TOPO_POINT_TO_POINT = 0,
    TOPO_RING           = 1,
    TOPO_MESH           = 2,
    TOPO_STAR           = 3,
    TOPO_BUS            = 4,
    TOPO_TREE           = 5
} wdm_topology_t;

/** WDM network node */
typedef struct {
    int      node_id;
    bool     has_oadm;         /**< Optical Add-Drop Multiplexer capability */
    bool     has_roadm;        /**< Reconfigurable OADM */
    bool     has_amplifier;    /**< In-line amplifier */
    bool     has_regenerator;  /**< 3R regenerator */
    int      num_add_ports;
    int      num_drop_ports;
    int      num_pass_through; /**< Express channels */
} wdm_node_t;

/** WDM network link */
typedef struct {
    int      link_id;
    int      src_node_id;
    int      dst_node_id;
    double   length_km;
    double   loss_db;
    int      num_wavelengths;
    int     *wavelength_indices; /**< Allocated wavelength indices */
} wdm_link_t;

/* =========================================================================
 * Error Codes (L1)
 * ========================================================================= */

typedef enum {
    WDM_OK                 =  0,
    WDM_ERR_NULL_PTR       = -1,
    WDM_ERR_INVALID_PARAM  = -2,
    WDM_ERR_NO_MEMORY      = -3,
    WDM_ERR_CHANNEL_FULL   = -4,
    WDM_ERR_WAVELENGTH_UNAVAIL = -5,
    WDM_ERR_LINK_BUDGET_FAIL = -6,
    WDM_ERR_OSNR_TOO_LOW   = -7,
    WDM_ERR_CONVERGENCE    = -8,
    WDM_ERR_NOT_IMPLEMENTED = -9
} wdm_error_t;

/* =========================================================================
 * Conversion Functions (L1)
 * ========================================================================= */

/**
 * Convert frequency (THz) to wavelength in vacuum (nm).
 * λ (nm) = c (m/s) / f (THz) * 1e-3
 */
double wdm_freq_to_wavelength(double freq_thz);

/**
 * Convert wavelength (nm) to frequency (THz).
 * f (THz) = c (m/s) / λ (nm) * 1e-3
 */
double wdm_wavelength_to_freq(double wl_nm);

/**
 * Compute channel center frequency n relative to ITU-T anchor (193.10 THz).
 * f_n = 193.10 + n * Δf (THz), where Δf is the channel spacing in THz.
 *
 * ITU-T G.694.1, Section 7.
 */
double wdm_itu_dwdm_channel_freq(int channel_number, double spacing_thz);

/**
 * Get the ITU-T channel number closest to a given frequency.
 * Returns the integer n such that |f - (193.10 + n * Δf)| is minimized.
 */
int wdm_itu_channel_number(double freq_thz, double spacing_thz);

/**
 * Get the CWDM nominal wavelength for a given channel index (0-17).
 * ITU-T G.694.2 defines: λ_n = 1271 + n*20 (nm) for n = 0..17.
 */
double wdm_cwdm_wavelength(int channel_index);

/**
 * Get DWDM band wavelength range.
 * @param band  Optical band
 * @param wl_start_nm  [out] Start wavelength (nm)
 * @param wl_end_nm    [out] End wavelength (nm)
 */
int wdm_band_wavelength_range(dwdm_band_t band,
                               double *wl_start_nm, double *wl_end_nm);

#ifdef __cplusplus
}
#endif

#endif /* WDM_TYPES_H */
