/**
 * fiber_types.h — Core Data Structures for Optical Fiber Communications
 *
 * Reference: Agrawal, "Fiber-Optic Communication Systems" (5th Ed, 2021)
 *            Agrawal, "Nonlinear Fiber Optics" (6th Ed, 2019)
 *
 * This header defines the fundamental types for modeling:
 *   - Optical fiber physical parameters
 *   - Signal representations (time & frequency domain)
 *   - Optical pulses and modulation symbols
 *   - WDM channel grids
 *   - Noise and impairment models
 *
 * L1 (Definitions): All core fiber communication definitions as C structs
 * L2 (Core Concepts): Single-mode, multi-mode, dispersion, nonlinearity
 * L3 (Math Structures): Complex fields, Jones vectors, Stokes parameters
 */

#ifndef FIBER_TYPES_H
#define FIBER_TYPES_H

#include <stdlib.h>
#include <stdint.h>
#include <complex.h>
#include <math.h>

/*---------------------------------------------------------------------------
 * L1: Core Fiber Parameters
 *---------------------------------------------------------------------------*/

/** Fiber attenuation coefficient [dB/km]
 *
 * Dominated by Rayleigh scattering (~C/λ^4), infrared absorption,
 * and OH- ion absorption peaks at 1.24 μm and 1.39 μm.
 * Standard SMF-28: α ≈ 0.2 dB/km at 1550 nm.
 */
typedef struct {
    double alpha_1550;      /**< Attenuation at 1550 nm [dB/km] */
    double alpha_1310;      /**< Attenuation at 1310 nm [dB/km] */
    double rayleigh_coeff;  /**< Rayleigh scattering coefficient [dB·μm^4/km] */
    double oh_peak;         /**< OH- absorption peak height [dB/km] */
    double ir_absorption;   /**< Infrared absorption tail coefficient */
} FiberAttenuation;

/**
 * Chromatic dispersion parameters
 *
 * D(λ) = S0*(λ - λ0^3/λ^2)/4  [ps/(nm·km)]
 * β2 = -λ^2/(2πc)·D  [ps^2/km]
 *
 * Standard SMF: D ≈ 17 ps/(nm·km) at 1550 nm, λ0 ≈ 1310 nm
 */
typedef struct {
    double D;            /**< Dispersion parameter [ps/(nm·km)] */
    double S;            /**< Dispersion slope [ps/(nm^2·km)] */
    double beta2;        /**< GVD parameter [ps^2/km] */
    double beta3;        /**< Third-order dispersion [ps^3/km] */
    double lambda_zero;  /**< Zero-dispersion wavelength [nm] */
    double D_pmd;        /**< PMD coefficient [ps/√km] */
} FiberDispersion;

/**
 * Nonlinear fiber parameters
 *
 * γ = 2π·n2/(λ·Aeff)  [1/(W·km)]
 * where n2 ≈ 2.6×10^(-20) m^2/W for silica fiber
 */
typedef struct {
    double gamma;           /**< Nonlinear coefficient [1/(W·km)] */
    double n2;              /**< Nonlinear refractive index [m^2/W] */
    double A_eff;           /**< Effective mode area [μm^2] */
    double brillouin_gain;  /**< SBS gain coefficient [m/W] */
    double raman_gain;      /**< SRS gain coefficient [m/W] */
    double brillouin_bw;    /**< SBS bandwidth [MHz] */
    double raman_shift;     /**< Raman frequency shift [THz] */
} FiberNonlinear;

/** Complete fiber specification */
typedef struct {
    char name[64];
    double length;          /**< Fiber length [km] */
    double core_radius;     /**< Core radius [μm] */
    double cladding_radius; /**< Cladding radius [μm] */
    double n_core;          /**< Core refractive index */
    double n_cladding;      /**< Cladding refractive index */
    double NA;              /**< Numerical aperture */
    double V_number;        /**< Normalized frequency (V-parameter) */
    int num_modes;          /**< Number of guided modes */
    FiberAttenuation atten;
    FiberDispersion disp;
    FiberNonlinear nonlinear;
} OpticalFiber;

/*---------------------------------------------------------------------------
 * L1: Signal Representations
 *---------------------------------------------------------------------------*/

/**
 * Complex optical field envelope
 *
 * A(z,t) is the slowly-varying complex envelope in:
 *   E(z,t) = Re{ A(z,t) · exp[j(β0·z - ω0·t)] }
 *
 * Governed by the Nonlinear Schrödinger Equation (NLSE).
 */
typedef double complex ComplexField;

/** Time-domain sample of optical field */
typedef struct {
    double t;             /**< Time [ps] */
    ComplexField A;       /**< Complex field amplitude [√W] */
} FieldSample;

/** Complete optical signal (time series) */
typedef struct {
    int N;                /**< Number of samples */
    double dt;            /**< Time step [ps] */
    double T_span;        /**< Time window span [ps] */
    double center_freq;   /**< Center frequency [THz] */
    double center_wavelength; /**< Center wavelength [nm] */
    double power;         /**< Average power [mW] */
    double peak_power;    /**< Peak power [mW] */
    ComplexField *samples; /**< Array of N field samples */
} OpticalSignal;

/**
 * Frequency-domain representation
 * Obtained via FFT of OpticalSignal
 */
typedef struct {
    int N;
    double df;            /**< Frequency resolution [GHz] */
    double f_span;        /**< Frequency span [GHz] */
    ComplexField *spectrum; /**< N-point complex spectrum */
} OpticalSpectrum;

/*---------------------------------------------------------------------------
 * L2: Modulation Symbols & Formats
 *---------------------------------------------------------------------------*/

/** Modulation format type */
typedef enum {
    MOD_OOK_NRZ,       /**< On-Off Keying, Non-Return-to-Zero */
    MOD_OOK_RZ,        /**< On-Off Keying, Return-to-Zero (50% duty) */
    MOD_BPSK,          /**< Binary Phase Shift Keying */
    MOD_QPSK,          /**< Quadrature Phase Shift Keying */
    MOD_16QAM,         /**< 16-ary Quadrature Amplitude Modulation */
    MOD_64QAM,         /**< 64-ary QAM */
    MOD_DP_QPSK,       /**< Dual-Polarization QPSK */
    MOD_DP_16QAM,      /**< Dual-Polarization 16QAM */
    MOD_PAM4,          /**< 4-level Pulse Amplitude Modulation */
    MOD_OFDM           /**< Optical OFDM */
} ModulationFormat;

/** Constellation point (IQ plane) */
typedef struct {
    double in_phase;    /**< In-phase component */
    double quadrature;  /**< Quadrature component */
    uint8_t bits;       /**< Bit mapping */
} ConstellationPoint;

/** Modulation format specification */
typedef struct {
    ModulationFormat format;
    int M;              /**< Constellation order (e.g., 4 for QPSK) */
    int bits_per_symbol; /**< Spectral efficiency without coding */
    double symbol_rate; /**< Symbol rate [GBaud] */
    double E_s;         /**< Energy per symbol */
    double E_b;         /**< Energy per bit */
    ConstellationPoint *constellation;
    int const_size;
} ModulationSpec;

/** A single modulation symbol */
typedef struct {
    int index;
    ComplexField value; /**< Complex symbol value on IQ plane */
    uint8_t *bits;
    int nbits;
} ModSymbol;

/** Stream of modulation symbols */
typedef struct {
    int N_sym;
    ModSymbol *symbols;
    ModulationSpec *spec;
} SymbolStream;

/*---------------------------------------------------------------------------
 * L1: Noise and Impairment Models
 *---------------------------------------------------------------------------*/

/**
 * Optical noise model
 *
 * ASE (Amplified Spontaneous Emission) noise:
 *   P_ASE = n_sp·h·ν·(G-1)·Δν
 *   n_sp ≥ 1 is the spontaneous emission factor
 *
 * OSNR = P_signal / P_noise (in 0.1 nm reference bandwidth)
 */
typedef struct {
    double noise_figure;  /**< Amplifier noise figure [dB] */
    double n_sp;          /**< Spontaneous emission factor */
    double ase_power;     /**< ASE noise power [mW] */
    double osnr;          /**< Optical SNR [dB] (0.1nm RBW) */
    double eb_n0;         /**< Electrical SNR per bit [dB] */
} OpticalNoise;

/** Error performance metrics */
typedef struct {
    double BER;           /**< Bit Error Rate */
    double SER;           /**< Symbol Error Rate */
    double Q_factor;      /**< Q-factor [dB] (20·log10(Q)) */
    double EVM;           /**< Error Vector Magnitude [% rms] */
    double SNR_elec;      /**< Electrical SNR [dB] */
    int errors_detected;
    int bits_total;
} ErrorMetrics;

/*---------------------------------------------------------------------------
 * L2: Wavelength Division Multiplexing
 *---------------------------------------------------------------------------*/

/** ITU-T G.694.1 DWDM frequency grid (C-band) */
typedef struct {
    double start_freq;    /**< Start frequency [THz] (typ. 191.0) */
    double end_freq;      /**< End frequency [THz] (typ. 196.1) */
    double spacing;       /**< Channel spacing [GHz] (12.5, 25, 50, 100) */
    int num_channels;
    double *center_freqs; /**< Array of channel center frequencies */
    double *wavelengths;  /**< Corresponding wavelengths [nm] */
} WDMGrid;

/** Single WDM channel */
typedef struct {
    int ch_id;
    double wavelength;    /**< Center wavelength [nm] */
    double frequency;     /**< Center frequency [THz] */
    double power;         /**< Launch power [dBm] */
    double osnr;          /**< Channel OSNR [dB] */
    double BER;           /**< Channel BER */
    OpticalSignal signal; /**< Optical signal on this channel */
} WDMChannel;

/** Complete WDM system */
typedef struct {
    int N_ch;
    WDMGrid grid;
    WDMChannel *channels;
    double total_power;   /**< Total launched power [dBm] */
} WDMSystem;

/*---------------------------------------------------------------------------
 * L1: Optical Component Models
 *---------------------------------------------------------------------------*/

/** Laser diode parameters (rate equation model) */
typedef struct {
    double wavelength;    /**< Emission wavelength [nm] */
    double power;         /**< Output power [mW] */
    double linewidth;     /**< Laser linewidth [MHz] */
    double RIN;           /**< Relative Intensity Noise [dB/Hz] */
    double threshold_current; /**< Threshold current [mA] */
    double slope_efficiency;  /**< Slope efficiency [mW/mA] */
    double bias_current;  /**< Bias current [mA] */
} LaserDiode;

/** External modulator (Mach-Zehnder) */
typedef struct {
    double V_pi;          /**< Half-wave voltage [V] */
    double insertion_loss; /**< [dB] */
    double extinction_ratio; /**< [dB] */
    double bandwidth;     /**< Electro-optic bandwidth [GHz] */
    double chirp_factor;  /**< Chirp parameter (α) */
} MachZehnderModulator;

/** Photodetector parameters */
typedef struct {
    double responsivity;   /**< [A/W] */
    double dark_current;   /**< [nA] */
    double bandwidth;      /**< Electrical bandwidth [GHz] */
    double thermal_noise;  /**< Thermal noise current [pA/√Hz] */
    int is_APD;            /**< 1 for APD, 0 for PIN */
    double apd_gain;       /**< APD multiplication factor M */
    double apd_excess_noise; /**< k_eff factor */
} PhotoDetector;

/** EDFA parameters (Giles model) */
typedef struct {
    double gain;          /**< Small-signal gain [dB] */
    double gain_saturation; /**< Saturation output power [dBm] */
    double noise_figure;  /**< [dB] */
    double bandwidth;     /**< Gain bandwidth [nm] */
    double pump_power;    /**< Pump power [mW] */
    double pump_wavelength; /**< 980 or 1480 nm */
    double fiber_length;  /**< Er-doped fiber length [m] */
    double n_ion;         /**< Er ion concentration [m^(-3)] */
} EDFA;

/** Optical filter */
typedef struct {
    double center_freq;   /**< [THz] */
    double bandwidth;     /**< 3-dB bandwidth [GHz] */
    double shape_order;   /**< Super-Gaussian order m */
    double insertion_loss; /**< [dB] */
    int type;             /**< 0=Gaussian, 1=Super-Gaussian, 2=FBG, 3=AWG */
} OpticalFilter;

/*---------------------------------------------------------------------------
 * L2: Polarization State Representations
 *---------------------------------------------------------------------------*/

/** Jones vector: (E_x, E_y)^T */
typedef struct {
    ComplexField E_x;
    ComplexField E_y;
} JonesVector;

/** Stokes parameters: (S0, S1, S2, S3) */
typedef struct {
    double S0;  /**< Total power */
    double S1;  /**< Linear horizontal/vertical */
    double S2;  /**< Linear ±45° */
    double S3;  /**< Circular */
} StokesVector;

/** PMD vector Ω = (Ω1, Ω2, Ω3) on Poincaré sphere */
typedef struct {
    double Omega1;  /**< First component [ps/km] */
    double Omega2;  /**< Second component [ps/km] */
    double Omega3;  /**< Third component [ps/km] */
    double DGD;     /**< Differential group delay [ps] */
} PMDVector;

/*---------------------------------------------------------------------------
 * L3: Propagation Constants and Modes
 *---------------------------------------------------------------------------*/

/**
 * Propagation constant β(ω) Taylor expansion:
 *
 * β(ω) = β0 + β1·(ω-ω0) + (1/2)·β2·(ω-ω0)^2 + (1/6)·β3·(ω-ω0)^3 + ...
 *
 * where:
 *   β1 = 1/vg (group velocity inverse)
 *   β2 = GVD parameter
 *   β3 = Third-order dispersion
 */
typedef struct {
    double beta0;         /**< Propagation constant [rad/m] */
    double beta1;         /**< Inverse group velocity [ps/km] */
    double beta2;         /**< GVD [ps^2/km] */
    double beta3;         /**< TOD [ps^3/km] */
    double n_eff;         /**< Effective refractive index */
    double v_group;       /**< Group velocity [km/ps] */
    double D;             /**< Dispersion parameter [ps/(nm·km)] */
} PropagationConstant;

/** LP mode description (Linearly Polarized mode) */
typedef struct {
    int l;                /**< Azimuthal mode number */
    int m;                /**< Radial mode number */
    double beta;          /**< Propagation constant of this mode */
    double n_eff;         /**< Effective index */
    double mode_field_diameter; /**< MFD [μm] */
    double U;             /**< Normalized transverse phase constant */
    double W;             /**< Normalized transverse attenuation */
    double b;             /**< Normalized propagation constant */
} LPMode;

/** Complete mode set of a fiber */
typedef struct {
    int N_modes;
    LPMode *modes;
    double V;
    int is_single_mode;   /**< 1 if V < 2.405 */
} ModeSet;

/*---------------------------------------------------------------------------
 * L3: Nonlinear Schrödinger Equation Context
 *---------------------------------------------------------------------------*/

/**
 * NLSE simulation context
 *
 * ∂A/∂z + (α/2)·A + (i·β2/2)·∂²A/∂t² - (β3/6)·∂³A/∂t³ =
 *     i·γ·|A|²·A
 *
 * When Raman effect included:
 *   + i·γ·T_R·A·∂|A|²/∂t
 */
typedef struct {
    double alpha;         /**< Loss coefficient [1/km] */
    double beta2;         /**< GVD [ps^2/km] */
    double beta3;         /**< TOD [ps^3/km] */
    double gamma;         /**< Nonlinear coefficient [1/(W·km)] */
    double T_R;           /**< Raman response time [fs] */
    double step_size;     /**< Propagation step [km] */
    double total_length;  /**< Total length [km] */
    int N_steps;
    int use_raman;        /**< Include Raman self-frequency shift */
    int use_self_steepening; /**< Self-steepening effect */
} NLSEContext;

/** FFT workspace for SSFM */
typedef struct {
    int N;
    double dt;
    ComplexField *time_domain;
    ComplexField *freq_domain;
    ComplexField *omega;  /**< Angular frequency grid ω_n */
    /* Precomputed linear operator for SSFM:
     * exp[ (i·β2·ω^2/2 + i·β3·ω^3/6 - α/2) · Δz/2 ]
     */
    ComplexField *D_half_step;
    void *fft_plan_forward;   /**< Opaque FFT plan */
    void *fft_plan_backward;  /**< Opaque FFT plan */
} FFTWorkspace;

/*---------------------------------------------------------------------------
 * L1: Link Budget
 *---------------------------------------------------------------------------*/

/** Optical link budget parameters */
typedef struct {
    double tx_power_dbm;      /**< Transmitter power [dBm] */
    double rx_sensitivity_dbm; /**< Receiver sensitivity at target BER [dBm] */
    double fiber_loss;        /**< Total fiber loss [dB] */
    double connector_loss;    /**< Connector loss [dB] */
    double splice_loss;       /**< Splice loss [dB] */
    double margin;            /**< System margin [dB] */
    double max_reach;         /**< Maximum reach [km] */
    double dispersion_penalty; /**< Dispersion penalty [dB] */
    double nonlinear_penalty; /**< Nonlinear penalty [dB] */
    double total_penalty;     /**< Total penalty [dB] */
} LinkBudget;

/** BER vs OSNR characterization */
typedef struct {
    double osnr_values[100];
    double ber_values[100];
    int N_points;
    double osnr_at_1e3;   /**< OSNR required for BER=10^(-3) [dB] */
    double osnr_at_1e12;  /**< OSNR required for BER=10^(-12) [dB] */
    double coding_gain;   /**< FEC coding gain [dB] */
} BERvsOSNR;

#endif /* FIBER_TYPES_H */
