/**
 * vlc_channel.h — VLC Channel Modeling: LOS, NLOS, Multipath
 *
 * Implements the optical wireless channel models for visible light
 * communication including Lambertian LOS, diffuse NLOS reflections,
 * and multipath impulse response characterization.
 *
 * Key references:
 *   - Kahn & Barry, "Wireless Infrared Communications", Proc. IEEE 1997
 *   - Carruthers & Kahn, "Modeling of Nondirected Wireless Infrared Channels",
 *     IEEE Trans. Comm, 1997
 *   - Komine & Nakagawa, "Fundamental Analysis for Visible-Light
 *     Communication System using LED Lights", IEEE Trans. Consum. Electron. 2004
 *   - IEEE 802.15.7-2018 Annex A (Channel models)
 *
 * Knowledge:
 *   L1: channel DC gain, delay spread, coherence BW
 *   L2: LOS/NLOS classification, IM/DD
 *   L3: Lambertian pattern, power integration
 *   L4: optical Friis equation, path loss law
 *   L6: room-scale VLC channel problem
 */

#ifndef VLC_CHANNEL_H
#define VLC_CHANNEL_H

#include "vlc_common.h"
#include <stddef.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ── Room Geometry ─────────────────────────────────────────────────── */

/** Maximum number of reflecting surfaces in room model */
#define VLC_MAX_SURFACES 32

/** A rectangular reflecting surface in the room */
typedef struct {
    double x_min, x_max;     /* x-extent (m) */
    double y_min, y_max;     /* y-extent (m) */
    double z_min, z_max;     /* z-extent (m) */
    double reflectivity;     /* rho in [0,1] */
    int    surface_id;       /* unique surface index */
    int    is_active;        /* 1 = active reflector */
} vlc_surface_t;

/** 3D room geometry for indoor VLC channel modeling */
typedef struct {
    double length_x;         /* room length in x (m) */
    double length_y;         /* room width in y (m) */
    double height_z;         /* room height in z (m) */
    vlc_surface_t surfaces[VLC_MAX_SURFACES];
    int    num_surfaces;
    double wall_reflectivity; /* average wall rho */
    double ceiling_reflectivity;
    double floor_reflectivity;
} vlc_room_t;

/* ── Channel Profile ───────────────────────────────────────────────── */

/** A single multipath component (tap) */
typedef struct {
    double power;            /* normalized power */
    double delay;            /* delay in seconds */
    double angle_arrival;    /* AoA azimuth (rad) */
    double angle_elevation;  /* AoA elevation (rad) */
} vlc_mpc_t;

/** Channel impulse response as tapped-delay line */
typedef struct {
    vlc_mpc_t taps[128];    /* multipath components */
    int       num_taps;
    double    mean_excess_delay;   /* tau_mean (s) */
    double    rms_delay_spread;    /* tau_rms (s) */
    double    dc_gain;             /* H(0) aggregate */
    double    max_delay;           /* max tap delay (s) */
} vlc_cir_t;

/* ── Channel Model Parameters ──────────────────────────────────────── */

/**
 * Ceiling bounce model parameters.
 * Carruthers & Kahn (1997): single-bounce ceiling reflection for diffuse IR.
 * Applicable to VLC with ceiling-mounted LEDs.
 */
typedef struct {
    double height_tx;        /* TX height above ground (m) */
    double height_rx;        /* RX height above ground (m) */
    double room_height;      /* total room height (m) */
    double reflectivity;     /* ceiling reflectivity */
    double alpha;            /* decay time constant parameter */
} vlc_ceiling_bounce_t;

/* ── Channel API ───────────────────────────────────────────────────── */

/**
 * Initialize a room with standard dimensions.
 *
 * @param room      output room struct
 * @param lx,ly,lz  room dimensions (m)
 * @param rho_wall  wall reflectivity
 * @param rho_ceil  ceiling reflectivity
 * @param rho_floor floor reflectivity
 */
void vlc_room_init(vlc_room_t *room, double lx, double ly, double lz,
                   double rho_wall, double rho_ceil, double rho_floor);

/**
 * Add a reflecting surface to the room model.
 */
int  vlc_room_add_surface(vlc_room_t *room, double x_min, double x_max,
                           double y_min, double y_max, double z_min, double z_max,
                           double reflectivity);

/**
 * Compute the LOS channel DC gain H(0) between TX and RX.
 *
 * L4: Optical Friis equation with Lambertian source.
 *
 * H(0) = {
 *   (m+1)*A_rx / (2*pi*d^2) * cos^m(phi) * T_s(psi) * g(psi) * cos(psi),
 *   0 <= psi <= psi_c
 *   { 0, psi > psi_c
 *
 * @param tx       transmitter parameters
 * @param rx       receiver parameters
 * @param tx_pose  transmitter pose
 * @param rx_pose  receiver pose
 * @return         H(0) channel DC gain (unitless)
 */
double vlc_channel_los_gain(const vlc_tx_t *tx, const vlc_rx_t *rx,
                             const vlc_pose_t *tx_pose,
                             const vlc_pose_t *rx_pose);

/**
 * Compute optical concentrator gain g(psi).
 *
 * For a hemispherical lens with refractive index n:
 *   g(psi) = n^2 / sin^2(psi_c),  for 0 <= psi <= psi_c
 *   g(psi) = 0,                   otherwise
 */
double vlc_concentrator_gain(double psi, double psi_c, double n);

/**
 * Estimate the first-order reflection path gain from a Lambertian
 * reflector at position (x_r, y_r, z_r) with area dA and reflectivity rho.
 *
 * Uses the two-stage Lambertian reflection model:
 *   H_ref(0) = (m+1)*A_rx / (2*pi*d1^2*d2^2) * rho*dA*cos(alpha)*cos(beta)
 *              * cos^m(phi_rx) * T_s * g(psi) * cos(psi)
 *
 * @param tx        transmitter
 * @param rx        receiver
 * @param tx_pose   TX pose
 * @param rx_pose   RX pose
 * @param refl_x,y,z reflector center position
 * @param refl_area reflector effective area (m^2)
 * @param rho       reflector reflectivity
 * @return          reflected path DC gain
 */
double vlc_channel_reflection_gain(const vlc_tx_t *tx, const vlc_rx_t *rx,
                                    const vlc_pose_t *tx_pose,
                                    const vlc_pose_t *rx_pose,
                                    double refl_x, double refl_y, double refl_z,
                                    double refl_area, double rho);

/**
 * Compute total NLOS channel gain by integrating over multiple
 * reflectors in the room (up to first-order reflections).
 *
 * @param tx      transmitter
 * @param rx      receiver
 * @param room    room with reflecting surfaces
 * @param n_ref   number of sample points per surface
 * @return        total NLOS DC gain
 */
double vlc_channel_nlos_gain(const vlc_tx_t *tx, const vlc_rx_t *rx,
                              const vlc_pose_t *tx_pose,
                              const vlc_pose_t *rx_pose,
                              const vlc_room_t *room, int n_ref);

/**
 * Compute the ceiling bounce impulse response.
 *
 * L6: Classic diffuse IR/VLC channel problem.
 *
 * Carruthers & Kahn ceiling bounce model:
 *   h(t) = G0 * (6*a^6) / ((t + a)^7) * u(t)
 * where a = 2*H/c, H = ceiling height, c = speed of light.
 *
 * @param model  ceiling bounce parameters
 * @param t_max  maximum simulation time (s)
 * @param n_pts  number of time points
 * @param t_out  output time array (caller-allocated, length n_pts)
 * @param h_out  output impulse response array
 */
void vlc_ceiling_bounce_cir(const vlc_ceiling_bounce_t *model,
                             double t_max, int n_pts,
                             double *t_out, double *h_out);

/**
 * Compute channel DC gain map over a 2D grid at receiver height.
 * Used for indoor VLC coverage analysis.
 *
 * @param tx        transmitter
 * @param rx        receiver (height used from rx_pose.z)
 * @param tx_x,y,z  transmitter position
 * @param rx_z      receiver z-height
 * @param grid_nx   x grid points
 * @param grid_ny   y grid points
 * @param x_min,x_max grid bounds in x
 * @param y_min,y_max grid bounds in y
 * @param gain_map  output 2D array [grid_ny][grid_nx] (caller-allocated)
 */
void vlc_channel_gain_map(const vlc_tx_t *tx, const vlc_rx_t *rx,
                           double tx_x, double tx_y, double tx_z, double rx_z,
                           int grid_nx, int grid_ny,
                           double x_min, double x_max,
                           double y_min, double y_max,
                           double *gain_map);

/**
 * Estimate RMS delay spread from impulse response.
 *
 * tau_rms = sqrt( mean(tau^2) - mean(tau)^2 )
 * where mean is power-weighted.
 *
 * @param cir  channel impulse response
 * @return     RMS delay spread in seconds
 */
double vlc_rms_delay_spread(const vlc_cir_t *cir);

/**
 * Estimate coherence bandwidth from RMS delay spread.
 * B_c ≈ 1 / (k * tau_rms), where k depends on correlation threshold.
 * Typical values: k = 5 for 0.5 correlation, k = 50 for 0.9 correlation.
 *
 * @param tau_rms  RMS delay spread (s)
 * @param k_factor correlation factor (default 5.0)
 * @return         coherence bandwidth (Hz)
 */
double vlc_coherence_bandwidth(double tau_rms, double k_factor);

/**
 * Compute optical path loss in dB.
 *
 * L_opt = -10 * log10(H(0))
 */
double vlc_path_loss_db(double dc_gain);

/**
 * Determine if a VLC link is LOS or obstructed, based on
 * TX-RX geometry and any blocking objects.
 *
 * @param tx_pose  TX pose
 * @param rx_pose  RX pose
 * @param blockers array of blocking objects (room surfaces can act)
 * @param n_block  number of blockers
 * @return 1 if LOS, 0 if blocked
 */
int vlc_is_los(const vlc_pose_t *tx_pose, const vlc_pose_t *rx_pose,
               const vlc_surface_t *blockers, int n_block);

/**
 * Compute irradiance angle phi and incidence angle psi
 * for a given TX-RX geometry.
 *
 * @param tx_pose   TX pose
 * @param rx_pose   RX pose
 * @param phi_out   output irradiance angle (rad)
 * @param psi_out   output incidence angle (rad)
 * @param dist_out  output distance (m)
 */
void vlc_compute_angles(const vlc_pose_t *tx_pose,
                         const vlc_pose_t *rx_pose,
                         double *phi_out, double *psi_out, double *dist_out);

#ifdef __cplusplus
}
#endif

#endif /* VLC_CHANNEL_H */
