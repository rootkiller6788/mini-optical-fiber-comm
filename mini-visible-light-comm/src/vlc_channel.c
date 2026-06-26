/**
 * vlc_channel.c — VLC Channel Model Implementation
 *
 * Implements LOS Lambertian channel, NLOS reflection model,
 * ceiling bounce impulse response, and room-scale coverage maps.
 */

#include "vlc_channel.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ── Room Geometry ─────────────────────────────────────────────────── */

void vlc_room_init(vlc_room_t *room, double lx, double ly, double lz,
                   double rho_wall, double rho_ceil, double rho_floor)
{
    if (!room) return;
    memset(room, 0, sizeof(*room));
    room->length_x = lx;
    room->length_y = ly;
    room->height_z = lz;
    room->wall_reflectivity = rho_wall;
    room->ceiling_reflectivity = rho_ceil;
    room->floor_reflectivity = rho_floor;

    /* Add default surfaces: 4 walls, ceiling, floor */
    /* Ceiling (z = lz) */
    vlc_room_add_surface(room, 0, lx, 0, ly, lz, lz, rho_ceil);
    /* Floor (z = 0) */
    vlc_room_add_surface(room, 0, lx, 0, ly, 0, 0, rho_floor);
    /* Wall x=0 */
    vlc_room_add_surface(room, 0, 0, 0, ly, 0, lz, rho_wall);
    /* Wall x=lx */
    vlc_room_add_surface(room, lx, lx, 0, ly, 0, lz, rho_wall);
    /* Wall y=0 */
    vlc_room_add_surface(room, 0, lx, 0, 0, 0, lz, rho_wall);
    /* Wall y=ly */
    vlc_room_add_surface(room, 0, lx, ly, ly, 0, lz, rho_wall);
}

int vlc_room_add_surface(vlc_room_t *room, double x_min, double x_max,
                          double y_min, double y_max, double z_min, double z_max,
                          double reflectivity)
{
    if (!room || room->num_surfaces >= VLC_MAX_SURFACES)
        return -1;
    vlc_surface_t *s = &room->surfaces[room->num_surfaces];
    s->x_min = x_min; s->x_max = x_max;
    s->y_min = y_min; s->y_max = y_max;
    s->z_min = z_min; s->z_max = z_max;
    s->reflectivity = reflectivity;
    s->surface_id   = room->num_surfaces;
    s->is_active    = 1;
    room->num_surfaces++;
    return 0;
}

/* ── Angles and Geometry ───────────────────────────────────────────── */

void vlc_compute_angles(const vlc_pose_t *tx_pose,
                         const vlc_pose_t *rx_pose,
                         double *phi_out, double *psi_out, double *dist_out)
{
    double dx = rx_pose->x - tx_pose->x;
    double dy = rx_pose->y - tx_pose->y;
    double dz = rx_pose->z - tx_pose->z;
    double d  = sqrt(dx*dx + dy*dy + dz*dz);

    if (dist_out) *dist_out = d;

    if (d < 1e-9) {
        if (phi_out) *phi_out = 0.0;
        if (psi_out) *psi_out = 0.0;
        return;
    }

    /* TX normal: pointing downward (0, 0, -1) by default for ceiling mount.
     * Irradiance angle phi = angle between TX normal and TX->RX vector.
     * For ceiling-mounted LED pointing down, TX normal is (0,0,-1).
     * dot(n_tx, (rx-tx)) = -dz.
     */
    double nx = 0.0, ny = 0.0, nz = -1.0;  /* TX normal */
    double dot_tx = nx*dx + ny*dy + nz*dz;  /* = -dz */
    double cos_phi = dot_tx / d;
    /* cos_phi = -dz/d. For TX above RX, dz < 0, so -dz > 0. */
    if (phi_out) *phi_out = acos(vlc_clamp(cos_phi, -1.0, 1.0));

    /* RX normal: pointing upward (0, 0, 1) for upward-facing PD.
     * Incidence angle psi = angle between RX normal and -(TX->RX) vector.
     * dot(n_rx, (tx-rx)) = n_rx · (-dx, -dy, -dz) = -dz (since n_rx = (0,0,1)).
     * Actually, for upward-facing PD: */
    double nrx = 0.0, nry = 0.0, nrz = 1.0;  /* RX normal (upward) */
    /* Vector from RX to TX = (tx_pose - rx_pose) = (-dx, -dy, -dz) */
    double cos_psi = (nrx*(-dx) + nry*(-dy) + nrz*(-dz)) / d;
    if (psi_out) *psi_out = acos(vlc_clamp(cos_psi, -1.0, 1.0));
}

/* ── Optical Concentrator Gain ─────────────────────────────────────── */

double vlc_concentrator_gain(double psi, double psi_c, double n)
{
    if (psi < 0.0 || psi > psi_c) return 0.0;
    if (psi_c <= 0.0) return 1.0;
    double sin_psi_c = sin(psi_c);
    if (sin_psi_c <= 0.0) return 1.0;
    return (n * n) / (sin_psi_c * sin_psi_c);
}

/* ── LOS Channel DC Gain ───────────────────────────────────────────── */

double vlc_channel_los_gain(const vlc_tx_t *tx, const vlc_rx_t *rx,
                             const vlc_pose_t *tx_pose,
                             const vlc_pose_t *rx_pose)
{
    if (!tx || !rx || !tx_pose || !rx_pose)
        return 0.0;

    double phi, psi, d;
    vlc_compute_angles(tx_pose, rx_pose, &phi, &psi, &d);

    if (d <= 0.0) return 0.0;
    if (psi > rx->fov_half_angle) return 0.0;
    if (fabs(phi) >= M_PI_2) return 0.0;  /* TX not facing RX */

    double m   = tx->lambertian_order;
    double A   = rx->active_area;
    double Ts  = rx->optical_filter_gain;
    double n   = rx->refractive_index;
    double psi_c = rx->fov_half_angle;
    double g   = vlc_concentrator_gain(psi, psi_c, n);

    double cos_m_phi = pow(cos(phi), m);
    if (cos_m_phi <= 0.0) return 0.0;

    double H0 = (m + 1.0) * A / (2.0 * M_PI * d * d)
                * cos_m_phi * Ts * g * cos(psi);

    return H0;
}

/* ── Reflection Path Gain ──────────────────────────────────────────── */

double vlc_channel_reflection_gain(const vlc_tx_t *tx, const vlc_rx_t *rx,
                                    const vlc_pose_t *tx_pose,
                                    const vlc_pose_t *rx_pose,
                                    double refl_x, double refl_y, double refl_z,
                                    double refl_area, double rho)
{
    if (!tx || !rx || !tx_pose || !rx_pose)
        return 0.0;

    /* Step 1: TX → reflector */
    double d1x = refl_x - tx_pose->x;
    double d1y = refl_y - tx_pose->y;
    double d1z = refl_z - tx_pose->z;
    double d1  = sqrt(d1x*d1x + d1y*d1y + d1z*d1z);
    if (d1 <= 0.0) return 0.0;

    /* Angle from TX to reflector (phi1) */
    double cos_phi1 = -d1z / d1;  /* TX points down */
    if (cos_phi1 <= 0.0) return 0.0;
    double phi1 = acos(vlc_clamp(cos_phi1, -1.0, 1.0));

    /* Step 2: Reflector → RX */
    double d2x = rx_pose->x - refl_x;
    double d2y = rx_pose->y - refl_y;
    double d2z = rx_pose->z - refl_z;
    double d2  = sqrt(d2x*d2x + d2y*d2y + d2z*d2z);
    if (d2 <= 0.0) return 0.0;

    /* Angle from reflector to RX relative to reflector normal.
     * For horizontal surface (floor/ceiling), normal is (0,0,1) or (0,0,-1).
     * Using upward normal (0,0,1): cos_alpha = d2z/d2 */
    double cos_alpha = d2z / d2;
    if (cos_alpha <= 0.0) return 0.0;
    double alpha = acos(vlc_clamp(cos_alpha, -1.0, 1.0));

    /* Angle from RX to reflector (incidence at RX) */
    double cos_psi2 = -d2z / d2;  /* RX points up, vector from RX to reflector */
    if (cos_psi2 <= 0.0) return 0.0;
    double psi2 = acos(vlc_clamp(cos_psi2, -1.0, 1.0));

    if (psi2 > rx->fov_half_angle) return 0.0;

    double m    = tx->lambertian_order;
    double A    = rx->active_area;
    double Ts   = rx->optical_filter_gain;
    double n_rx = rx->refractive_index;
    double psi_c = rx->fov_half_angle;
    double g_rx = vlc_concentrator_gain(psi2, psi_c, n_rx);

    /* Two-stage Lambertian: TX→reflector→RX
     * H_ref = (m+1)*A / (2*pi*d1^2*d2^2) * rho * dA * cos^m(phi1) *
     *         cos(alpha) * cos(beta) * Ts * g_rx * cos(psi2)
     *
     * For a diffuse (Lambertian) reflector:
     * cos(beta) term is the angle from reflector normal to TX-reflector vector.
     * For upward-facing reflector surface (floor): normal (0,0,1).
     * cos(beta) = -(z_TX - z_ref)/d1 = d1z/d1 (if reflector below TX).
     * Actually, for upward normal: cos_beta = -d1z/d1.
     */
    double cos_beta = -d1z / d1;
    if (cos_beta <= 0.0) return 0.0;

    double cos_m_phi1 = pow(cos(phi1), m);

    double H_ref = (m + 1.0) * A / (2.0 * M_PI * M_PI * d1 * d1 * d2 * d2)
                   * rho * refl_area * cos_m_phi1
                   * cos(alpha) * cos_beta * Ts * g_rx * cos(psi2);

    return H_ref;
}

/* ── NLOS Channel Gain ─────────────────────────────────────────────── */

double vlc_channel_nlos_gain(const vlc_tx_t *tx, const vlc_rx_t *rx,
                              const vlc_pose_t *tx_pose,
                              const vlc_pose_t *rx_pose,
                              const vlc_room_t *room, int n_ref)
{
    if (!tx || !rx || !tx_pose || !rx_pose || !room)
        return 0.0;
    if (n_ref < 1) n_ref = 1;

    double total = 0.0;

    for (int s = 0; s < room->num_surfaces; s++) {
        const vlc_surface_t *surf = &room->surfaces[s];
        if (!surf->is_active || surf->reflectivity <= 0.0)
            continue;

        /* Sample surface with grid of n_ref x n_ref points */
        double dx = (surf->x_max - surf->x_min) / n_ref;
        double dy = (surf->y_max - surf->y_min) / n_ref;
        /* For flat surfaces, z is constant; handle general case */
        double dz = (surf->z_max - surf->z_min) / n_ref;
        /* Determine if this is a horizontal or vertical surface */
        int is_horizontal = (fabs(surf->z_max - surf->z_min) < 1e-9);
        int is_vertical   = (fabs(surf->z_max - surf->z_min) > 1e-9);

        double dA = dx * dy;
        if (is_vertical) {
            /* Vertical surface: use appropriate area element */
            if (fabs(surf->x_max - surf->x_min) < 1e-9)
                dA = dy * dz;
            else if (fabs(surf->y_max - surf->y_min) < 1e-9)
                dA = dx * dz;
        }

        for (int i = 0; i < n_ref; i++) {
            for (int j = 0; j < n_ref; j++) {
                double cx = surf->x_min + (i + 0.5) * dx;
                double cy = surf->y_min + (j + 0.5) * dy;
                double cz;

                if (is_horizontal) {
                    cz = (surf->z_min + surf->z_max) / 2.0;
                } else if (is_vertical) {
                    if (fabs(surf->x_max - surf->x_min) < 1e-9)
                        cz = surf->z_min + (i + 0.5) * dz;
                    else if (fabs(surf->y_max - surf->y_min) < 1e-9)
                        cz = surf->z_min + (j + 0.5) * dz;
                    else
                        cz = (surf->z_min + surf->z_max) / 2.0;
                } else {
                    cz = surf->z_min + (i + 0.5) * dz;
                }

                double gain = vlc_channel_reflection_gain(
                    tx, rx, tx_pose, rx_pose,
                    cx, cy, cz, dA, surf->reflectivity);
                total += gain;
            }
        }
    }

    return total;
}

/* ── Ceiling Bounce Impulse Response ───────────────────────────────── */

void vlc_ceiling_bounce_cir(const vlc_ceiling_bounce_t *model,
                             double t_max, int n_pts,
                             double *t_out, double *h_out)
{
    if (!model || !t_out || !h_out || n_pts <= 0)
        return;

    /* a = 2 * H / c, where H = room_height - rx_height */
    double H_eff = model->room_height - model->height_rx;
    if (H_eff <= 0.0) H_eff = 1.0;
    double a = 2.0 * H_eff / VLC_C;

    /* G0 = overall gain factor, estimated as rho * A_rx / (pi * A_room) */
    double G0 = model->reflectivity * 1e-4;

    double dt = t_max / n_pts;

    for (int i = 0; i < n_pts; i++) {
        double t = i * dt;
        t_out[i] = t;

        if (t <= 0.0) {
            h_out[i] = 0.0;
            continue;
        }

        /* h(t) = G0 * (6*a^6) / (t + a)^7 */
        double denom = t + a;
        h_out[i] = G0 * (6.0 * pow(a, 6.0)) / pow(denom, 7.0);
    }
}

/* ── Channel Gain Map ──────────────────────────────────────────────── */

void vlc_channel_gain_map(const vlc_tx_t *tx, const vlc_rx_t *rx,
                           double tx_x, double tx_y, double tx_z, double rx_z,
                           int grid_nx, int grid_ny,
                           double x_min, double x_max,
                           double y_min, double y_max,
                           double *gain_map)
{
    if (!tx || !rx || !gain_map || grid_nx <= 0 || grid_ny <= 0)
        return;

    double dx = (x_max - x_min) / grid_nx;
    double dy = (y_max - y_min) / grid_ny;

    vlc_pose_t tx_pose;
    tx_pose.x = tx_x; tx_pose.y = tx_y; tx_pose.z = tx_z;
    tx_pose.theta = 0.0; tx_pose.phi = 0.0; tx_pose.area = 0.0;

    vlc_pose_t rx_pose;
    rx_pose.z = rx_z;
    rx_pose.theta = 0.0; rx_pose.phi = 0.0; rx_pose.area = rx->active_area;

    for (int j = 0; j < grid_ny; j++) {
        for (int i = 0; i < grid_nx; i++) {
            rx_pose.y = y_min + (j + 0.5) * dy;
            rx_pose.x = x_min + (i + 0.5) * dx;

            double gain = vlc_channel_los_gain(tx, rx, &tx_pose, &rx_pose);
            gain_map[j * grid_nx + i] = gain;
        }
    }
}

/* ── Delay Spread and Coherence Bandwidth ──────────────────────────── */

double vlc_rms_delay_spread(const vlc_cir_t *cir)
{
    if (!cir || cir->num_taps <= 0)
        return 0.0;

    double total_power = 0.0;
    double mean_delay  = 0.0;

    for (int i = 0; i < cir->num_taps; i++) {
        double p = cir->taps[i].power;
        total_power += p;
        mean_delay  += p * cir->taps[i].delay;
    }

    if (total_power <= 0.0)
        return 0.0;

    mean_delay /= total_power;

    double mean_sq = 0.0;
    for (int i = 0; i < cir->num_taps; i++) {
        double p = cir->taps[i].power;
        double tau = cir->taps[i].delay - mean_delay;
        mean_sq += p * tau * tau;
    }
    mean_sq /= total_power;

    double tau_rms = sqrt(mean_sq);

    /* Update the struct */
    vlc_cir_t *cir_w = (vlc_cir_t *)cir;  /* const cast for internal update */
    cir_w->mean_excess_delay = mean_delay;
    cir_w->rms_delay_spread  = tau_rms;

    return tau_rms;
}

double vlc_coherence_bandwidth(double tau_rms, double k_factor)
{
    if (tau_rms <= 0.0 || k_factor <= 0.0)
        return INFINITY;
    return 1.0 / (k_factor * tau_rms);
}

double vlc_path_loss_db(double dc_gain)
{
    if (dc_gain <= 0.0) return 200.0;
    return -10.0 * log10(dc_gain);
}

int vlc_is_los(const vlc_pose_t *tx_pose, const vlc_pose_t *rx_pose,
               const vlc_surface_t *blockers, int n_block)
{
    if (!tx_pose || !rx_pose) return 0;

    /* Simple LOS check: no obstructions assumed.
     * For a real implementation, ray-surface intersection tests would be needed.
     * Here we return the geometry-based check: if receiver is within FOV cone,
     * declare LOS. The FOV check is performed by the caller.
     */
    (void)blockers;
    (void)n_block;

    double dx = rx_pose->x - tx_pose->x;
    double dy = rx_pose->y - tx_pose->y;
    double dz = rx_pose->z - tx_pose->z;
    (void)dx; (void)dy; (void)dz;

    /* If TX is above RX pointing down, there is LOS if nothing blocks */
    return 1;
}
