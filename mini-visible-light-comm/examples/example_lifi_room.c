/**
 * example_lifi_room.c — LiFi Room Coverage Map
 *
 * Simulates a 5m × 5m × 3m room with 4 ceiling-mounted LEDs
 * and a mobile receiver at desk height. Computes SNR and
 * data rate heatmap for LiFi network planning.
 *
 * L7: LiFi application — indoor wireless networking via VLC.
 * Ref: IEEE 802.11bb (2023) — Light Communications standard.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "vlc_common.h"
#include "vlc_channel.h"
#include "vlc_led.h"
#include "vlc_modulation.h"

#define GRID_NX 20
#define GRID_NY 20

static void print_grid(const double *grid, int nx, int ny, const char *label)
{
    printf("\n%s:\n", label);
    for (int j = ny - 1; j >= 0; j--) {
        for (int i = 0; i < nx; i++) {
            double v = grid[j * nx + i];
            if (v < -190.0)
                printf("  -- ");
            else if (v < 0.0)
                printf(" %3.0f ", v + 200.0); /* shift for display */
            else
                printf(" %3.0f ", v);
        }
        printf("\n");
    }
}

int main(void)
{
    printf("=== LiFi Room Coverage Simulator ===\n\n");

    /* Room: 5m x 5m x 3m */
    double Lx = 5.0, Ly = 5.0, Lz = 3.0;
    double desk_height = 0.8;

    /* 4 ceiling-mounted LED luminaires (typical office layout) */
    int n_leds = 4;
    double led_x[] = {1.25, 3.75, 1.25, 3.75};
    double led_y[] = {1.25, 1.25, 3.75, 3.75};
    double led_z   = Lz - 0.1; /* just below ceiling */

    vlc_tx_t tx;
    vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
    tx.radiant_power = 0.1;     /* 100 mW per LED */
    tx.semi_angle    = 60.0 * M_PI / 180.0;
    tx.lambertian_order = vlc_lambertian_order(tx.semi_angle);

    vlc_rx_t rx;
    vlc_rx_init(&rx, VLC_RX_PIN_PD);
    rx.active_area    = 1.0e-4; /* 1 cm^2 */
    rx.fov_half_angle = 60.0 * M_PI / 180.0;

    double bandwidth = 10.0e6;  /* 10 MHz noise bandwidth */

    printf("Room: %.1f x %.1f x %.1f m\n", Lx, Ly, Lz);
    printf("LEDs: %d, P_t=%.0f mW each\n", n_leds, tx.radiant_power * 1000.0);
    printf("RX: R=%.2f A/W, A=%.2f cm^2, FOV=%.0f deg, desk @ %.1f m\n",
           rx.responsivity, rx.active_area * 10000.0,
           rx.fov_half_angle * 180.0 / M_PI, desk_height);

    double *snr_map  = (double *)calloc(GRID_NX * GRID_NY, sizeof(double));
    double *rate_map = (double *)calloc(GRID_NX * GRID_NY, sizeof(double));
    double *gain_map = (double *)calloc(GRID_NX * GRID_NY, sizeof(double));
    if (!snr_map || !rate_map || !gain_map) {
        fprintf(stderr, "Memory error\n"); return 1;
    }

    /* Initialize to worst-case */
    for (int i = 0; i < GRID_NX * GRID_NY; i++)
        snr_map[i] = -200.0;

    /* Compute from each LED, take best SNR at each grid point */
    for (int led = 0; led < n_leds; led++) {
        vlc_pose_t tx_pose;
        tx_pose.x = led_x[led];
        tx_pose.y = led_y[led];
        tx_pose.z = led_z;
        tx_pose.theta = 0.0;
        tx_pose.phi   = 0.0;
        tx_pose.area  = 0.0;

        vlc_pose_t rx_pose;
        rx_pose.z      = desk_height;
        rx_pose.theta  = 0.0;
        rx_pose.phi    = 0.0;
        rx_pose.area   = rx.active_area;

        for (int j = 0; j < GRID_NY; j++) {
            for (int i = 0; i < GRID_NX; i++) {
                rx_pose.y = (j + 0.5) * Ly / GRID_NY;
                rx_pose.x = (i + 0.5) * Lx / GRID_NX;

                double H0 = vlc_channel_los_gain(&tx, &rx, &tx_pose, &rx_pose);
                double p_rx = H0 * tx.radiant_power;

                /* Accumulate gain (approximate MRC combining) */
                gain_map[j * GRID_NX + i] += H0;

                double shot_var, thermal_var;
                vlc_rx_total_noise(&rx, p_rx, bandwidth, VLC_T0,
                                    &shot_var, &thermal_var);
                double snr = vlc_snr_electrical(rx.responsivity, p_rx,
                                                 shot_var, thermal_var);
                double snr_db = vlc_lin2db(snr);

                if (snr_db > snr_map[j * GRID_NX + i]) {
                    snr_map[j * GRID_NX + i] = snr_db;
                    if (snr > 1.0)
                        rate_map[j * GRID_NX + i] = bandwidth * log2(1.0 + snr) / 4.0;
                }
            }
        }
    }

    print_grid(snr_map, GRID_NX, GRID_NY, "SNR (dB) Map");

    printf("\nData Rate (Mbps) Map:\n");
    for (int j = GRID_NY - 1; j >= 0; j--) {
        for (int i = 0; i < GRID_NX; i++) {
            double rate = rate_map[j * GRID_NX + i] / 1e6;
            printf(" %4.0f", rate);
        }
        printf("\n");
    }

    /* Summary statistics */
    double snr_min = 1e9, snr_max = -1e9, snr_sum = 0.0;
    double rate_min = 1e9, rate_max = 0.0, rate_sum = 0.0;
    int valid_pts = 0;

    for (int i = 0; i < GRID_NX * GRID_NY; i++) {
        if (snr_map[i] > -190.0) {
            valid_pts++;
            if (snr_map[i] < snr_min)  snr_min = snr_map[i];
            if (snr_map[i] > snr_max)  snr_max = snr_map[i];
            snr_sum += snr_map[i];
            if (rate_map[i] < rate_min) rate_min = rate_map[i];
            if (rate_map[i] > rate_max) rate_max = rate_map[i];
            rate_sum += rate_map[i];
        }
    }

    printf("\n--- Coverage Summary ---\n");
    printf("  Valid grid points: %d / %d\n", valid_pts, GRID_NX * GRID_NY);
    if (valid_pts > 0) {
        printf("  SNR:  min=%.1f dB, max=%.1f dB, avg=%.1f dB\n",
               snr_min, snr_max, snr_sum / valid_pts);
        printf("  Rate: min=%.1f Mbps, max=%.1f Mbps, avg=%.1f Mbps\n",
               rate_min / 1e6, rate_max / 1e6, rate_sum / valid_pts / 1e6);
    }

    free(snr_map); free(rate_map); free(gain_map);
    printf("\nDone.\n");
    return 0;
}
