/**
 * @file demo_visualize.h
 * @brief Visualization helpers for photonic demos
 *
 * Provides simple ASCII/CSV output routines for visualizing:
 * - Waveguide mode profiles (1D cross-section)
 * - Transfer function curves (MZI, ring resonator, AWG)
 * - Array factor patterns (OPA beam steering)
 * - S-matrix magnitude/phase plots
 */

#ifndef DEMO_VISUALIZE_H
#define DEMO_VISUALIZE_H

#include <stdio.h>
#include <math.h>

/** Print a simple ASCII bar chart for an array of values */
static inline void demo_bar_chart(const char *title, double *values, int n,
                                   double vmin, double vmax) {
    printf("\n%s\n", title);
    int bar_width = 40;
    for (int i = 0; i < n; i++) {
        double v = values[i];
        if (v < vmin) v = vmin;
        if (v > vmax) v = vmax;
        int n_chars = (int)((v - vmin) / (vmax - vmin) * bar_width);
        printf("  %3d: ", i);
        for (int j = 0; j < n_chars; j++) printf("#");
        printf(" %.4f\n", v);
    }
}

/** Write X-Y data to CSV file */
static inline void demo_write_csv(const char *filename, double *x, double *y,
                                   int n, const char *xlabel, const char *ylabel) {
    FILE *f = fopen(filename, "w");
    if (!f) return;
    fprintf(f, "%s,%s\n", xlabel, ylabel);
    for (int i = 0; i < n; i++) {
        fprintf(f, "%.6e,%.6e\n", x[i], y[i]);
    }
    fclose(f);
    printf("Written %d points to %s\n", n, filename);
}

#endif /* DEMO_VISUALIZE_H */
