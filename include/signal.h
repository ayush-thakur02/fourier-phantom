/* SPDX-License-Identifier: MIT */
#ifndef FOURIER_PHANTOM_SIGNAL_H
#define FOURIER_PHANTOM_SIGNAL_H

#include <stddef.h>
#include <stdint.h>

typedef enum {
    SIGNAL_IMPULSE = 0,
    SIGNAL_SINUSOID = 1,
    SIGNAL_CHIRP = 2,
    SIGNAL_NOISE = 3
} SignalKind;

int signal_generate(double *output, size_t count, SignalKind kind, double frequency,
                    double sample_rate, uint64_t seed);
int signal_max_abs(const double *values, size_t count, size_t *index, double *value);

#endif /* FOURIER_PHANTOM_SIGNAL_H */
