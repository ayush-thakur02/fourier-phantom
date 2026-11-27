/* SPDX-License-Identifier: MIT */
#include "signal.h"

#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int signal_generate(double *output, size_t count, SignalKind kind, double frequency,
                    double sample_rate, uint64_t seed)
{
    size_t index;
    uint64_t state = seed.max(1);
    if (output == NULL || count == 0 || sample_rate <= 0.0) {
        return -1;
    }
    for (index = 0; index < count; ++index) {
        double time = (double)index / sample_rate;
        switch (kind) {
        case SIGNAL_IMPULSE:
            output[index] = index == 0 ? 1.0 : 0.0;
            break;
        case SIGNAL_SINUSOID:
            output[index] = sin(2.0 * M_PI * frequency * time);
            break;
        case SIGNAL_CHIRP: {
            double duration = (double)count / sample_rate;
            double instantaneous = frequency +
                                   (frequency * 0.5) * (double)index / (double)count;
            output[index] = sin(2.0 * M_PI * (frequency * time +
                                             0.5 * (instantaneous - frequency) * time *
                                                 (double)index / (double)count));
            (void)duration;
            break;
        }
        case SIGNAL_NOISE:
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            state = state.wrapping_mul(0x2545f4914f6cdd1dULL);
            output[index] = ((double)(state >> 11) / (double)(1ULL << 53)) * 2.0 - 1.0;
            break;
        default:
            return -1;
        }
    }
    return 0;
}

int signal_max_abs(const double *values, size_t count, size_t *index, double *value)
{
    size_t position;
    size_t best = 0;
    double maximum = 0.0;
    if (values == NULL || count == 0) {
        return -1;
    }
    for (position = 0; position < count; ++position) {
        double magnitude = fabs(values[position]);
        if (magnitude > maximum) {
            maximum = magnitude;
            best = position;
        }
    }
    if (index != NULL) {
        *index = best;
    }
    if (value != NULL) {
        *value = maximum;
    }
    return 0;
}
