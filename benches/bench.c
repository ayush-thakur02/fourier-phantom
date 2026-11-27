/* SPDX-License-Identifier: MIT */
#define _POSIX_C_SOURCE 200809L

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "fft.h"

static double now_ms(void)
{
    struct timespec value;
    (void)clock_gettime(CLOCK_MONOTONIC, &value);
    return (double)value.tv_sec * 1000.0 + (double)value.tv_nsec / 1.0e6;
}

int main(void)
{
    static const size_t sizes[] = {64, 256, 1024, 4096, 16384, 65536};
    size_t size_index;
    (void)printf("n,median_ms,operations_per_second\n");
    for (size_index = 0; size_index < sizeof(sizes) / sizeof(sizes[0]);
         ++size_index) {
        size_t size = sizes[size_index];
        Complex *data = (Complex *)malloc(size * sizeof(Complex));
        double timings[5];
        int repetition;
        size_t index;
        if (data == NULL) {
            return 1;
        }
        for (index = 0; index < size; ++index) {
            data[index].re = cos((double)index * 0.01);
            data[index].im = sin((double)index * 0.01);
        }
        for (repetition = 0; repetition < 5; ++repetition) {
            double start = now_ms();
            if (fft_radix2(data, size, 0) != 0) {
                free(data);
                return 1;
            }
            timings[repetition] = now_ms() - start;
        }
        for (repetition = 1; repetition < 5; ++repetition) {
            double value = timings[repetition];
            int position = repetition;
            while (position > 0 && timings[position - 1] > value) {
                timings[position] = timings[position - 1];
                --position;
            }
            timings[position] = value;
        }
        (void)printf("%zu,%.4f,%.2f\n", size, timings[2],
                     1000.0 / timings[2]);
        free(data);
    }
    return 0;
}
