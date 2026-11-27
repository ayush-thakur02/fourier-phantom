/* SPDX-License-Identifier: MIT */
#include "conv.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

int convolution_fft(const double *left, size_t left_count, const double *right,
                    size_t right_count, double *output)
{
    size_t output_count;
    size_t size;
    Complex *a;
    Complex *b;
    size_t index;

    if (left == NULL || right == NULL || output == NULL || left_count == 0 ||
        right_count == 0) {
        return -1;
    }
    output_count = left_count + right_count - 1u;
    size = fft_next_pow2(output_count);
    if (size == 0) {
        return -1;
    }
    a = (Complex *)calloc(size, sizeof(Complex));
    b = (Complex *)calloc(size, sizeof(Complex));
    if (a == NULL || b == NULL) {
        free(a);
        free(b);
        return -1;
    }
    for (index = 0; index < left_count; ++index) {
        a[index].re = left[index];
    }
    for (index = 0; index < right_count; ++index) {
        b[index].re = right[index];
    }
    if (fft_any(a, size, 0) != 0 || fft_any(b, size, 0) != 0) {
        free(a);
        free(b);
        return -1;
    }
    for (index = 0; index < size; ++index) {
        double real = a[index].re * b[index].re - a[index].im * b[index].im;
        double imag = a[index].re * b[index].im + a[index].im * b[index].re;
        a[index].re = real;
        a[index].im = imag;
    }
    if (fft_any(a, size, 1) != 0) {
        free(a);
        free(b);
        return -1;
    }
    for (index = 0; index < output_count; ++index) {
        output[index] = a[index].re;
    }
    free(a);
    free(b);
    return 0;
}

int convolution_direct(const double *left, size_t left_count, const double *right,
                       size_t right_count, double *output)
{
    size_t index;
    size_t other;
    if (left == NULL || right == NULL || output == NULL || left_count == 0 ||
        right_count == 0) {
        return -1;
    }
    for (index = 0; index < left_count + right_count - 1u; ++index) {
        double sum = 0.0;
        for (other = 0; other < left_count; ++other) {
            if (index >= other && index - other < right_count) {
                sum += left[other] * right[index - other];
            }
        }
        output[index] = sum;
    }
    return 0;
}
