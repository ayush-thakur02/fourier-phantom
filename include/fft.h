/* SPDX-License-Identifier: MIT */
#ifndef FOURIER_PHANTOM_FFT_H
#define FOURIER_PHANTOM_FFT_H

#include <stddef.h>

typedef struct {
    double re;
    double im;
} Complex;

size_t fft_next_pow2(size_t value);
int fft_is_pow2(size_t value);
int fft_radix2(Complex *data, size_t n, int inverse);
int fft_any(Complex *data, size_t n, int inverse);
int dft_naive(const Complex *input, Complex *output, size_t n, int inverse);
int fft_real(const double *input, Complex *spectrum, size_t n);
int ifft_real(const Complex *spectrum, double *output, size_t n);

#endif /* FOURIER_PHANTOM_FFT_H */
