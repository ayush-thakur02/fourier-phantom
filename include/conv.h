/* SPDX-License-Identifier: MIT */
#ifndef FOURIER_PHANTOM_CONV_H
#define FOURIER_PHANTOM_CONV_H

#include <stddef.h>

#include "fft.h"

int convolution_fft(const double *left, size_t left_count, const double *right,
                    size_t right_count, double *output);
int convolution_direct(const double *left, size_t left_count, const double *right,
                       size_t right_count, double *output);

#endif /* FOURIER_PHANTOM_CONV_H */
