/* SPDX-License-Identifier: MIT */
#ifndef FFTFORGE_CONV_H
#define FFTFORGE_CONV_H

#include <stddef.h>

#include "fft.h"

int convolution_fft(const double *left, size_t left_count, const double *right,
                    size_t right_count, double *output);
int convolution_direct(const double *left, size_t left_count, const double *right,
                       size_t right_count, double *output);

#endif /* FFTFORGE_CONV_H */
