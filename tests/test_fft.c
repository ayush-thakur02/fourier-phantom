/* SPDX-License-Identifier: MIT */
#include <stdlib.h>
#include <string.h>

#include "fft.h"
#include "test.h"

static int check_size(size_t size)
{
    Complex *actual = (Complex *)malloc(size * sizeof(Complex));
    Complex *reference = (Complex *)malloc(size * sizeof(Complex));
    Complex *original = (Complex *)malloc(size * sizeof(Complex));
    Complex *expected = (Complex *)malloc(size * sizeof(Complex));
    size_t index;
    double maximum = 0.0;
    if (actual == NULL || reference == NULL || original == NULL ||
        expected == NULL) {
        free(actual);
        free(reference);
        free(original);
        free(expected);
        return 1;
    }
    for (index = 0; index < size; ++index) {
        actual[index].re = cos((double)index * 0.13) + 0.2;
        actual[index].im = sin((double)index * 0.07) - 0.1;
    }
    memcpy(original, actual, size * sizeof(Complex));
    memcpy(reference, actual, size * sizeof(Complex));
    TEST_ASSERT(fft_any(actual, size, 0) == 0);
    TEST_ASSERT(dft_naive(reference, expected, size, 0) == 0);
    for (index = 0; index < size; ++index) {
        double error = hypot(actual[index].re - expected[index].re,
                             actual[index].im - expected[index].im);
        if (error > maximum) {
            maximum = error;
        }
    }
    TEST_ASSERT(maximum < 1e-7);
    TEST_ASSERT(fft_any(actual, size, 1) == 0);
    for (index = 0; index < size; ++index) {
        TEST_ASSERT_NEAR(actual[index].re, original[index].re, 1e-6);
        TEST_ASSERT_NEAR(actual[index].im, original[index].im, 1e-6);
    }
    free(actual);
    free(reference);
    free(original);
    free(expected);
    return 0;
}

int test_fft(void)
{
    static const size_t sizes[] = {1, 2, 3, 4, 5, 7, 8, 16, 17, 31};
    size_t index;
    for (index = 0; index < sizeof(sizes) / sizeof(sizes[0]); ++index) {
        if (check_size(sizes[index]) != 0) {
            return 1;
        }
    }
    TEST_ASSERT(fft_next_pow2(1) == 1);
    TEST_ASSERT(fft_next_pow2(17) == 32);
    TEST_ASSERT(fft_is_pow2(64));
    TEST_ASSERT(!fft_is_pow2(63));
    TEST_ASSERT(fft_radix2(NULL, 4, 0) != 0);
    return 0;
}
