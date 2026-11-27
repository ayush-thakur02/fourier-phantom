/* SPDX-License-Identifier: MIT */
#include "fft.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static Complex cadd(Complex a, Complex b)
{
    Complex result = {a.re + b.re, a.im + b.im};
    return result;
}

static Complex csub(Complex a, Complex b)
{
    Complex result = {a.re - b.re, a.im - b.im};
    return result;
}

static Complex cmul(Complex a, Complex b)
{
    Complex result = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return result;
}

static Complex cscale(Complex a, double scale)
{
    Complex result = {a.re * scale, a.im * scale};
    return result;
}

static Complex cexp_i(double angle)
{
    Complex result = {cos(angle), sin(angle)};
    return result;
}

size_t fft_next_pow2(size_t value)
{
    size_t result = 1;
    while (result < value) {
        if (result > SIZE_MAX / 2u) {
            return 0;
        }
        result *= 2u;
    }
    return result;
}

int fft_is_pow2(size_t value)
{
    return value != 0 && (value & (value - 1u)) == 0;
}

static void bit_reverse(Complex *data, size_t n)
{
    size_t index;
    size_t j = 0;
    for (index = 1; index < n; ++index) {
        size_t bit = n >> 1u;
        while (j & bit) {
            j ^= bit;
            bit >>= 1u;
        }
        j ^= bit;
        if (index < j) {
            Complex temporary = data[index];
            data[index] = data[j];
            data[j] = temporary;
        }
    }
}

int fft_radix2(Complex *data, size_t n, int inverse)
{
    size_t length;
    size_t index;
    if (data == NULL || n == 0 || !fft_is_pow2(n)) {
        return -1;
    }
    bit_reverse(data, n);
    for (length = 2; length <= n; length <<= 1u) {
        double angle = (inverse ? 2.0 : -2.0) * M_PI / (double)length;
        Complex step = cexp_i(angle);
        size_t half = length / 2u;
        for (index = 0; index < n; index += length) {
            Complex twiddle = {1.0, 0.0};
            size_t offset;
            for (offset = 0; offset < half; ++offset) {
                Complex even = data[index + offset];
                Complex odd = cmul(data[index + offset + half], twiddle);
                data[index + offset] = cadd(even, odd);
                data[index + offset + half] = csub(even, odd);
                twiddle = cmul(twiddle, step);
            }
        }
    }
    if (inverse) {
        for (index = 0; index < n; ++index) {
            data[index] = cscale(data[index], 1.0 / (double)n);
        }
    }
    return 0;
}

int dft_naive(const Complex *input, Complex *output, size_t n, int inverse)
{
    size_t k;
    size_t t;
    if (input == NULL || output == NULL || n == 0) {
        return -1;
    }
    for (k = 0; k < n; ++k) {
        Complex sum = {0.0, 0.0};
        for (t = 0; t < n; ++t) {
            double angle = (inverse ? 2.0 : -2.0) * M_PI * (double)((k * t) % n) /
                           (double)n;
            sum = cadd(sum, cmul(input[t], cexp_i(angle)));
        }
        if (inverse) {
            sum = cscale(sum, 1.0 / (double)n);
        }
        output[k] = sum;
    }
    return 0;
}

int fft_any(Complex *data, size_t n, int inverse)
{
    size_t m;
    Complex *a = NULL;
    Complex *b = NULL;
    size_t k;
    if (data == NULL || n == 0) {
        return -1;
    }
    if (fft_is_pow2(n)) {
        return fft_radix2(data, n, inverse);
    }
    m = fft_next_pow2(2u * n - 1u);
    if (m == 0) {
        return -1;
    }
    a = (Complex *)calloc(m, sizeof(Complex));
    b = (Complex *)calloc(m, sizeof(Complex));
    if (a == NULL || b == NULL) {
        free(a);
        free(b);
        return -1;
    }
    for (k = 0; k < n; ++k) {
        double sign = inverse ? 1.0 : -1.0;
        double square = (double)k * (double)k;
        double angle = sign * M_PI * fmod(square, 2.0 * (double)n) / (double)n;
        Complex chirp = cexp_i(angle);
        a[k] = cmul(data[k], chirp);
    }
    for (k = 0; k < n; ++k) {
        double sign = inverse ? -1.0 : 1.0;
        double square = (double)k * (double)k;
        double angle = sign * M_PI * fmod(square, 2.0 * (double)n) / (double)n;
        Complex value = cexp_i(angle);
        b[k] = value;
        if (k > 0) {
            b[m - k] = value;
        }
    }
    if (fft_radix2(a, m, 0) != 0 || fft_radix2(b, m, 0) != 0) {
        free(a);
        free(b);
        return -1;
    }
    for (k = 0; k < m; ++k) {
        a[k] = cmul(a[k], b[k]);
    }
    if (fft_radix2(a, m, 1) != 0) {
        free(a);
        free(b);
        return -1;
    }
    for (k = 0; k < n; ++k) {
        double sign = inverse ? 1.0 : -1.0;
        double square = (double)k * (double)k;
        double angle = sign * M_PI * fmod(square, 2.0 * (double)n) / (double)n;
        Complex chirp = cexp_i(angle);
        data[k] = cmul(a[k], chirp);
    }
    if (inverse) {
        for (k = 0; k < n; ++k) {
            data[k] = cscale(data[k], 1.0 / (double)n);
        }
    }
    free(a);
    free(b);
    return 0;
}

int fft_real(const double *input, Complex *spectrum, size_t n)
{
    Complex *buffer;
    size_t index;
    if (input == NULL || spectrum == NULL || n == 0) {
        return -1;
    }
    buffer = (Complex *)malloc(n * sizeof(Complex));
    if (buffer == NULL) {
        return -1;
    }
    for (index = 0; index < n; ++index) {
        buffer[index].re = input[index];
        buffer[index].im = 0.0;
    }
    if (fft_any(buffer, n, 0) != 0) {
        free(buffer);
        return -1;
    }
    memcpy(spectrum, buffer, n * sizeof(Complex));
    free(buffer);
    return 0;
}

int ifft_real(const Complex *spectrum, double *output, size_t n)
{
    Complex *buffer;
    size_t index;
    if (spectrum == NULL || output == NULL || n == 0) {
        return -1;
    }
    buffer = (Complex *)malloc(n * sizeof(Complex));
    if (buffer == NULL) {
        return -1;
    }
    memcpy(buffer, spectrum, n * sizeof(Complex));
    if (fft_any(buffer, n, 1) != 0) {
        free(buffer);
        return -1;
    }
    for (index = 0; index < n; ++index) {
        output[index] = buffer[index].re;
    }
    free(buffer);
    return 0;
}
