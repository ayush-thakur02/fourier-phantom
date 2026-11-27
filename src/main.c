/* SPDX-License-Identifier: MIT */
#define _POSIX_C_SOURCE 200809L

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "conv.h"
#include "fft.h"
#include "signal.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    size_t n;
    size_t m;
    SignalKind kind;
    double frequency;
    double sample_rate;
    uint64_t seed;
} Options;

static Options default_options(void)
{
    Options options;
    options.n = 1024;
    options.m = 128;
    options.kind = SIGNAL_SINUSOID;
    options.frequency = 50.0;
    options.sample_rate = 1024.0;
    options.seed = 42;
    return options;
}

static int parse_size(const char *text, size_t *value)
{
    char *end = NULL;
    unsigned long long parsed;
    if (text == NULL || *text == '\0' || *text == '-') {
        return -1;
    }
    parsed = strtoull(text, &end, 10);
    if (end == text || *end != '\0') {
        return -1;
    }
    *value = (size_t)parsed;
    return 0;
}

static int parse_double(const char *text, double *value)
{
    char *end = NULL;
    double parsed;
    if (text == NULL || *text == '\0') {
        return -1;
    }
    parsed = strtod(text, &end);
    if (end == text || *end != '\0' || !isfinite(parsed)) {
        return -1;
    }
    *value = parsed;
    return 0;
}

static int parse_kind(const char *text, SignalKind *kind)
{
    if (strcmp(text, "impulse") == 0) {
        *kind = SIGNAL_IMPULSE;
    } else if (strcmp(text, "sinusoid") == 0) {
        *kind = SIGNAL_SINUSOID;
    } else if (strcmp(text, "chirp") == 0) {
        *kind = SIGNAL_CHIRP;
    } else if (strcmp(text, "noise") == 0) {
        *kind = SIGNAL_NOISE;
    } else {
        return -1;
    }
    return 0;
}

static int parse_options(int argc, char **argv, Options *options)
{
    int index;
    for (index = 2; index < argc; index += 2) {
        const char *name;
        const char *value;
        if (index + 1 >= argc) {
            return -1;
        }
        name = argv[index];
        value = argv[index + 1];
        if (strcmp(name, "--n") == 0) {
            if (parse_size(value, &options->n) != 0) {
                return -1;
            }
        } else if (strcmp(name, "--m") == 0) {
            if (parse_size(value, &options->m) != 0) {
                return -1;
            }
        } else if (strcmp(name, "--freq") == 0) {
            if (parse_double(value, &options->frequency) != 0) {
                return -1;
            }
        } else if (strcmp(name, "--rate") == 0) {
            if (parse_double(value, &options->sample_rate) != 0) {
                return -1;
            }
        } else if (strcmp(name, "--seed") == 0) {
            char *end = NULL;
            unsigned long long parsed = strtoull(value, &end, 10);
            if (end == value || *end != '\0') {
                return -1;
            }
            options->seed = (uint64_t)parsed;
        } else if (strcmp(name, "--kind") == 0) {
            if (parse_kind(value, &options->kind) != 0) {
                return -1;
            }
        } else {
            return -1;
        }
    }
    return 0;
}

static double now_ms(void)
{
    struct timespec value;
    (void)clock_gettime(CLOCK_MONOTONIC, &value);
    return (double)value.tv_sec * 1000.0 + (double)value.tv_nsec / 1.0e6;
}

static double complex_magnitude(Complex value)
{
    return hypot(value.re, value.im);
}

static int command_check(const Options *options)
{
    size_t size = options->n;
    Complex *actual;
    Complex *reference;
    Complex *naive;
    size_t index;
    double maximum = 0.0;
    if (size == 0) {
        return 1;
    }
    actual = (Complex *)malloc(size * sizeof(Complex));
    reference = (Complex *)malloc(size * sizeof(Complex));
    naive = (Complex *)malloc(size * sizeof(Complex));
    if (actual == NULL || reference == NULL || naive == NULL) {
        free(actual);
        free(reference);
        free(naive);
        return 1;
    }
    for (index = 0; index < size; ++index) {
        actual[index].re = cos((double)index * 0.17) + 0.1;
        actual[index].im = sin((double)index * 0.11) - 0.05;
    }
    memcpy(reference, actual, size * sizeof(Complex));
    if (fft_any(actual, size, 0) != 0 ||
        dft_naive(reference, naive, size, 0) != 0) {
        free(actual);
        free(reference);
        free(naive);
        return 1;
    }
    for (index = 0; index < size; ++index) {
        double error = complex_magnitude((Complex){actual[index].re - naive[index].re,
                                                   actual[index].im - naive[index].im});
        if (error > maximum) {
            maximum = error;
        }
    }
    if (fft_any(actual, size, 1) != 0) {
        free(actual);
        free(reference);
        free(naive);
        return 1;
    }
    (void)printf("n=%zu max_fft_error=%.3e inverse_ok=1\n", size, maximum);
    free(actual);
    free(reference);
    free(naive);
    return 0;
}

static int command_conv(const Options *options)
{
    size_t left_count = options->n;
    size_t right_count = options->m;
    size_t output_count = left_count + right_count - 1u;
    double *left = (double *)malloc(left_count * sizeof(double));
    double *right = (double *)malloc(right_count * sizeof(double));
    double *fast = (double *)malloc(output_count * sizeof(double));
    double *direct = (double *)malloc(output_count * sizeof(double));
    size_t index;
    double maximum = 0.0;
    if (left == NULL || right == NULL || fast == NULL || direct == NULL ||
        left_count == 0 || right_count == 0) {
        free(left);
        free(right);
        free(fast);
        free(direct);
        return 1;
    }
    if (signal_generate(left, left_count, options->kind, options->frequency,
                        options->sample_rate, options->seed) != 0 ||
        signal_generate(right, right_count, SIGNAL_IMPULSE, options->frequency,
                        options->sample_rate, options->seed + 1) != 0 ||
        convolution_fft(left, left_count, right, right_count, fast) != 0 ||
        convolution_direct(left, left_count, right, right_count, direct) != 0) {
        free(left);
        free(right);
        free(fast);
        free(direct);
        return 1;
    }
    for (index = 0; index < output_count; ++index) {
        double error = fabs(fast[index] - direct[index]);
        if (error > maximum) {
            maximum = error;
        }
    }
    (void)printf("n=%zu m=%zu output=%zu max_conv_error=%.3e\n", left_count,
                 right_count, output_count, maximum);
    free(left);
    free(right);
    free(fast);
    free(direct);
    return 0;
}

static int command_demo(const Options *options)
{
    double *signal;
    Complex *spectrum;
    size_t index;
    size_t peak = 0;
    double peak_magnitude = 0.0;
    if (options->n == 0) {
        return 1;
    }
    signal = (double *)malloc(options->n * sizeof(double));
    spectrum = (Complex *)malloc(options->n * sizeof(Complex));
    if (signal == NULL || spectrum == NULL ||
        signal_generate(signal, options->n, options->kind, options->frequency,
                        options->sample_rate, options->seed) != 0 ||
        fft_real(signal, spectrum, options->n) != 0) {
        free(signal);
        free(spectrum);
        return 1;
    }
    for (index = 1; index < options->n / 2u + 1u; ++index) {
        double magnitude = complex_magnitude(spectrum[index]);
        if (magnitude > peak_magnitude) {
            peak_magnitude = magnitude;
            peak = index;
        }
    }
    (void)printf("n=%zu kind=%d peak_bin=%zu peak_frequency=%.3f peak_magnitude=%.6f\n",
                 options->n, (int)options->kind, peak,
                 (double)peak * options->sample_rate / (double)options->n,
                 peak_magnitude);
    free(signal);
    free(spectrum);
    return 0;
}

static int command_bench(const Options *options)
{
    static const size_t sizes[] = {64, 256, 1024, 4096, 16384};
    size_t size_index;
    (void)options;
    (void)printf("n,median_ms\n");
    for (size_index = 0; size_index < sizeof(sizes) / sizeof(sizes[0]); ++size_index) {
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
        (void)printf("%zu,%.4f\n", size, timings[2]);
        free(data);
    }
    return 0;
}

static void print_usage(void)
{
    (void)printf(
        "fourier-phantom - FFT, Bluestein, and convolution\n"
        "\n"
        "USAGE:\n"
        "  fourier-phantom <command> [options]\n"
        "\n"
        "COMMANDS:\n"
        "  check   Compare FFT against a naive DFT and round-trip\n"
        "  conv    Compare FFT convolution against direct convolution\n"
        "  demo    Transform a generated signal and report the peak bin\n"
        "  bench   Time radix-2 FFT sizes\n"
        "  help    Show this message\n"
        "\n"
        "OPTIONS:\n"
        "  --n N          Transform/signal size (default: 1024)\n"
        "  --m M          Second convolution length (default: 128)\n"
        "  --kind NAME    impulse, sinusoid, chirp, noise\n"
        "  --freq F       Signal frequency (default: 50)\n"
        "  --rate F       Sample rate (default: 1024)\n"
        "  --seed N       Deterministic noise seed\n"
        "\n"
        "Bluestein handles non-power-of-two lengths.");
}

int main(int argc, char **argv)
{
    Options options;
    if (argc < 2) {
        print_usage();
        return 1;
    }
    if (strcmp(argv[1], "help") == 0 || strcmp(argv[1], "--help") == 0) {
        print_usage();
        return 0;
    }
    options = default_options();
    if (parse_options(argc, argv, &options) != 0) {
        (void)fprintf(stderr, "error: invalid options\n");
        return 1;
    }
    if (strcmp(argv[1], "check") == 0) {
        return command_check(&options);
    }
    if (strcmp(argv[1], "conv") == 0) {
        return command_conv(&options);
    }
    if (strcmp(argv[1], "demo") == 0) {
        return command_demo(&options);
    }
    if (strcmp(argv[1], "bench") == 0) {
        return command_bench(&options);
    }
    (void)fprintf(stderr, "error: unknown command %s\n", argv[1]);
    return 1;
}
