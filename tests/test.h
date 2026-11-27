/* SPDX-License-Identifier: MIT */
#ifndef FOURIER_PHANTOM_TEST_H
#define FOURIER_PHANTOM_TEST_H

#include <math.h>
#include <stdio.h>

#define TEST_ASSERT(condition)                                                \
    do {                                                                      \
        if (!(condition)) {                                                   \
            (void)fprintf(stderr, "  %s:%d assertion failed: %s\n", __FILE__, \
                          __LINE__, #condition);                              \
            return 1;                                                         \
        }                                                                     \
    } while (0)

#define TEST_ASSERT_NEAR(actual, expected, tolerance)                         \
    do {                                                                      \
        double test_actual = (double)(actual);                                \
        double test_expected = (double)(expected);                            \
        double test_tolerance = (double)(tolerance);                         \
        if (fabs(test_actual - test_expected) > test_tolerance) {             \
            (void)fprintf(stderr, "  %s:%d expected %g, got %g\n", __FILE__,  \
                          __LINE__, test_expected, test_actual);              \
            return 1;                                                         \
        }                                                                     \
    } while (0)

#define RUN_TEST(test_function)                                               \
    do {                                                                      \
        int test_status = (test_function)();                                  \
        (void)printf("%s %s\n", test_status == 0 ? "ok  " : "FAIL",           \
                     #test_function);                                         \
        failures += test_status != 0;                                         \
    } while (0)

#endif /* FOURIER_PHANTOM_TEST_H */
