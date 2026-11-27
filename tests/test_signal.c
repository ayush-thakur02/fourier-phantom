/* SPDX-License-Identifier: MIT */
#include <stdlib.h>

#include "signal.h"
#include "test.h"

int test_signal(void)
{
    double values[16];
    size_t index;
    size_t peak_index = 0;
    double peak = 0.0;

    TEST_ASSERT(signal_generate(values, 16, SIGNAL_IMPULSE, 10.0, 16.0, 1) == 0);
    TEST_ASSERT(values[0] == 1.0);
    TEST_ASSERT(values[1] == 0.0);
    TEST_ASSERT(signal_generate(values, 16, SIGNAL_SINUSOID, 2.0, 16.0, 1) == 0);
    TEST_ASSERT(signal_max_abs(values, 16, &peak_index, &peak) == 0);
    TEST_ASSERT(peak_index < 16);
    TEST_ASSERT(peak > 0.5 && peak <= 1.0);
    TEST_ASSERT(signal_generate(values, 16, SIGNAL_NOISE, 0.0, 16.0, 7) == 0);
    for (index = 0; index < 16; ++index) {
        TEST_ASSERT(values[index] >= -1.0 && values[index] <= 1.0);
    }
    TEST_ASSERT(signal_generate(values, 16, SIGNAL_CHIRP, 2.0, 16.0, 1) == 0);
    TEST_ASSERT(signal_generate(values, 0, SIGNAL_IMPULSE, 1.0, 1.0, 1) != 0);
    return 0;
}
