/* SPDX-License-Identifier: MIT */
#include <stdlib.h>

#include "conv.h"
#include "test.h"

int test_conv(void)
{
    double left[5] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double right[4] = {0.5, -1.0, 2.0, 0.25};
    double fast[8];
    double direct[8];
    size_t index;
    TEST_ASSERT(convolution_fft(left, 5, right, 4, fast) == 0);
    TEST_ASSERT(convolution_direct(left, 5, right, 4, direct) == 0);
    for (index = 0; index < 8; ++index) {
        TEST_ASSERT_NEAR(fast[index], direct[index], 1e-9);
    }
    TEST_ASSERT(convolution_fft(NULL, 5, right, 4, fast) != 0);
    TEST_ASSERT(convolution_direct(left, 0, right, 4, direct) != 0);
    return 0;
}
