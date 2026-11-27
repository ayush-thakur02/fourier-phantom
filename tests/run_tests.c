/* SPDX-License-Identifier: MIT */
#include <stdio.h>

#include "test.h"

int test_fft(void);
int test_conv(void);
int test_signal(void);

int main(void)
{
    int failures = 0;
    RUN_TEST(test_fft);
    RUN_TEST(test_conv);
    RUN_TEST(test_signal);
    (void)printf("%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
