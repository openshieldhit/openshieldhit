#include <math.h>
#include <stdio.h>

#include "common/osh_coord.h"
#include "test_assert.h"

/* Largest |(a*b)_ij - I_ij| over the 4x4 product a*b. */
static double max_dev_from_identity(double const a[16], double const b[16]) {
    double dev;
    double sum;
    int i;
    int j;
    int k;

    dev = 0.0;
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            sum = 0.0;
            for (k = 0; k < 4; k++) {
                sum += a[(i * 4) + k] * b[(k * 4) + j];
            }
            if (i == j) {
                sum -= 1.0;
            }
            dev = fmax(dev, fabs(sum));
        }
    }
    return dev;
}

/* A general, well-conditioned matrix inverts, and m * im = I. */
static void test_invert_general(void) {
    double const m[16] = {2.0, 1.0, 0.0, 3.0, -1.0, 4.0, 2.0, 0.5, 0.0, 1.5, 3.0, -2.0, 0.0, 0.0, 0.0, 1.0};
    double im[16];

    ASSERT_TRUE(osh_invert_matrix(m, im) == 1);
    ASSERT_TRUE(max_dev_from_identity(m, im) < 1e-12);
    ASSERT_TRUE(max_dev_from_identity(im, m) < 1e-12);
}

/* No scale threshold: the same matrix scaled by 1e-8 (det scales by 1e-32)
 * still inverts. */
static void test_invert_scaled(void) {
    double const m[16] = {2.0, 1.0, 0.0, 3.0, -1.0, 4.0, 2.0, 0.5, 0.0, 1.5, 3.0, -2.0, 0.0, 0.0, 0.0, 1.0};
    double ms[16];
    double im[16];
    int i;

    for (i = 0; i < 16; i++) {
        ms[i] = 1e-8 * m[i];
    }
    ASSERT_TRUE(osh_invert_matrix(ms, im) == 1);
    ASSERT_TRUE(max_dev_from_identity(ms, im) < 1e-12);
}

/* An exactly singular matrix (two equal rows, or all zero) has det == 0 and
 * is rejected. */
static void test_invert_singular(void) {
    double const m[16] = {1.0, 2.0, 3.0, 4.0, 1.0, 2.0, 3.0, 4.0, 0.0, 1.0, 0.0, 2.0, 0.0, 0.0, 0.0, 1.0};
    double const z[16] = {0.0};
    double im[16];

    ASSERT_TRUE(osh_invert_matrix(m, im) == 0);
    ASSERT_TRUE(osh_invert_matrix(z, im) == 0);
}

int main(void) {
    test_invert_general();
    test_invert_scaled();
    test_invert_singular();
    printf("test_osh_coord: all tests passed\n");
    return 0;
}
