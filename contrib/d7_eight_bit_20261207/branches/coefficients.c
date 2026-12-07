/* Assemble the reciprocal determinant by adding its rows to column subsets.
   The four base variables are the two fields and the two real swaps.
   Working long-double coefficients are search seeds, not certificates. */
#include <stdint.h>
#include <stdlib.h>

int coefficient_table(int n, int terms, const double *transfer,
                      const double *controls, const int32_t *increments,
                      const int32_t *degrees, double *output)
{
    const size_t width = (2 * n + 1) * (size_t)terms;
    const int subsets = 1 << n;
    long double *tab = calloc(subsets * width, sizeof(*tab));
    if (!tab)
        return 1;
    /* The first monomial has degree zero. */
    tab[n * terms] = 1;
    for (int mask = 0; mask < subsets - 1; ++mask) {
        const int row = __builtin_popcount((unsigned)mask);
        for (int j = 0; j < n; ++j) {
            if (mask & (1 << j))
                continue;
            const int sign = __builtin_popcount((unsigned)mask >> (j+1)) % 2 ? -1 : 1;
            const long double up = sign * transfer[row*n + j];
            const long double down = sign * transfer[j*n + row];
            long double weights[4];
            for (int c = 0; c < 4; ++c)
                weights[c] = sign * controls[(c*n + row)*n + j];
            for (int q = -row; q <= row; ++q) {
                const long double *src = tab + mask*width + (n+q)*terms;
                long double *dst = tab + (mask | (1 << j))*width + (n+q)*terms;
                for (int i = 0; i < terms; ++i) {
                    if (degrees[i] > row - abs(q))
                        break;
                    const long double v = src[i];
                    if (!v)
                        continue;
                    dst[i+terms] += v*up;
                    dst[i-terms] += v*down;
                    for (int c = 0; c < 4; ++c)
                        if (weights[c])
                            dst[increments[4*i+c]] += v*weights[c];
                }
            }
        }
    }
    for (int q = 0; q <= n; ++q)
        for (int i = 0; i < terms; ++i)
            output[q*terms+i] = (double)tab[(subsets-1)*width + (n+q)*terms+i];
    free(tab);
    return 0;
}
