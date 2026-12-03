#ifndef LPC_H
#define LPC_H

#include <stddef.h>

typedef struct
{
    int *status;
    double **coeff;
    double *gain;
    size_t *period;
} coeffs;

double rms(const double *samples, size_t count);
int solve_gauss(double *table, double *num, size_t n, double *result);
int coder(const double *chunk, size_t count, size_t n, double *result);
int lpc_uv_half(const double *coeff, size_t n, double *u, double *v);
int lpc_uv_value(const double *uv, size_t half, double omega, double *result);
int lpc_find_roots(const double *uv, size_t half, size_t grid, double *roots, size_t *found_out);

#endif