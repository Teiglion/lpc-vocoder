#ifndef CODE_H
#define CODE_H

#include <stddef.h>

typedef struct
{
    int *status;
    double **coeff;
    double *gain;
    size_t *period;
}coeffs;

int coder(const double *chunk, size_t count, size_t n,double *result);
double rms(const double *samples, size_t count);
double correlation(const double *samples, size_t count, size_t lag);
size_t find_period(const double *samples, size_t count, size_t min_lag, size_t max_lag, double *quality);
int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result);
int solve_gauss(double *table, double *num, size_t n, double *result);

#endif