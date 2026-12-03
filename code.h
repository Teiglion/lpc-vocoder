#ifndef CODE_H
#define CODE_H

#include <stddef.h>
#include <stdint.h>

typedef struct
{
    int *status;
    double **coeff;
    double *gain;
    size_t *period;
    double *angles;
}coeffs;

int coder(const double *chunk, size_t count, size_t n,double *result);
double rms(const double *samples, size_t count);
double correlation(const double *samples, size_t count, size_t lag);
size_t find_period(const double *samples, size_t count, size_t min_lag, size_t max_lag, double *quality);
int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result);
int solve_gauss(double *table, double *num, size_t n, double *result);
int lpc_uv_half(const double *coeff, size_t n, double *u, double *v);
int lpc_uv_value(const double *uv, size_t half, double omega, double *result);
int lpc_find_roots(const double *uv, size_t half, size_t grid, double *roots, size_t *found_out);
int encode_stream(const double *samples, size_t length, uint32_t samplerate, const char *path);

#endif