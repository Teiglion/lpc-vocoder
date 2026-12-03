#include "lpc.h"
#include <math.h>
#include <stdlib.h>

double rms(const double *samples, size_t count)
{
    if(!samples || count == 0) return 0.0;
    double energy = 0.0;
    for(size_t i=0; i < count; i++) energy += samples[i] * samples[i];
    return sqrt(energy / (double)count);
}

int solve_gauss(double *table, double *num, size_t n, double *result)
{
    if(!table || !num || !result || n == 0) return 1;

    for(size_t i=0; i+1 < n; i++)
    {
        size_t pivot = i;
        for(size_t j=i+1; j < n; j++)
        {
            if(fabs(table[j*n + i]) > fabs(table[pivot*n + i])) pivot = j;
        }
        if(table[pivot*n + i] == 0.0) return 1;

        if(pivot != i)
        {
            for(size_t k=0; k < n; k++)
            {
                double temp = table[i*n + k];
                table[i*n + k] = table[pivot*n + k];
                table[pivot*n + k] = temp;
            }
            double temp = num[i];
            num[i] = num[pivot];
            num[pivot] = temp;
        }

        for(size_t j=i+1; j < n; j++)
        {
            double m = table[j*n + i] / table[i*n + i];
            table[j*n + i] = 0.0;
            for(size_t k=i+1; k < n; k++) table[j*n + k] -= m * table[i*n + k];
            num[j] -= m * num[i];
        }
    }

    for(size_t i=n; i > 0; )
    {
        --i;
        if(table[i*n + i] == 0.0) return 1;
        double value = num[i];
        for(size_t j=i+1; j < n; j++) value -= table[i*n + j] * result[j];
        result[i] = value / table[i*n + i];
    }
    return 0;
}

int coder(const double *chunk, size_t count, size_t n, double *result)
{
    if(!chunk || count <= n || n == 0 || !result) return 1;
    double *num = calloc(n, sizeof(double));
    if(!num) return 1;
    double *table = calloc(n*n, sizeof(double));
    if(!table)
    {
        free(num);
        return 1;
    }

    for(size_t i=n; i < count; i++)
    {
        for(size_t j=0; j < n; j++)
        {
            num[j] += chunk[i-j-1] * chunk[i];
            for(size_t k=0; k < n; k++) table[j*n + k] += chunk[i-j-1] * chunk[i-k-1];
        }
    }

    int status = solve_gauss(table, num, n, result);
    free(num);
    free(table);
    return status;
}

int lpc_uv_half(const double *coeff, size_t n, double *u, double *v)
{
    if(!coeff || !u || !v || n == 0 || n % 2) return 1;

    size_t half = n / 2;
    u[0] = 1.0;
    v[0] = 1.0;
    for(size_t i=1; i <= half; i++)
    {
        double left = -coeff[i - 1];
        double right = -coeff[n - i];
        u[i] = left + right - u[i - 1];
        v[i] = left - right + v[i - 1];
    }
    return 0;
}

int lpc_uv_value(const double *uv, size_t half, double omega, double *result)
{
    if(!uv || !result || half == 0 || !isfinite(omega)) return 1;

    double value = uv[half];
    double prev = 1.0, c = cos(omega), now = c;
    for(size_t i=1; i <= half; i++)
    {
        value += 2.0 * uv[half - i] * now;
        double temp = 2 * c * now - prev;
        prev = now;
        now = temp;
    }
    if(!isfinite(value)) return 1;

    *result = value;
    return 0;
}

int lpc_find_roots(const double *uv, size_t half, size_t grid, double *roots, size_t *found_out)
{
    if(found_out) *found_out = 0;
    if(!uv || !roots || half == 0 || grid < 2) return 1;

    const double pi = acos(-1.0);
    double step = pi / (double)grid;
    size_t found = 0;
    double left = 0.0;
    double f_left;
    if(lpc_uv_value(uv, half, left, &f_left)) return 1;

    for(size_t i=1; i <= grid; i++)
    {
        double right = step * (double)i;
        double f_right;
        if(lpc_uv_value(uv, half, right, &f_right)) return 1;

        if(f_left * f_right < 0.0)
        {
            if(found < half)
            {
                double lo = left;
                double hi = right;
                double f_lo = f_left;
                for(int it=0; it < 50; it++)
                {
                    double mid = 0.5 * (lo + hi);
                    double f_mid;
                    if(lpc_uv_value(uv, half, mid, &f_mid)) return 1;
                    if(f_lo * f_mid <= 0.0) hi = mid;
                    else
                    {
                        lo = mid;
                        f_lo = f_mid;
                    }
                }
                roots[found] = 0.5 * (lo + hi);
            }
            found++;
        }
        left = right;
        f_left = f_right;
    }

    if(found_out) *found_out = found;
    return found == half ? 0 : 1;
}