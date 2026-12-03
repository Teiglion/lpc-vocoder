#include "code.h"
#include <math.h>
#include <stdlib.h>

double rms(const double *samples, size_t count)
{
    if (!samples || count == 0) return 0.0;
    double energy = 0.0;
    for(size_t i=0; i < count; i++) energy += samples[i] * samples[i];
    return sqrt(energy/(double)count);
}

double correlation(const double *samples, size_t count, size_t lag)
{
    if(!samples || lag >= count) return 0.0;

    double cross = 0, energy1 = 0, energy2 = 0;
    for(size_t i=lag; i < count; i++)
    {
        cross += samples[i-lag] * samples[i];
        energy1 += samples[i] * samples[i];
        energy2 += samples[i-lag] * samples[i-lag];
    }
    if(energy1 == 0 || energy2 == 0) return 0.0;

    return cross/sqrt(energy1*energy2);
}

size_t find_period(const double *samples, size_t count, size_t min_lag, size_t max_lag, double *quality)
{
    if (!quality) return 0;
    *quality = 0.0;
    if(!samples || count == 0 || min_lag > max_lag) return 0;

    if (min_lag == 0) min_lag = 1;
    if(max_lag > count - 1)max_lag = count - 1;

    size_t best_lag = 0;
    double best_quality = 0.0;
    for(size_t i = min_lag; i <= max_lag; i++)
    {
        double temp = correlation(samples, count, i);
        if(temp > best_quality)
        {
            best_quality = temp; 
            best_lag = i;
        } 
    }
    if (best_lag == 0)return 0;

    *quality = best_quality;

    double peak_ratio = 0.95;
    double threshold = peak_ratio * best_quality;

    for (size_t i = min_lag; i < best_lag; i++)
    {
        double left = correlation(samples, count, i - 1);
        double center = correlation(samples, count, i);
        double right = correlation(samples, count, i + 1);

        if (center > left && center >= right && center >= threshold)
        {
            *quality = center;
            return i;
        }
    }

    return best_lag;
}

int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result)
{
    if(!c || !c->gain || !c->period || !result || chunk_size < 3 || length < 3) return 1;

    size_t offset=0;
    size_t frame_index = 0;
    size_t phase = 0;
    while (offset < length)
    {
        size_t count = length - offset;
        if (count > chunk_size)count = chunk_size;
        double gain = c->gain[frame_index];
        size_t period = c->period[frame_index];

        for (size_t i = 0; i < count; i++)
        {
            size_t n = offset + i;

            if(period == 0)
            {
                phase = 0;
                double uniform = (double)rand() / (double)RAND_MAX;
                double centered = 2.0 * uniform - 1.0;
                result[n] = sqrt(3.0) * centered * gain;
            }
            else
            {
                if (phase >= period)phase = 0;

                if(phase == 0) result[n] = gain * sqrt((double)period);
                else result[n] = 0.0;

                phase++;
            }
        }
        offset += count;
        frame_index++;
    }

    return 0;
}

int solve_gauss(double *table, double *num, size_t n, double *result)
{
    if(!table || !num || !result || n == 0)return 1;

    for(size_t i=0; i+1 < n; i++)
    {
        size_t pivot = i;
        for (size_t j = i + 1; j < n; j++)
        {
            if (fabs(table[j*n + i]) >
                fabs(table[pivot*n + i]))
            {
                pivot = j;
            }
        }
        if (table[pivot*n + i] == 0.0)return 1;

        if (pivot != i)
        {
            for (size_t k = 0; k < n; k++)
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
            for (size_t k = i + 1; k < n; k++)
            {
                table[j*n + k] -= m * table[i*n + k];
            }
            num[j] -= m * num[i];
        }
    }

    for (size_t i = n; i > 0; )
    {
        --i;

        if (table[i*n + i] == 0.0)return 1;

        double value = num[i];

        for (size_t j = i + 1; j < n; j++)
        {
            value -= table[i*n + j] * result[j];
        }

        result[i] = value / table[i*n + i];
    }

    return 0;
}

int coder(const double *chunk, size_t count, size_t n,double *result)
{
    if(!chunk || count <=n || n == 0 || !result)return 1;
    double *num = calloc(n, sizeof(double));
    if(!num)return 1;
    double *table = calloc(n*n,sizeof(double));
    if(!table)
    {
        free(num);
        return 1;
    }
    
    for(size_t i=n;i < count;i++)
    {
        for(size_t j=0; j < n; j++)
        {
            num[j] += chunk[i-j-1] * chunk[i];
            for(size_t k=0; k < n; k++)
            {
                table[j*n+k] += chunk[i-j-1] * chunk[i-k-1];
            }
        }
    }

    int status = solve_gauss(table, num, n, result);

    free(num);
    free(table);
    return status;
}