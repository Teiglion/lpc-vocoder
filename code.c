#include "code.h"
#include "codec.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define VOICING_THRESHOLD 0.35
#define PULSE_FRACTION 0.08
#define NOISE_FRACTION 0.8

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
    if (min_lag > max_lag) return 0;
    double *cache = malloc((max_lag - min_lag + 2)*sizeof(double));
    if(!cache) return 0;

    size_t best_lag = 0;
    double best_quality = 0.0;

    cache[0] = correlation(samples, count, min_lag - 1);
    for(size_t i = min_lag; i <= max_lag; i++)
    {
        cache[i-min_lag+1] = correlation(samples, count, i);
        if(cache[i-min_lag+1] > best_quality)
        {
            best_quality = cache[i-min_lag+1]; 
            best_lag = i;
        } 
    }
    
    if (best_lag == 0)
    {
        free(cache);
        return 0;
    }

    *quality = best_quality;

    double peak_ratio = 0.95;
    double threshold = peak_ratio * best_quality;

    for (size_t i = min_lag; i < best_lag; i++)
    {
        double left = cache[i-min_lag];
        double center = cache[i-min_lag+1];
        double right = cache[i-min_lag+2];

        if (center > left && center >= right && center >= threshold)
        {
            *quality = center;
            free(cache);
            return i;
        }
    }
    free(cache);
    return best_lag;
}

int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result)
{
    if(!c || !c->gain || !c->period || !result || chunk_size < 3 || length < 3) return 1;
    const double pi = acos(-1.0);
    for(size_t i=0; i < length; i++) result[i] = 0.0;
    size_t offset = 0;
    size_t frame_index = 0;
    size_t phase = 0;
    double prev_centered = 0.0;
    double prev_gain = c->gain[0];
    size_t prev_period = c->period[frame_index];
    while(offset < length)
    {
        size_t count = length - offset;
        if(count > chunk_size) count = chunk_size;
        double gain = c->gain[frame_index];
        size_t period = c->period[frame_index];
        size_t width = (size_t)(PULSE_FRACTION * (double)period);
        if(width < 1) width = 1;
        double energy = 0.0;
        for(size_t k=0; k < width; k++)
        {
            double s = sin(pi * ((double)k + 0.5) / (double)width);
            energy += s * s;
        }
        double norm = sqrt((double)period / energy);

        for(size_t i=0; i < count; i++)
        {
            size_t n = offset + i;
            double p = period;

            if(period !=0 && prev_period !=0)p = (double)prev_period + ((double)period - (double)prev_period) * ((double)(i + 1) / (double)count);

            double g = prev_gain + (gain - prev_gain) * ((double)(i + 1) / (double)count);
            if(period == 0)
            {
                phase = 0;
                double uniform = (double)rand() / (double)RAND_MAX;
                double centered = 2.0 * uniform - 1.0;
                result[n] += sqrt(3.0) * centered * g;
            }
            else
            {
                if((double)phase >= p) phase = 0;
                double uniform = (double)rand() / (double)RAND_MAX;
                double centered = 2.0 * uniform - 1.0;
                double filtered = (centered-prev_centered)/sqrt(2.0);
                prev_centered = centered;
                result[n] += sqrt(3.0) * filtered * g * sqrt(NOISE_FRACTION);
                if(phase == 0)
                {
                    for(size_t k=0; k < width && n + k < length; k++) result[n + k] += g * norm * sin(pi * ((double)k + 0.5) / (double)width) * sqrt(1-NOISE_FRACTION);
                }

                phase++;
            }
        }
        offset += count;
        prev_gain = gain;
        prev_period = period;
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

int lpc_uv_half(const double *coeff, size_t n, double *u, double *v)
{
    if(!coeff || !u || !v || n == 0 || n % 2)return 1;

    size_t half = n / 2;

    u[0] = 1.0;
    v[0] = 1.0;

    for(size_t i = 1; i <= half; i++)
    {
        double left  = -coeff[i - 1];
        double right = -coeff[n - i];

        u[i] = left + right - u[i - 1];
        v[i] = left - right + v[i - 1];
    }
    return 0;
}


int lpc_uv_value(const double *uv, size_t half, double omega, double *result)
{
    if(!uv || !result || half == 0 || !isfinite(omega))return 1;

    double value = uv[half];
    double prev=1.0,c = cos(omega),now = c;
    for(size_t i = 1; i <= half; i++)
    {
        value += 2.0 * uv[half - i] * now;
        double temp = 2 * c * now - prev;
        prev = now;
        now = temp;
    }

    if(!isfinite(value))return 1;

    *result = value;
    return 0;
}

int lpc_find_roots(const double *uv, size_t half, size_t grid, double *roots, size_t *found_out)
{
    if(found_out)*found_out = 0;
    if(!uv || !roots || half == 0 || grid < 2)return 1;

    const double pi = acos(-1.0);
    double step = pi / (double)grid;

    size_t found = 0;
    double left = 0.0;
    double f_left;

    if(lpc_uv_value(uv, half, left, &f_left))return 1;

    for(size_t i = 1; i <= grid; i++)
    {
        double right = step * (double)i;
        double f_right;

        if(lpc_uv_value(uv, half, right, &f_right))return 1;

        if(f_left * f_right < 0.0)
        {
            if(found < half)
            {
                double lo = left;
                double hi = right;
                double f_lo = f_left;

                for(int it = 0; it < 50; it++)
                {
                    double mid = 0.5 * (lo + hi);
                    double f_mid;

                    if(lpc_uv_value(uv, half, mid, &f_mid))return 1;

                    if(f_lo * f_mid <= 0.0)hi = mid;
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

    if(found_out)*found_out = found;
    return found == half ? 0 : 1;
}

static int lpc_stable(const double *coeff, size_t n)
{
    long double *a = malloc(n * sizeof *a);
    long double *next = malloc(n * sizeof *next);
    if(!a || !next)
    {
        free(a);
        free(next);
        return -1;
    }
    for(size_t i=0; i < n; i++) a[i] = (long double)coeff[i];
    int status = 1;
    for(size_t m = n; m > 0; m--)
    {
        long double k = a[m - 1];
        if(!isfinite(k) || fabsl(k) >= 1.0L)
        {
            status = 0;
            break;
        }
        if(m == 1) break;
        long double denominator = 1.0L - k * k;
        for(size_t j=0; j < m - 1; j++) next[j] = (a[j] + k * a[m - j - 2]) / denominator;
        long double *temp = a;
        a = next;
        next = temp;
    }
    free(a);
    free(next);
    return status;
}


static void stabilize_lpc(double *coeff, size_t n)
{
    for(int pass=0; pass < 20; pass++)
    {
        if(lpc_stable(coeff, n) == 1) return;
        double factor = 0.995;
        for(size_t j=0; j < n; j++)
        {
            coeff[j] *= factor;
            factor *= 0.995;
        }
    }
    if(lpc_stable(coeff, n) == 1) return;
    for(size_t j=0; j < n; j++) coeff[j] = 0.0;
}


static int quantize_lsp(const double *ru, const double *rv, size_t half, unsigned short *idx)
{
    const double pi = acos(-1.0);
    size_t m = 2 * half;
    long levels = (1L << LSP_BITS) - 1;
    if(levels < (long)m + 1) return 1;
    long q[m];
    for(size_t i=0; i < half; i++)
    {
        q[2*i] = (long)floor(ru[i] / pi * (double)levels + 0.5);
        q[2*i+1] = (long)floor(rv[i] / pi * (double)levels + 0.5);
    }
    for(size_t k=0; k < m; k++)
    {
        if(q[k] < 1) q[k] = 1;
        if(q[k] > levels - 1) q[k] = levels - 1;
    }
    for(size_t k=1; k < m; k++) if(q[k] <= q[k-1]) q[k] = q[k-1] + 1;
    if(q[m-1] > levels - 1) q[m-1] = levels - 1;
    for(size_t k = m - 1; k > 0; k--) if(q[k-1] >= q[k]) q[k-1] = q[k] - 1;
    for(size_t k=0; k < m; k++) idx[k] = (unsigned short)q[k];
    return 0;
}


static unsigned quantize_gain(double g)
{
    unsigned levels = (1u << GAIN_BITS) - 1u;
    if(!(g > 0.0)) return 0;
    double pos = (log2(g) - GAIN_LOG2_MIN) / (-GAIN_LOG2_MIN) * (double)(levels - 1u);
    long idx = 1 + (long)floor(pos + 0.5);
    if(idx < 1) idx = 1;
    if(idx > (long)levels) idx = (long)levels;
    return (unsigned)idx;
}


static void put_bits(bitio *b, unsigned value, unsigned nbits)
{
    for(unsigned i = nbits; i > 0; i--)
    {
        size_t byte = b->bitpos >> 3;
        unsigned shift = 7u - (unsigned)(b->bitpos & 7u);
        if((value >> (i - 1)) & 1u) b->buf[byte] |= (unsigned char)(1u << shift);
        b->bitpos++;
    }
}


static int write_stream(const char *path, uint32_t samplerate, uint32_t length, size_t frames, const unsigned short *lsp, const unsigned char *gain, const unsigned short *period)
{
    size_t n = CODEC_ORDER;
    size_t payload = (frames * (n * LSP_BITS + GAIN_BITS + PERIOD_BITS) + 7) / 8;
    unsigned char *buf = calloc(payload, 1);
    if(!buf) return 1;
    bitio w = {buf, 0};
    for(size_t f=0; f < frames; f++)
    {
        if(period[f] >= (1u << PERIOD_BITS))
        {
            free(buf);
            return 1;
        }
        for(size_t j=0; j < n; j++) put_bits(&w, lsp[f * n + j], LSP_BITS);
        put_bits(&w, gain[f], GAIN_BITS);
        put_bits(&w, period[f], PERIOD_BITS);
    }
    unsigned char header[STREAM_HEADER_BYTES];
    for(int i=0; i < 4; i++)
    {
        header[i] = (unsigned char)((samplerate >> (8 * i)) & 0xFFu);
        header[4 + i] = (unsigned char)((length >> (8 * i)) & 0xFFu);
    }
    FILE *fp = fopen(path, "wb");
    if(!fp)
    {
        free(buf);
        return 1;
    }
    int ok = fwrite(header, 1, sizeof header, fp) == sizeof header && fwrite(buf, 1, payload, fp) == payload;
    if(fclose(fp) != 0) ok = 0;
    free(buf);
    return ok ? 0 : 1;
}


int encode_stream(const double *samples, size_t length, uint32_t samplerate, const char *path)
{
    size_t n = CODEC_ORDER;
    size_t half = n / 2;
    size_t chunk_size = samplerate / CODEC_FRAMES_PER_SEC;
    if(!samples || !path || length == 0 || chunk_size <= n) return 1;

    size_t frames = (length + chunk_size - 1) / chunk_size;
    size_t min_lag = (size_t)ceil((double)samplerate / 400.0);
    size_t max_lag = (size_t)floor((double)samplerate / 50.0);
    if(max_lag > chunk_size / 2) max_lag = chunk_size / 2;

    unsigned short *lsp = calloc(frames * n, sizeof *lsp);
    unsigned char *gain = calloc(frames, sizeof *gain);
    unsigned short *period = calloc(frames, sizeof *period);
    double *coeff = malloc(n * sizeof *coeff);
    double *residual = malloc(chunk_size * sizeof *residual);
    double *u = calloc(half + 1, sizeof *u);
    double *v = calloc(half + 1, sizeof *v);
    double *roots_u = malloc(half * sizeof *roots_u);
    double *roots_v = malloc(half * sizeof *roots_v);
    int status = 1;

    if(!lsp || !gain || !period || !coeff || !residual || !u || !v || !roots_u || !roots_v) goto done;

    size_t voiced = 0;
    for(size_t frame=0; frame < frames; frame++)
    {
        size_t offset = frame * chunk_size;
        size_t count = length - offset;
        if(count > chunk_size) count = chunk_size;
        const double *chunk = samples + offset;

        if(coder(chunk, count, n, coeff)) for(size_t j=0; j < n; j++) coeff[j] = 0.0;
        stabilize_lpc(coeff, n);

        for(size_t i=0; i < count; i++)
        {
            size_t pos = offset + i;
            double prediction = 0.0;
            for(size_t j=0; j < n && j < pos; j++) prediction += coeff[j] * samples[pos - j - 1];
            residual[i] = samples[pos] - prediction;
        }

        if(lpc_uv_half(coeff, n, u, v)) goto done;
        if(lpc_find_roots(u, half, 1000, roots_u, NULL) || lpc_find_roots(v, half, 1000, roots_v, NULL))
        {
            fprintf(stderr, "frame %zu: line spectral roots not found\n", frame);
            goto done;
        }
        if(quantize_lsp(roots_u, roots_v, half, &lsp[frame * n])) goto done;

        gain[frame] = (unsigned char)quantize_gain(rms(residual, count));

        double quality = 0.0;
        size_t best = 0;
        if(count / 2 >= max_lag)
        {
            size_t temp = find_period(chunk, count, min_lag, max_lag, &quality);
            if(quality >= VOICING_THRESHOLD && temp != 0) best = temp;
        }
        period[frame] = best ? (unsigned short)(best - min_lag + 1) : 0;
        if(period[frame]) voiced++;
    }
    status = write_stream(path, samplerate, (uint32_t)length, frames, lsp, gain, period);

    done:
        free(lsp);
        free(gain);
        free(period);
        free(coeff);
        free(residual);
        free(u);
        free(v);
        free(roots_u);
        free(roots_v);
    return status;
}