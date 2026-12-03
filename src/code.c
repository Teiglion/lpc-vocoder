#include "code.h"
#include "codec.h"
#include "lpc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define VOICING_THRESHOLD 0.55

static double correlation(const double *samples, size_t count, size_t lag)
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

    return cross / sqrt(energy1 * energy2);
}

static size_t find_period(const double *samples, size_t count, size_t min_lag, size_t max_lag, double *quality)
{
    if(!quality) return 0;
    *quality = 0.0;
    if(!samples || count == 0 || min_lag > max_lag) return 0;

    if(min_lag == 0) min_lag = 1;
    if(max_lag > count - 1) max_lag = count - 1;
    if(min_lag > max_lag) return 0;
    double *cache = malloc((max_lag - min_lag + 2) * sizeof(double));
    if(!cache) return 0;

    size_t best_lag = 0;
    double best_quality = 0.0;

    cache[0] = correlation(samples, count, min_lag - 1);
    for(size_t i=min_lag; i <= max_lag; i++)
    {
        cache[i-min_lag+1] = correlation(samples, count, i);
        if(cache[i-min_lag+1] > best_quality)
        {
            best_quality = cache[i-min_lag+1];
            best_lag = i;
        }
    }

    if(best_lag == 0)
    {
        free(cache);
        return 0;
    }

    *quality = best_quality;

    double peak_ratio = 0.95;
    double threshold = peak_ratio * best_quality;

    for(size_t i=min_lag; i < best_lag; i++)
    {
        double left = cache[i-min_lag];
        double center = cache[i-min_lag+1];
        double right = cache[i-min_lag+2];

        if(center > left && center >= right && center >= threshold)
        {
            *quality = center;
            free(cache);
            return i;
        }
    }
    free(cache);
    return best_lag;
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
    for(size_t m=n; m > 0; m--)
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
    for(size_t k=m-1; k > 0; k--) if(q[k-1] >= q[k]) q[k-1] = q[k] - 1;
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
    for(unsigned i=nbits; i > 0; i--)
    {
        size_t byte = b->bitpos >> 3;
        unsigned shift = 7u - (unsigned)(b->bitpos & 7u);
        if((value >> (i - 1)) & 1u) b->buf[byte] |= (unsigned char)(1u << shift);
        b->bitpos++;
    }
}

static int write_stream(const char *path, uint32_t samplerate, uint32_t length, size_t frames,
                        const unsigned short *lsp, const unsigned char *gain, const unsigned short *period)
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

    int prev_voiced = 0;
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
            double thr = prev_voiced ? 0.40 : VOICING_THRESHOLD;
            if(quality >= thr && temp != 0) best = temp;
        }
        period[frame] = best ? (unsigned short)(best - min_lag + 1) : 0;
        prev_voiced = period[frame] != 0;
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