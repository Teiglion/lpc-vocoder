#include "decode.h"
#include "codec.h"
#include "lpc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <sndfile.h>

#define SUBFRAMES 4
#define PULSE_FRACTION 0.08
#define NOISE_FRACTION 0.8
#define NOISE_HP_A 0.6

static int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result)
{
    if(!c || !c->gain || !c->period || !result || chunk_size < 3 || length < 3) return 1;
    const double pi = acos(-1.0);
    for(size_t i=0; i < length; i++) result[i] = 0.0;
    size_t offset = 0;
    size_t frame_index = 0;
    size_t phase = 0;
    double lp = 0.0;
    const double hp_norm = 1.0 / sqrt(1.0 - 2.0*(1.0-NOISE_HP_A) + (1.0-NOISE_HP_A)/(1.0+NOISE_HP_A));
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

            if(period != 0 && prev_period != 0)
                p = (double)prev_period + ((double)period - (double)prev_period) * ((double)(i + 1) / (double)count);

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
                lp += (1.0 - NOISE_HP_A) * (centered - lp);
                double filtered = (centered - lp) * hp_norm;
                result[n] += sqrt(3.0) * filtered * g * sqrt(NOISE_FRACTION);
                if(phase == 0)
                {
                    for(size_t k=0; k < width && n + k < length; k++)
                        result[n + k] += g * norm * sin(pi * ((double)k + 0.5) / (double)width) * sqrt(1-NOISE_FRACTION);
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

static int decoder(const coeffs *c, size_t chunk_size, size_t length, size_t n, double *result)
{
    if(!c || !c->coeff || !result || chunk_size < 3 || length < 3) return 1;

    if(length > SIZE_MAX / sizeof(double)) return 1;
    double *excitation = malloc(length * sizeof *excitation);
    if(!excitation) return 1;

    if(generate_excitation(c, chunk_size, length, excitation))
    {
        free(excitation);
        return 1;
    }

    size_t offset = 0;
    size_t frame_index = 0;

    while(offset < length)
    {
        size_t count = length - offset;
        if(count > chunk_size) count = chunk_size;
        for(size_t s=0; s < SUBFRAMES; s++)
        {
            if(!c->coeff[frame_index * SUBFRAMES + s])
            {
                free(excitation);
                return 1;
            }
        }

        for(size_t i=0; i < count; i++)
        {
            size_t pos = offset + i;
            double value = excitation[pos];
            size_t sub = i * SUBFRAMES / count;
            const double *a = c->coeff[frame_index * SUBFRAMES + sub];
            for(size_t j=0; j < n && j < pos; j++) value += a[j] * result[pos - j - 1];
            result[pos] = value;
        }

        offset += count;
        frame_index++;
    }

    free(excitation);
    return 0;
}

static unsigned get_bits(bitio *b, unsigned nbits)
{
    unsigned value = 0;
    for(unsigned i=0; i < nbits; i++)
    {
        size_t byte = b->bitpos >> 3;
        unsigned shift = 7u - (unsigned)(b->bitpos & 7u);
        value = (value << 1) | (((unsigned)b->buf[byte] >> shift) & 1u);
        b->bitpos++;
    }
    return value;
}

static void poly_mul_quadratic(long double *p, size_t deg, long double c)
{
    for(size_t j=deg + 2; ; j--)
    {
        long double value = (j <= deg) ? p[j] : 0.0L;
        if(j >= 1) value -= 2.0L * c * ((j - 1 <= deg) ? p[j - 1] : 0.0L);
        if(j >= 2) value += p[j - 2];
        p[j] = value;
        if(j == 0) break;
    }
}

static int lpc_from_roots(const double *ru, const double *rv, size_t n, double *coeff)
{
    size_t half = n / 2;
    long double *U = calloc(n + 2, sizeof *U);
    long double *V = calloc(n + 2, sizeof *V);
    if(!U || !V)
    {
        free(U);
        free(V);
        return 1;
    }
    U[0] = 1.0L;
    V[0] = 1.0L;
    for(size_t i=0; i < half; i++)
    {
        poly_mul_quadratic(U, 2 * i, cosl((long double)ru[i]));
        poly_mul_quadratic(V, 2 * i, cosl((long double)rv[i]));
    }
    for(size_t j=1; j <= n; j++)
    {
        long double p = U[j] + U[j - 1];
        long double q = V[j] - V[j - 1];
        coeff[j - 1] = (double)(-(0.5L * (p + q)));
    }
    free(U);
    free(V);
    return 0;
}

static int angles_to_coeff(const double *mixed, double *coeff)
{
    size_t half = CODEC_ORDER / 2;
    double ru[half], rv[half];
    for(size_t i=0; i < half; i++)
    {
        ru[i] = (double)mixed[2 * i];
        rv[i] = (double)mixed[2 * i + 1];
    }
    return lpc_from_roots(ru, rv, CODEC_ORDER, coeff);
}

static double dequantize_gain(unsigned idx)
{
    unsigned levels = (1u << GAIN_BITS) - 1u;
    if(idx == 0) return 0.0;
    return exp2(GAIN_LOG2_MIN + (double)(idx - 1u) / (double)(levels - 1u) * (-GAIN_LOG2_MIN));
}

static void free_coeffs(coeffs *c, size_t frames)
{
    if(c->coeff) for(size_t f=0; f < frames; f++) free(c->coeff[f]);
    free(c->coeff);
    free(c->gain);
    free(c->period);
}

int decode_stream(const char *path, double **result, size_t *length_out, uint32_t *samplerate_out)
{
    if(!path || !result || !length_out || !samplerate_out) return 1;

    FILE *fp = fopen(path, "rb");
    if(!fp) return 1;
    unsigned char header[STREAM_HEADER_BYTES];
    if(fread(header, 1, sizeof header, fp) != sizeof header)
    {
        fclose(fp);
        return 1;
    }
    uint32_t samplerate = 0, length32 = 0;
    for(int i=0; i < 4; i++)
    {
        samplerate |= (uint32_t)header[i] << (8 * i);
        length32 |= (uint32_t)header[4 + i] << (8 * i);
    }

    size_t n = CODEC_ORDER;
    size_t length = length32;
    size_t chunk_size = samplerate / CODEC_FRAMES_PER_SEC;
    if(length == 0 || chunk_size <= n)
    {
        fclose(fp);
        return 1;
    }
    size_t frames = (length + chunk_size - 1) / chunk_size;
    size_t min_lag = (size_t)ceil((double)samplerate / 400.0);
    size_t payload = (frames * (n * LSP_BITS + GAIN_BITS + PERIOD_BITS) + 7) / 8;

    unsigned char *buf = malloc(payload);
    if(!buf || fread(buf, 1, payload, fp) != payload)
    {
        free(buf);
        fclose(fp);
        return 1;
    }
    fclose(fp);

    coeffs c = {0};
    c.coeff = calloc(frames * SUBFRAMES, sizeof *c.coeff);
    c.gain = calloc(frames, sizeof *c.gain);
    c.period = calloc(frames, sizeof *c.period);
    double *restored = malloc(length * sizeof *restored);
    double *s_prev = calloc(n, sizeof *s_prev);
    double *cur = malloc(n * sizeof *cur);
    double *mixed = malloc(n * sizeof(double));
    int status = 1;
    if(!c.coeff || !c.gain || !c.period || !restored || !s_prev || !cur || !mixed) goto done;

    bitio r = {buf, 0};

    const double pi = acos(-1.0);
    const double levels = (double)((1u << LSP_BITS) - 1u);

    for(size_t f=0; f < frames; f++)
    {
        unsigned short idx[CODEC_ORDER];
        for(size_t j=0; j < n; j++) idx[j] = (unsigned short)get_bits(&r, LSP_BITS);

        for(size_t j=0; j < n; j++) cur[j] = (double)idx[j] * pi / levels;
        if(!f) for(size_t j=0; j < n; j++) s_prev[j] = cur[j];
        for(size_t k=0; k < SUBFRAMES; k++)
        {
            c.coeff[f*SUBFRAMES + k] = malloc(n * sizeof(double));
            if(!c.coeff[f*SUBFRAMES + k]) goto done;

            for(size_t i=0; i < n; i++) mixed[i] = s_prev[i] + (cur[i] - s_prev[i]) * ((double)(k+1) / (double)SUBFRAMES);

            if(angles_to_coeff(mixed, c.coeff[f*SUBFRAMES + k])) goto done;
        }

        for(size_t i=0; i < n; i++) s_prev[i] = cur[i];
        c.gain[f] = dequantize_gain(get_bits(&r, GAIN_BITS));
        unsigned p = get_bits(&r, PERIOD_BITS);
        c.period[f] = p ? (size_t)p + min_lag - 1 : 0;
    }

    srand(1);
    if(decoder(&c, chunk_size, length, n, restored)) goto done;

    *result = restored;
    *length_out = length;
    *samplerate_out = samplerate;
    restored = NULL;
    status = 0;

    done:
        free(cur);
        free(mixed);
        free(s_prev);
        free(restored);
        free(buf);
        free_coeffs(&c, frames * SUBFRAMES);
    return status;
}

int write_wav(const char *path, double *data, size_t length, uint32_t samplerate)
{
    double peak = 0.0;
    for(size_t i=0; i < length; i++)
    {
        if(!isfinite(data[i])) return 1;
        if(fabs(data[i]) > peak) peak = fabs(data[i]);
    }
    if(peak > 1.0)
    {
        double scale = 0.99 / peak;
        for(size_t i=0; i < length; i++) data[i] *= scale;
    }
    SF_INFO info = {0};
    info.samplerate = (int)samplerate;
    info.channels = 1;
    info.format = SF_FORMAT_WAV | SF_FORMAT_PCM_16;
    SNDFILE *o = sf_open(path, SFM_WRITE, &info);
    if(!o) return 1;
    sf_count_t written = sf_write_double(o, data, (sf_count_t)length);
    sf_close(o);
    return written == (sf_count_t)length ? 0 : 1;
}