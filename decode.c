#include "decode.h"
#include "codec.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <sndfile.h>

int decoder(const coeffs *c, size_t chunk_size, size_t length, size_t n, double *result)
{
    if(!c || !c->coeff || !result || chunk_size < 3 || length < 3)return 1;

    if (length > SIZE_MAX / sizeof(double)) return 1;
    double *excitation = malloc(length * sizeof *excitation);
    if (!excitation)return 1;

    int gen_result = generate_excitation(c, chunk_size, length, excitation);
    if(gen_result) 
    {
        free(excitation);
        return 1;
    }
    
    size_t offset=0;
    size_t frame_index = 0;

    while (offset < length)
    {
        size_t count = length - offset;
        if (count > chunk_size)count = chunk_size;
        if (!c->coeff[frame_index])
        {
            free(excitation);
            return 1;
        } 

        for (size_t i = 0; i < count; i++)
        {
            size_t pos = offset + i;
            double value = excitation[pos];

            for (size_t j = 0; j < n && j < pos; j++)
            {
                value += c->coeff[frame_index][j] * result[pos - j - 1];
            }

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
    for(size_t j = deg + 2; ; j--)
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


static int lsp_to_coeff(const unsigned short *idx, double *coeff)
{
    const double pi = acos(-1.0);
    const double levels = (double)((1u << LSP_BITS) - 1u);
    size_t half = CODEC_ORDER / 2;
    double ru[half], rv[half];
    for(size_t i=0; i < half; i++)
    {
        ru[i] = (double)idx[2 * i] * pi / levels;
        rv[i] = (double)idx[2 * i + 1] * pi / levels;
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
    free(c->status);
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
    c.coeff = calloc(frames, sizeof *c.coeff);
    c.status = calloc(frames, sizeof *c.status);
    c.gain = calloc(frames, sizeof *c.gain);
    c.period = calloc(frames, sizeof *c.period);
    double *restored = malloc(length * sizeof *restored);
    int status = 1;
    if(!c.coeff || !c.status || !c.gain || !c.period || !restored) goto done;

    bitio r = {buf, 0};
    for(size_t f=0; f < frames; f++)
    {
        unsigned short idx[CODEC_ORDER];
        c.coeff[f] = malloc(n * sizeof(double));
        if(!c.coeff[f]) goto done;
        for(size_t j=0; j < n; j++) idx[j] = (unsigned short)get_bits(&r, LSP_BITS);
        if(lsp_to_coeff(idx, c.coeff[f])) goto done;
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
        free(restored);
        free(buf);
        free_coeffs(&c, frames);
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