#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <sndfile.h>
#include "code.h"
#include "decode.h"

#define PREEMPH 0.9

static double *preemphasis_copy(const double *x, size_t len)
{
    double *y = malloc(len * sizeof *y);
    if(!y) return NULL;
    y[0] = x[0];
    for(size_t i=1; i < len; i++) y[i] = x[i] - PREEMPH * x[i - 1];
    return y;
}

static void deemphasis_inplace(double *y, size_t len)
{
    for(size_t i=1; i < len; i++) y[i] += PREEMPH * y[i - 1];
}

int main(int argc, char **argv)
{
    if(argc != 4)
    {
        fprintf(stderr, "usage: %s in.wav out.lpc out.wav\n", argv[0]);
        return 1;
    }

    SF_INFO info = {0};
    SNDFILE *snd = sf_open(argv[1], SFM_READ, &info);
    if(!snd)
    {
        fprintf(stderr, "Cannot open file: %s\n", sf_strerror(NULL));
        return 1;
    }
    if(info.channels != 1 || info.frames <= 0)
    {
        sf_close(snd);
        return 1;
    }

    double *arr = malloc((size_t)info.frames * sizeof(double));
    if(!arr)
    {
        sf_close(snd);
        return 1;
    }
    sf_count_t total = sf_readf_double(snd, arr, info.frames);
    sf_close(snd);

    double *pre = preemphasis_copy(arr, (size_t)total);
    free(arr);
    if(!pre) return 1;
    int status = total != info.frames || encode_stream(pre, (size_t)total, (uint32_t)info.samplerate, argv[2]);
    free(pre);
    if(status) return 1;

    double *restored = NULL;
    size_t length = 0;
    uint32_t samplerate = 0;
    if(decode_stream(argv[2], &restored, &length, &samplerate)) return 1;
    deemphasis_inplace(restored, length);

    status = write_wav(argv[3], restored, length, samplerate);
    free(restored);
    return status;
}