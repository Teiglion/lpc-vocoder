#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <sndfile.h>
#include "code.h"
#include "decode.h"


int main(int argc, char **argv)
{
    if(argc != 4)
    {
        fprintf(stderr, "usage: %s in.ogg out.lpc out.wav\n", argv[0]);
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
    int status = total != info.frames || encode_stream(arr, (size_t)total, (uint32_t)info.samplerate, argv[2]);
    free(arr);
    if(status) return 1;

    double *restored = NULL;
    size_t length = 0;
    uint32_t samplerate = 0;
    if(decode_stream(argv[2], &restored, &length, &samplerate)) return 1;
    status = write_wav(argv[3], restored, length, samplerate);
    free(restored);
    return status;
}