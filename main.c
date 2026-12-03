#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <sndfile.h>
#include "code.h"
#include "decode.h"


int main()
{
    SF_INFO info = {0};
    SNDFILE *snd = sf_open("voice_original.wav", SFM_READ, &info);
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
    int status = total != info.frames || encode_stream(arr, (size_t)total, (uint32_t)info.samplerate, "voice.lpc");
    free(arr);
    if(status) return 1;

    double *restored = NULL;
    size_t length = 0;
    uint32_t samplerate = 0;
    if(decode_stream("voice.lpc", &restored, &length, &samplerate)) return 1;
    status = write_wav("out1.wav", restored, length, samplerate);
    free(restored);
    return status;
}