#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "decode.h"


int main(int argc, char **argv)
{
    const char *in_path = argc > 1 ? argv[1] : "voice.lpc";
    const char *out_path = argc > 2 ? argv[2] : "out_from_stream.wav";
    double *restored = NULL;
    size_t length = 0;
    uint32_t samplerate = 0;
    if(decode_stream(in_path, &restored, &length, &samplerate)) return 1;
    int status = write_wav(out_path, restored, length, samplerate);
    free(restored);
    return status;
}