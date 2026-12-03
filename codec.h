#ifndef CODEC_H
#define CODEC_H

#include <stddef.h>

#define CODEC_ORDER 50
#define CODEC_FRAMES_PER_SEC 25
#define LSP_BITS 10
#define GAIN_BITS 6
#define GAIN_LOG2_MIN (-16.0)
#define PERIOD_BITS 10
#define STREAM_HEADER_BYTES 8

typedef struct
{
    unsigned char *buf;
    size_t bitpos;
} bitio;

#endif