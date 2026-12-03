#ifndef DECODE_H
#define DECODE_H

#include <stddef.h>
#include <stdint.h>

int decode_stream(const char *path, double **result, size_t *length, uint32_t *samplerate);
int write_wav(const char *path, double *data, size_t length, uint32_t samplerate);

#endif