#ifndef DECODE_H
#define DECODE_H

#include <stddef.h>
#include <stdint.h>
#include "code.h"

int decoder(const coeffs *c, size_t chunk_size, size_t length, size_t n, double *result);
int decode_stream(const char *path, double **result, size_t *length, uint32_t *samplerate);
int write_wav(const char *path, double *data, size_t length, uint32_t samplerate);
int write_ogg(const char *path, const double *s, size_t n, uint32_t rate);

#endif