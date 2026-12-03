#ifndef CODE_H
#define CODE_H

#include <stddef.h>
#include <stdint.h>

int encode_stream(const double *samples, size_t length, uint32_t samplerate, const char *path);

#endif