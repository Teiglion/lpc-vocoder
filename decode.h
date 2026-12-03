#ifndef DECODE_H
#define DECODE_H

#include <stddef.h>
#include "code.h"

int decoder(const coeffs *c, size_t chunk_size, size_t length, size_t n, double *result);

#endif