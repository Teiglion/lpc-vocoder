#include "decode.h"
#include <stdlib.h>
#include <stdint.h>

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