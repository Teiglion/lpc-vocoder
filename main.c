#include <stdio.h>
#include <stdint.h>
#include <sndfile.h>
#include <stdlib.h>
#include <math.h>

typedef struct
{
    int *status;
    double **coeff;
}coeffs;

int coder(const double *chunk, size_t count, double *result);
int decoder(const double *residual, const coeffs *c, size_t chunk_size, size_t length, double *result);

int main()
{
    SF_INFO info = {0};
    SNDFILE *snd = sf_open("original_mono.wav", SFM_READ, &info);
    if(!snd)
    {
        fprintf(stderr, "Cannot open file: %s\n", sf_strerror(NULL));
        return 1;
    }
    printf("Format: %0x, frames count: %jd, samplerate: %d, channels: %d, sections: %d, duration: %.3f \n",info.format, (intmax_t)info.frames, info.samplerate, info.channels, info.sections, (double)info.frames/info.samplerate);
    if(info.channels == 1)
    {
        if (info.frames > 0 && (uintmax_t)info.frames <= SIZE_MAX / sizeof(double))
        {
            double *arr = malloc ((size_t)info.frames * sizeof(double));
            if(!arr)
            {
                sf_close(snd);
                return 1;
            }
            sf_count_t total = sf_readf_double(snd, arr, info.frames);
            if(total == info.frames)
            {
                size_t chunk_size = (size_t)info.samplerate/50;
                if (chunk_size < 3)
                {
                    printf("wrong size\n");
                    sf_close(snd);
                    free(arr);
                    return 1;
                }
                size_t samples_count = info.frames % chunk_size ? (info.frames / chunk_size)+1 : info.frames / chunk_size;
                coeffs c;
                c.coeff = malloc(samples_count * sizeof(double *));
                if(!c.coeff) 
                {
                    sf_close(snd);
                    free(arr);
                    return 1;
                }

                for(size_t i=0; i < samples_count; i++)
                {
                    c.coeff[i] = malloc (2 * sizeof(double));
                    if(!c.coeff[i])
                    {
                        for(size_t j=0;j<i;j++)free(c.coeff[j]);
                        free(c.coeff);
                        free(arr);
                        sf_close(snd);
                        return 1;
                    }
                }
                c.status = malloc(samples_count * sizeof(int));
                if(!c.status) 
                {
                    sf_close(snd);
                    free(arr);
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    return 1;
                }

                double *residual = malloc ((size_t)info.frames * sizeof(double));
                if(!residual)
                {
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(arr);
                    sf_close(snd);
                    return 1;
                }

                double *restored = malloc ((size_t)info.frames * sizeof(double));
                if(!restored)
                {
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(arr);
                    free(residual);
                    sf_close(snd);
                    return 1;
                }

                size_t offset=0;
                size_t length = (size_t)total;
                size_t frame_index = 0;
                while (offset < length)
                {
                    size_t count = length - offset;

                    if (count > chunk_size)count = chunk_size;

                    c.status[frame_index] = coder(arr + offset, count, c.coeff[frame_index]);

                    if (c.status[frame_index])
                    {
                        c.coeff[frame_index][0] = 0.0;
                        c.coeff[frame_index][1] = 0.0;
                    }

                    double b1 = c.coeff[frame_index][0];
                    double b2 = c.coeff[frame_index][1];

                    for (size_t i = 0; i < count; i++)
                    {
                        size_t n = offset + i;

                        if (n < 2)residual[n] = arr[n];
                        else residual[n] = arr[n] - b1 * arr[n - 1] - b2 * arr[n - 2];
                    }

                    offset += count;
                    frame_index++;
                }

                double signal_energy = 0.0;
                double residual_energy = 0.0;

                for (size_t i = 0; i < length; i++)
                {
                    signal_energy   += arr[i] * arr[i];
                    residual_energy += residual[i] * residual[i];
                }

                printf("signal energy   = %.17e\n", signal_energy);
                printf("residual energy = %.17e\n", residual_energy);

                if (signal_energy > 0.0) printf("residual / signal = %.6f\n",residual_energy / signal_energy);
                
                int decode_status = decoder(residual, &c, chunk_size, length, restored);
                if (decode_status != 0)
                {
                    fprintf(stderr, "decode error\n");
                    free(restored);
                    free(residual);
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(arr);
                    sf_close(snd);
                    return 1;
                }

                SF_INFO out = {0};
                out.samplerate = info.samplerate;
                out.channels = 1;
                out.format = SF_FORMAT_WAV | SF_FORMAT_PCM_16;

                SNDFILE *o = sf_open("out1.wav", SFM_WRITE, &out);
                if(!o)
                {
                    fprintf(stderr, "Cannot open file: %s\n", sf_strerror(NULL));
                    free(restored);
                    free(residual);
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(arr);
                    sf_close(snd);
                    return 1;
                }
                
                sf_count_t written = sf_write_double(o, restored, total);

                if (written != total) fprintf(stderr, "write error: %s\n", sf_strerror(o));

                sf_close(o);
                double max_error = 0;
                for(size_t i=0; i < total; i++)
                {
                    double temp = fabs(restored[i]-arr[i]);
                    if(temp > max_error)max_error = temp;
                }
                printf("max error = %.17e\n", max_error);
                free(restored);
                free(residual);
                for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                free(c.coeff);
                free(c.status);
            }
            else printf("read err");
            free(arr);
        }
        sf_close(snd);
    }
    else 
    {
        printf("not mono\n");
        sf_close(snd);
        return 1;
    }
    
    return 0;
}

int coder(const double *chunk, size_t count, double *result)
{
    if(!chunk || count < 3 || !result)return 1;
    double b1,b2,a = 0, b = 0, c = 0,d = 0, e = 0;
    for(size_t i=2;i < count;i++)
    {
        a += *(chunk+i-1) * *(chunk+i-1);
        b += *(chunk+i-1) * *(chunk+i-2);
        c += *(chunk+i-2) * *(chunk+i-2);
        d += *(chunk+i) * *(chunk+i-1);
        e += *(chunk+i) * *(chunk+i-2);
    }
    double den = a*c - b*b;
    if(!den || !a) return 1;
    b2 = (a*e - b*d)/den;
    b1 = (d - b*b2)/a;
    result[0] = b1;
    result[1] = b2;
    return 0;
}

int decoder(const double *residual, const coeffs *c, size_t chunk_size, size_t length, double *result)
{
    if(!residual || !c || !c->coeff || !result || chunk_size < 3 || length < 3)return 1;
    size_t offset=0;
    size_t frame_index = 0;
    while (offset < length)
    {
        size_t count = length - offset;
        if (count > chunk_size)count = chunk_size;
        if (!c->coeff[frame_index]) return 1;
        double b1 = c->coeff[frame_index][0];
        double b2 = c->coeff[frame_index][1];

        for (size_t i = 0; i < count; i++)
        {
            size_t n = offset + i;

            if (n < 2) result[n] = residual[n];
            else  result[n] = residual[n] + b1 * result[n - 1] + b2 * result[n - 2];
        }
        offset += count;
        frame_index++;
    }

        return 0;
}