#include <stdio.h>
#include <sndfile.h>
#include <stdlib.h>
#include <math.h>
#include "code.h"
#include "decode.h"

#define voicing_threshold 0.5

int main()
{
    SF_INFO info = {0};
    SNDFILE *snd = sf_open("voice_original.wav", SFM_READ, &info);
    if(!snd)
    {
        fprintf(stderr, "Cannot open file: %s\n", sf_strerror(NULL));
        return 1;
    }
   // printf("Format: %0x, frames count: %jd, samplerate: %d, channels: %d, sections: %d, duration: %.3f \n",info.format, (intmax_t)info.frames, info.samplerate, info.channels, info.sections, (double)info.frames/info.samplerate);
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
                size_t n = 50; 
                size_t chunk_size = (size_t)info.samplerate/25;
                if (chunk_size <= n)
                {
                    printf("wrong size\n");
                    sf_close(snd);
                    free(arr);
                    return 1;
                }
                size_t samples_count = info.frames % chunk_size ? (info.frames / chunk_size)+1 : info.frames / chunk_size;
                coeffs c={0};
                c.coeff = malloc(samples_count * sizeof(double *));
                if(!c.coeff) 
                {
                    sf_close(snd);
                    free(arr);
                    return 1;
                }

                for(size_t i=0; i < samples_count; i++)
                {
                    c.coeff[i] = malloc (n * sizeof(double));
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

                c.gain = malloc(samples_count * sizeof(double));
                if(!c.gain) 
                {
                    sf_close(snd);
                    free(arr);
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    return 1;
                }

                c.period = malloc(samples_count * sizeof *c.period);
                if(!c.period) 
                {
                    sf_close(snd);
                    free(arr);
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(c.gain);
                    return 1;
                }

                double *residual = malloc (chunk_size * sizeof *residual);
                if(!residual)
                {
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(c.gain);
                    free(c.period);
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
                    free(c.gain);
                    free(c.period);
                    free(arr);
                    free(residual);
                    sf_close(snd);
                    return 1;
                }

                size_t min_lag = (size_t)ceil((double)info.samplerate / 400.0);
                size_t max_lag = (size_t)floor((double)info.samplerate / 50.0);

                size_t offset=0;
                size_t length = (size_t)total;
                size_t frame_index = 0;

                while (offset < length)
                {
                    size_t count = length - offset;

                    if (count > chunk_size)count = chunk_size;

                    c.status[frame_index] = coder(arr + offset, count, n, c.coeff[frame_index]);

                    if (c.status[frame_index])
                    {
                        for(size_t i=0; i < n; i++) c.coeff[frame_index][i] = 0.0;
                    }

                    for (size_t i = 0; i < count; i++)
                    {
                        size_t pos = offset + i;
                        double prediction = 0.0;

                        for (size_t j = 0; j < n && j < pos; j++)
                        {
                            prediction += c.coeff[frame_index][j] * arr[pos - j - 1];
                        }

                        residual[i] = arr[pos] - prediction;
                    }

                    c.gain[frame_index] = rms(residual, count);
                    double quality = 0;
                    c.period[frame_index] = 0;
                    if (count / 2 >= max_lag)
                    {
                        size_t temp_period = find_period(arr + offset, count, min_lag, max_lag, &quality);
                        if(quality >= voicing_threshold  && temp_period != 0)c.period[frame_index] = temp_period;
                    }

printf("block=%zu status=%d G=%.6g quality=%.3f P=%zu\n",
       frame_index,
       c.status[frame_index],
       c.gain[frame_index],
       quality,
       c.period[frame_index]);
                    

                    offset += count;
                    frame_index++;
                }
                
                int decode_status = decoder(&c, chunk_size, length, n, restored);
                if (decode_status != 0)
                {
                    fprintf(stderr, "decode error\n");
                    free(restored);
                    free(residual);
                    for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                    free(c.coeff);
                    free(c.status);
                    free(c.gain);
                    free(c.period);
                    free(arr);
                    sf_close(snd);
                    return 1;
                }

                double peak = 0.0;
                int invalid_output = 0;

                for (size_t i = 0; i < length; i++)
                {
                    if (!isfinite(restored[i]))
                    {
                        fprintf(stderr,
                                "Non-finite output at sample %zu\n", i);

                        invalid_output = 1;
                        break;
                    }

                    double magnitude = fabs(restored[i]);

                    if (magnitude > peak)
                        peak = magnitude;
                }

                printf("output peak before scaling = %.9g\n", peak);

                if (invalid_output)
                {
                    free(restored);
                    free(residual);

                    for (size_t i = 0; i < samples_count; i++)
                        free(c.coeff[i]);

                    free(c.coeff);
                    free(c.status);
                    free(c.gain);
                    free(c.period);
                    free(arr);

                    sf_close(snd);
                    return 1;
                }

                if (peak > 1.0)
                {
                    double scale = 0.99 / peak;

                    for (size_t i = 0; i < length; i++)
                        restored[i] *= scale;

                    printf("output scale = %.9g\n", scale);
                    printf("output peak after scaling = %.9g\n",
                        peak * scale);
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
                    free(c.gain);
                    free(c.period);
                    free(arr);
                    sf_close(snd);
                    return 1;
                }

                sf_count_t written = sf_write_double(o, restored, total);

                if (written != total) fprintf(stderr, "write error: %s\n", sf_strerror(o));

                sf_close(o);
                free(restored);
                free(residual);
                for(size_t i=0; i < samples_count; i++)free(c.coeff[i]);
                free(c.coeff);
                free(c.status);
                free(c.gain);
                free(c.period);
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





