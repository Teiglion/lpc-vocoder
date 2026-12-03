#include <stdio.h>
#include <stdint.h>
#include <sndfile.h>
#include <stdlib.h>
#include <math.h>

#define voicing_threshold 0.5
typedef struct
{
    int *status;
    double **coeff;
    double *gain;
    size_t *period;
}coeffs;

int coder(const double *chunk, size_t count, double *result);
int decoder(const coeffs *c, size_t chunk_size, size_t length, double *result);
double rms(const double *samples, size_t count);
double correlation(const double *samples, size_t count, size_t lag);
size_t find_period(const double *samples, size_t count, size_t min_lag, size_t max_lag, double *quality);
int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result);

int main()
{
    SF_INFO info = {0};
    SNDFILE *snd = sf_open("original_mono.wav", SFM_READ, &info);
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
                size_t chunk_size = (size_t)info.samplerate/25;
                if (chunk_size < 3)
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

                printf("samplerate=%d chunk_size=%zu\n",
       info.samplerate, chunk_size);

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

                        if (n < 2)residual[i] = arr[n];
                        else residual[i] = arr[n] - b1 * arr[n - 1] - b2 * arr[n - 2];
                    }

                    c.gain[frame_index] = rms(residual, count);
                    double quality = 0;
                    c.period[frame_index] = 0;
                    if (count / 2 >= max_lag)
                    {
                        size_t temp_period = find_period(arr + offset, count, min_lag, max_lag, &quality);
                        if(quality >= voicing_threshold  && temp_period != 0)c.period[frame_index] = temp_period;
                    }

                    double speech_quality = 0.0;
size_t speech_period = 0;

if (count / 2 >= max_lag)
{
    speech_period = find_period(
        arr + offset,
        count,
        min_lag,
        max_lag,
        &speech_quality
    );
}
printf("block=%zu G=%.6g quality=%.3f P=%zu\n",
       frame_index,
       c.gain[frame_index],
       quality,
       c.period[frame_index]);
                    

                    offset += count;
                    frame_index++;
                }
                
                int decode_status = decoder(&c, chunk_size, length, restored);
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

                for (size_t i = 0; i < length; i++)
                {
                    if (!isfinite(restored[i]))
                    {
                        fprintf(stderr, "Non-finite output at sample %zu\n", i);
                        break;
                    }

                    double magnitude = fabs(restored[i]);
                    if (magnitude > peak)
                        peak = magnitude;
                }

                printf("output peak = %.9g\n", peak);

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

int decoder(const coeffs *c, size_t chunk_size, size_t length, double *result)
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
        double b1 = c->coeff[frame_index][0];
        double b2 = c->coeff[frame_index][1];
        
        for (size_t i = 0; i < count; i++)
        {
            size_t n = offset + i;
            double value = excitation[n];
            if (n >= 1)value += b1 * result[n - 1];
            if (n >= 2)value += b2 * result[n - 2];
            result[n] = value;
        }
            
        offset += count;
        frame_index++;
    }

    free(excitation);
    return 0;
}

double rms(const double *samples, size_t count)
{
    if (!samples || count == 0) return 0.0;
    double energy = 0.0;
    for(size_t i=0; i < count; i++) energy += samples[i] * samples[i];
    return sqrt(energy/(double)count);
}

double correlation(const double *samples, size_t count, size_t lag)
{
    if(!samples || lag >= count) return 0.0;

    double cross = 0, energy1 = 0, energy2 = 0;
    for(size_t i=lag; i < count; i++)
    {
        cross += samples[i-lag] * samples[i];
        energy1 += samples[i] * samples[i];
        energy2 += samples[i-lag] * samples[i-lag];
    }
    if(energy1 == 0 || energy2 == 0) return 0.0;

    return cross/sqrt(energy1*energy2);
}

size_t find_period(const double *samples, size_t count, size_t min_lag, size_t max_lag, double *quality)
{
    if (!quality) return 0;
    *quality = 0.0;
    if(!samples || count == 0 || min_lag > max_lag) return 0;

    if (min_lag == 0) min_lag = 1;
    if(max_lag > count - 1)max_lag = count - 1;

    size_t lag = 0;
    for(size_t i = min_lag; i <= max_lag; i++)
    {
        double temp = correlation(samples, count, i);
        if(temp > *quality)
        {
            *quality = temp; 
            lag = i;
        } 
    }
    return lag;
}

int generate_excitation(const coeffs *c, size_t chunk_size, size_t length, double *result)
{
    if(!c || !c->gain || !c->period || !result || chunk_size < 3 || length < 3) return 1;

    size_t offset=0;
    size_t frame_index = 0;
    size_t phase = 0;
    while (offset < length)
    {
        size_t count = length - offset;
        if (count > chunk_size)count = chunk_size;
        double gain = c->gain[frame_index];
        size_t period = c->period[frame_index];

        for (size_t i = 0; i < count; i++)
        {
            size_t n = offset + i;

            if(period == 0)
            {
                phase = 0;
                double uniform = (double)rand() / (double)RAND_MAX;
                double centered = 2.0 * uniform - 1.0;
                result[n] = sqrt(3.0) * centered * gain;
            }
            else
            {
                if (phase >= period)phase = 0;

                if(phase == 0) result[n] = gain * sqrt((double)period);
                else result[n] = 0.0;

                phase++;
            }
        }
        offset += count;
        frame_index++;
    }

    return 0;
}