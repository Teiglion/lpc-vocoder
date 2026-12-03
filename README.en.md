# lpc-vocoder

[Русская версия](README.md)

A speech vocoder written in C. It compresses mono speech to about **14.8 kbit/s** using linear prediction (LPC) with line spectral pair (LSP) quantization, then decodes it back to a WAV file so you can listen to the result.

The encoder and decoder run in a single program: `encoder in.wav out.lpc out.wav` writes the compressed stream and the reconstructed audio.

## How it works

```mermaid
flowchart TD
    A["Input file (mono)"] --> B["Pre-emphasis, 0.9"]
    B --> C["Split into 20 ms frames"]
    C --> D["LPC, order 28<br/>(normal equations, Gauss)"]
    D --> E["Stability check<br/>and bandwidth expansion"]
    E --> F["LPC to LSP<br/>(root search)"]
    F --> G["10-bit LSP quantization"]
    E --> H["Prediction residual"]
    H --> I["Gain: 6 bit, log scale"]
    C --> J["Pitch and voicing<br/>(normalized correlation<br/>with lagged copy)"]
    J --> K["Period: 10 bit, 0 = unvoiced"]
    G --> L[("out.lpc<br/>bitstream")]
    I --> L
    K --> L
    L --> M["Unpack, dequantize"]
    M --> N["LSP interpolation<br/>4 subframes per frame"]
    N --> O["LSP to LPC"]
    M --> P["Excitation:<br/>pulses + noise (voiced),<br/>noise (unvoiced)"]
    O --> Q["Synthesis filter"]
    P --> Q
    Q --> R["De-emphasis"]
    R --> S["out.wav (16-bit)"]
```

**Encoder.** The signal is pre-emphasized and cut into 20 ms frames (sample rate / 50). For each frame the program:

1. Computes 28 LPC coefficients by solving the normal equations with Gaussian elimination.
2. Checks filter stability through the reflection coefficients and, if needed, shrinks the coefficients (factor 0.995, up to 20 passes).
3. Converts the coefficients to line spectral pairs by searching for the roots of two symmetric polynomials on a 1000-point grid with bisection. The 28 angles are quantized uniformly to 10 bits each.
4. Measures the RMS of the prediction residual and stores it as a 6-bit logarithmic gain (0 means silence).
5. Looks for a pitch period of 100–400 Hz using the normalized correlation of the frame with its lagged copy. A frame is voiced if the correlation is at least 0.55, or 0.40 if the previous frame was voiced. Among the candidate peaks the shortest one that reaches 95% of the best is chosen, which avoids octave errors. The period is stored in 10 bits (0 means unvoiced).

**Decoder.** It unpacks the stream, restores the LSP angles and interpolates them linearly across 4 subframes per frame, then converts them back to LPC coefficients. The excitation is built from the gain and period:

- unvoiced frames use white noise;
- voiced frames use a train of half-sine pulses (8% of the period wide) mixed with high-passed noise, 20% pulse power and 80% noise power.

The excitation passes through the synthesis filter, then de-emphasis, and is written as a 16-bit WAV (scaled down only if it would clip). The noise generator is seeded with a fixed value, so the output is reproducible.

## Bitstream format

| Part | Size | Content |
|---|---|---|
| Header | 8 bytes | sample rate and sample count, both 32-bit little-endian |
| Frame | 296 bits | 28 x 10 bit LSP, 6 bit gain, 10 bit period |

Frames are packed back to back, most significant bit first. The last byte is padded with zeros. At 50 frames per second the rate is 296 x 50 = 14 800 bit/s regardless of the input sample rate.

## Build and run

Requirements: `gcc`, `make` and libsndfile (package `libsndfile1-dev`).

```bash
make
./encoder voice_in.wav voice.lpc voice_out.wav
```

Input: any mono file that libsndfile can read (WAV, OGG, FLAC and others) at any sample rate, as long as the frame (sample rate / 50) is longer than 28 samples. The output is always WAV.

## Parameters

| Macro | Value | File |
|---|---|---|
| `CODEC_ORDER` | 28 | `src/codec.h` |
| `CODEC_FRAMES_PER_SEC` | 50 | `src/codec.h` |
| `LSP_BITS`, `GAIN_BITS`, `PERIOD_BITS` | 10, 6, 10 | `src/codec.h` |
| `VOICING_THRESHOLD` | 0.55 | `src/code.c` |
| `PULSE_FRACTION`, `NOISE_FRACTION` | 0.08, 0.8 | `src/decode.c` |
| `PREEMPH` | 0.9 | `src/main.c` |

## Project layout

```
src/
  main.c     read input, pre-/de-emphasis, run encoder and decoder
  code.c     frame analysis, quantization, bitstream writer
  decode.c   bitstream reader, excitation, synthesis, WAV writer
  lpc.c      LPC solver, LSP polynomials and root search
  codec.h    format constants and bit buffer
Makefile
```

## Limitations

- Mono input only.
- Pitch search is limited to 100–400 Hz, because the lag may not exceed half a frame.
