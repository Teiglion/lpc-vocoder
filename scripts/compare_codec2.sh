#!/bin/bash
set -e
mkdir -p cmp && cd cmp

# 1. Эталон и st_6 (8 кГц, чтобы сравнивать в одной полосе)
ffmpeg -y -loglevel error -i ../voice.wav -ar 8000 -ac 1 orig_8k.wav
ffmpeg -y -loglevel error -i ../rec2.wav  -ar 8000 -ac 1 st6_8k.wav

# 2. Codec 2 из оригинала
for m in 3200 2400 1300; do
  ffmpeg -y -loglevel error -i ../voice.wav -ar 8000 -ac 1 -c:a libcodec2 -mode $m c2_$m.c2
  ffmpeg -y -loglevel error -i c2_$m.c2 c2_$m.wav
done

# 3. Выровнять громкость у всех файлов
for f in orig_8k st6_8k c2_3200 c2_2400 c2_1300; do
  ffmpeg -y -loglevel error -i $f.wav -af loudnorm=I=-23:TP=-2:LRA=11 -ar 8000 ${f}_n.wav
done
ffmpeg -y -loglevel error -i ../voice.wav -af loudnorm=I=-23:TP=-2:LRA=11 orig_48k_n.wav
ffmpeg -y -loglevel error -i ../rec2.wav  -af loudnorm=I=-23:TP=-2:LRA=11 st6_48k_n.wav

# 4. Слепой тест: случайные имена, ключ в key.txt
mkdir -p blind
i=0
for f in $(ls *_n.wav | shuf); do
  i=$((i+1)); n=$(printf "X%02d" $i)
  cp $f blind/$n.wav
  echo "$n = $f" >> key.txt
done
echo "готово: файлы в cmp/blind, ключ в cmp/key.txt (не открывай до оценки)"
