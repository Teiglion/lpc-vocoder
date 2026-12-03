CC      = gcc
CFLAGS  = -std=c11 -O2 -Wall -Wextra -Werror
LDLIBS  = -lsndfile -lm
SRC     = src/main.c src/code.c src/lpc.c src/decode.c

encoder: $(SRC) src/code.h src/lpc.h src/decode.h src/codec.h
	$(CC) $(CFLAGS) -o $@ $(SRC) $(LDLIBS)

clean:
	rm -f encoder
