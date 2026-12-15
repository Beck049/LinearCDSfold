
CC=g++

CFLAGS=-std=c++17 -O3

objects=LinearCDSfold

linearcdsfold:

		$(CC) $(CFLAGS) src/main.cpp -o $(objects)

clean:
	-rm $(objects)
