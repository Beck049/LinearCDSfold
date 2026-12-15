
CC=g++

CFLAGS=-std=c++17 -O3 -pthread

objects=LinearCDSfold

linearcdsfold:

		$(CC) $(CFLAGS) src/main.cpp -o $(objects)

clean:
	-rm $(objects)
