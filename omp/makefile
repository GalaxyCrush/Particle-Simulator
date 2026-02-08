CC = g++
CFLAGS = -Wall -g -O2 -fopenmp
LDFLAGS = -lm

SRCS = init_particles.cpp parsim-omp.cpp
OBJS = $(SRCS:.cpp=.o)
EXEC = parsim-omp

all: $(EXEC)

$(EXEC): $(OBJS)    
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

%.o: %.cpp
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -rf $(OBJS) $(EXEC)

.PHONY: all clean