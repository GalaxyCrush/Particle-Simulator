CC = g++
CFLAGS = -Wall -O2 -fopenmp
LDFLAGS = -lm

SRCS = init_particles.cpp parsim.cpp
OBJS = $(SRCS:.cpp=.o)
EXEC = parsim

all: $(EXEC)

$(EXEC): $(OBJS)    
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

%.o: %.cpp
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -rf $(OBJS) $(EXEC)

.PHONY: all clean