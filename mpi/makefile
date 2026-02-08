CC = mpic++
CFLAGS = -g -Wall -O2 -fopenmp
LDFLAGS = -lm -lmpi -fopenmp

SRCS = init_particles.cpp utils.cpp parsim-mpi.cpp
OBJS = $(SRCS:.cpp=.o)
EXEC = parsim-mpi

all: $(EXEC)

$(EXEC): $(OBJS)    
	$(CC) $(CFLAGS) -o $@ $^ $(LDFLAGS)

%.o: %.cpp
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -rf $(OBJS) $(EXEC)

.PHONY: all clean