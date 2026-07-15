#########################################
# GWAStoolkit - Makefile
#########################################

CXX = g++
CXXFLAGS = -std=c++17 -O3 -fopenmp -Iinclude -DUSE_RMATH
LDFLAGS  = -lz -lm

SRC = $(wildcard src/*.cpp)
OBJ = $(SRC:.cpp=.o)
TARGET = GWAStoolkit

#########################################
all: $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

#########################################
clean:
	rm -f $(OBJ) $(TARGET)

#########################################
.PHONY: all clean
