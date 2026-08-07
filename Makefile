#########################################
# GWAStoolkit - Makefile
#########################################

CXX = g++
CXXFLAGS = -std=c++17 -O3 -fopenmp -Iinclude -DUSE_RMATH
LDFLAGS  = -lz -lm

SRC       = $(wildcard src/*.cpp)
BUILD_DIR = build
OBJ       = $(patsubst src/%.cpp,$(BUILD_DIR)/%.o,$(SRC))
DEP       = $(OBJ:.o=.d)
TARGET    = GWAStoolkit

#########################################
all: $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(BUILD_DIR)/%.o: src/%.cpp Makefile
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@

#########################################
clean:
	rm -rf $(BUILD_DIR) $(TARGET)

#########################################
.PHONY: all clean

-include $(DEP)
