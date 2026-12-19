# pandia-cpp: self-contained C++17 reimplementation of Pandia (no vg).
#   make            -> bin/pandia-cpp
#   make test       -> builds every tests/*.cpp driver (linked with all modules but main) and runs
#                      the tests/test_*.cpp ones without arguments (the others are helper CLIs used
#                      by the Python comparison scripts in tests/)
#   make clean
CXX      ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pthread
LDLIBS   := -lz

SRC     := $(wildcard src/*.cpp)
OBJ     := $(patsubst src/%.cpp,build/%.o,$(SRC))
LIBOBJ  := $(filter-out build/main.o,$(OBJ))
TESTSRC := $(wildcard tests/*.cpp)
TESTBIN := $(patsubst tests/%.cpp,build/tests/%,$(TESTSRC))
TESTRUN := $(patsubst tests/%.cpp,build/tests/%,$(wildcard tests/test_*.cpp))

.PHONY: all test clean

all: bin/pandia-cpp

bin/pandia-cpp: $(OBJ)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDLIBS)

build/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -MMD -MP -c -o $@ $<

build/tests/%: tests/%.cpp $(LIBOBJ)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -Isrc -MMD -MP -o $@ $< $(LIBOBJ) $(LDLIBS)

test: all $(TESTBIN)
	@set -e; for t in $(TESTRUN); do echo "== $$t"; ./$$t; done; echo "all tests passed"

clean:
	rm -rf build bin

-include $(OBJ:.o=.d) $(TESTBIN:=.d)
