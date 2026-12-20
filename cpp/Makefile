# Pandia: self-contained C++17 program (no vg). Alternative to the CMake build (../CMakeLists.txt).
#   make            -> bin/pandia
#   make test       -> builds every tests/*.cpp driver (linked with all modules but main) and runs
#                      the tests/test_*.cpp ones without arguments (the others are helper CLIs used
#                      by the Python comparison scripts in tests/)
#   make clean
CXX      ?= g++
CXXFLAGS ?= -O3 -Wall -Wextra
# Required whatever CXXFLAGS is set to (e.g. by a conda compiler activation).
override CXXFLAGS += -std=c++17 -ffp-contract=off -pthread
LDLIBS   := -lz

SRC     := $(wildcard src/*.cpp)
OBJ     := $(patsubst src/%.cpp,build/%.o,$(SRC))
LIBOBJ  := $(filter-out build/main.o,$(OBJ))
TESTSRC := $(wildcard tests/*.cpp)
TESTBIN := $(patsubst tests/%.cpp,build/tests/%,$(TESTSRC))
TESTRUN := $(patsubst tests/%.cpp,build/tests/%,$(wildcard tests/test_*.cpp))

PREFIX ?= /usr/local

.PHONY: all test install clean

all: bin/pandia

bin/pandia: $(OBJ)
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

install: bin/pandia
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 bin/pandia $(DESTDIR)$(PREFIX)/bin/pandia

clean:
	rm -rf build bin

-include $(OBJ:.o=.d) $(TESTBIN:=.d)
