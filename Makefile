BOOST ?= /opt/homebrew/opt/boost
HAJIMU ?= ../../../jp/nihongo
CXXFLAGS ?= -O2 -Wall -Wextra -std=c++17
TARGET := hajimu_stats.hjp
.PHONY: all test
all: $(TARGET)
$(TARGET): plugin.cpp $(wildcard *.hpp *.h) Makefile
	$(CXX) $(CXXFLAGS) -I. -isystem "$(BOOST)/include" -fPIC -shared plugin.cpp $(LDLIBS) -o $@
test: all
	python3 tests/regression.py "$(HAJIMU)"
