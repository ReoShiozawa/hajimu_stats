SYSTEM := $(shell uname -s)
ifeq ($(SYSTEM),Darwin)
BOOST ?= /opt/homebrew/opt/boost
endif
ifneq (,$(filter MINGW% MSYS% UCRT%,$(SYSTEM)))
# Also link winpthreads statically.
WIN_LINK := -static
endif
ifneq ($(strip $(BOOST)),)
BOOST_FLAGS := -isystem "$(BOOST)/include"
endif
HAJIMU ?= ../../../jp/nihongo
CXXFLAGS ?= -O2 -Wall -Wextra -std=c++17
TARGET := hajimu_stats.hjp
.PHONY: all test
all: $(TARGET)
$(TARGET): plugin.cpp $(wildcard *.hpp *.h) Makefile
	$(CXX) $(CXXFLAGS) -I. $(BOOST_FLAGS) -fPIC -shared plugin.cpp $(WIN_LINK) $(LDLIBS) -o $@
test: all
	python3 tests/regression.py "$(HAJIMU)"
	python3 tests/measurement.py "$(HAJIMU)"
