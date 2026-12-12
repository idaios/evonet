# GSL location: set GSL_PREFIX if GSL is not installed system-wide, e.g.
#   make GSL_PREFIX=$CONDA_PREFIX
GSL_PREFIX ?=
ifneq ($(GSL_PREFIX),)
  GSL_CFLAGS = -I$(GSL_PREFIX)/include
  GSL_LIBS   = -L$(GSL_PREFIX)/lib -Wl,-rpath,$(GSL_PREFIX)/lib
endif

CC      ?= gcc
OPTFLAGS ?= -O2 -g
CFLAGS  = $(OPTFLAGS) -std=c11 -D_POSIX_C_SOURCE=200809L -Wall -Wextra -Wpedantic $(GSL_CFLAGS)
LDLIBS   = $(GSL_LIBS) -lgsl -lgslcblas -lm

CORE = src/grn.c src/population.c src/sim.c src/params.c
HDR  = src/evonet.h

all: evonet

evonet: $(CORE) src/main.c $(HDR)
	$(CC) $(CFLAGS) $(CORE) src/main.c -o $@ $(LDLIBS)

tests/test_evonet: $(CORE) tests/test_evonet.c $(HDR)
	$(CC) $(CFLAGS) -Isrc $(CORE) tests/test_evonet.c -o $@ $(LDLIBS)

test: tests/test_evonet evonet
	./tests/test_evonet
	./tests/test_cli.sh ./evonet

# Address/undefined-behaviour sanitizer build of the tests
sanitize:
	$(MAKE) clean
	$(MAKE) test OPTFLAGS="-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer"

clean:
	rm -f evonet tests/test_evonet

.PHONY: all test sanitize clean
