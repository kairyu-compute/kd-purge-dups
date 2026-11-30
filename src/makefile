CC?=      gcc
CFLAGS=   -O3 -Wall
CPPFLAGS=
INCLUDES=
LDFLAGS=  -lz -lm

# Optional libdeflate acceleration (HAVE_LIBDEFLATE=auto|1|0)
HAVE_LIBDEFLATE?= auto
LIBDEFLATE_PREFIX?=

ifeq ($(HAVE_LIBDEFLATE),auto)
	ifneq ($(LIBDEFLATE_PREFIX),)
		HAVE_LIBDEFLATE:= 1
	else ifneq ($(wildcard /opt/homebrew/opt/libdeflate/include/libdeflate.h),)
		LIBDEFLATE_PREFIX:= /opt/homebrew/opt/libdeflate
		HAVE_LIBDEFLATE:= 1
	else ifneq ($(wildcard /usr/local/opt/libdeflate/include/libdeflate.h),)
		LIBDEFLATE_PREFIX:= /usr/local/opt/libdeflate
		HAVE_LIBDEFLATE:= 1
	else ifeq ($(shell pkg-config --exists libdeflate 2>/dev/null && echo 1),1)
		HAVE_LIBDEFLATE:= 1
	else ifneq ($(wildcard /usr/include/libdeflate.h),)
		HAVE_LIBDEFLATE:= 1
	else
		HAVE_LIBDEFLATE:= 0
	endif
endif

ifeq ($(HAVE_LIBDEFLATE),1)
	CPPFLAGS+= -DHAVE_LIBDEFLATE
	ifneq ($(LIBDEFLATE_PREFIX),)
		INCLUDES+= -I$(LIBDEFLATE_PREFIX)/include
		LDFLAGS:= -L$(LIBDEFLATE_PREFIX)/lib -Wl,-rpath,$(LIBDEFLATE_PREFIX)/lib -ldeflate $(LDFLAGS)
	else ifeq ($(shell pkg-config --exists libdeflate 2>/dev/null && echo 1),1)
		INCLUDES+= $(shell pkg-config --cflags libdeflate)
		LDFLAGS:= $(shell pkg-config --libs libdeflate) $(LDFLAGS)
	else ifneq ($(wildcard /opt/homebrew/opt/libdeflate/include/libdeflate.h),)
		INCLUDES+= -I/opt/homebrew/opt/libdeflate/include
		LDFLAGS:= -L/opt/homebrew/opt/libdeflate/lib -Wl,-rpath,/opt/homebrew/opt/libdeflate/lib -ldeflate $(LDFLAGS)
	else ifneq ($(wildcard /usr/local/opt/libdeflate/include/libdeflate.h),)
		INCLUDES+= -I/usr/local/opt/libdeflate/include
		LDFLAGS:= -L/usr/local/opt/libdeflate/lib -Wl,-rpath,/usr/local/opt/libdeflate/lib -ldeflate $(LDFLAGS)
	else
		LDFLAGS:= -ldeflate $(LDFLAGS)
	endif
endif

PROG = calcuts purge_dups pbcstat split_fa get_seqs ngscstat

.SUFFIXES:.c .o
.PHONY: all clean

all: $(PROG)
	mkdir -p ../bin && cp $(PROG) ../bin

calcuts: calcuts.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

purge_dups: opt.o sdict.o asset.o cov.o paf.o kd_gzio.o purge_dups.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

pbcstat: asset.o pbcstat.o paf.o kd_gzio.o sdict.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

ngscstat: asset.o ngscstat.o bamlite.o kd_gzio.o sdict.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

split_fa: split_fa.o kd_gzio.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

get_seqs: get_seqs.o kd_gzio.o sdict.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDFLAGS)

.c.o:
	$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

clean:
	rm -fr *.o $(PROG) *.dSYM ../bin
