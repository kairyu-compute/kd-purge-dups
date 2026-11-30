.PHONY: all clean

all:
	$(MAKE) -C src -f makefile HAVE_LIBDEFLATE=$(or $(HAVE_LIBDEFLATE),auto)

clean:
	$(MAKE) -C src -f makefile clean
	rm -f build.log
