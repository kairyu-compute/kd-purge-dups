# Third-Party Notices

`kd-purge-dups` (internal codename `BasenjiPurge`) is an Apple Silicon ARM64 and RAM-aware derivative of upstream `purge_dups` (`dfguan/purge_dups`). All upstream copyright notices and permissive licenses are preserved verbatim.

## Upstream Base Software

- **purge_dups** (`v1.2.6`, release tag `v1.2.6`, commit `e2a94b67a5f363088486d31686fbed8ac602530a`)
  - Source: `https://github.com/dfguan/purge_dups`
  - Author: Dengfeng Guan
  - License: MIT License (preserved verbatim in `LICENSE`)

## Bundled Upstream Components

- **klib headers** (`khash.h`, `kseq.h`, `ksort.h`, `kvec.h`)
  - Author: Heng Li
  - License: MIT License
- **bamlite** (`bamlite.h`, `bamlite.c`, derived from SAMtools / Heng Li)
  - License: MIT License

## Dynamic Library Dependencies

- **libdeflate** (optional acceleration, disabled cleanly with `HAVE_LIBDEFLATE=0`)
  - Source: `https://github.com/ebiggers/libdeflate`
  - Author: Eric Biggers
  - License: MIT License
- **zlib** (always-available streaming gzip/BGZF fallback)
  - Source: `https://zlib.net/`
  - Authors: Jean-loup Gailly and Mark Adler
  - License: zlib License
