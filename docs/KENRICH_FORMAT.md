# KENRICH version 1

KENRICH is an immutable single-taxon snapshot with explicit byte order and section lengths. Files contain a fixed header, a UTF-8 JSON index, and contiguous sorted gene-key arrays. Native Rust layouts are never serialized.

| Offset | Length | Meaning |
| ---: | ---: | --- |
| 0 | 8 | ASCII KENRICH followed by one zero byte |
| 8 | 4 | Unsigned little-endian format version |
| 12 | 8 | Unsigned little-endian JSON index length |
| 20 | 8 | Unsigned little-endian membership section length |
| 28 | 32 | SHA-256 of the raw index bytes |
| 60 | 32 | SHA-256 of the raw membership bytes |
| 92 | Variable | JSON index followed by membership arrays |

The writer pads the JSON index with up to three ASCII spaces. The padding is part of the index length and digest and aligns the memberships to a four-byte boundary without changing v1. Older readers accept the padding. Older unaligned v1 snapshots are still supported through little-endian decoding.

The index stores inspection metadata, lexical canonical identifiers, namespace-specific alias postings, sorted collection and term records, and optional GO graph source records. The `count` in each term record defines the length of its contiguous array of little-endian `u32` gene keys. Keys index the canonical dictionary and must be strictly increasing within an array. An identifier alias can point to multiple canonical keys. The graph's lookup indexes are reconstructed and validated at open.

The reader validates file length, section bounds, digests, cardinalities, ordering, taxonomy metadata, alias targets, and graph structure. The index limit is 128 MiB. The membership section limit is 512 MiB. Inspect verifies only the index digest and section lengths. Validate opens the full snapshot.

Build writes and synchronizes a temporary file in the same directory before publishing via a hard link that preserves an existing destination. The destination filesystem must support hard links. The safe preferred reader borrows memberships directly from a read-only mapping when the OS proves file immutability and the section has native little-endian alignment. On Linux this is available with an appropriately sealed memfd or an fs-verity file. Ordinary mutable files, unaligned v1 snapshots, and platforms without that OS check use the owned reader. The JSON index and graph are decoded into Rust values in both readers. The library also offers an explicit unsafe mapping for caller-managed immutable generations. Maintain external source immutability during compilation and keep snapshot checksums alongside the analysis.
