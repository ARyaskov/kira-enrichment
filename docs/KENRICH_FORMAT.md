# KENRICH indexed snapshot

The layout identifier is KENRCH02 and is independent of the crate version. Build a fresh snapshot from the original resources when the reader reports an unsupported layout. The reader never rewrites an input file.

All integers are unsigned little-endian. Byte positions and local ordinals start at zero. External evidence uses canonical identifiers.

## Header and directory

| Header offset | Bytes | Field |
| ---: | ---: | --- |
| 0 | 8 | ASCII KENRCH02 |
| 8 | 4 | Header and directory length, 1024 |
| 12 | 4 | Descriptor count, 14 |
| 16 | 8 | Exact file byte length |
| 24 | 4 | Gene count G |
| 28 | 4 | Term count T |
| 32 | 4 | Alias count A |
| 36 | 4 | Packed string count S |
| 40 | 8 | Unique incidence count E |
| 48 | 4 | Nonzero taxonomy ID |
| 52 | 4 | Flags. Bit zero indicates an ontology section with records. |
| 56 | 4 | GO term count, zero without ontology |
| 60 | 4 | Reserved, all zero |
| 64 | 32 | Structural SHA-256, also the snapshot identifier |
| 96 | 32 | Reserved, all zero |
| 128 | 896 | Fourteen 64-byte descriptors in increasing kind order |

A descriptor contains a u16 kind, u16 element width, u32 required alignment (64), u64 byte start, u64 byte length, u64 logical count, and SHA-256 of the exact section bytes. The first section begins at byte 1024. Each next section starts at the previous end rounded up to 64 bytes. Intermediate padding is zero and there is no final padding after the last section. Empty sections keep their directory entry and the digest of zero bytes.

The structural digest hashes bytes 0 through 63 followed by bytes 128 through 1023. Section digests are included through the directory. The hexadecimal form is snapshot_id. Scientific opens also compute SHA-256 over the entire immutable snapshot or its complete owned byte stream. This exact file hash includes padding and the structural digest. Checksums detect accidental corruption and do not establish authenticity.

## Sections

| Kind | Section | Width | Count and encoding |
| ---: | --- | ---: | --- |
| 1 | Summary | 1 | Compact canonical JSON for species, canonical namespace, ordered collection sizes and resource provenance. Sizes define contiguous term ranges. |
| 2 | String offsets | 8 | S+1 byte offsets into the packed strings |
| 3 | Packed strings | 1 | Distinct UTF-8 strings concatenated in lexical order |
| 4 | Canonical gene dictionary | 4 | G string ordinals in lexical canonical ID order |
| 5 | Terms | 20 | T records with string ordinals for collection, ID, name and description and u32 original cardinality. Order is collection, then ID. |
| 6 | Alias records | 24 | A records ordered by namespace and alias. Each has two u32 string ordinals and two u64 target endpoints. |
| 7 | Alias targets | 4 | Strictly increasing, nonempty gene lists |
| 8 | Forward offsets | 8 | T+1 offsets into gene keys |
| 9 | Forward keys | 4 | E keys, strictly increasing within each term |
| 10 | Reverse offsets | 8 | G+1 offsets into term ordinals, including empty postings for unannotated genes |
| 11 | Reverse keys | 4 | E term ordinals, strictly increasing within each posting |
| 12 | Bitmap slots | 4 | T mask ordinals or the reserved value 0xffffffff |
| 13 | Bitmap words | 8 | Fixed-width masks of ceil(G/64) words per stored term, with zero padding bits |
| 14 | Ontology | 1 | Optional compact JSON with GO graph source records, alternate IDs and header |

Summary, packed strings and ontology have byte counts. Integer-array sections have element counts. Labels are exact. Identical term IDs in different collections remain distinct. The builder deduplicates members and alias targets.

## Storage and queries

The builder computes reverse degrees and exclusive offsets, then fills postings with cursors in ascending term order. Inverse construction requires O(G + T + E) work and O(G) cursor workspace in addition to output. The reverse index adds 8(G+1) + 4E payload bytes. Bitmap slots add 4T bytes. A mask is stored when the term has at least 512 members and at least four members per bitmap word, until the 32 MiB mask ceiling in term order. The encoding depends solely on normalized input and build rules.

Use `--db-access auto` for normal use. `owned` reads aligned section buffers. `mapped` requires OS-backed file immutability. Auto falls back to owned reads when that guarantee is unavailable. Format or checksum failure ends the open. Safe mapping uses [memmap2 0.9.12](https://docs.rs/memmap2/0.9.12/memmap2/struct.MmapOptions.html#method.map_if_safe). On Linux, sealed memfd and fs-verity files can provide the guarantee. Caller-managed unsafe mapping requires file immutability until every cloned view is dropped.

Borrowed views retain immutable backing. Numeric views check width, bounds and native alignment before borrowing little-endian words. Other host representations decode into aligned words. String ranges are checked against verified UTF-8 character boundaries.

`db inspect` verifies the header and summary only. Metadata, dictionary, membership and ontology queries use selective plans. A selective success verifies only those sections. A numerical analysis verifies all digests and padding, every key, cardinality, alias, membership order, the exact transpose and each bitmap. GO source bytes are checksum-verified at numerical open. `db validate` also compiles and verifies the GO graph. GO queries initialize it lazily and cache either the graph or its error.

The file limit is 1 GiB. Summary, strings, masks and ontology have limits of 4, 256, 32 and 64 MiB, respectively. The directory is checked before payload allocation or seeking. The budgeted open estimates owned section and decoding allocations. Mapping pages and later GO graph allocations are separate. Inspect reports each section payload size and the exact overall file size.

Publication writes sections and computes digests incrementally, fills the reserved prefix and synchronizes the complete file. A hard link publishes the same-directory temporary file without overwriting an existing destination. The filesystem must support hard links.

## Sealed Linux check

The library and CLI sealed-memfd tests run through the public auto reader. The benchmark's memfd is created and sealed explicitly outside timed opens. On Linux with the current release examples built, run the following from the repository root.

```sh
work="$(mktemp -d)"
python3 -B scripts/benchmark/make_open_fixture.py "$work"
cargo build --release --locked --bin kira-enrichment --example kenrich_open
target/release/kira-enrichment db build --species "Synthetic fixture" --taxonomy-id 9606 \
  --id-type custom --resource-release performance-v1 --gmt "$work/sets.gmt" \
  --genes "$work/catalog.txt" --output "$work/observed.kenrich"
python3 -B scripts/benchmark/kenrich_open.py target/release/examples/kenrich_open \
  "$work/observed.kenrich" --repeat 7 --revision "$(git rev-parse HEAD)" \
  --toolchain "$(rustc --version)" --source "$work/catalog.txt" --source "$work/sets.gmt" \
  > "$work/kenrich-open.json"
```

The [Linux aarch64 observations](../benchmarks/kenrich-open-linux-arm64.json) compare owned and verified mapped access to the same 8,734,464-byte snapshot on an Apple M1 OrbStack guest. The fixture has 20,000 genes, 4,000 terms and 1,004,080 forward edges. Forward keys account for 4,016,320 bytes, reverse keys for another 4,016,320 bytes, and forward plus reverse offsets for 192,016 bytes. Seven warm pairs were run with alternating order. The copy and seal took 9.32 ms. Median opens were 59.10 ms owned and 63.93 ms mapped with substantial variance under concurrent host work. The run shows no consistent open-latency advantage. There is no controlled cold-cache observation.

The sum of proportional set size for four held readers was 37,904 KiB owned and 13,732 KiB mapped. The corresponding private totals were 37,004 KiB and 4,300 KiB. Summed RSS was 40,652 KiB and 42,076 KiB because it counts shared pages in each mapping. Ordinary-path auto used owned backing. PSS describes the held readers only and excludes the separate staging process.
