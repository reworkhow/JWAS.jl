# Converting a QC’d hard-call CSV

The production `prepare_streaming_genotypes` call used `conversion_mode=:lowmem` and `quality_control=false` on both paths. The fixture had 3,001 individuals, 65,539 unique SNP IDs, and 196,682,539 calls. Thirty-one row patterns were generated with Python's `random.Random(73)` using 0/1/2 weights of 5/4/1 and repeated by individual. The CSV input was approximately 394 MB. Each call ran in a fresh Julia 1.11.6 process on Apple Silicon with the same input and filesystem.

| Checkout | Conversion time | Process peak RSS |
| --- | ---: | ---: |
| Upstream `7f61fbb5` | 54.37 s | 666 MB |
| Combined parsing and grouped transpose | 14.63 s | 629 MB |

Time covers the converter call. `Sys.maxrss()` includes package loading and compilation. Each path was timed once, with upstream first, so filesystem cache state may differ. These timings apply to the fixture and hardware above.

The 49,219,789-byte packed payload and all six sidecars matched byte for byte. The sampled ID ranges were `i1` through `i3001` and `m1` through `m65539` in input order. Both ID lists had the expected counts and unique keys. The payload SHA-256 was `4acf7f3d786f205764a9cd3cf2c50c3cad4f70a6357658655efbaa0ef2fecdf2`.

At 50,000 individuals and 1 million SNPs, the packed payload and temporary spool each occupy 12.5 GB before sidecars. For that shape the transpose plans 94 contiguous output groups, each using at most 128 MiB for packed output scratch and 1 MiB for packed input scratch. The fixture in the table is the measured case.
