# Third-Party Notices & Algorithmic Attributions

CARINA (`openevidence/carina`) is licensed under the MIT License (see [LICENSE](LICENSE)).
The C++20 implementation incorporates or is compatible with the following well-known public algorithms, data formats, and standard libraries:

1. **`yak` K-mer Hash (`hash64`) & `YAK\2` Binary Table Format — Heng Li / Thomas Wang**
   - `TrioYakFilter` (`src/carina/cpp/include/carina/carina_ext_store.hpp`) parses the `YAK\2` parental k-mer count table format introduced by Heng Li's [`yak`](https://github.com/lh3/yak) (MIT License) and uses Thomas Wang's / Heng Li's standard 64-bit invertible integer hash (`yak_hash64`).

2. **Myers Bit-Parallel Edit Distance Algorithm — Eugene W. Myers (1999)**
   - `src/carina/cpp/include/carina/v10/edit_distance.hpp` implements Myers' bit-vector dynamic programming algorithm for exact Levenshtein edit distance: E. W. Myers, *"A Fast Bit-Vector Algorithm for Approximate String Matching Based on Dynamic Programming"*, Journal of the ACM 46(3):395–415 (1999).

3. **SplitMix64 Mixing Function — Guy L. Steele Jr., Doug Lea, and Christine H. Flood (2014)**
   - `src/carina/cpp/include/carina/common.hpp` uses the public-domain SplitMix64 64-bit integer mixer (`z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; ...`): G. L. Steele Jr., D. Lea, and C. H. Flood, *"Fast Splittable Pseudorandom Number Generators"*, OOPSLA 2014.

4. **`zlib` Compression Library — Jean-loup Gailly and Mark Adler**
   - CARINA links against the system `zlib` library (zlib License) for RFC-1951/1952 gzip/BGZF decompression and `.fa.gz` output compression.

5. **NumPy — NumPy Developers**
   - The Python package lists `numpy>=1.24` (BSD-3-Clause License) as its sole runtime dependency.
