# Multi-Diagonal Truncated Differentials of AES — Experiments

This repository contains the source code for the experiments in the paper
**"Multiple Active Diagonals: New Truncated Differentials and Known-Plaintext Attacks on Reduced-Round AES"**
(Section 7, Experimental Validation).

All programs are single-file C programs parallelized with OpenMP.

## Requirements and build

- A C compiler with OpenMP support (e.g., GCC)
- The standard math library

Each program is compiled separately, for example:

```
gcc -O3 -march=native -fopenmp aes128_5round_cbc_known_plaintext_experiment.c -o cbc5 -lm
```

The number of OpenMP threads is set at compile time with `-DNUM_THREADS=<n>` (default: 12). Other parameters (number of keys, number of structures, random seed) can also be overridden with `-D` flags; the defaults correspond to the values used in the paper.

## Repository structure

| File | Experiment | Paper |
|---|---|---|
| `aes128_5round_cbc_known_plaintext_experiment.c` | Input differences, 5-round AES-128, CBC | Section 7.1, Table 5 |
| `aes128_5round_cfb_known_plaintext_experiment.c` | Input differences, 5-round AES-128, CFB | Section 7.1, Table 5 |
| `aes128_5round_ofb_known_plaintext_experiment.c` | Input differences, 5-round AES-128, OFB | Section 7.1, Table 5 |
| `aes128_10round_cbc_known_plaintext_experiment.c` | Input differences, 10-round AES-128, CBC | Section 7.1, Table 5 |
| `aes128_10round_cfb_known_plaintext_experiment.c` | Input differences, 10-round AES-128, CFB | Section 7.1, Table 5 |
| `aes128_10round_ofb_known_plaintext_experiment.c` | Input differences, 10-round AES-128, OFB | Section 7.1, Table 5 |
| `theorem1_small_aes_m1.c` … `theorem1_small_aes_m4.c` | Theorem 1 on 5-round Small-AES, m = 1, 2, 3, 4 | Section 7.2, Table 2 |
| `small_aes_e5_experiment.c` | Event E5 of the 6-round attack | Section 7.3 |
| `small_aes_e6_experiment.c` | Event E6 of the 6-round attack | Section 7.3 |
| `MC_transitions.c` | Exhaustive count of AES MixColumns transitions between active and passive bytes | Lemma 1 |

---

## 1. Input difference distributions in modes of operation (Section 7.1)

Checks whether the inputs of the block cipher in CBC, CFB, and OFB modes behave like uniformly random inputs.

- Cipher: AES-128, 5 rounds and 10 rounds (the last round omits MixColumns)
- Keys: 100 random keys per mode and round configuration, each with a random IV
- Data: 2^20 blocks per key; the first input state is discarded and all pairs of the remaining 2^20 − 1 input states are compared (≈ 2^45.64 pairs in total)
- Counted events: input differences with exactly one passive byte (16 positions) and exactly two passive bytes (120 position pairs)

**Run:** `./cbc5` (and analogously for the other five programs)

**Output:** printed to the standard output — per-key and total counts for each passive-byte position, the observed and theoretical probabilities, and their sums over all 16 and 120 positions (the values reported in Table 5).

## 2. Truncated differential probabilities on Small-AES (Section 7.2)

Evaluates the probabilities of Theorem 1 for a single active input diagonal on 5-round Small-AES [Cid, Murphy, Robshaw, FSE 2005] (64-bit block, 4-bit nibbles, last round without MixColumns).

| Program | m | Varied nibbles | Keys | Structures per key | Pairs per structure | Total pairs |
|---|---|---|---|---|---|---|
| `theorem1_small_aes_m1.c` | 1 | {0} | 125 000 | 2^23 | 120 | 2^46.84 |
| `theorem1_small_aes_m2.c` | 2 | {0, 5} | 125 000 | 2^16 | 28 800 | 2^47.75 |
| `theorem1_small_aes_m3.c` | 3 | {0, 5, 10} | 125 000 | 2^9 | 6 912 000 | 2^48.65 |
| `theorem1_small_aes_m4.c` | 4 | {0, 5, 10, 15} | 500 000 | 1 | 1 658 880 000 | 2^49.56 |

Only plaintext pairs that differ in all m varied nibbles are counted. For each pair, the programs record whether each specified inverse diagonal (or pair of inverse diagonals) is passive, whether exactly i inverse diagonals are passive, and whether at least i inverse diagonals are passive. The value of χ(m → i⁺) in Table 2 is the average over the C(4, i) specified choices.

**Run:** `./m1` (and analogously for m = 2, 3, 4)

**Output:** printed to the standard output and saved to a result file in the working directory (`m1_sonuclar_<date>.txt`, `sonuclar_<date>.txt`, `m3_sonuclar_<date>.txt`, `theorem1_m4_125000_keys.txt`).

## 3. Experimental evaluation of the 6-round attack (Section 7.3)

Estimates the probabilities underlying the 6-round key-recovery attack on Small-AES in the decryption direction; they are converted to the encryption direction with Bayes' theorem as described in the paper.

| Program | Event | Structure | Keys | Structures per key | Total pairs |
|---|---|---|---|---|---|
| `small_aes_e5_experiment.c` | E5 | 2^4 states before the 5th-round MixColumns, one active nibble in the first column (120 pairs per structure) | 100 | 2^29 for each of the 4 nibble positions | 2^44.55 |
| `small_aes_e6_experiment.c` | E6 | 2^16 ciphertexts, active inverse diagonal {0, 7, 10, 13}; only pairs differing in all four nibbles (1 658 880 000 pairs per structure) | 100 | 2^16 | 2^53.27 |

Both programs count the pairs whose plaintext difference contains exactly three active diagonals. The two programs are run separately, so the keys used for E5 and E6 are generated independently.

**Run:** `./e5` and `./e6` (`./e5 --test` and `./e6 --test` only run the built-in self-tests)

**Output:** printed to the standard output and appended to `small_aes_e5_results.txt` and `small_aes_e6_results.txt`.

## 4. MixColumns transitions (Lemma 1)

`MC_transitions.c` enumerates all 255^4 fully active input columns of the AES MixColumns matrix and counts the outputs with exactly one, two, three, and four zero bytes.

---

## Self-tests

All Small-AES programs check their implementation (encryption/decryption round trips, structure generation, and the fast pair-counting method against brute force) before starting the experiment and abort if a check fails.

## Running time

<approximate running time and hardware for each experiment>

## License

<license>
