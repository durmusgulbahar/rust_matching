# rust_matching vs PyMatching: Darwin arm64

2026-12-17; 8 CPUs; Python 3.14.6, stim 1.16.0, PyMatching 2.4.0; rustc 1.91.1 (ed61e7d7e 2025-11-07). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.86, best 0.45, worst 1.09.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.17 | 0.11 | 0.66 | 0.38 | 0.32 | 0.83 | 8% | yes |
| 5 | 0.001 | 120 | 100000 | 1.50e-04 | 0.28 | 0.22 | 0.80 | 0.72 | 0.65 | 0.90 | 8% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.53 | 0.52 | 0.97 | 1.55 | 1.43 | 0.92 | 63% | yes |
| 5 | 0.005 | 120 | 100000 | 1.65e-02 | 1.55 | 1.57 | 1.01 | 4.21 | 4.19 | 1.00 | 2% | yes |
| 5 | 0.01 | 120 | 88716 | 9.66e-02 | 3.71 | 3.89 | 1.05 | 9.75 | 10.48 | 1.08 | 13% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 1.00 | 0.69 | 0.69 | 2.38 | 2.10 | 0.88 | 14% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.74 | 1.42 | 0.82 | 4.60 | 4.60 | 1.00 | 27% | yes |
| 9 | 0.002 | 720 | 97481 | 9.23e-05 | 3.56 | 3.32 | 0.93 | 9.73 | 9.37 | 0.96 | 35% | yes |
| 9 | 0.005 | 720 | 33223 | 9.06e-03 | 11.69 | 12.07 | 1.03 | 30.50 | 31.00 | 1.02 | 8% | yes |
| 9 | 0.01 | 720 | 10972 | 1.54e-01 | 35.15 | 36.74 | 1.05 | 85.46 | 87.70 | 1.03 | 9% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 2.97 | 2.13 | 0.72 | 7.64 | 6.29 | 0.82 | 8% | yes |
| 13 | 0.001 | 2184 | 70489 | 0 of 70489 | 5.28 | 4.46 | 0.85 | 14.59 | 13.23 | 0.91 | 14% | yes |
| 13 | 0.002 | 2184 | 31401 | 0 of 31401 | 10.78 | 10.26 | 0.95 | 29.99 | 28.95 | 0.97 | 1% | yes |
| 13 | 0.005 | 2184 | 9107 | 4.39e-03 | 40.25 | 42.83 | 1.06 | 116.79 | 108.71 | 0.93 | 15% | yes |
| 13 | 0.01 | 2184 | 2674 | 2.07e-01 | 146.19 | 158.63 | 1.09 | 357.26 | 356.13 | 1.00 | 43% | yes |
| 17 | 0.0005 | 4896 | 49674 | 0 of 49674 | 6.78 | 4.95 | 0.73 | 19.05 | 14.30 | 0.75 | 17% | yes |
| 17 | 0.001 | 4896 | 30515 | 0 of 30515 | 12.10 | 10.56 | 0.87 | 39.67 | 33.01 | 0.83 | 42% | yes |
| 17 | 0.002 | 4896 | 14305 | 0 of 14305 | 25.13 | 24.20 | 0.96 | 83.86 | 67.77 | 0.81 | 17% | yes |
| 17 | 0.005 | 4896 | 3816 | 3.14e-03 | 99.15 | 102.75 | 1.04 | 269.58 | 247.80 | 0.92 | 5% | yes |
| 17 | 0.01 | 4896 | 976 | 2.92e-01 | 396.95 | 427.83 | 1.08 | 931.93 | 933.95 | 1.00 | 12% | yes |
| 21 | 0.0005 | 9240 | 28103 | 0 of 28103 | 13.03 | 10.16 | 0.78 | 44.46 | 28.79 | 0.65 | 18% | yes |
| 21 | 0.001 | 9240 | 15645 | 0 of 15645 | 23.32 | 20.83 | 0.89 | 79.19 | 58.40 | 0.74 | 32% | yes |
| 21 | 0.002 | 9240 | 7357 | 0 of 7357 | 51.29 | 48.07 | 0.94 | 174.36 | 131.75 | 0.76 | 25% | yes |
| 21 | 0.005 | 9240 | 1980 | 1.52e-03 | 200.25 | 208.88 | 1.04 | 620.87 | 496.79 | 0.80 | 13% | yes |
| 21 | 0.01 | 9240 | 466 | 3.73e-01 | 837.70 | 900.79 | 1.08 | 2166.07 | 1993.86 | 0.92 | 7% | yes |
| 25 | 0.0005 | 15600 | 13629 | 0 of 13629 | 22.97 | 16.93 | 0.74 | 87.44 | 49.93 | 0.57 | 5% | yes |
| 25 | 0.001 | 15600 | 8405 | 0 of 8405 | 41.76 | 36.34 | 0.87 | 172.84 | 109.25 | 0.63 | 21% | yes |
| 25 | 0.002 | 15600 | 3904 | 0 of 3904 | 92.84 | 87.78 | 0.95 | 349.88 | 255.38 | 0.73 | 16% | yes |
| 25 | 0.005 | 15600 | 1090 | 0 of 1090 | 396.76 | 422.59 | 1.07 | 1140.05 | 913.17 | 0.80 | 22% | yes |
| 25 | 0.01 | 15600 | 200 | 4.45e-01 | 1738.17 | 1737.53 | 1.00 | 4037.79 | 3970.42 | 0.98 | 28% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 1.20e-04 | 0.49 | 0.40 | 0.82 | 1.26 | 1.18 | 0.93 | 5% | yes |
| 5 | 0.005 | 200 | 100000 | 1.25e-02 | 2.99 | 3.04 | 1.02 | 7.73 | 7.99 | 1.03 | 9% | yes |
| 9 | 0.001 | 1296 | 100000 | 0 of 100000 | 3.27 | 2.79 | 0.86 | 8.50 | 8.12 | 0.95 | 1% | yes |
| 9 | 0.005 | 1296 | 15684 | 5.16e-03 | 23.82 | 24.63 | 1.03 | 59.98 | 61.06 | 1.02 | 2% | yes |
| 13 | 0.001 | 4056 | 35470 | 0 of 35470 | 10.22 | 8.87 | 0.87 | 27.30 | 25.24 | 0.92 | 1% | yes |
| 13 | 0.005 | 4056 | 4596 | 2.39e-03 | 84.11 | 87.66 | 1.04 | 214.94 | 210.65 | 0.98 | 4% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.67 | 0.39 | 0.58 | 1.30 | 1.04 | 0.80 | 2% | yes |
| 25 | 0.01 | 624 | 71764 | 0 of 71764 | 5.03 | 4.59 | 0.91 | 12.11 | 12.03 | 0.99 | 1% | yes |
| 101 | 0.001 | 10200 | 33188 | 0 of 33188 | 10.65 | 6.23 | 0.58 | 20.06 | 16.02 | 0.80 | 1% | yes |
| 101 | 0.01 | 10200 | 4107 | 0 of 4107 | 95.71 | 88.65 | 0.93 | 218.77 | 217.75 | 1.00 | 1% | yes |
| 401 | 0.001 | 160800 | 1202 | 0 of 1202 | 374.85 | 167.75 | 0.45 | 824.20 | 472.04 | 0.57 | 4% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 4327.39 | 2129.21 | 0.49 | 10607.00 | 5130.94 | 0.48 | 6% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.6 | 0.8 | 0.7 | 0.7 |
| rotated surface code | 5 | 120 | correlated | 3.6 | 2.1 | 1.9 | 1.4 |
| rotated surface code | 9 | 720 | plain | 9.2 | 4.4 | 4.3 | 2.5 |
| rotated surface code | 9 | 720 | correlated | 19.5 | 10.0 | 13.2 | 6.3 |
| rotated surface code | 13 | 2184 | plain | 22.1 | 9.5 | 13.6 | 6.5 |
| rotated surface code | 13 | 2184 | correlated | 49.0 | 25.7 | 42.0 | 18.1 |
| rotated surface code | 17 | 4896 | plain | 41.7 | 19.8 | 24.5 | 11.8 |
| rotated surface code | 17 | 4896 | correlated | 106.1 | 58.3 | 91.2 | 41.0 |
| rotated surface code | 21 | 9240 | plain | 76.5 | 34.1 | 45.2 | 19.1 |
| rotated surface code | 21 | 9240 | correlated | 187.5 | 109.1 | 172.6 | 74.2 |
| rotated surface code | 25 | 15600 | plain | 114.3 | 54.3 | 69.3 | 36.7 |
| rotated surface code | 25 | 15600 | correlated | 313.4 | 188.0 | 294.4 | 129.2 |
| unrotated surface code | 5 | 200 | plain | 3.6 | 1.5 | 1.4 | 1.1 |
| unrotated surface code | 5 | 200 | correlated | 5.9 | 2.8 | 3.2 | 2.2 |
| unrotated surface code | 9 | 1296 | plain | 16.6 | 6.9 | 9.0 | 4.6 |
| unrotated surface code | 9 | 1296 | correlated | 31.1 | 16.7 | 25.5 | 11.6 |
| unrotated surface code | 13 | 4056 | plain | 41.1 | 17.8 | 27.6 | 11.6 |
| unrotated surface code | 13 | 4056 | correlated | 88.9 | 48.4 | 83.7 | 36.2 |
| repetition code | 25 | 624 | plain | 1.3 | 0.4 | 0.9 | 1.0 |
| repetition code | 25 | 624 | correlated | 2.0 | 0.8 | 1.8 | 1.7 |
| repetition code | 101 | 10200 | plain | 16.1 | 4.5 | 16.8 | 8.5 |
| repetition code | 101 | 10200 | correlated | 27.6 | 11.3 | 29.5 | 21.5 |
| repetition code | 401 | 160800 | plain | 313.0 | 71.8 | 266.4 | 148.7 |
| repetition code | 401 | 160800 | correlated | 511.0 | 192.2 | 463.9 | 331.3 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.2 | 2.5 | 4.7 | 7.8 | 19.1 |
| 9 | 0.001 | correlated | 100000 | 3.8 | 7.4 | 13.2 | 27.0 | 173.3 |
| 9 | 0.005 | plain | 33223 | 10.6 | 19.3 | 33.7 | 53.9 | 128.1 |
| 9 | 0.005 | correlated | 33223 | 28.5 | 47.2 | 75.6 | 115.2 | 808.1 |
| 17 | 0.001 | plain | 30515 | 10.0 | 13.5 | 17.9 | 22.5 | 53.6 |
| 17 | 0.001 | correlated | 30515 | 28.7 | 38.0 | 47.9 | 57.3 | 116.3 |
| 17 | 0.005 | plain | 3816 | 101.8 | 137.4 | 193.3 | 281.1 | 409.2 |
| 17 | 0.005 | correlated | 3816 | 248.3 | 320.9 | 445.8 | 1136.5 | 1478.5 |
| 25 | 0.001 | plain | 8405 | 36.5 | 43.8 | 52.2 | 67.6 | 125.8 |
| 25 | 0.001 | correlated | 8405 | 107.4 | 127.8 | 150.1 | 169.2 | 334.4 |
| 25 | 0.005 | plain | 1090 | 375.3 | 448.6 | 547.5 | 761.8 | 946.2 |
| 25 | 0.005 | correlated | 1090 | 963.0 | 1131.1 | 1379.3 | 1712.8 | 2641.4 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 49,454 | 1.00 |
| 0.001 | plain | 2 | 96,270 | 1.95 |
| 0.001 | plain | 4 | 149,445 | 3.02 |
| 0.001 | plain | 8 | 182,636 | 3.69 |
| 0.001 | correlated | 1 | 16,208 | 1.00 |
| 0.001 | correlated | 2 | 31,803 | 1.96 |
| 0.001 | correlated | 4 | 58,588 | 3.61 |
| 0.001 | correlated | 8 | 66,796 | 4.12 |
| 0.005 | plain | 1 | 4,783 | 1.00 |
| 0.005 | plain | 2 | 8,962 | 1.87 |
| 0.005 | plain | 4 | 15,509 | 3.24 |
| 0.005 | plain | 8 | 18,927 | 3.96 |
| 0.005 | correlated | 1 | 1,468 | 1.00 |
| 0.005 | correlated | 2 | 3,655 | 2.49 |
| 0.005 | correlated | 4 | 6,639 | 4.52 |
| 0.005 | correlated | 8 | 7,273 | 4.96 |
