# rust_matching vs PyMatching: Darwin arm64

2026-12-25; 8 CPUs; Python 3.14.6, stim 1.16.0, PyMatching 2.4.0; rustc 1.91.1 (ed61e7d7e 2025-11-07). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.79, best 0.51, worst 0.94.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.15 | 0.10 | 0.63 | 0.35 | 0.29 | 0.82 | 5% | yes |
| 5 | 0.001 | 120 | 100000 | 1.50e-04 | 0.26 | 0.19 | 0.75 | 0.66 | 0.59 | 0.90 | 4% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.50 | 0.41 | 0.83 | 1.41 | 1.22 | 0.87 | 2% | yes |
| 5 | 0.005 | 120 | 100000 | 1.65e-02 | 1.48 | 1.25 | 0.85 | 3.94 | 3.54 | 0.90 | 7% | yes |
| 5 | 0.01 | 120 | 100000 | 9.51e-02 | 3.51 | 2.97 | 0.85 | 9.02 | 7.90 | 0.88 | 4% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 0.98 | 0.63 | 0.64 | 2.34 | 1.95 | 0.83 | 3% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.72 | 1.31 | 0.76 | 4.56 | 3.94 | 0.86 | 3% | yes |
| 9 | 0.002 | 720 | 97999 | 7.14e-05 | 3.48 | 2.84 | 0.82 | 9.52 | 8.42 | 0.88 | 2% | yes |
| 9 | 0.005 | 720 | 33166 | 8.32e-03 | 11.58 | 9.64 | 0.83 | 30.17 | 26.02 | 0.86 | 3% | yes |
| 9 | 0.01 | 720 | 10753 | 1.54e-01 | 34.45 | 27.84 | 0.81 | 84.68 | 70.17 | 0.83 | 2% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 3.00 | 2.05 | 0.68 | 7.20 | 5.99 | 0.83 | 4% | yes |
| 13 | 0.001 | 2184 | 69504 | 0 of 69504 | 5.29 | 4.22 | 0.80 | 14.19 | 12.29 | 0.87 | 2% | yes |
| 13 | 0.002 | 2184 | 30899 | 0 of 30899 | 10.99 | 9.30 | 0.85 | 30.49 | 26.51 | 0.87 | 3% | yes |
| 13 | 0.005 | 2184 | 8840 | 3.85e-03 | 40.69 | 34.36 | 0.84 | 103.28 | 88.37 | 0.86 | 3% | yes |
| 13 | 0.01 | 2184 | 2696 | 2.20e-01 | 144.34 | 116.89 | 0.81 | 336.75 | 273.20 | 0.81 | 3% | yes |
| 17 | 0.0005 | 4896 | 51047 | 0 of 51047 | 6.72 | 4.95 | 0.74 | 17.25 | 13.51 | 0.78 | 12% | yes |
| 17 | 0.001 | 4896 | 27603 | 0 of 27603 | 11.99 | 10.01 | 0.83 | 35.00 | 28.72 | 0.82 | 3% | yes |
| 17 | 0.002 | 4896 | 13540 | 0 of 13540 | 25.46 | 22.74 | 0.89 | 74.72 | 62.36 | 0.83 | 4% | yes |
| 17 | 0.005 | 4896 | 3859 | 2.07e-03 | 101.55 | 86.31 | 0.85 | 266.09 | 213.95 | 0.80 | 3% | yes |
| 17 | 0.01 | 4896 | 996 | 2.86e-01 | 391.56 | 324.77 | 0.83 | 921.37 | 734.78 | 0.80 | 3% | yes |
| 21 | 0.0005 | 9240 | 26750 | 0 of 26750 | 12.91 | 9.50 | 0.74 | 39.50 | 27.17 | 0.69 | 6% | yes |
| 21 | 0.001 | 9240 | 14805 | 0 of 14805 | 23.72 | 19.97 | 0.84 | 76.42 | 56.68 | 0.74 | 3% | yes |
| 21 | 0.002 | 9240 | 6967 | 0 of 6967 | 50.53 | 45.63 | 0.90 | 169.83 | 126.21 | 0.74 | 3% | yes |
| 21 | 0.005 | 9240 | 1855 | 1.08e-03 | 204.78 | 172.73 | 0.84 | 569.23 | 430.67 | 0.76 | 6% | yes |
| 21 | 0.01 | 9240 | 460 | 3.72e-01 | 872.70 | 738.59 | 0.85 | 2062.03 | 1611.99 | 0.78 | 2% | yes |
| 25 | 0.0005 | 15600 | 13604 | 0 of 13604 | 22.55 | 17.03 | 0.76 | 74.99 | 48.12 | 0.64 | 4% | yes |
| 25 | 0.001 | 15600 | 7846 | 0 of 7846 | 41.68 | 35.96 | 0.86 | 153.31 | 102.32 | 0.67 | 5% | yes |
| 25 | 0.002 | 15600 | 4000 | 0 of 4000 | 89.43 | 80.42 | 0.90 | 322.69 | 226.25 | 0.70 | 6% | yes |
| 25 | 0.005 | 15600 | 1086 | 9.21e-04 | 358.90 | 308.15 | 0.86 | 1071.06 | 764.58 | 0.71 | 3% | yes |
| 25 | 0.01 | 15600 | 247 | 4.62e-01 | 1636.64 | 1373.34 | 0.84 | 4059.13 | 3079.00 | 0.76 | 5% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 1.20e-04 | 0.48 | 0.37 | 0.77 | 1.29 | 1.09 | 0.84 | 3% | yes |
| 5 | 0.005 | 200 | 100000 | 1.25e-02 | 2.97 | 2.54 | 0.86 | 7.86 | 6.96 | 0.89 | 3% | yes |
| 9 | 0.001 | 1296 | 100000 | 0 of 100000 | 3.32 | 2.56 | 0.77 | 8.63 | 7.62 | 0.88 | 4% | yes |
| 9 | 0.005 | 1296 | 15448 | 4.01e-03 | 24.08 | 20.15 | 0.84 | 61.41 | 51.88 | 0.84 | 3% | yes |
| 13 | 0.001 | 4056 | 34816 | 0 of 34816 | 10.38 | 8.83 | 0.85 | 29.08 | 24.11 | 0.83 | 3% | yes |
| 13 | 0.005 | 4056 | 4612 | 2.82e-03 | 86.54 | 72.52 | 0.84 | 220.61 | 182.53 | 0.83 | 3% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.68 | 0.37 | 0.55 | 1.31 | 1.07 | 0.81 | 4% | yes |
| 25 | 0.01 | 624 | 72072 | 0 of 72072 | 5.12 | 4.11 | 0.80 | 12.11 | 11.07 | 0.91 | 3% | yes |
| 101 | 0.001 | 10200 | 31248 | 0 of 31248 | 10.77 | 6.13 | 0.57 | 20.56 | 15.78 | 0.77 | 3% | yes |
| 101 | 0.01 | 10200 | 3806 | 0 of 3806 | 97.70 | 84.27 | 0.86 | 227.56 | 213.50 | 0.94 | 3% | yes |
| 401 | 0.001 | 160800 | 1063 | 0 of 1063 | 355.03 | 179.56 | 0.51 | 849.64 | 506.26 | 0.60 | 6% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 4289.75 | 2223.98 | 0.52 | 10499.43 | 5364.37 | 0.51 | 7% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.1 | 0.8 | 1.0 | 0.7 |
| rotated surface code | 5 | 120 | correlated | 3.2 | 1.6 | 2.0 | 1.4 |
| rotated surface code | 9 | 720 | plain | 9.1 | 3.9 | 4.6 | 2.5 |
| rotated surface code | 9 | 720 | correlated | 16.9 | 9.2 | 13.0 | 6.2 |
| rotated surface code | 13 | 2184 | plain | 21.9 | 9.8 | 13.8 | 6.5 |
| rotated surface code | 13 | 2184 | correlated | 47.9 | 26.8 | 41.8 | 18.2 |
| rotated surface code | 17 | 4896 | plain | 42.0 | 19.2 | 25.4 | 11.8 |
| rotated surface code | 17 | 4896 | correlated | 100.7 | 59.4 | 92.6 | 41.1 |
| rotated surface code | 21 | 9240 | plain | 72.7 | 33.8 | 45.1 | 19.1 |
| rotated surface code | 21 | 9240 | correlated | 188.2 | 111.0 | 172.2 | 80.3 |
| rotated surface code | 25 | 15600 | plain | 116.9 | 56.4 | 70.2 | 36.7 |
| rotated surface code | 25 | 15600 | correlated | 313.2 | 196.0 | 294.8 | 129.2 |
| unrotated surface code | 5 | 200 | plain | 3.6 | 1.5 | 1.6 | 1.1 |
| unrotated surface code | 5 | 200 | correlated | 5.8 | 2.9 | 3.3 | 2.2 |
| unrotated surface code | 9 | 1296 | plain | 16.8 | 7.2 | 8.9 | 4.6 |
| unrotated surface code | 9 | 1296 | correlated | 31.7 | 17.2 | 25.5 | 11.7 |
| unrotated surface code | 13 | 4056 | plain | 40.9 | 18.2 | 27.9 | 11.6 |
| unrotated surface code | 13 | 4056 | correlated | 89.7 | 50.4 | 83.6 | 36.2 |
| repetition code | 25 | 624 | plain | 1.3 | 0.4 | 1.2 | 1.0 |
| repetition code | 25 | 624 | correlated | 2.0 | 0.9 | 1.8 | 1.8 |
| repetition code | 101 | 10200 | plain | 16.1 | 4.5 | 17.2 | 8.6 |
| repetition code | 101 | 10200 | correlated | 28.0 | 12.6 | 31.0 | 21.5 |
| repetition code | 401 | 160800 | plain | 326.5 | 74.5 | 266.6 | 148.6 |
| repetition code | 401 | 160800 | correlated | 517.0 | 207.7 | 464.3 | 331.3 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.1 | 2.2 | 4.0 | 6.5 | 50.7 |
| 9 | 0.001 | correlated | 100000 | 3.7 | 6.8 | 11.1 | 16.6 | 64.6 |
| 9 | 0.005 | plain | 33166 | 8.8 | 15.6 | 27.3 | 44.9 | 96.9 |
| 9 | 0.005 | correlated | 33166 | 24.0 | 38.8 | 59.5 | 85.0 | 134.7 |
| 17 | 0.001 | plain | 27603 | 10.0 | 13.2 | 17.0 | 23.9 | 39.0 |
| 17 | 0.001 | correlated | 27603 | 28.0 | 36.5 | 46.1 | 58.9 | 136.3 |
| 17 | 0.005 | plain | 3859 | 82.3 | 110.1 | 150.5 | 216.3 | 261.9 |
| 17 | 0.005 | correlated | 3859 | 212.5 | 266.6 | 328.9 | 408.8 | 485.3 |
| 25 | 0.001 | plain | 7846 | 35.6 | 42.0 | 49.1 | 62.8 | 139.2 |
| 25 | 0.001 | correlated | 7846 | 100.7 | 118.0 | 136.7 | 156.2 | 342.1 |
| 25 | 0.005 | plain | 1086 | 307.3 | 370.5 | 457.4 | 651.4 | 701.9 |
| 25 | 0.005 | correlated | 1086 | 749.1 | 859.5 | 1041.1 | 1142.6 | 1321.7 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 48,643 | 1.00 |
| 0.001 | plain | 2 | 97,869 | 2.01 |
| 0.001 | plain | 4 | 182,751 | 3.76 |
| 0.001 | plain | 8 | 230,359 | 4.74 |
| 0.001 | correlated | 1 | 17,511 | 1.00 |
| 0.001 | correlated | 2 | 33,558 | 1.92 |
| 0.001 | correlated | 4 | 61,176 | 3.49 |
| 0.001 | correlated | 8 | 73,525 | 4.20 |
| 0.005 | plain | 1 | 5,782 | 1.00 |
| 0.005 | plain | 2 | 11,181 | 1.93 |
| 0.005 | plain | 4 | 18,790 | 3.25 |
| 0.005 | plain | 8 | 24,328 | 4.21 |
| 0.005 | correlated | 1 | 2,334 | 1.00 |
| 0.005 | correlated | 2 | 4,462 | 1.91 |
| 0.005 | correlated | 4 | 8,186 | 3.51 |
| 0.005 | correlated | 8 | 9,419 | 4.04 |
