# rust_matching vs PyMatching: Linux x86_64

2026-12-24; 4 CPUs; Python 3.12.16, stim 1.16.0, PyMatching 2.4.0; rustc 1.101.0 (4fe83d837 2026-12-22). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.80, best 0.52, worst 1.00.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.22 | 0.19 | 0.85 | 0.58 | 0.54 | 0.94 | 4% | yes |
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.40 | 0.37 | 0.93 | 1.13 | 1.07 | 0.95 | 3% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.80 | 0.78 | 0.97 | 2.28 | 2.24 | 0.98 | 1% | yes |
| 5 | 0.005 | 120 | 100000 | 1.67e-02 | 2.38 | 2.30 | 0.97 | 6.48 | 6.29 | 0.97 | 8% | yes |
| 5 | 0.01 | 120 | 62424 | 9.35e-02 | 5.80 | 5.34 | 0.92 | 14.94 | 13.92 | 0.93 | 2% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 1.46 | 1.19 | 0.82 | 4.03 | 3.53 | 0.88 | 13% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 2.85 | 2.50 | 0.88 | 8.10 | 7.30 | 0.90 | 1% | yes |
| 9 | 0.002 | 720 | 64344 | 1.71e-04 | 6.18 | 5.50 | 0.89 | 17.70 | 15.82 | 0.89 | 7% | yes |
| 9 | 0.005 | 720 | 17414 | 8.56e-03 | 21.27 | 18.29 | 0.86 | 56.91 | 47.67 | 0.84 | 5% | yes |
| 9 | 0.01 | 720 | 6597 | 1.49e-01 | 60.12 | 50.25 | 0.84 | 152.10 | 123.30 | 0.81 | 1% | yes |
| 13 | 0.0005 | 2184 | 71685 | 0 of 71685 | 5.25 | 3.91 | 0.74 | 14.49 | 11.61 | 0.80 | 7% | yes |
| 13 | 0.001 | 2184 | 37074 | 0 of 37074 | 10.20 | 8.16 | 0.80 | 31.70 | 24.41 | 0.77 | 3% | yes |
| 13 | 0.002 | 2184 | 17964 | 5.57e-05 | 22.04 | 18.55 | 0.84 | 67.00 | 51.16 | 0.76 | 5% | yes |
| 13 | 0.005 | 2184 | 4858 | 3.71e-03 | 77.95 | 63.66 | 0.82 | 218.56 | 165.37 | 0.76 | 5% | yes |
| 13 | 0.01 | 2184 | 1548 | 2.21e-01 | 257.08 | 205.03 | 0.80 | 631.56 | 480.91 | 0.76 | 4% | yes |
| 17 | 0.0005 | 4896 | 29105 | 0 of 29105 | 12.46 | 9.60 | 0.77 | 37.60 | 28.08 | 0.75 | 2% | yes |
| 17 | 0.001 | 4896 | 16109 | 0 of 16109 | 24.44 | 19.81 | 0.81 | 79.61 | 57.28 | 0.72 | 2% | yes |
| 17 | 0.002 | 4896 | 7232 | 0 of 7232 | 53.15 | 44.16 | 0.83 | 168.89 | 127.33 | 0.75 | 6% | yes |
| 17 | 0.005 | 4896 | 1980 | 2.53e-03 | 204.93 | 169.79 | 0.83 | 571.62 | 418.90 | 0.73 | 1% | yes |
| 17 | 0.01 | 4896 | 539 | 2.76e-01 | 744.20 | 598.63 | 0.80 | 1858.11 | 1392.48 | 0.75 | 2% | yes |
| 21 | 0.0005 | 9240 | 14995 | 0 of 14995 | 25.39 | 19.44 | 0.77 | 81.42 | 55.68 | 0.68 | 5% | yes |
| 21 | 0.001 | 9240 | 6764 | 0 of 6764 | 51.55 | 41.73 | 0.81 | 174.92 | 118.11 | 0.68 | 2% | yes |
| 21 | 0.002 | 9240 | 3329 | 0 of 3329 | 112.53 | 94.09 | 0.84 | 394.24 | 261.54 | 0.66 | 6% | yes |
| 21 | 0.005 | 9240 | 892 | 0 of 892 | 422.64 | 359.33 | 0.85 | 1251.82 | 888.84 | 0.71 | 3% | yes |
| 21 | 0.01 | 9240 | 236 | 3.43e-01 | 1711.92 | 1362.43 | 0.80 | 4313.25 | 3051.98 | 0.71 | 1% | yes |
| 25 | 0.0005 | 15600 | 7489 | 0 of 7489 | 46.58 | 34.69 | 0.74 | 166.24 | 101.80 | 0.61 | 7% | yes |
| 25 | 0.001 | 15600 | 3919 | 0 of 3919 | 92.50 | 75.52 | 0.82 | 345.49 | 219.90 | 0.64 | 8% | yes |
| 25 | 0.002 | 15600 | 1771 | 0 of 1771 | 218.83 | 183.62 | 0.84 | 795.87 | 508.84 | 0.64 | 4% | yes |
| 25 | 0.005 | 15600 | 490 | 0 of 490 | 808.27 | 660.04 | 0.82 | 2518.78 | 1676.27 | 0.67 | 4% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 3688.34 | 2779.56 | 0.75 | 8665.64 | 6132.00 | 0.71 | 5% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.77 | 0.72 | 0.93 | 2.18 | 2.04 | 0.93 | 2% | yes |
| 5 | 0.005 | 200 | 71645 | 1.22e-02 | 5.09 | 4.72 | 0.93 | 13.62 | 12.47 | 0.92 | 2% | yes |
| 9 | 0.001 | 1296 | 62311 | 0 of 62311 | 6.10 | 4.92 | 0.81 | 16.95 | 14.58 | 0.86 | 7% | yes |
| 9 | 0.005 | 1296 | 8110 | 5.18e-03 | 45.80 | 37.78 | 0.82 | 119.76 | 99.41 | 0.83 | 1% | yes |
| 13 | 0.001 | 4056 | 19323 | 0 of 19323 | 20.95 | 17.21 | 0.82 | 63.51 | 50.15 | 0.79 | 2% | yes |
| 13 | 0.005 | 4056 | 2388 | 8.38e-04 | 171.36 | 141.04 | 0.82 | 484.81 | 353.74 | 0.73 | 7% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.94 | 0.80 | 0.85 | 2.03 | 1.97 | 0.97 | 5% | yes |
| 25 | 0.01 | 624 | 39982 | 0 of 39982 | 9.45 | 9.48 | 1.00 | 22.66 | 21.38 | 0.94 | 28% | yes |
| 101 | 0.001 | 10200 | 19859 | 0 of 19859 | 18.83 | 14.45 | 0.77 | 48.85 | 35.27 | 0.72 | 4% | yes |
| 101 | 0.01 | 10200 | 1724 | 0 of 1724 | 215.98 | 187.83 | 0.87 | 632.41 | 458.96 | 0.73 | 5% | yes |
| 401 | 0.001 | 160800 | 555 | 0 of 555 | 691.58 | 514.17 | 0.74 | 1692.79 | 1098.79 | 0.65 | 14% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 8149.37 | 4772.54 | 0.59 | 22341.26 | 11708.75 | 0.52 | 23% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 3.5 | 1.4 | 0.6 | 0.4 |
| rotated surface code | 5 | 120 | correlated | 5.4 | 2.6 | 1.3 | 0.8 |
| rotated surface code | 9 | 720 | plain | 14.5 | 6.3 | 3.1 | 2.2 |
| rotated surface code | 9 | 720 | correlated | 29.1 | 15.2 | 9.9 | 4.0 |
| rotated surface code | 13 | 2184 | plain | 36.5 | 16.2 | 7.8 | 5.7 |
| rotated surface code | 13 | 2184 | correlated | 93.5 | 45.8 | 32.1 | 13.0 |
| rotated surface code | 17 | 4896 | plain | 70.7 | 32.8 | 16.6 | 11.3 |
| rotated surface code | 17 | 4896 | correlated | 211.5 | 103.2 | 74.6 | 28.5 |
| rotated surface code | 21 | 9240 | plain | 124.7 | 58.4 | 30.9 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 429.0 | 205.7 | 144.4 | 58.6 |
| rotated surface code | 25 | 15600 | plain | 200.8 | 99.0 | 52.2 | 32.4 |
| rotated surface code | 25 | 15600 | correlated | 733.1 | 358.1 | 248.8 | 101.0 |
| unrotated surface code | 5 | 200 | plain | 6.1 | 2.4 | 1.2 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 9.6 | 4.9 | 2.5 | 1.5 |
| unrotated surface code | 9 | 1296 | plain | 28.7 | 11.6 | 5.8 | 4.2 |
| unrotated surface code | 9 | 1296 | correlated | 57.3 | 28.6 | 19.1 | 8.5 |
| unrotated surface code | 13 | 4056 | plain | 70.1 | 30.8 | 15.3 | 11.1 |
| unrotated surface code | 13 | 4056 | correlated | 186.3 | 91.1 | 62.9 | 26.7 |
| repetition code | 25 | 624 | plain | 2.4 | 0.8 | 1.2 | 0.5 |
| repetition code | 25 | 624 | correlated | 3.7 | 1.6 | 1.7 | 1.0 |
| repetition code | 101 | 10200 | plain | 29.9 | 12.6 | 17.8 | 7.5 |
| repetition code | 101 | 10200 | correlated | 59.2 | 24.8 | 28.2 | 15.8 |
| repetition code | 401 | 160800 | plain | 554.4 | 213.7 | 284.7 | 121.0 |
| repetition code | 401 | 160800 | correlated | 1148.8 | 468.0 | 446.2 | 275.5 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 2.4 | 4.5 | 8.2 | 14.6 | 40.3 |
| 9 | 0.001 | correlated | 100000 | 6.8 | 12.7 | 20.6 | 29.9 | 79.5 |
| 9 | 0.005 | plain | 17414 | 16.7 | 28.9 | 47.4 | 76.0 | 123.9 |
| 9 | 0.005 | correlated | 17414 | 44.6 | 70.0 | 105.1 | 147.6 | 281.1 |
| 17 | 0.001 | plain | 16109 | 19.6 | 26.1 | 34.2 | 44.3 | 56.8 |
| 17 | 0.001 | correlated | 16109 | 56.8 | 74.3 | 93.0 | 113.7 | 159.9 |
| 17 | 0.005 | plain | 1980 | 161.9 | 209.8 | 307.3 | 416.1 | 448.9 |
| 17 | 0.005 | correlated | 1980 | 412.4 | 505.3 | 638.9 | 793.5 | 863.6 |
| 25 | 0.001 | plain | 3919 | 74.2 | 88.1 | 102.9 | 113.4 | 167.6 |
| 25 | 0.001 | correlated | 3919 | 221.5 | 259.2 | 300.5 | 360.4 | 545.8 |
| 25 | 0.005 | plain | 490 | 628.8 | 753.4 | 939.3 | 1210.6 | 1210.6 |
| 25 | 0.005 | correlated | 490 | 1707.9 | 1956.6 | 2277.5 | 2663.0 | 2663.0 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 24,398 | 1.00 |
| 0.001 | plain | 2 | 48,200 | 1.98 |
| 0.001 | plain | 4 | 57,834 | 2.37 |
| 0.001 | plain | 8 | 53,719 | 2.20 |
| 0.001 | correlated | 1 | 8,612 | 1.00 |
| 0.001 | correlated | 2 | 16,253 | 1.89 |
| 0.001 | correlated | 4 | 19,018 | 2.21 |
| 0.001 | correlated | 8 | 17,538 | 2.04 |
| 0.005 | plain | 1 | 2,855 | 1.00 |
| 0.005 | plain | 2 | 5,630 | 1.97 |
| 0.005 | plain | 4 | 7,420 | 2.60 |
| 0.005 | plain | 8 | 6,545 | 2.29 |
| 0.005 | correlated | 1 | 1,125 | 1.00 |
| 0.005 | correlated | 2 | 2,180 | 1.94 |
| 0.005 | correlated | 4 | 2,737 | 2.43 |
| 0.005 | correlated | 8 | 2,563 | 2.28 |
