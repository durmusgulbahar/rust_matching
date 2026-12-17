# rust_matching vs PyMatching: Linux aarch64

2026-12-17; 4 CPUs; Python 3.12.16, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.69, best 0.43, worst 1.02.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 2.00e-05 | 0.19 | 0.17 | 0.86 | 0.48 | 0.47 | 0.98 | 2% | yes |
| 5 | 0.001 | 120 | 100000 | 2.30e-04 | 0.34 | 0.32 | 0.94 | 0.92 | 0.92 | 1.00 | 2% | yes |
| 5 | 0.002 | 120 | 100000 | 1.20e-03 | 0.66 | 0.66 | 1.00 | 1.87 | 1.88 | 1.01 | 1% | yes |
| 5 | 0.005 | 120 | 100000 | 1.61e-02 | 1.90 | 1.92 | 1.01 | 5.26 | 5.21 | 0.99 | 1% | yes |
| 5 | 0.01 | 120 | 80228 | 9.53e-02 | 4.45 | 4.52 | 1.02 | 11.85 | 11.65 | 0.98 | 0% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 1.26 | 1.01 | 0.80 | 4.34 | 2.91 | 0.67 | 1% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 2.36 | 2.01 | 0.85 | 8.60 | 5.88 | 0.68 | 2% | yes |
| 9 | 0.002 | 720 | 70345 | 9.95e-05 | 4.89 | 4.43 | 0.91 | 18.04 | 12.70 | 0.70 | 0% | yes |
| 9 | 0.005 | 720 | 22345 | 8.59e-03 | 15.96 | 15.47 | 0.97 | 53.70 | 40.29 | 0.75 | 1% | yes |
| 9 | 0.01 | 720 | 9053 | 1.58e-01 | 44.12 | 44.02 | 1.00 | 133.99 | 106.81 | 0.80 | 0% | yes |
| 13 | 0.0005 | 2184 | 74613 | 0 of 74613 | 4.59 | 3.13 | 0.68 | 18.09 | 9.99 | 0.55 | 9% | yes |
| 13 | 0.001 | 2184 | 32375 | 0 of 32375 | 8.68 | 6.48 | 0.75 | 36.79 | 20.24 | 0.55 | 3% | yes |
| 13 | 0.002 | 2184 | 18209 | 0 of 18209 | 18.48 | 14.64 | 0.79 | 80.51 | 43.97 | 0.55 | 1% | yes |
| 13 | 0.005 | 2184 | 5608 | 4.46e-03 | 65.84 | 54.96 | 0.83 | 271.92 | 145.45 | 0.53 | 2% | yes |
| 13 | 0.01 | 2184 | 1863 | 2.18e-01 | 216.05 | 180.74 | 0.84 | 712.54 | 430.57 | 0.60 | 1% | yes |
| 17 | 0.0005 | 4896 | 23704 | 0 of 23704 | 12.20 | 8.07 | 0.66 | 51.02 | 26.04 | 0.51 | 2% | yes |
| 17 | 0.001 | 4896 | 13641 | 0 of 13641 | 24.06 | 16.38 | 0.68 | 105.90 | 53.55 | 0.51 | 3% | yes |
| 17 | 0.002 | 4896 | 6118 | 0 of 6118 | 54.44 | 38.23 | 0.70 | 280.15 | 121.55 | 0.43 | 2% | yes |
| 17 | 0.005 | 4896 | 1774 | 3.38e-03 | 213.71 | 148.04 | 0.69 | 795.19 | 406.98 | 0.51 | 7% | yes |
| 17 | 0.01 | 4896 | 530 | 2.98e-01 | 766.72 | 543.20 | 0.71 | 2297.86 | 1303.05 | 0.57 | 1% | yes |
| 21 | 0.0005 | 9240 | 12137 | 0 of 12137 | 26.79 | 17.63 | 0.66 | 115.88 | 63.51 | 0.55 | 3% | yes |
| 21 | 0.001 | 9240 | 5611 | 0 of 5611 | 58.67 | 38.36 | 0.65 | 283.70 | 131.61 | 0.46 | 2% | yes |
| 21 | 0.002 | 9240 | 2307 | 0 of 2307 | 138.94 | 89.94 | 0.65 | 614.65 | 283.59 | 0.46 | 1% | yes |
| 21 | 0.005 | 9240 | 738 | 0 of 738 | 508.44 | 356.03 | 0.70 | 1971.81 | 977.59 | 0.50 | 2% | yes |
| 21 | 0.01 | 9240 | 200 | 3.70e-01 | 1751.23 | 1352.77 | 0.77 | 5684.54 | 3129.95 | 0.55 | 2% | yes |
| 25 | 0.0005 | 15600 | 5671 | 0 of 5671 | 54.33 | 37.81 | 0.70 | 278.98 | 126.43 | 0.45 | 3% | yes |
| 25 | 0.001 | 15600 | 2708 | 0 of 2708 | 121.89 | 89.41 | 0.73 | 618.63 | 272.50 | 0.44 | 6% | yes |
| 25 | 0.002 | 15600 | 1138 | 0 of 1138 | 297.62 | 206.56 | 0.69 | 1279.21 | 622.15 | 0.49 | 3% | yes |
| 25 | 0.005 | 15600 | 334 | 2.99e-03 | 1014.74 | 757.46 | 0.75 | 4269.17 | 2022.61 | 0.47 | 4% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 3984.34 | 3174.84 | 0.80 | 11722.46 | 6697.62 | 0.57 | 2% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 6.00e-05 | 0.64 | 0.60 | 0.94 | 1.81 | 1.72 | 0.95 | 1% | yes |
| 5 | 0.005 | 200 | 94030 | 1.32e-02 | 3.91 | 3.85 | 0.98 | 10.82 | 10.30 | 0.95 | 0% | yes |
| 9 | 0.001 | 1296 | 60201 | 0 of 60201 | 4.87 | 4.04 | 0.83 | 19.41 | 11.90 | 0.61 | 2% | yes |
| 9 | 0.005 | 1296 | 9502 | 5.05e-03 | 35.43 | 32.41 | 0.91 | 126.28 | 83.45 | 0.66 | 0% | yes |
| 13 | 0.001 | 4056 | 18614 | 0 of 18614 | 20.20 | 13.90 | 0.69 | 83.94 | 45.61 | 0.54 | 2% | yes |
| 13 | 0.005 | 4056 | 2252 | 4.44e-04 | 183.97 | 122.73 | 0.67 | 651.79 | 329.19 | 0.51 | 2% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.88 | 0.65 | 0.73 | 2.02 | 1.69 | 0.84 | 2% | yes |
| 25 | 0.01 | 624 | 43890 | 0 of 43890 | 7.95 | 6.85 | 0.86 | 20.46 | 18.12 | 0.89 | 1% | yes |
| 101 | 0.001 | 10200 | 15256 | 0 of 15256 | 23.64 | 12.72 | 0.54 | 55.63 | 34.00 | 0.61 | 1% | yes |
| 101 | 0.01 | 10200 | 1105 | 0 of 1105 | 302.89 | 204.01 | 0.67 | 856.56 | 518.57 | 0.61 | 2% | yes |
| 401 | 0.001 | 160800 | 376 | 0 of 376 | 927.35 | 533.90 | 0.58 | 2670.60 | 1584.76 | 0.59 | 11% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 9155.42 | 5373.79 | 0.59 | 27403.82 | 13136.12 | 0.48 | 6% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 3.9 | 1.2 | -0.7 | 0.5 |
| rotated surface code | 5 | 120 | correlated | 5.7 | 2.2 | 0.0 | 0.8 |
| rotated surface code | 9 | 720 | plain | 17.2 | 5.6 | 2.8 | 2.3 |
| rotated surface code | 9 | 720 | correlated | 33.0 | 12.9 | 9.3 | 4.1 |
| rotated surface code | 13 | 2184 | plain | 41.0 | 14.4 | 8.1 | 6.0 |
| rotated surface code | 13 | 2184 | correlated | 104.0 | 39.6 | 33.0 | 13.3 |
| rotated surface code | 17 | 4896 | plain | 81.7 | 29.0 | 16.7 | 11.8 |
| rotated surface code | 17 | 4896 | correlated | 230.4 | 90.2 | 75.4 | 29.0 |
| rotated surface code | 21 | 9240 | plain | 140.1 | 52.0 | 29.7 | 20.4 |
| rotated surface code | 21 | 9240 | correlated | 486.3 | 174.1 | 144.2 | 56.1 |
| rotated surface code | 25 | 15600 | plain | 227.9 | 86.0 | 52.2 | 33.4 |
| rotated surface code | 25 | 15600 | correlated | 849.0 | 302.3 | 248.9 | 97.4 |
| unrotated surface code | 5 | 200 | plain | 6.7 | 2.2 | 0.1 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 10.4 | 4.0 | 1.4 | 1.5 |
| unrotated surface code | 9 | 1296 | plain | 31.8 | 10.5 | 5.0 | 4.4 |
| unrotated surface code | 9 | 1296 | correlated | 64.0 | 25.0 | 17.6 | 8.7 |
| unrotated surface code | 13 | 4056 | plain | 80.2 | 27.9 | 15.5 | 11.6 |
| unrotated surface code | 13 | 4056 | correlated | 194.9 | 77.9 | 61.7 | 25.7 |
| repetition code | 25 | 624 | plain | 2.4 | 0.7 | 1.9 | 0.5 |
| repetition code | 25 | 624 | correlated | 3.9 | 1.3 | 0.5 | 1.0 |
| repetition code | 101 | 10200 | plain | 29.4 | 9.1 | 18.8 | 7.5 |
| repetition code | 101 | 10200 | correlated | 56.0 | 19.6 | 28.2 | 15.6 |
| repetition code | 401 | 160800 | plain | 527.3 | 154.1 | 287.4 | 126.0 |
| repetition code | 401 | 160800 | correlated | 1134.3 | 356.4 | 450.8 | 277.6 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.8 | 3.5 | 6.0 | 9.6 | 57.1 |
| 9 | 0.001 | correlated | 100000 | 5.4 | 10.1 | 16.2 | 23.3 | 50.9 |
| 9 | 0.005 | plain | 22345 | 14.0 | 24.2 | 39.3 | 58.6 | 93.3 |
| 9 | 0.005 | correlated | 22345 | 37.6 | 59.5 | 88.6 | 118.8 | 168.9 |
| 17 | 0.001 | plain | 13641 | 16.7 | 22.2 | 29.0 | 36.9 | 52.0 |
| 17 | 0.001 | correlated | 13641 | 55.8 | 72.3 | 90.9 | 107.6 | 129.7 |
| 17 | 0.005 | plain | 1774 | 140.1 | 181.0 | 246.0 | 327.3 | 388.3 |
| 17 | 0.005 | correlated | 1774 | 415.0 | 499.4 | 601.6 | 696.5 | 795.2 |
| 25 | 0.001 | plain | 2708 | 83.1 | 97.9 | 115.3 | 126.4 | 134.0 |
| 25 | 0.001 | correlated | 2708 | 275.2 | 320.0 | 362.7 | 390.6 | 412.9 |
| 25 | 0.005 | plain | 334 | 731.0 | 846.0 | 1019.2 | 1154.0 | 1154.0 |
| 25 | 0.005 | correlated | 334 | 1999.6 | 2219.3 | 2563.6 | 3207.4 | 3207.4 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 26,250 | 1.00 |
| 0.001 | plain | 2 | 49,329 | 1.88 |
| 0.001 | plain | 4 | 89,867 | 3.42 |
| 0.001 | plain | 8 | 81,417 | 3.10 |
| 0.001 | correlated | 1 | 7,660 | 1.00 |
| 0.001 | correlated | 2 | 14,226 | 1.86 |
| 0.001 | correlated | 4 | 26,706 | 3.49 |
| 0.001 | correlated | 8 | 24,834 | 3.24 |
| 0.005 | plain | 1 | 2,751 | 1.00 |
| 0.005 | plain | 2 | 5,304 | 1.93 |
| 0.005 | plain | 4 | 10,298 | 3.74 |
| 0.005 | plain | 8 | 9,421 | 3.42 |
| 0.005 | correlated | 1 | 1,047 | 1.00 |
| 0.005 | correlated | 2 | 2,078 | 1.98 |
| 0.005 | correlated | 4 | 3,789 | 3.62 |
| 0.005 | correlated | 8 | 3,623 | 3.46 |
