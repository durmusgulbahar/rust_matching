# rust_matching vs PyMatching: Linux x86_64

2026-12-17; 4 CPUs; Python 3.12.16, stim 1.16.0, PyMatching 2.4.0; rustc 1.100.1 (20ddd0171 2026-11-25). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.83, best 0.37, worst 1.09.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 0 of 100000 | 0.14 | 0.11 | 0.82 | 0.35 | 0.35 | 0.98 | 5% | yes |
| 5 | 0.001 | 120 | 100000 | 1.10e-04 | 0.26 | 0.24 | 0.94 | 0.68 | 0.73 | 1.07 | 3% | yes |
| 5 | 0.002 | 120 | 100000 | 1.14e-03 | 0.53 | 0.56 | 1.05 | 1.52 | 1.56 | 1.03 | 4% | yes |
| 5 | 0.005 | 120 | 100000 | 1.67e-02 | 1.65 | 1.76 | 1.07 | 4.29 | 4.41 | 1.03 | 4% | yes |
| 5 | 0.01 | 120 | 77519 | 9.44e-02 | 4.16 | 4.32 | 1.04 | 10.40 | 11.37 | 1.09 | 6% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 0.94 | 0.83 | 0.88 | 2.46 | 2.34 | 0.95 | 7% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 1.77 | 1.70 | 0.96 | 5.18 | 4.92 | 0.95 | 6% | yes |
| 9 | 0.002 | 720 | 92990 | 8.60e-05 | 4.13 | 3.92 | 0.95 | 11.31 | 10.73 | 0.95 | 13% | yes |
| 9 | 0.005 | 720 | 24904 | 9.44e-03 | 14.78 | 14.57 | 0.99 | 38.81 | 36.25 | 0.93 | 12% | yes |
| 9 | 0.01 | 720 | 9291 | 1.51e-01 | 44.17 | 43.82 | 0.99 | 106.26 | 103.58 | 0.97 | 8% | yes |
| 13 | 0.0005 | 2184 | 100000 | 0 of 100000 | 3.15 | 2.43 | 0.77 | 8.21 | 7.33 | 0.89 | 8% | yes |
| 13 | 0.001 | 2184 | 56952 | 0 of 56952 | 6.37 | 5.44 | 0.85 | 17.60 | 15.00 | 0.85 | 12% | yes |
| 13 | 0.002 | 2184 | 27610 | 0 of 27610 | 13.85 | 12.24 | 0.88 | 38.88 | 34.70 | 0.89 | 6% | yes |
| 13 | 0.005 | 2184 | 7244 | 4.69e-03 | 51.49 | 49.31 | 0.96 | 132.33 | 122.61 | 0.93 | 10% | yes |
| 13 | 0.01 | 2184 | 2250 | 2.19e-01 | 177.16 | 170.34 | 0.96 | 419.85 | 404.50 | 0.96 | 5% | yes |
| 17 | 0.0005 | 4896 | 46946 | 0 of 46946 | 8.01 | 5.96 | 0.74 | 21.32 | 16.97 | 0.80 | 4% | yes |
| 17 | 0.001 | 4896 | 24822 | 0 of 24822 | 15.54 | 12.45 | 0.80 | 42.83 | 36.17 | 0.84 | 4% | yes |
| 17 | 0.002 | 4896 | 11099 | 0 of 11099 | 32.58 | 28.18 | 0.86 | 94.27 | 82.94 | 0.88 | 7% | yes |
| 17 | 0.005 | 4896 | 3015 | 1.33e-03 | 135.08 | 121.52 | 0.90 | 342.36 | 289.85 | 0.85 | 10% | yes |
| 17 | 0.01 | 4896 | 792 | 2.78e-01 | 507.31 | 485.78 | 0.96 | 1189.03 | 1065.89 | 0.90 | 5% | yes |
| 21 | 0.0005 | 9240 | 23223 | 0 of 23223 | 15.46 | 11.78 | 0.76 | 48.00 | 33.62 | 0.70 | 5% | yes |
| 21 | 0.001 | 9240 | 12001 | 0 of 12001 | 30.08 | 24.86 | 0.83 | 115.85 | 70.79 | 0.61 | 22% | yes |
| 21 | 0.002 | 9240 | 5269 | 0 of 5269 | 70.87 | 58.56 | 0.83 | 251.73 | 165.60 | 0.66 | 13% | yes |
| 21 | 0.005 | 9240 | 1457 | 0 of 1457 | 282.43 | 258.23 | 0.91 | 1044.54 | 641.36 | 0.61 | 9% | yes |
| 21 | 0.01 | 9240 | 313 | 3.77e-01 | 1314.50 | 1176.23 | 0.89 | 3472.50 | 2490.69 | 0.72 | 16% | yes |
| 25 | 0.0005 | 15600 | 8636 | 0 of 8636 | 30.17 | 22.64 | 0.75 | 122.58 | 66.08 | 0.54 | 19% | yes |
| 25 | 0.001 | 15600 | 5174 | 0 of 5174 | 58.43 | 44.92 | 0.77 | 252.46 | 145.97 | 0.58 | 11% | yes |
| 25 | 0.002 | 15600 | 2693 | 0 of 2693 | 129.00 | 102.75 | 0.80 | 534.88 | 317.27 | 0.59 | 8% | yes |
| 25 | 0.005 | 15600 | 728 | 1.37e-03 | 615.67 | 456.84 | 0.74 | 1869.42 | 1178.17 | 0.63 | 18% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2584.85 | 2150.70 | 0.83 | 6197.76 | 5130.53 | 0.83 | 19% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 7.00e-05 | 0.51 | 0.49 | 0.95 | 1.39 | 1.42 | 1.02 | 21% | yes |
| 5 | 0.005 | 200 | 100000 | 1.18e-02 | 3.63 | 3.73 | 1.03 | 9.47 | 9.32 | 0.98 | 3% | yes |
| 9 | 0.001 | 1296 | 93288 | 0 of 93288 | 3.82 | 3.36 | 0.88 | 10.77 | 9.69 | 0.90 | 10% | yes |
| 9 | 0.005 | 1296 | 11485 | 4.01e-03 | 31.52 | 30.73 | 0.97 | 80.21 | 75.72 | 0.94 | 10% | yes |
| 13 | 0.001 | 4056 | 29589 | 0 of 29589 | 13.70 | 11.07 | 0.81 | 37.32 | 31.47 | 0.84 | 21% | yes |
| 13 | 0.005 | 4056 | 3529 | 1.13e-03 | 113.93 | 105.95 | 0.93 | 295.21 | 256.62 | 0.87 | 6% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.59 | 0.47 | 0.80 | 1.19 | 1.20 | 1.01 | 50% | yes |
| 25 | 0.01 | 624 | 59161 | 0 of 59161 | 6.05 | 5.92 | 0.98 | 13.80 | 14.08 | 1.02 | 6% | yes |
| 101 | 0.001 | 10200 | 32909 | 0 of 32909 | 11.39 | 8.16 | 0.72 | 25.81 | 20.58 | 0.80 | 11% | yes |
| 101 | 0.01 | 10200 | 3080 | 0 of 3080 | 120.62 | 107.52 | 0.89 | 304.93 | 250.68 | 0.82 | 4% | yes |
| 401 | 0.001 | 160800 | 744 | 0 of 744 | 498.31 | 191.70 | 0.38 | 1292.15 | 579.75 | 0.45 | 30% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 5176.54 | 2423.77 | 0.47 | 18508.72 | 6822.09 | 0.37 | 19% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 2.1 | 0.8 | 0.8 | 0.4 |
| rotated surface code | 5 | 120 | correlated | 3.8 | 1.7 | 1.4 | 0.7 |
| rotated surface code | 9 | 720 | plain | 9.1 | 3.8 | 3.1 | 2.2 |
| rotated surface code | 9 | 720 | correlated | 19.1 | 9.2 | 9.7 | 4.1 |
| rotated surface code | 13 | 2184 | plain | 21.6 | 8.9 | 7.7 | 5.8 |
| rotated surface code | 13 | 2184 | correlated | 54.9 | 26.4 | 32.3 | 13.1 |
| rotated surface code | 17 | 4896 | plain | 44.7 | 19.0 | 16.6 | 11.4 |
| rotated surface code | 17 | 4896 | correlated | 140.8 | 62.5 | 74.7 | 28.7 |
| rotated surface code | 21 | 9240 | plain | 80.6 | 34.3 | 30.8 | 19.8 |
| rotated surface code | 21 | 9240 | correlated | 321.7 | 131.9 | 144.3 | 56.2 |
| rotated surface code | 25 | 15600 | plain | 140.1 | 60.0 | 52.3 | 32.3 |
| rotated surface code | 25 | 15600 | correlated | 628.2 | 242.6 | 248.6 | 96.6 |
| unrotated surface code | 5 | 200 | plain | 3.8 | 1.5 | 1.3 | 0.9 |
| unrotated surface code | 5 | 200 | correlated | 6.4 | 3.0 | 2.7 | 1.6 |
| unrotated surface code | 9 | 1296 | plain | 17.9 | 6.7 | 6.0 | 4.3 |
| unrotated surface code | 9 | 1296 | correlated | 37.1 | 17.6 | 19.1 | 8.5 |
| unrotated surface code | 13 | 4056 | plain | 44.1 | 17.9 | 15.5 | 11.2 |
| unrotated surface code | 13 | 4056 | correlated | 119.7 | 54.1 | 63.1 | 25.3 |
| repetition code | 25 | 624 | plain | 1.6 | 0.5 | 1.2 | 0.6 |
| repetition code | 25 | 624 | correlated | 2.6 | 1.0 | 1.7 | 1.0 |
| repetition code | 101 | 10200 | plain | 21.0 | 7.3 | 17.9 | 7.7 |
| repetition code | 101 | 10200 | correlated | 37.7 | 16.4 | 27.9 | 15.6 |
| repetition code | 401 | 160800 | plain | 397.7 | 119.7 | 284.7 | 115.3 |
| repetition code | 401 | 160800 | correlated | 866.5 | 317.8 | 446.2 | 275.5 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.5 | 3.0 | 5.8 | 10.3 | 84.4 |
| 9 | 0.001 | correlated | 100000 | 4.4 | 8.6 | 14.8 | 22.5 | 138.0 |
| 9 | 0.005 | plain | 24904 | 12.7 | 23.1 | 38.7 | 61.2 | 109.0 |
| 9 | 0.005 | correlated | 24904 | 33.1 | 55.0 | 84.5 | 121.0 | 179.4 |
| 17 | 0.001 | plain | 24822 | 12.1 | 16.7 | 23.0 | 30.6 | 55.7 |
| 17 | 0.001 | correlated | 24822 | 35.4 | 47.2 | 60.6 | 73.8 | 93.6 |
| 17 | 0.005 | plain | 3015 | 117.7 | 160.0 | 263.3 | 526.2 | 620.7 |
| 17 | 0.005 | correlated | 3015 | 283.9 | 358.2 | 455.6 | 618.8 | 875.9 |
| 25 | 0.001 | plain | 5174 | 43.5 | 53.1 | 65.3 | 78.6 | 124.7 |
| 25 | 0.001 | correlated | 5174 | 133.6 | 160.1 | 193.0 | 281.9 | 359.8 |
| 25 | 0.005 | plain | 728 | 463.6 | 558.4 | 679.0 | 743.9 | 819.6 |
| 25 | 0.005 | correlated | 728 | 1191.8 | 1392.5 | 1752.1 | 2387.3 | 2650.0 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 40,351 | 1.00 |
| 0.001 | plain | 2 | 78,444 | 1.94 |
| 0.001 | plain | 4 | 104,447 | 2.59 |
| 0.001 | plain | 8 | 93,202 | 2.31 |
| 0.001 | correlated | 1 | 12,944 | 1.00 |
| 0.001 | correlated | 2 | 24,760 | 1.91 |
| 0.001 | correlated | 4 | 32,211 | 2.49 |
| 0.001 | correlated | 8 | 26,483 | 2.05 |
| 0.005 | plain | 1 | 3,967 | 1.00 |
| 0.005 | plain | 2 | 7,586 | 1.91 |
| 0.005 | plain | 4 | 9,895 | 2.49 |
| 0.005 | plain | 8 | 9,049 | 2.28 |
| 0.005 | correlated | 1 | 1,468 | 1.00 |
| 0.005 | correlated | 2 | 2,812 | 1.92 |
| 0.005 | correlated | 4 | 3,828 | 2.61 |
| 0.005 | correlated | 8 | 3,360 | 2.29 |
