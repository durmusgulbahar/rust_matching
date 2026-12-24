# rust_matching vs PyMatching: Linux aarch64

2026-12-24; 4 CPUs; Python 3.12.16, stim 1.16.0, PyMatching 2.4.0; rustc 1.101.0 (4fe83d837 2026-12-22). Made by `benches/detailed.py`.

Times are medians of the repeats; *spread* is (max − min) / median of the slower decoder's repeats. Ratio = rust_matching / PyMatching: below 1, rust_matching is faster.

## Summary

- 84 measurements; predictions identical in 84.
- Ratio: geometric mean 0.68, best 0.40, worst 0.94.

## Decoding: rotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.0005 | 120 | 100000 | 2.00e-05 | 0.16 | 0.12 | 0.78 | 0.38 | 0.34 | 0.90 | 4% | yes |
| 5 | 0.001 | 120 | 100000 | 2.30e-04 | 0.27 | 0.24 | 0.88 | 0.74 | 0.69 | 0.93 | 3% | yes |
| 5 | 0.002 | 120 | 100000 | 1.20e-03 | 0.55 | 0.51 | 0.92 | 1.56 | 1.46 | 0.94 | 1% | yes |
| 5 | 0.005 | 120 | 100000 | 1.61e-02 | 1.62 | 1.47 | 0.91 | 4.43 | 4.03 | 0.91 | 1% | yes |
| 5 | 0.01 | 120 | 96917 | 9.44e-02 | 3.81 | 3.37 | 0.88 | 9.99 | 8.91 | 0.89 | 1% | yes |
| 9 | 0.0005 | 720 | 100000 | 0 of 100000 | 1.10 | 0.79 | 0.72 | 2.75 | 2.26 | 0.82 | 1% | yes |
| 9 | 0.001 | 720 | 100000 | 0 of 100000 | 2.03 | 1.60 | 0.79 | 5.53 | 4.61 | 0.83 | 1% | yes |
| 9 | 0.002 | 720 | 88711 | 4.51e-05 | 4.22 | 3.45 | 0.82 | 11.72 | 9.85 | 0.84 | 1% | yes |
| 9 | 0.005 | 720 | 27251 | 8.99e-03 | 13.57 | 11.45 | 0.84 | 36.38 | 30.18 | 0.83 | 1% | yes |
| 9 | 0.01 | 720 | 10637 | 1.51e-01 | 38.13 | 31.70 | 0.83 | 95.98 | 78.59 | 0.82 | 0% | yes |
| 13 | 0.0005 | 2184 | 84447 | 0 of 84447 | 3.58 | 2.51 | 0.70 | 11.38 | 7.15 | 0.63 | 3% | yes |
| 13 | 0.001 | 2184 | 42769 | 0 of 42769 | 6.72 | 5.31 | 0.79 | 22.85 | 14.82 | 0.65 | 4% | yes |
| 13 | 0.002 | 2184 | 23895 | 0 of 23895 | 13.99 | 11.40 | 0.81 | 49.75 | 32.20 | 0.65 | 2% | yes |
| 13 | 0.005 | 2184 | 7529 | 3.98e-03 | 47.73 | 40.03 | 0.84 | 160.15 | 102.11 | 0.64 | 3% | yes |
| 13 | 0.01 | 2184 | 2571 | 2.22e-01 | 153.16 | 128.61 | 0.84 | 458.76 | 302.14 | 0.66 | 3% | yes |
| 17 | 0.0005 | 4896 | 28077 | 0 of 28077 | 8.85 | 5.99 | 0.68 | 34.36 | 17.81 | 0.52 | 10% | yes |
| 17 | 0.001 | 4896 | 18415 | 0 of 18415 | 16.62 | 12.43 | 0.75 | 76.87 | 37.12 | 0.48 | 8% | yes |
| 17 | 0.002 | 4896 | 9916 | 0 of 9916 | 34.57 | 27.32 | 0.79 | 176.01 | 80.35 | 0.46 | 10% | yes |
| 17 | 0.005 | 4896 | 3076 | 1.63e-03 | 121.41 | 97.62 | 0.80 | 511.54 | 253.86 | 0.50 | 9% | yes |
| 17 | 0.01 | 4896 | 910 | 2.93e-01 | 435.46 | 356.05 | 0.82 | 1455.11 | 833.82 | 0.57 | 1% | yes |
| 21 | 0.0005 | 9240 | 15480 | 0 of 15480 | 19.45 | 12.16 | 0.63 | 80.19 | 39.12 | 0.49 | 25% | yes |
| 21 | 0.001 | 9240 | 8417 | 0 of 8417 | 36.39 | 24.72 | 0.68 | 174.70 | 80.33 | 0.46 | 8% | yes |
| 21 | 0.002 | 9240 | 3714 | 0 of 3714 | 78.95 | 53.63 | 0.68 | 399.94 | 168.75 | 0.42 | 18% | yes |
| 21 | 0.005 | 9240 | 1259 | 1.59e-03 | 280.60 | 198.00 | 0.71 | 1180.21 | 551.35 | 0.47 | 5% | yes |
| 21 | 0.01 | 9240 | 340 | 3.76e-01 | 1097.57 | 776.48 | 0.71 | 3689.23 | 1909.65 | 0.52 | 5% | yes |
| 25 | 0.0005 | 15600 | 7381 | 0 of 7381 | 37.55 | 22.94 | 0.61 | 184.40 | 78.86 | 0.43 | 5% | yes |
| 25 | 0.001 | 15600 | 4697 | 0 of 4697 | 71.95 | 45.93 | 0.64 | 395.80 | 159.82 | 0.40 | 30% | yes |
| 25 | 0.002 | 15600 | 1920 | 0 of 1920 | 155.85 | 100.97 | 0.65 | 795.88 | 333.63 | 0.42 | 11% | yes |
| 25 | 0.005 | 15600 | 610 | 0 of 610 | 625.67 | 386.08 | 0.62 | 2594.39 | 1103.90 | 0.43 | 16% | yes |
| 25 | 0.01 | 15600 | 200 | 4.25e-01 | 2638.77 | 1703.59 | 0.65 | 7952.43 | 3949.17 | 0.50 | 8% | yes |

## Decoding: unrotated surface code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.001 | 200 | 100000 | 6.00e-05 | 0.53 | 0.46 | 0.86 | 1.45 | 1.33 | 0.92 | 1% | yes |
| 5 | 0.005 | 200 | 100000 | 1.22e-02 | 3.37 | 2.95 | 0.87 | 8.90 | 7.91 | 0.89 | 0% | yes |
| 9 | 0.001 | 1296 | 81627 | 0 of 81627 | 4.08 | 3.13 | 0.77 | 12.09 | 9.00 | 0.74 | 1% | yes |
| 9 | 0.005 | 1296 | 12392 | 5.08e-03 | 28.85 | 23.98 | 0.83 | 82.06 | 61.28 | 0.75 | 5% | yes |
| 13 | 0.001 | 4056 | 23804 | 0 of 23804 | 13.71 | 10.59 | 0.77 | 52.93 | 30.30 | 0.57 | 5% | yes |
| 13 | 0.005 | 4056 | 3653 | 2.46e-03 | 101.21 | 83.96 | 0.83 | 372.81 | 212.57 | 0.57 | 2% | yes |

## Decoding: repetition code

| d | p | detectors | shots | logical error rate | plain PyMatching µs | plain rust_matching µs | ratio | correlated PyMatching µs | correlated rust_matching µs | ratio | spread | identical |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | 0.001 | 624 | 100000 | 0 of 100000 | 0.76 | 0.50 | 0.66 | 1.51 | 1.26 | 0.84 | 1% | yes |
| 25 | 0.01 | 624 | 53294 | 0 of 53294 | 6.66 | 5.33 | 0.80 | 15.49 | 13.96 | 0.90 | 1% | yes |
| 101 | 0.001 | 10200 | 21430 | 0 of 21430 | 16.06 | 8.70 | 0.54 | 39.08 | 21.93 | 0.56 | 6% | yes |
| 101 | 0.01 | 10200 | 2531 | 0 of 2531 | 150.71 | 101.52 | 0.67 | 451.21 | 259.17 | 0.57 | 8% | yes |
| 401 | 0.001 | 160800 | 604 | 0 of 604 | 593.86 | 395.93 | 0.67 | 1529.26 | 789.09 | 0.52 | 11% | yes |
| 401 | 0.01 | 160800 | 200 | 0 of 200 | 7222.30 | 4064.44 | 0.56 | 19464.61 | 9942.21 | 0.51 | 26% | yes |

## Load time and memory

From model text to a ready decoder. Memory: peak of the process above an empty model's. Shown at the lowest p of each code and distance; p changes them little.

| code | d | detectors | mode | PyMatching ms | rust_matching ms | PyMatching MB | rust_matching MB |
|---|---|---|---|---|---|---|---|
| rotated surface code | 5 | 120 | plain | 3.0 | 0.9 | -0.2 | 0.5 |
| rotated surface code | 5 | 120 | correlated | 4.4 | 1.7 | -1.0 | 0.8 |
| rotated surface code | 9 | 720 | plain | 12.7 | 4.3 | 1.1 | 2.3 |
| rotated surface code | 9 | 720 | correlated | 24.9 | 10.1 | 7.7 | 4.2 |
| rotated surface code | 13 | 2184 | plain | 30.4 | 10.8 | 6.1 | 6.0 |
| rotated surface code | 13 | 2184 | correlated | 72.2 | 30.5 | 30.8 | 13.3 |
| rotated surface code | 17 | 4896 | plain | 60.1 | 21.9 | 15.1 | 11.8 |
| rotated surface code | 17 | 4896 | correlated | 182.5 | 68.6 | 73.1 | 29.0 |
| rotated surface code | 21 | 9240 | plain | 104.0 | 39.6 | 30.9 | 20.5 |
| rotated surface code | 21 | 9240 | correlated | 360.4 | 133.1 | 144.4 | 59.3 |
| rotated surface code | 25 | 15600 | plain | 166.6 | 64.4 | 50.0 | 33.4 |
| rotated surface code | 25 | 15600 | correlated | 613.3 | 229.1 | 247.7 | 102.0 |
| unrotated surface code | 5 | 200 | plain | 5.2 | 1.6 | -1.0 | 1.0 |
| unrotated surface code | 5 | 200 | correlated | 7.9 | 3.4 | 2.6 | 1.5 |
| unrotated surface code | 9 | 1296 | plain | 23.8 | 8.0 | 4.5 | 4.4 |
| unrotated surface code | 9 | 1296 | correlated | 47.2 | 19.3 | 17.7 | 8.7 |
| unrotated surface code | 13 | 4056 | plain | 59.6 | 20.8 | 15.5 | 11.6 |
| unrotated surface code | 13 | 4056 | correlated | 142.6 | 58.2 | 63.2 | 25.7 |
| repetition code | 25 | 624 | plain | 1.8 | 0.5 | 1.1 | 0.5 |
| repetition code | 25 | 624 | correlated | 2.8 | 0.9 | 0.5 | 1.0 |
| repetition code | 101 | 10200 | plain | 22.4 | 6.8 | 16.1 | 7.5 |
| repetition code | 101 | 10200 | correlated | 41.7 | 14.7 | 26.3 | 15.8 |
| repetition code | 401 | 160800 | plain | 355.8 | 112.6 | 286.6 | 126.1 |
| repetition code | 401 | 160800 | correlated | 795.1 | 255.9 | 452.1 | 277.6 |

## Latency per shot (rust_matching)

Rotated surface code, one thread. Microseconds.

| d | p | mode | shots | p50 | p90 | p99 | p99.9 | max |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.001 | plain | 100000 | 1.4 | 2.7 | 4.6 | 7.3 | 21.5 |
| 9 | 0.001 | correlated | 100000 | 4.2 | 7.8 | 12.5 | 17.9 | 34.7 |
| 9 | 0.005 | plain | 27251 | 10.4 | 17.6 | 29.6 | 44.2 | 71.5 |
| 9 | 0.005 | correlated | 27251 | 28.4 | 44.0 | 66.4 | 87.7 | 148.9 |
| 17 | 0.001 | plain | 18415 | 12.2 | 15.9 | 20.1 | 23.7 | 30.9 |
| 17 | 0.001 | correlated | 18415 | 36.8 | 47.5 | 58.4 | 67.1 | 84.8 |
| 17 | 0.005 | plain | 3076 | 94.6 | 122.8 | 163.3 | 209.1 | 307.2 |
| 17 | 0.005 | correlated | 3076 | 249.9 | 305.3 | 380.2 | 460.1 | 553.5 |
| 25 | 0.001 | plain | 4697 | 46.3 | 53.6 | 61.3 | 68.3 | 150.3 |
| 25 | 0.001 | correlated | 4697 | 160.1 | 184.6 | 207.5 | 229.8 | 374.7 |
| 25 | 0.005 | plain | 610 | 386.8 | 453.3 | 546.3 | 725.0 | 823.8 |
| 25 | 0.005 | correlated | 610 | 1139.4 | 1272.3 | 1450.4 | 1590.0 | 1590.3 |

## Threads (rust_matching)

Rotated surface code d = 21: the shots split across threads, one decoder clone each. Median of 3.

| p | mode | threads | shots/s | speedup |
|---|---|---|---|---|
| 0.001 | plain | 1 | 40,603 | 1.00 |
| 0.001 | plain | 2 | 79,653 | 1.96 |
| 0.001 | plain | 4 | 158,516 | 3.90 |
| 0.001 | plain | 8 | 137,854 | 3.40 |
| 0.001 | correlated | 1 | 12,163 | 1.00 |
| 0.001 | correlated | 2 | 24,485 | 2.01 |
| 0.001 | correlated | 4 | 44,238 | 3.64 |
| 0.001 | correlated | 8 | 37,818 | 3.11 |
| 0.005 | plain | 1 | 5,042 | 1.00 |
| 0.005 | plain | 2 | 9,924 | 1.97 |
| 0.005 | plain | 4 | 19,606 | 3.89 |
| 0.005 | plain | 8 | 16,167 | 3.21 |
| 0.005 | correlated | 1 | 1,817 | 1.00 |
| 0.005 | correlated | 2 | 3,570 | 1.96 |
| 0.005 | correlated | 4 | 7,004 | 3.85 |
| 0.005 | correlated | 8 | 6,116 | 3.37 |
