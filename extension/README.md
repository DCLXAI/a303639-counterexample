# Extension of the search to 3*10^12 (December 2026)

An exhaustive search of every n with 2*10^9 <= n < 3*10^12 found four more n with
a(n) = 0. Together with n = 800,322,180 they are the only exceptions with
1 < n < 3*10^12 (NOTE.md, Proposition 3).

| n | pairs K(n) | free pairs F(n) | certificate |
|---:|---:|---:|---|
| 800,322,180 | 136 | 30 | [`../certificates/certificates.json`](../certificates/certificates.json) |
| 29,828,941,947 | 189 | 52 | [`certificates/certificates_29828941947.json`](certificates/certificates_29828941947.json) |
| 367,705,314,396 | 230 | 60 | [`certificates/certificates_367705314396.json`](certificates/certificates_367705314396.json) |
| 609,055,593,159 | 231 | 62 | [`certificates/certificates_609055593159.json`](certificates/certificates_609055593159.json) |
| 941,804,542,812 | 231 | 54 | [`certificates/certificates_941804542812.json`](certificates/certificates_941804542812.json) |

K(n) counts the pairs (c, d), c <= d, with B(c) + B(d) <= n, where B(k) = C(2k+1, k).
F(n) counts those not excluded by residues alone (the classes of Lemma 4.1, NOTE.md §4.2).

## Each of them has a(n) = 0

```
for f in extension/certificates/*.json; do python3 extension/check_certificates.py "$f"; done
```

`check_certificates.py` uses only the Python standard library and works for any n. It
re-derives the pair list from n, so a missing pair is caught, and for every pair it checks
that p is prime (by trial division), that p == 3 (mod 4), that e is odd and that p^e
divides r = n - B(c) - B(d) exactly. By Fermat's two-squares theorem no such r is a sum
of two squares. The file format is that of `certificates/certificates.json`, which this
checker also accepts. It rejects a missing or repeated pair, a wrong count, a wrong n, a
wrong prime and a wrong exponent. The 881 new certificates check in well under a second.

`enumerate_check.c` reaches the same conclusion without factoring anything: for each pair
it runs through a and tests whether n - B(c) - B(d) - a^2 is a perfect square.

```
$ gcc -O3 -o enumerate_check extension/enumerate_check.c -lm
$ ./enumerate_check 29828941946 29828941947 29828941948
n=29828941946  pairs 189, pairs leaving a sum of two squares 44
n=29828941947  pairs 189, pairs leaving a sum of two squares 0
n=29828941948  pairs 189, pairs leaving a sum of two squares 27
```

## There are no others below 3*10^12

Two search programs were written for the extension. They share no code with each other or
with `searcher/search.c`, though both were written by Claude in the same session.

- `search_segment.c` works through segments of 2^30. It marks the sums of two squares in a
  bitmap and ORs in the 55 shifts B(c) + B(d) <= 2*10^5. Every n still uncovered is decided
  against the larger shifts by complete trial division.
- `search_range.c` works through blocks of 2^22 and applies the shifts up to 2,704,156
  (= 2*B(11)) by OR-ing shifted copies of the bitmap. What is left is tested against the
  larger shifts by trial division by small primes and then Miller-Rabin with bases 2 to 17,
  which is deterministic below 3.4*10^14. An n with no representation found is re-checked
  against every shift by complete trial division before it is reported.

| range | `search_segment.c` | `search_range.c` | exceptions |
|---|:---:|:---:|---|
| [2, 2*10^9) | | yes (and `searcher/search.c`) | 800,322,180 |
| [2*10^9, 3*10^11) | yes | yes | 29,828,941,947 |
| [3*10^11, 3*10^12) | | yes | 367,705,314,396, 609,055,593,159, 941,804,542,812 |

n = 3*10^12 itself was not searched. Every run's RANGE and EXCEPTION lines are in
[`search_log.txt`](search_log.txt). Single-threaded on a cloud machine,
`search_segment.c` took 53 minutes for [2*10^9, 3*10^11) and `search_range.c` about two
minutes per 10^11.

Two further checks:

- **Same uncovered sets.** In check mode, `./search_range LO HI CAP` lists the n that the
  shifts <= CAP leave uncovered, and `crosscheck_factoring.c` lists them by trial division
  alone. Eight windows between 4*10^6 and 10^13, with caps from 600 to 2,704,156, gave
  identical lists.
- **Known answers.** `search_range.c` re-finds 800,322,180 on [2, 2*10^9) and each new
  exception in a window of n +- 5*10^6. CI runs the window checks.

```
gcc -O3 -o search_range extension/search_range.c -lm
./search_range 2 2000000000                 # 2 s: EXCEPTION 800322180
./search_range 300000000000 400000000000    # about 2 min: EXCEPTION 367705314396
```

## How many to expect (NOTE.md §4.4)

`model.c` samples n uniformly in each interval and averages the probability that every
pair fails. Each pair starts from the Landau-Ramanujan density of sums of two squares and
gets the exact local factor at 2 (the odd part of r must be 1 mod 4) and at every prime
p == 3 (mod 4) up to 131 (p must not divide r exactly once). The sampler is seeded, so the
output below is reproducible; +- is one standard error of the Monte Carlo mean.

```
$ gcc -O3 -o model extension/model.c -lm
$ ./model 20000000 1.0 0 1e8 2e9 1e10 5.1e10 1e11 3e11 1e12 3e12 1e13    # about 8 min
[1e+08,2e+09) mean P 5.891e-11 +- 6.6e-12  expected 0.1119 +- 0.013  (largest single-sample share 0.08)  (already searched)
[2e+09,1e+10) mean P 2.025e-11 +- 3.1e-12  expected 0.162 +- 0.025  (largest single-sample share 0.10)
[1e+10,5.1e+10) mean P 6.398e-12 +- 5.3e-13  expected 0.2623 +- 0.022  (largest single-sample share 0.04)
[5.1e+10,1e+11) mean P 4.061e-12 +- 4.3e-13  expected 0.199 +- 0.021  (largest single-sample share 0.08)
[1e+11,3e+11) mean P 3.565e-12 +- 5.1e-13  expected 0.7131 +- 0.1  (largest single-sample share 0.09)
[3e+11,1e+12) mean P 2.474e-12 +- 9.5e-13  expected 1.732 +- 0.67  (largest single-sample share 0.34)
[1e+12,3e+12) mean P 6.658e-13 +- 1.1e-13  expected 1.332 +- 0.22  (largest single-sample share 0.12)
[3e+12,1e+13) mean P 1.407e-13 +- 1.5e-14  expected 0.9848 +- 0.1  (largest single-sample share 0.05)
sum from 2e9: 5.384
```

| interval | expected | found |
|---|---:|---:|
| [10^8, 2*10^9) | 0.11 +- 0.01 | 1 |
| [2*10^9, 10^10) | 0.16 +- 0.03 | 0 |
| [10^10, 5.1*10^10) | 0.26 +- 0.02 | 1 |
| [5.1*10^10, 10^11) | 0.20 +- 0.02 | 0 |
| [10^11, 3*10^11) | 0.71 +- 0.10 | 0 |
| [3*10^11, 10^12) | 1.73 +- 0.67 | 3 |
| [10^12, 3*10^12) | 1.33 +- 0.22 | 0 |
| [3*10^12, 10^13) | 0.98 +- 0.10 | not searched |
| **[2*10^9, 3*10^12)** | **4.40 +- 0.71** | **4** |

The total is less certain than its standard error suggests. A smaller run gives less for
the same range:

```
$ ./model 3000000 1.0 0 1e8 2e9 3e11 1e12 3e12 1e13
[1e+08,2e+09) mean P 8.591e-11 +- 3.4e-11  expected 0.1632 +- 0.065  (largest single-sample share 0.38)  (already searched)
[2e+09,3e+11) mean P 4.038e-12 +- 8.6e-13  expected 1.203 +- 0.26  (largest single-sample share 0.18)
[3e+11,1e+12) mean P 1.027e-12 +- 1.7e-13  expected 0.7192 +- 0.12  (largest single-sample share 0.10)
[1e+12,3e+12) mean P 3.445e-13 +- 6.1e-14  expected 0.6891 +- 0.12  (largest single-sample share 0.15)
[3e+12,1e+13) mean P 1.144e-13 +- 2.1e-14  expected 0.8011 +- 0.15  (largest single-sample share 0.13)
sum from 2e9: 3.412
```

Here [2*10^9, 3*10^12) gets 2.61 instead of 4.40. The average is carried by rare,
heavily obstructed n (see the largest single-sample share), so it converges slowly and the
standard errors are themselves uncertain. Under either run four exceptions is an
unremarkable count: P(X >= 4) = 0.27 and 0.64 for a Poisson count.

The model can be tested against a number the search counts exactly: how many n the shifts
<= 2*10^5 leave uncovered, which are the survivors of `search_segment.c`.

```
$ ./model 3000000 1.0 200000
[1e+08,4e+08) mean P 2.547e-05 +- 5.7e-07  expected 7641 +- 1.7e+02  (largest single-sample share 0.01)  (already searched)
[4e+08,2e+09) mean P 4.097e-05 +- 7.1e-07  expected 6.556e+04 +- 1.1e+03  (largest single-sample share 0.01)  (already searched)
[2e+09,1e+10) mean P 6.239e-05 +- 6.6e-07  expected 4.991e+05 +- 5.3e+03  (largest single-sample share 0.00)
[1e+10,5.1e+10) mean P 9.287e-05 +- 9.7e-07  expected 3.808e+06 +- 4e+04  (largest single-sample share 0.00)
[5.1e+10,1e+11) mean P 1.121e-04 +- 9.4e-07  expected 5.494e+06 +- 4.6e+04  (largest single-sample share 0.00)
[1e+11,3e+11) mean P 1.367e-04 +- 1.0e-06  expected 2.734e+07 +- 2e+05  (largest single-sample share 0.00)
[3e+11,1e+12) mean P 1.711e-04 +- 1.1e-06  expected 1.198e+08 +- 7.8e+05  (largest single-sample share 0.00)
[1e+12,1e+13) mean P 2.417e-04 +- 1.3e-06  expected 2.175e+09 +- 1.2e+07  (largest single-sample share 0.00)
[1e+13,1e+14) mean P 3.423e-04 +- 1.6e-06  expected 3.081e+10 +- 1.4e+08  (largest single-sample share 0.00)
sum from 2e9: 3.314e+10
```

| interval | model | counted by `search_segment.c` |
|---|---:|---:|
| [2*10^9, 5.1*10^10) | 4.31 million | 4,169,415 |
| [5.1*10^10, 10^11) | 5.49 million | 5,414,849 |
| [10^11, 3*10^11) | 27.3 million | 26,797,897 |

## Files

- `certificates/certificates_<n>.json`: one certificate per qualifying pair, for each new n
- `check_certificates.py`: checker for any n, standard library only
- `search_segment.c`, `search_range.c`: the two search programs
- `crosscheck_factoring.c`: trial-division check of the check mode of `search_range.c`
- `enumerate_check.c`: check of single n without factoring
- `model.c`: the heuristic model of NOTE.md §4.4
- `search_log.txt`: output of every search run and cross-check

## Provenance

The searches, certificates, programs and model were produced by Anthropic's Claude working
with SU (Sunsu Jeong) on 23 December 2026. As for the rest of the repository, mathematical
responsibility rests with the human author (NOTE.md §6.4).
