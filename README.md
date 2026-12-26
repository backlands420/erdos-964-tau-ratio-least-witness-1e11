# Erdős #964 — least n with τ(n+1)/τ(n) = p/q, extended from n ≤ 10^8 to n ≤ 10^11

Finite computational partial result for Erdős problem #964 (is τ(n+1)/τ(n) everywhere dense in (0,∞)? Eberhard 2025: yes, every positive rational occurs; the problem is settled). This repository does **not** solve anything and claims no prize. It extends the exact least-witness table of David Balsa (erdos-964-tau-ratio-least-witness, reduced p,q ≤ 100, n ≤ 10^8) by three decades.

## Results (exact)

For every reduced pair p/q with 1 ≤ p,q ≤ 100 (6,087 ratios) the least n ≤ 10^11 with τ(n+1)/τ(n) = p/q, with τ(n) and τ(n+1), is in `data/results964_to_1e11.csv` (1,811 ratios occur; the table at n ≤ 10^10 is `data/results964_to_1e10.csv`, 1,512 ratios). The 929 rows of Balsa's table at 10^8 are reproduced exactly.

| bound on n | ratios found (p,q ≤ 100) | all p,q ≤ 12 (91) | max(p,q) ≤ 13 | ≤ 16 | ≤ 20 | ≤ 30 | ≤ 50 |
|---|---|---|---|---|---|---|---|
| 10^8 | 929 | 91/91 | 113/115 | 157/159 | 228/255 | 378/555 | 598/1,547 |
| 10^10 | 1,512 | 91/91 | **115/115** | **159/159** | 246/255 | 459/555 | 811/1,547 |
| 10^11 | 1,811 | 91/91 | 115/115 | 159/159 | 249/255 | 490/555 | 903/1,547 |

New first occurrences that complete the cases with max(p,q) ≤ 16: 13/11 at n = 1,233,474,560 (τ = 44, 52) and 11/13 at n = 2,624,196,608 (τ = 52, 44). The largest least witness for p,q ≤ 12 stays 12,813,632 (11/7). With max(p,q) ≤ 20, six ratios are still missing at 10^11: 11/19, 13/19, 17/13, 17/19, 19/13, 19/17 (13/17 at 15,926,755,328, 17/11 at 52,387,859,456 and 19/11 at 57,600,114,687 were found between 10^10 and 10^11). A ratio absent by 10^11 is **not** claimed unattainable (Eberhard's theorem says each occurs). The largest least witness for p,q ≤ 100 found is 99,816,833,024 (90/19).

## Method

`src/s964.c` (C, OpenMP): segmented sieve for τ (blocks of 2^19, primes up to √N, exact division by 2-adic inverses; the leftover cofactor is 1 or a prime), adjacent τ pairs reduced through a 4096×4096 table (τ < 4096 for n ≤ 10^11), per-thread minima of n for each reduced (p,q), p,q ≤ 100. `./s964 10000000000 100` takes 1 min 13 s on 4 cores, `./s964 100000000000 100` about 15 min.

## Verification

- At 10^8 the output equals Balsa's table (929 of 929 rows identical, same last first n 99,352,575).
- A separate Claude instance, given only the definition, wrote its own sieve (validated against trial division) and reproduced exactly the first occurrences of all 255 reduced pairs with p,q ≤ 20 for n ≤ 3·10^9 and n ≤ 10^10 (review/).
- Each of the 1,811 witnesses of the 10^11 table was re-checked by trial-division τ(n), τ(n+1) and the ratio (0 failures).
- Not independently checked: minimality for pairs with max(p,q) > 20 and for all n between 10^10 and 10^11.

## Authorship

backlands420. Programs and text by Claude (Anthropic, via Claude Code); the submitter did not check the mathematics personally. No human referee. Not a priority claim: Balsa's table above is the previous one.

Second session (before publishing): re-checked by trial division the 6 largest and 8 random witnesses of the 10^11 table; checked that every row of the 10^10 table is unchanged in the 10^11 table; recomputed by brute force every least witness n ≤ 2·10^5 (309 ratios): all equal.
