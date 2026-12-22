# Finite interval checks for the non-split Cartan case

The research archive reports conditional exclusions for 71 primes \(223\le p<653\). This extract lets a reader check the union and selected numerical implications of the archived data. It does not prove the exclusions. In particular, **16 primes have only an index entry here**.

From the repository root, use Python 3.10 or later. The checker needs only the standard library and reads the JSON files next to it.

    python -B interval/verify.py --self-test

Omit the flag for the same checks without the four in-memory rejection tests. An exception or a nonzero exit status indicates failure. The tests remove a prime, duplicate another, change the selected columns, and replace a positive margin by a negative one. Each change must be rejected.

## What the checker can establish

| Data | Scope | Check |
|---|---|---|
| [Coverage](coverage.json) | All 71 primes | Trial division reproduces the exact prime set. The prior 63 levels start at 263. Adding 239, 241, 251, 257 gives 67. Adding 223 and 229 gives 69. Finally 227 and 233 fill the two holes. |
| [227](level227.json) and [233](level233.json) | 7 and 14 auxiliary tables | Reconcile 89,793 and 176,050 reported records, the retained CM hits, and 70 and 98 ledger entries. Check each first strict crossing of the final cap. |
| [Comparisons](comparisons.json) | 223, 229, 239, 251, 257 | Check every inert rational CM discriminant, the reported lower bounds, cap and margins. For 229 verify that only the row at \(D=-163\) gets the initial contribution. |
| [Comparisons](comparisons.json) | 241 and 263 | Check only the reported minimum against the cap. For 263 this uses the four-table estimate. |
| [Height tests](height.json) | 337, 347, 349, 353, 359 | Check positivity of the integral and two nonintegral branch margins of the separate diagonal calculation. |
| [Height tests](height.json) | All 41 primes from 397 to 647 | Check the signs of the supplied slopes and margins. Recompute the first prime \(q\equiv\pm1\bmod p\) and bound \(p\log q\) by rational series with explicit remainder. Check the supplied nonintegral height upper bound lies strictly below it. |

Only coverage is checked here at 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331, 367, 373, 379, 383 and 389. The list printed by the checker is computed by set difference. The interval record on its own provides no numerical certificate at these levels.

## Reading the tables

A local hit is recorded as \([D,j\bmod q,\mathrm{signature}]\). The signature contains field elements indexed by the channels of that table. Repeated triples retain their multiplicities. The checker tests the CM value of \(j\), compares coordinates shared across tables, and checks whether the selected columns separate the **exported hits**. It cannot detect a point missing from the export. Here “marked” counts the trace-zero-modulo-\(p\) part of the enumeration. The three counts after each auxiliary prime in the 223 and 229 records are ordinary, marked and cuspidal.

The 227 and 233 exports combine the archived cumulative sums with the final height caps. Earlier provisional caps were superseded. At 227 the individual increments are also available. At 233 the checker checks growth and crossings using only cumulative values. The smallest first-crossing margins exceed 38 at \(D=-3\) and 78 at \(D=-163\), respectively. The 227 calculation uses seven completed tables. No further tables are presumed complete.

In the comparison file, rows have the order \([D,\mathrm{lower},\mathrm{margin}]\). For 229 the unadjusted sum precedes the adjusted lower bound. This uses the more conservative of the two recorded caps. The 251 and 257 comparisons use table contributions alone. All decimal intervals are parsed as exact rational endpoints. Signs and strict inequalities must hold across the entire interval. When two rounded computations represent the same quantity, the checker requires their intervals to overlap.

## Limits and dependencies

This release contains selected numeric fields, without raw point enumerations, all local witnesses, detailed height computations, or source transcripts. The underlying computations depend on global Kummer comparison, specialization at bad and good places, the CM and endomorphism identifications, horizontal multiplicities, the modular relations and the spectral height estimates for the chosen covers. These inputs and the original interval enclosures remain assumptions for the checks here. A successful run verifies internal consistency of the supplied fields. It gives no conclusion for levels outside the stated interval or for the general Frey–Mazur problem.
