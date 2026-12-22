# Level 211 · correction to an exploratory estimate

**No exclusion at 211 is asserted.** This note explains why an early forecast of a first crossing between tables 8 and 20 was withdrawn. The interval in [the separate coverage check](../interval/README.md) starts at 223.

The computation used two main tables at 2111 and 4643. These primes are $1\bmod 211$. The extrapolation then started at 4645 in steps of 422. Every subsequent candidate in that progression is $3\bmod211$. The table rule requires $1\bmod211$. This error affects the extrapolation, independently of the two tables already constructed.

The next **progression term** is $4643+422=5065$. Direct primality testing below $210^2$ gives 19 eligible primes after the first two.

~~~text
8863  10973  12239  14771  15193  21101  21523  22367  23633  25321
27431  28697  32917  34183  35027  35449  36293  41357  43889
~~~

A second issue is that reaching the end of the list does not prove a strict crossing. A replay of the planning calculation using the previous gain functions, outward-rounded starting values and the smaller of the one- and two-dimensional credits left an estimated shortfall on the $D=-163$ row of about 2791 in the scalar scenario and 2433 in the mixed-cusp scenario. These are planning figures under hypothetical hits. No additional primary table is certified here. The full height engine is outside this extract.

Only 8863 and 10973 also meet the earlier shortcut $4q<211^2$. From 12239 onward the possible ordinary traces $t=\pm211$ must be addressed. A vanishing trace modulo 211 need not be an exact vanishing trace. Future checks should report the signed interval difference before and after a proposed crossing, or explicitly return exhaustion.

The prime list can be verified independently with Python.

~~~python
from math import isqrt
p = 211
qs = [n for n in range(4644, (p-1)**2)
      if n % p == 1 and all(n % d for d in range(2, isqrt(n)+1))]
assert len(qs) == 19 and qs[-1] == 43889
assert [q for q in qs if 4*q < p*p] == [8863, 10973]
print(qs)
~~~
