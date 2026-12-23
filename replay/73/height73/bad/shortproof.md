## A second proof of the coordinate with weaker specialization input

Here is a shortcut specific to 73, also valid at primes \(p=12k+1\) with \(k\ge2\). It avoids all individual assignments of the moving fibre orbits to the three components, and the formulas for principal vertical coefficients. Work on the normal crossings model of EP Theorem 3.4. Use the following geometric input from its description and H §5.2.

1. At the generic points of components, \(j\) is nonconstant on \(A\), and reduces to the corresponding finite label on each attached arm. In particular distinct supersingular arms have distinct labels and the extra ordinary arm has label zero.
2. Horizontal cusp poles meet only \(A\), with their generic multiplicities.

These are weaker than the full H Proposition 5.2.9. In particular we need no elliptic horizontal multiplicity, no regularity of the rational \(j\)-map at intersection points, and no claim that the orbit size of a geometric point automatically determines its reduction in a resolution.

Choose \(u\) over the unramified ring reducing to the non-elliptic supersingular label \(s\). The usual short elliptic model is smooth. Its formal multiplication by \(p\) has coefficient \(p\) at degree one, all coefficients below \(p^2\) divisible by \(p\), and unit coefficient at \(p^2\), by height two. With \(\pi^{p^2-1}=p\), the polynomial obtained by reducing \([p](\pi X)/(p\pi)\) is \(X+cX^{p^2}\) with \(c\ne0\). The restricted series has \(p^2\) distinct Hensel roots, accounting for the whole torsion. The leading terms are an additive copy of \(\mathbf F_{p^2}\) times a constant. Inertia acts by all nonzero field multiplications. This argument works over \(W\) for nonrational \(s\) too, without requiring the curve to be defined over \(\mathbf F_p\).

Thus on the markings inertia acts projectively through a cyclic group of order \(p+1\). The multiplication Cartan gives its unique fixed marking. Any nonidentity element in the projective torus of another marking, if it also belongs to the first torus, has a nonscalar lift with a unique nonsplit centralizer algebra, forcing the same marking. The intersection of the acting torus with the normalizer of a different marking therefore injects into the quotient of order two. All horizontal closed points of \(j=u\) consequently have degrees in
\[
 \{1,(p+1)/2,p+1\}.
\]
No detailed counts are needed. These are \(1,37,74\) at 73.

A horizontal closed point over this henselian ring specializes to just one point and has intersection with the full fibre equal to its degree. At a smooth point of \(A\) its degree would be divisible by \(6k\), which divides none of \(1,6k+1,12k+2\). At a node with a supersingular arm its degree would be at least \(6k+12k+2\), too large. At the remaining node its degree would be divisible by \(\gcd(6k,4k)=2k\), again impossible for \(k\ge2\). Thus the whole horizontal zero divisor misses \(A\).

Intersect \({\rm div}(j-u)\) with \(A\). Its coefficient on \(A\) is zero by nonconstancy. At its neighbours all coefficients except that on \(D_s\) are zero by the distinct labels. The horizontal pole intersection is \(p(p-1)/(2\cdot6k)=p\), and the horizontal zero intersection is zero. Therefore \(\operatorname{ord}_{D_s}(j-u)=p\).

Now \(\operatorname{ord}_{F_s}(j-u)\ge1\). Vary \(u\) by an unramified multiple of \(p\) to make this order exactly one. At most one residue choice can raise the order since \(\operatorname{ord}_{F_s}p=1\). The function \(t=(j-u)/p\) on \(F_s\) has order zero at its generic point and can have a pole only at \(D_s\cap F_s\), of order at most one by the calculation on \(D_s\). The one unramified marked point over \(u\) lies on \(F_s\) away from the node. Indeed a section must hit a smooth multiplicity-one point, and at such a point \(j\) is regular by the absence of horizontal poles there and has the component's residual label. The section gives a zero of the reduction of \(t\). A nonzero rational function with a zero and polar degree at most one has degree one. Hence it is a coordinate. Every other lift of \(s\) changes it by a constant, so the conclusion holds for all lifts. This proves the length subtraction as in Lemma 1 of GEOMETRY.md.

The condition on \(k\) belongs to this proof. At 13 the ordinary node has multiplicities 6 and 4, and degree 14 is arithmetically possible there. The divisibility exclusion alone cannot be used at that prime.
