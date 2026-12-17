# Explicit data codes and known-pattern decoder

The results apply to every exactly Singleton-saturating data code, whether or not it is a stabilizer code. To make the attainable asymptotic regime explicit, we construct a standard CSS quantum MDS family from nested Reed–Solomon codes. The construction is inherited quantum and classical MDS theory, not a new family of error-correcting codes.

## Nested evaluation codes

Take any prime $`q\ge n`$ and choose distinct points $`a_1,\ldots,a_n`$ in $`\mathbb F_q`$. For $`1\le s\le n`$, let

```math
C_s=\{(f(a_1),\ldots,f(a_n)):
 f\in\mathbb F_q[x],\ \deg f\lt s\}.
```

This is an $`s`$-dimensional classical code of minimum Hamming distance $`n-s+1`$: a nonzero polynomial of degree at most $`s-1`$ has at most that many zeros, and equality is obtained by a polynomial with $`s-1`$ distinct evaluation roots. Define

```math
A=C_t,\qquad B=C_{n-t}^\perp.
```

We have $`\dim A=\dim B=t`$ and $`A\subseteq B^\perp`$. The dual of a Reed–Solomon code is generalized Reed–Solomon. Explicitly, with weights

```math
w_i=\left(\prod_{h\ne i}(a_i-a_h)\right)^{-1},
```

$`B`$ has generator rows $`(w_i a_i^j)_{i=1}^n`$ for $`0\le j\le t-1`$. For any polynomial of degree at most $`n-2`$, the interpolation identity for its highest-degree coefficient gives $`\sum_i w_i f(a_i)=0`$. This proves the required dual orthogonality, and the weighted evaluations are linearly independent. The nonzero weights preserve the distance $`n-t+1`$ of this dimension-$`t`$ evaluation code. The analogous statement for $`A^\perp`$ gives distance $`t+1`$.

## Quantum stabilizer and dimension

Write $`X(x)=\bigotimes_i X^{x_i}`$, $`Z(z)=\bigotimes_i Z^{z_i}`$ for field vectors over this prime field. Orthogonality of $`A,B`$ ensures that the $`t`$ independent generators of $`X(A)`$ and the $`t`$ independent generators of $`Z(B)`$ commute. Their common positive-eigenvalue sector is the CSS code space. More precisely, each independent check has eigenvalues among the $`q`$th roots of unity and the joint code space fixes eigenvalue one for every check. The resulting commuting stabilizer has $`q^{2t}`$ distinct operators modulo phase and the joint eigenspace has dimension $`q^{n-2t}`$.

The centralizing Pauli labels have $`x\in B^\perp=C_{n-t}`$ and $`z\in A^\perp`$. Both classical codes have distance $`t+1`$. Every nonidentity centralizer label therefore has weight at least $`t+1`$, so the quantum code corrects all known-location $`t`$-erasures exactly. Since the dimension saturates Singleton, the distance cannot exceed $`t+1`$. The parameters are precisely

```math
[[n,n-2t,t+1]]_q.
```

This gives available exact QMDS families at every fixed erasure fraction in $`(0,1/2)`$ with prime local dimension $`q\ge n`$.

## Recovery from a pattern index

With a known $`t`$-set $`E`$, measure the $`2t`$ stabilizer generators, yielding a syndrome in $`\mathbb F_q^{2t}`$. Every Pauli supported on this set has a distinct syndrome: two different errors with the same syndrome would differ by a nonidentity centralizer label supported on at most $`t`$ sites. There are $`q^{2t}`$ labels and $`q^{2t}`$ syndromes, so the map is bijective. It is a linear map on the pair of Pauli exponent vectors on $`E`$. Solving those $`2t`$ field equations recovers the error label, which can be inverted by its Pauli correction. Then decode the noiseless stabilizer state to the logical output.

A dimension-$`D`$ orthogonal monitor alphabet can transmit one of $`D`$ representative pattern indices using $`\lceil\log_2D\rceil`$ fixed-length bits. The receiver uses the above linear solver for the indicated pattern whether or not it was the actual erased set. For all true representative events the correction works exactly; incorrect representatives merely contribute whatever fidelity the resulting logical channel has. All trials are scored. This is the constructive protocol behind the [attainment proof](optimal_rate.md#classical-attainment).

Field arithmetic, linear syndrome solution and ordinary stabilizer encoding/decoding methods suffice. The monitor can enumerate or rank the patterns by combinatorial indexing; it does not need QRAM or coherent data access. We charge the side communication dimension and the data-code width explicitly. The analysis does not give an optimal local gate count, fault-tolerant layout, or noisy-syndrome implementation. The [finite verifier](../verification/README.md) checks the code and overlap identities in explicit prime-field examples, independently of the general proof.
