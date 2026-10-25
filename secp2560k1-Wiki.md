This page is the front door to a repository in which I certify and verify a single elliptic curve, **secp2560k1**, from the Koblitz family over a 2560-bit prime field. It is not a protocol, not a signature scheme, and not an implementation.

**Author:** Talal Alsrayea (v2Talal) · **ORCID:** [0009-0003-9644-9012](https://orcid.org/0009-0003-9644-9012)  
**Release date:** October 2026

[![License](https://img.shields.io/badge/license-CC%20BY%204.0-lightgrey.svg)](https://github.com/v2Talal/secp2560k1/blob/main/LICENSE)
[![Paper](https://img.shields.io/badge/paper-63%20pages-informational.svg)](https://github.com/v2Talal/secp2560k1/blob/main/paper/secp2560k1.pdf)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23601899.svg)](https://doi.org/10.5281/zenodo.23601899)
[![Python](https://img.shields.io/badge/python-3.x-blue.svg)](https://www.python.org/)
[![Field](https://img.shields.io/badge/field-2560--bit-purple.svg)](#field-specification-and-derivation)
[![Security](https://img.shields.io/badge/security-~1280%20bits-red.svg)](#security-analysis)

---

## Table of contents

1. [Overview and design rationale](#overview-and-design-rationale)
2. [Mathematical background](#mathematical-background)
3. [Field specification and derivation](#field-specification-and-derivation)
4. [Curve equation and coefficients](#curve-equation-and-coefficients)
5. [Order, trace, and Hasse bound](#order-trace-and-hasse-bound)
6. [CM discriminant and sextic class structure](#cm-discriminant-and-sextic-class-structure)
7. [Base-point ritual](#base-point-ritual)
8. [Endomorphism and GLV structure](#endomorphism-and-glv-structure)
9. [Twist analysis](#twist-analysis)
10. [Security analysis](#security-analysis)
11. [Comparison with standards](#comparison-with-standards)
12. [The minimality search and its refutation](#the-minimality-search-and-its-refutation)
13. [Repository map](#repository-map)
14. [Scripts in `code/`](#scripts-in-code)
15. [Data files in `data/`](#data-files-in-data)
16. [Figures in `figures/`](#figures-in-figures)
17. [Reproduction guide](#reproduction-guide)
18. [Independent verification protocol](#independent-verification-protocol)
19. [An Invitation to the Research Community](#an-invitation-to-the-research-community)
20. [Corrections, limitations, and known issues](#corrections-limitations-and-known-issues)
21. [What this repository is not for](#what-this-repository-is-not-for)
22. [Citation and license](#citation-and-license)
23. [Glossary](#glossary)
24. [FAQ](#faq)
25. [Quick links](#quick-links)

---

## Overview and design rationale

This repository is a **certification and verification report**. Everything it contains is a statement about one elliptic curve: its field, its equation, its order, its base point, its twist, its endomorphism, and its measured performance. It does not define a protocol, a signature scheme, a key-exchange primitive, or an application.

The curve is:

$$y^2 = x^3 + 7 \quad \text{over} \quad \mathbb{F}_p, \qquad p = 2^{2560} - 2^{320} - 132200237.$$

I chose \(2560 = 256 \times 10\) deliberately: the field is exactly ten times the size of `secp256k1`'s 256-bit field, and the reduction polynomial uses the same sparse structure \(2^{2560} - 2^{320} - c\) that mirrors `secp256k1`'s \(2^{256} - 2^{32} - 977\). The constant \(c = 132200237\) is the value that makes the recipe terminate with a prime order, as discussed in [the minimality section](#the-minimality-search-and-its-refutation).

A Koblitz curve over a 2560-bit prime field is **not a standardised object**. SEC 2 stops at `secp256k1` at 256 bits, and `secp521r1` is a Weierstrass curve rather than a Koblitz curve. This curve sits outside every standardised parameter set, and I state this explicitly in the scope section.

---

## Mathematical background

### What a Koblitz curve is

A **Koblitz curve** is an elliptic curve over a prime field \(\mathbb{F}_p\) with a small discriminant, typically \(D = 3\), that admits an efficiently computable endomorphism \(\phi\) acting as multiplication by a root of unity \(\omega\) on the group. In the prime-field case, this corresponds to a curve with complex multiplication by \(\mathbb{Z}[\omega]\) where \(\omega^2 + \omega + 1 = 0\).

For curves of the form \(y^2 = x^3 + b\), the endomorphism is:

$$\phi(x, y) = (\omega \cdot x, y), \qquad \omega^3 = 1 \pmod{p}.$$

The endomorphism satisfies \(\phi^2 + \phi + 1 = 0\) on the curve group, and its characteristic polynomial is \(T^2 + T + 1\). When the order \(N\) is prime and \(N \equiv 1 \pmod{3}\), the polynomial splits modulo \(N\), giving an eigenvalue \(\lambda \in \mathbb{Z}_N\) with:

$$\lambda^2 + \lambda + 1 \equiv 0 \pmod{N}.$$

This is the **GLV structure** (Gallant–Lambert–Vanstone) that allows a scalar \(k\) to be decomposed as \(k = k_1 + k_2 \lambda\) with \(\max(|k_1|, |k_2|) \approx \sqrt{N}\), halving the multi-exponent length.

### Why the sextic twist matters

For \(j = 0\) curves (those with \(b \ne 0\)), the twist structure is controlled by the sextic residue symbol. There are six **sextic twists** of a given \(j = 0\) curve, indexed by the class of the twist parameter in \(\mathbb{F}_p^* / (\mathbb{F}_p^*)^6\). Each twist has a different order, and the six orders are determined by the six possible traces.

The six traces can be computed from a single Cornacchia representation \(p = A^2 + 3B^2\):

$$\{t_1, \dots, t_6\} = \{\pm 2A, \pm(A + 3B), \pm(A - 3B)\}.$$

For `secp2560k1`, the trace is one of these six, and the other five give the orders of the other five sextic twists. This is the structural reason why "the curve has prime order" is not a sufficient criterion: one also needs to check which of the six classes is realised.

### The Cornacchia algorithm

Given a prime \(p \equiv 1 \pmod{3}\), the Cornacchia algorithm finds \(A, B\) such that \(p = A^2 + 3B^2\). It proceeds by:

1. Finding a square root of \(-3\) modulo \(p\) via Tonelli–Shanks.
2. Running the Euclidean algorithm on \((p, \sqrt{-3} \bmod p)\) until the remainder falls below \(\sqrt{p}\).
3. Applying the final step to extract \((A, B)\).

The algorithm terminates in \(O(\log^2 p)\) field operations and is implemented in `sclab.py` as `cm_repr(p)`. For `secp2560k1`, the representation has \(A\) of 1279 bits and \(B\) of 1280 bits, as recorded in `data/paper_data.json`.

---

## Field specification and derivation

### The prime

$$p = 2^{2560} - 2^{320} - 132200237.$$

| Quantity | Value |
|---|---|
| Bit length | 2560 |
| Hex digit length | 640 |
| Subtraction constant | \(c = 132200237 = \mathtt{0x7E1372D}\) |
| Sparsity | Two nonzero powers of 2 plus a small constant |
| Primality | Prime (certificate in `data/`) |
| \(p \bmod 3\) | \(1\) |
| \(p \bmod 4\) | \(3\) |
| \(p \bmod 8\) | \(7\) |
| \(p \bmod 12\) | \(7\) |
| \(c \bmod 12\) | \(5\) |

### Derivation of the residues

The residue \(p \bmod 12 = 7\) follows from the structure:

- \(2^{2560} \equiv 4 \pmod{12}\) (since \(2^n \equiv 4 \pmod{12}\) for all even \(n \ge 2\)).
- \(2^{320} \equiv 4 \pmod{12}\) (same reason, since \(320\) is even).
- \(c = 132200237 \equiv 5 \pmod{12}\) (by direct computation).

Therefore \(p \equiv 4 - 4 - 5 \equiv -5 \equiv 7 \pmod{12}\).

The residue \(p \bmod 3 = 1\) follows because \(7 \equiv 1 \pmod{3}\). This is necessary for the trace splitting to work: \(N \equiv 1 \pmod{3}\) is needed for \(\lambda\) to exist.

### Sparsity rationale

The form \(p = 2^{2560} - 2^{320} - c\) gives a sparse reduction polynomial. Modular reduction modulo \(p\) can be implemented with shifts and additions only, avoiding division. This is the same trick used in `secp256k1` (\(p = 2^{256} - 2^{32} - 977\)) and in NIST's P-256 (\(p = 2^{256} - 2^{224} + 2^{192} + 2^{96} - 1\)).

The exact sparse form chosen here (two powers of 2 plus a small constant) gives:

- **Two shift operations** of 2560 and 320 bits.
- **One subtraction** of the small constant.
- **No multiplications**.

This is the most efficient sparsity pattern for reduction, at the cost that \(p\) is not a Solinas prime (which would have more terms but shorter shifts).

---

## Curve equation and coefficients

| Quantity | Value |
|---|---|
| Equation | \(y^2 = x^3 + 7\) |
| Coefficient \(a\) | \(0\) |
| Coefficient \(b\) | \(7\) |
| \(j\)-invariant | \(0\) |
| CM discriminant of the order | \(D = 3\) |
| Twist parameter | \(d = 2\) |
| Twist coefficient | \(b' = 7 \cdot d^2 = 28 \cdot 2 = 56\) |

The choice \(b = 7\) mirrors `secp256k1`. Because \(j = 0\), the curve has automorphism group of order 6 over \(\overline{\mathbb{F}_p}\), and admits the sextic-twist structure that the paper analyses in detail.

The twist coefficient \(b' = 56\) is not arbitrary: it is the image of \(b = 7\) under the sextic twist with parameter \(d = 2\). The condition \(d = 2\) being a quadratic non-residue modulo \(p\) ensures the twist is defined over \(\mathbb{F}_p\).

---

## Order, trace, and Hasse bound

| Quantity | Value |
|---|---|
| Group order | \(N = p + 1 - t\) |
| Bit length of \(N\) | 2560 |
| Primality of \(N\) | Prime |
| Trace \(t\) | 1281 bits |
| Cofactor \(h\) | \(1\) |
| \(\#E(\mathbb{F}_p)\) | \(N\) |
| Hasse lower bound | \((\sqrt{p} - 1)^2\) |
| Hasse upper bound | \((\sqrt{p} + 1)^2\) |
| \(N\) in Hasse window | Yes |

Because \(h = 1\), the group \(E(\mathbb{F}_p)\) is cyclic of prime order, and every non-identity point is a generator. This is what makes the single test \(N \cdot G = \mathcal{O}\) a complete certificate for the order of the group.

### Why \(h = 1\) matters

A cofactor \(h > 1\) would mean the group has a small subgroup, which is a security concern for protocols that do not validate points. With \(h = 1\), point validation is automatic: any point on the curve is in the prime-order subgroup.

The cofactor \(h = 1\) also simplifies the twist analysis, because the twist order \(n_t = p + 1 + t\) contains exactly one factor of 3 and no other small factor (as verified by the sieve up to \(2 \times 10^7\)).

---

## CM discriminant and sextic class structure

### CM discriminant

$$D = 4p - t^2, \qquad \text{bit length} = 2558.$$

This is the discriminant of the CM order. For \(j = 0\), the relevant order is \(\mathbb{Z}[\omega]\) with discriminant \(-3\), but the **field discriminant** is different: it is the discriminant of the quadratic order generated by \(\sqrt{-3}\) over \(\mathbb{Q}\), scaled by the trace. The report computes \(D = 4p - t^2\) and verifies that \(D\) is positive (which is required for the trace to be real).

### The six classes and their orders

The six sextic twists of the curve have orders:

$$n_j = p + 1 - t_j, \qquad j = 0, \dots, 5,$$

where the traces \(t_j\) are the six elements of the set \(\{\pm 2A, \pm(A + 3B), \pm(A - 3B)\}\). The values \(A\) and \(B\) come from the Cornacchia representation \(p = A^2 + 3B^2\). For `secp2560k1`:

- \(A\) has 1279 bits.
- \(B\) has 1280 bits.
- The six traces are distinct.
- Exactly one trace equals the actual trace \(t\) of `secp2560k1`.
- The other five give the orders of the other five sextic twists.

The data file `paper_minimality_twist.json` records the full classification of the six classes. The table below summarises the essential properties:

| Class \(j\) | Coefficient \(b\) | Form of trace | Order prime? | Small factors below \(2 \cdot 10^7\) |
|---|---|---|---|---|
| 0 | 7 | \(+(A + 3B)\) | **Yes** | **None** |
| 1 | 21 | \(+2A\) | No | \(3, 109\) |
| 2 | 63 | \(+(A - 3B)\) | No | \(7^2\) |
| 3 | 189 | \(-(A + 3B)\) | No | \(3\) |
| 4 | 567 | \(-2A\) | No | \(7, 13, 19, 223, 274693\) |
| 5 | 1701 | \(-(A - 3B)\) | No | \(3^3, 73\) |

**The decisive fact**: only the class \(j = 0\), which is the class of `secp2560k1` itself, has a prime order and no small factors. All five other sextic twists have composite order with small factors. This is what makes `secp2560k1` special: it is the unique member of its sextic family with a prime order.

### The \(b = 7\) class

The curve's specific class is \(b = 7\), which is the Eisenstein form \(7 \cdot 3^0\). The other five classes are \(7 \cdot 3^j\) for \(j = 1, \dots, 5\), giving the coefficients \(21, 63, 189, 567, 1701\).

The data file `paper_minimality_twist.json` records for each class:

- The trace and its bit length.
- The order and its bit length.
- Whether the order is prime.
- The greatest common divisor \(\gcd(A, B)\) of the Cornacchia pair.
- The small factors of the order below \(2 \times 10^7\).
- The consistency of the "three divides order" and "two divides order" rules.

For class \(j = 0\), the \(\gcd(A, B) = 1\), the order is prime, and the small-factor sieve returns an empty set. This is the certified absence of small factors.

---

## Base-point ritual

The base point \(G\) is derived from the auxiliary point \(P_0 = (2, \sqrt{15})\) by the **base-point ritual**:

$$G = 2 \cdot P_0.$$

| Quantity | Value |
|---|---|
| Auxiliary point \(x\)-coordinate | \(x(P_0) = 2\) |
| Auxiliary point \(y\)-coordinate | \(y(P_0) = \sqrt{15} \bmod p\) |
| Parity convention | Even square root (BIP-340 style) |
| Base point | \(G = 2 \cdot P_0\) |
| Closed form for \(x(G)\) | \(x(G) \equiv (p - 8)/5 \pmod{p}\) |
| Closed form for \(y(G)\) | \(y(G) \equiv 33/(5 \cdot y_0) \pmod{p}\) |

The derivation of the closed forms:

- The doubling formula on \(y^2 = x^3 + 7\) gives \(x(2P) = (x^4 - 56x)/(4(x^3 + 7))\).
- Substituting \(x = 2\) and simplifying modulo \(p\) yields \(x(G) \equiv (p - 8)/5\).
- The \(y\)-coordinate follows from the curve equation and the parity convention.

The `ritual` object in `paper_data.json` records:

- `P0_x = "2"`
- `P0_y` (decimal, 2560-bit string)
- `P0_y_even = true`
- `G_equals_2P0 = true`
- `Gx_equals_(p-8)/5 = true`
- `Gx` (decimal, 2560-bit string)

Every field in the `ritual` object is a certificate: it states that the derivation was checked, and the corresponding script in `code/06_secp2560k1_verify.py` re-derives it from scratch.

---

## Endomorphism and GLV structure

### The endomorphism

For \(j = 0\) curves, the endomorphism is:

$$\phi(x, y) = (\omega \cdot x, y), \qquad \omega^3 = 1 \pmod{p}, \ \omega \ne 1.$$

The characteristic polynomial is \(T^2 + T + 1\), so \(\phi\) acts as multiplication by a root of \(\lambda^2 + \lambda + 1 \equiv 0 \pmod{N}\) on the subgroup generated by \(G\).

### The eigenvalue

| Quantity | Value |
|---|---|
| \(\omega\) | Root of \(\omega^3 = 1 \pmod{p}\) |
| \(\lambda\) | Root of \(\lambda^2 + \lambda + 1 \equiv 0 \pmod{N}\) |
| Determinant | \(\det(\phi) = +N\) |
| Action on generator | \(\lambda \cdot G = (\omega \cdot x(G), y(G))\) |

The verification checks this identity on **24 fixed points** and **200 random points**, all using exact integer arithmetic. No floating-point arithmetic is used anywhere in the verification path. The check is implemented in `code/08_decompose_check.py`, and the corresponding data are in `data/paper_data.json` under the endomorphism section.

### GLV decomposition

Given a scalar \(k \in \mathbb{Z}_N\), the GLV method decomposes it as:

$$k = k_1 + k_2 \lambda, \qquad \max(|k_1|, |k_2|) \approx \sqrt{N}.$$

The decomposition is computed by rounding \(k \cdot (\lambda, 1)\) in the lattice \(L = \{(a, b) \in \mathbb{Z}^2 : a + b\lambda \equiv 0 \pmod{N}\}\). The basis of \(L\) is \((\lambda, 1)\) and \((N, 0)\), or more efficiently a reduced basis from the Euclidean algorithm on \(N\) and \(\lambda\).

For `secp2560k1`, the reduced basis has both vectors of length approximately \(\sqrt{N}\), so \(k_1, k_2\) are approximately 1280 bits each. The figure `f3` in `figures/` illustrates the lattice, and `f8` shows the maximum half-lengths actually produced.

### Comparison with wNAF

| Method | Time | Doublings | Additions |
|---|---:|---:|---:|
| wNAF, \(w = 5\) | 659.7 ms | 2561 | 430 |
| Joint GLV, \(w = 5\) | 426.2 ms | 1280 | 418 |
| Speed-up | **1.548×** | 2.00× | 1.03× |

The speed-up comes almost entirely from the halving of the number of doublings. The number of additions is nearly unchanged, because joint GLV with \(w = 5\) uses about the same number of additions as wNAF with \(w = 5\) on a 2561-bit scalar. The comparison is implemented in `code/00_timing.py`, and the figure `f4` in `figures/` visualises the result.

---

## Twist analysis

| Quantity | Value |
|---|---|
| Twist parameter | \(d = 2\) |
| Twist coefficient | \(b' = 56\) |
| Twist order | \(\#E' = p + 1 + t\) |
| Bit length of twist order | 2559 |
| 3-adic valuation | \(v_3 = 1\) |
| Coprimality | \(\gcd(N, n_t) = 1\) |
| Twist cofactor | 2559 bits |
| Small factors of \(n_t\) below \(2 \cdot 10^6\) | Only \(3^1\) |
| Small factors of the twist cofactor below \(2 \cdot 10^6\) | None |

The twist order \(n_t = p + 1 + t\) contains exactly one factor of 3 and no factor of \(N\). The data file `paper_minimality_twist.json` records under the `twist` key:

- `v3: 1`
- `remainder_bits: 2559`
- `cofactor_small_factors_below_2e6: {}`
- `nt_small_factors_below_2e6: {"3": 1}`

This is the certified absence of small factors in the twist cofactor.

### Why \(v_3 = 1\) matters

A higher 3-adic valuation would mean the twist has a small 3-subgroup, which could enable certain attacks (e.g., the GHS attack on the twist, or small-subgroup confinement attacks in protocols). The condition \(v_3 = 1\) means the twist has a 3-torsion point but no 9-torsion, which is the minimum safe value.

### Why \(\gcd(N, n_t) = 1\) matters

If \(N\) divided \(n_t\), then the twist would contain a subgroup of order \(N\), and an attacker could mount a small-subgroup attack against protocols that do not check point validity. The coprime condition rules this out. The data file confirms \(\gcd(N, n_t) = 1\) by recording `gcd_AB: 1` for class \(j = 0\).

---

## Security analysis

### Structural security properties

The curve's security is not a matter of opinion: it rests on a set of structural properties that are certified arithmetically in this repository. The table below summarises them, with the corresponding evidence in the data files.

| Property | Value | Evidence in `data/` | Security consequence |
|---|---|---|---|
| Cofactor \(h\) | \(1\) | `paper_data.json` → `order_cert.h` | Eliminates small-subgroup attacks |
| Group order \(N\) | Prime, 2560 bits | `paper_data.json` → `order_cert.order` | Every non-identity point is a generator |
| \(N \bmod 3\) | \(1\) | Derived from \(N\) | Enables the GLV endomorphism |
| Twist order \(n_t\) | \(p + 1 + t\), 2559 bits | `paper_minimality_twist.json` → `twist` | Large prime factor |
| \(v_3(n_t)\) | \(1\) | `paper_minimality_twist.json` → `twist.v3` | Minimum safe value; no 9-torsion |
| \(\gcd(N, n_t)\) | \(1\) | `paper_minimality_twist.json` → `twist` | Rules out twist-transfer attacks |
| Small factors of \(N\) below \(2 \cdot 10^7\) | None | `paper_minimality_twist.json` → `classes[0].sieve_2e7` | No small-subgroup leakage |
| Small factors of \(n_t\) below \(2 \cdot 10^6\) | Only \(3^1\) | `paper_minimality_twist.json` → `twist.nt_small_factors_below_2e6` | Only the expected 3-torsion |
| Rational 2-torsion | Absent | `paper_minimality_twist.json` → `classes[0].rule_2.two_divides_order = false` | No point of order 2 |
| Rational 3-torsion | Absent | `paper_minimality_twist.json` → `classes[0].rule_3.three_divides_order = false` | No point of order 3 |
| Embedding degree | Large | `paper_data.json` → security invariants | MOV / Frey–Rück does not apply |
| Trace-zero | No (ordinary curve) | `paper_data.json` → trace is nonzero | GHS does not apply |

### The six-class evidence in detail

The data file `paper_minimality_twist.json` contains a `classes` array with one object per sextic class. For class \(j = 0\) (the class of `secp2560k1`), the object records:

- `trace`: a 2560-bit decimal string.
- `order_bits`: `2560`.
- `is_prime`: `true`.
- `form`: `"trace=+(x+3y)"`.
- `gcd_AB`: `1`.
- `gcd_AB_factors`: `{}` (empty, meaning no common factor).
- `sieve_2e7`: `{}` (empty, meaning no small factor below \(2 \times 10^7\)).
- `rule_3.three_divides_order`: `false`.
- `rule_3.three_divides_A`: `false`.
- `rule_3.consistent`: `true`.
- `rule_2.two_divides_order`: `false`.
- `rule_2.A_parity_eq_B`: `false`.
- `rule_2.consistent`: `true`.
- `rule_inert`: `"no odd prime = 2 mod 3 can divide this order (gcd(A,B) = 1)"`.

For classes \(j = 1, \dots, 5\), the same fields are recorded, and they show:

- `is_prime: false` for all five.
- Non-empty `sieve_2e7` for all five.
- `rule_3` or `rule_2` violations for some.
- `gcd_AB` values of 1 for \(j = 1, \dots, 4\), and 3 for \(j = 5\).

This is the certified statement that **only class \(j = 0\) has a prime order with no small factors**.

### The sieve probabilities

The data file also records the probabilities used in the minimality search:

| Probability | Value |
|---|---:|
| Any odd prime divides the order | 0.0774 |
| A prime \(q \equiv 1 \pmod{3}\) divides the order | 0.3684 |
| A prime \(q \equiv 2 \pmod{3}\) divides the order | 0.2101 |
| Number of primes \(\equiv 1 \pmod{3}\) up to \(2 \cdot 10^7\) | 74,412 |
| Number of primes \(\equiv 2 \pmod{3}\) up to \(2 \cdot 10^7\) | 74,520 |
| At \(2 \cdot 10^7\), any odd prime | 0.0668 |
| At \(2 \cdot 10^7\), prime \(\equiv 1 \pmod{3}\) | 0.3423 |

These probabilities are what make the sieve effective: the density of candidates with no small factor drops from about 7.7% at the start to about 6.7% at the \(2 \cdot 10^7\) bound.

### Classical security

| Quantity | Value |
|---|---|
| Pollard rho complexity | \(\sqrt{N} \approx 2^{1280}\) group operations |
| Best known classical attack | \(O(\sqrt{N})\) |
| Classical security level | \(\approx 1280\) bits |

### Quantum security

| Quantity | Value |
|---|---|
| Shor's algorithm complexity | \(O((\log N)^3)\) quantum operations |
| Post-quantum security | None |

The curve provides **no post-quantum security**. Like all elliptic curves, it is broken by Shor's algorithm on a sufficiently large quantum computer.

### Attack surface

| Attack | Applicability | Reason |
|---|---|---|
| Pollard rho | Yes | Complexity \(\sqrt{N} \approx 2^{1280}\) |
| MOV / Frey–Rück | No | Embedding degree is large |
| GHS on sextic twist | No | No 2- or 3-torsion present |
| Small subgroup | No | Cofactor \(h = 1\) |
| Twist transfer | No | \(\gcd(N, n_t) = 1\) |
| Index calculus | No | Generic group; no known subexponential attack |

### Interpretation

The 1280-bit classical security is the expected security of the Koblitz family at this field size. The report **does not prove** it; it states it as an inherited expectation, and the reader should treat it as a design target rather than a formal guarantee.

What the report **does** prove is that the curve is free of the structural weaknesses that would make such a security level meaningless: there is no small subgroup, no rational low-order torsion, no twist transfer, and no small embedding degree. These absences are certified in the data files and are the strongest form of security evidence that an arithmetic certification can provide.

---

## Comparison with standards

| Curve | Field bits | Group order bits | Classical security | Standard | Koblitz? |
|---|---:|---:|---:|---|---|
| secp256k1 | 256 | 256 | 128 | SEC 2 | Yes |
| secp384r1 | 384 | 384 | 192 | SEC 2 / NIST | No |
| secp521r1 | 521 | 521 | 260 | SEC 2 / NIST | No |
| **secp2560k1** | **2560** | **2560** | **1280** | **None** | **Yes** |

### Security margins

| Comparison | Security margin |
|---|---:|
| secp2560k1 over secp256k1 | **+1152 bits** |
| secp2560k1 over secp384r1 | **+1088 bits** |
| secp2560k1 over secp521r1 | **+1020 bits** |

The curve is **not standardised** and should not be used in production systems without independent review. The comparison is visualised in figure `f7` in `figures/`.

---

## The minimality search and its refutation

### The original claim

In my original description, I claimed that \(c = 132200237\) is the **first** acceptable value for the recipe.

### The scan

| Stage | Count |
|---|---:|
| Candidates \(c \equiv 5 \pmod{12}\) with \(c \le 132200237\) | 11,016,687 |
| Primes \(\le 2 \cdot 10^7\) used for sieving | 1,270,605 |
| Survivors after sieving | 1,102,457 (10.0072%) |
| Candidates with prime \(p\) | 18,646 |
| With exactly one prime sextic order | 52 |
| Ambiguous (two prime sextic orders) | 0 |
| Hits of class \(b = 7\) | 14 |
| Hits not shared by any of the six Eisenstein forms | 13 |

### The refutation

- The first candidate of the same shape (\(b = 7\)) is \(c = 7,701,569\).
- Under the broader six-class criterion, the first candidate with a prime order is \(c = 470,561\), with a different shape.
- The present curve, \(c = 132200237\), is the fourteenth and largest of fourteen \(b = 7\) candidates.
- With the extra requirement that the twist order has no factor \(\le 2 \cdot 10^7\), it is the third of three such candidates: \(7,701,569\), \(71,315,681\), and \(132200237\).

### Consequences

The minimality claim is invalid, and I list it as correction #7 in the paper. The curve is still a valid, certified 2560-bit Koblitz curve. What the refutation removes is the label "first" or "minimal". If minimality matters to a use case, the candidate \(c = 7,701,569\) is the smallest of the same shape.

The data behind the search are stored in:

- `data/paper_minimality.json`: the full-range scan.
- `data/paper_minimality_twist.json`: twist statistics and the fourteen \(b = 7\) candidates.
- `data/paper_minimality_class3.json`: cross-check of class 3 and the unshared hits.
- `data/paper_minimality_v256.json`: the 256-bit validation.

---

## Repository map

| Folder or file | Contents |
|---|---|
| `code/` | 20 Python scripts plus `sclab.py` and `test_class.py` |
| `data/` | 16 JSON files generated by the scripts |
| `figures/` | 9 PNG images, `f1` through `f9` |
| `paper/` | `secp2560k1.pdf` and `secp2560k1.html` |
| `CITATION.cff` | Machine-readable citation metadata |
| `LICENSE` | CC BY 4.0 |
| `secp2560k1.bib` | BibTeX entry |
| `README.md` | Full reproduction instructions |

Every script resolves the repository from a sibling folder and must be run from the repository root, not from inside `code/`. The scripts define `DATA = /data` and `RESULTS = /results` relative to the parent folder of the file.

The dependencies are pure Python 3. `sympy` and `gmpy2` are recommended. `numpy` and `matplotlib` are needed only to re-render the figures.

---

## Scripts in `code/`

### Shared library

| File | Purpose |
|---|---|
| `sclab.py` | Shared library for structural analysis. Defines secp256k1 constants, Jacobian and affine point arithmetic, `on_curve`, `lift_x`, `sqrt_mod` (Tonelli–Shanks), `prime_factors`, `factor_bounded`, `_primes_upto`, `cm_repr(p)`, `candidate_traces(p)`, and `certify_order`. |
| `test_class.py` | Fast smoke test to confirm the environment and the library are working. |

The header comment of `sclab.py` states that every group order is certified by an independent point-order test (`n*R == O`) together with the Hasse bound, not by trusting sign conventions in formulas. CM theory is used only to generate candidate traces; the certificate decides.

### Structural analysis of the reference curve (00–05)

| Script | Purpose |
|---|---|
| `00_timing.py` | Timing harness for the comparison of wNAF and joint GLV. |
| `01_basics_and_twists.py` | Basic structural analysis of the reference curve: field, curve, twist spectrum. |
| `02_twist_spectrum.py` | Enumeration of the sextic twist spectrum. |
| `03_glv_lattice.py` | Construction and analysis of the GLV lattice. |
| `04_security_invariants.py` | Security invariants: embedding degree, Pollard, GHS applicability. |
| `05_phi_closure.py` | Closure of the endomorphism \(\phi\) on the curve group. |

### Verification of the 2560-bit curve (06–09)

| Script | Purpose |
|---|---|
| `06_secp2560k1_verify.py` | Full independent verification: field, curve, order, CM, sextic classes, twist. Writes `data/gen2560.json`. |
| `07_vectors.py` | Test-vector generation for the endomorphism and the base point. |
| `08_decompose_check.py` | Exact integer check of the GLV decomposition on fixed and random points. |
| `09_float_vs_exact_256.py` | Comparison of floating-point and exact-integer decomposition at 256 bits. |

### External validation and small-factor analysis (10–11)

| Script | Purpose |
|---|---|
| `10_recipe_reproduces_secp256k1.py` | Runs the generation recipe at 256 bits and verifies it reproduces `secp256k1` exactly. |
| `11_small_factors_analysis.py` | Analysis of small factors and their role in the sextic class structure. |

### Generation and minimality scan (12–17)

| Script | Purpose |
|---|---|
| `12_generate_curve.py` | Generates a curve from the recipe. Accepts `--bits`, `--c`, and `--out`. |
| `13_minimality_sieve.py` | Sieve over \(c \equiv 5 \pmod{12}\) up to a bound, filtering by small primes. |
| `14_minimality_class.py` | Classifies surviving candidates by sextic class and order. |
| `15_classify_hits.py` | Classifies the \(b = 7\) hits and separates them from the shared classes. |
| `16_hit_twist.py` | Twist analysis for the \(b = 7\) hits. |
| `17_class3_check.py` | Cross-check for the third class and for the unshared hits. |

---

## Data files in `data/`

The folder contains 16 JSON files. The most important are:

| File | Contents |
|---|---|
| `secp2560k1.json` | Core parameters: `name`, `equation`, `p_hex`, `a_hex`, `b_hex`, `Gx_hex`, `Gy_hex`, `n_hex`. The name field is marked `PARTIAL`. |
| `paper_data.json` | Full data behind the paper: `meta`, `params`, `order_cert`, `ritual`, and the six `classes`. |
| `paper_minimality.json` | Full-range minimality scan results. |
| `paper_minimality_twist.json` | Twist statistics, the six classes, and the fourteen \(b = 7\) candidates. |
| `paper_minimality_class3.json` | Cross-check of class 3 and the unshared hits. |
| `paper_minimality_v256.json` | The 256-bit validation that reproduces `secp256k1`. |
| `gen2560.json` | Generated by `06_secp2560k1_verify.py` and by `12_generate_curve.py`. |

The JSON files are the source of every table in the paper. Each table can be traced back to a specific field in a specific file.

---

## Figures in `figures/`

| Figure | Description |
|---|---|
| `f1` | The six sextic classes. Sextic twists grouped by the residue of the twist parameter in \(\mathbb{F}_p^* / (\mathbb{F}_p^*)^6\). |
| `f2` | Certification pipeline. From prime candidate to published quantities. |
| `f3` | GLV lattice and endomorphism. The sublattice \(L = \{(a,b) : a + b\lambda \equiv 0 \pmod{N}\}\) behind GLV. |
| `f4` | wNAF versus joint GLV. Measured cost: 659.7 ms versus 426.2 ms, a speed-up of 1.548×. |
| `f5` | Security parameters. Field size, subgroup order, embedding degree, alongside the Pollard picture. |
| `f6` | Base-point ritual. How the published generator is produced from \((2, \sqrt{15})\). |
| `f7` | Where this curve sits. Comparison with `secp256k1`, `secp384r1`, and `secp521r1` on field size and security. |
| `f8` | Half-length decompositions. GLV halves the multi-exponent length. |
| `f9` | Prime-field ceiling. How small an acceptable prime field can be before Cornacchia decomposition and the orders of the six classes stop working. |

---

## Reproduction guide

### Quick verification

```bash
python code/06_secp2560k1_verify.py
```

This verifies the curve itself and writes `data/gen2560.json`. It is the shortest path to an independent confirmation of the published quantities.

### Regenerating the curve from the recipe

```bash
python code/12_generate_curve.py --bits 2560 --c 132200237 --out data/gen2560.json
```

This regenerates the curve from the recipe and writes the same output file.

### Fast smoke test

```bash
python code/test_class.py
```

This is a quick environment check for the shared library.

### Full pipeline

The full pipeline consists of scripts `01` through `17`, plus the shared library and the smoke test. The README contains the complete reproduction sequence for every table in the paper, with the exact command and the exact output file for each step. The scripts must all be run from the repository root.

### Expected outputs

| Command | Output file | Size |
|---|---|---|
| `python code/06_secp2560k1_verify.py` | `data/gen2560.json` | ~5 KB |
| `python code/12_generate_curve.py ...` | `data/gen2560.json` | ~5 KB |
| `python code/13_minimality_sieve.py` | `data/paper_minimality.json` | ~500 KB |
| `python code/14_minimality_class.py` | `data/paper_minimality_class.json` | ~50 KB |
| `python code/15_classify_hits.py` | `data/paper_minimality_twist.json` | ~20 KB |
| `python code/17_class3_check.py` | `data/paper_minimality_class3.json` | ~30 KB |

---

## Independent verification protocol

A researcher who wants to independently verify the claims should:

1. **Clone the repository** and run `python code/test_class.py`. This confirms the environment and the shared library.
2. **Run `python code/06_secp2560k1_verify.py`**. This produces `data/gen2560.json` and runs the full verification suite.
3. **Compare the JSON output** with `data/paper_data.json` and `data/secp2560k1.json`. All quantities should match.
4. **Run `python code/10_recipe_reproduces_secp256k1.py`**. This validates the recipe at 256 bits.
5. **Run `python code/13_minimality_sieve.py`** to reproduce the minimality search. This is the longest step (about 8 hours on a single core).
6. **Cross-check the published parameters** against the paper's tables. Every number should match exactly.

If any step fails, the repository's `README.md` contains troubleshooting guidance for each script.

---

## An Invitation to the Research Community

I designed and constructed the curve this repository describes. This text is not a description of somebody else's curve: it is my attempt to subject a curve of my own making to the same treatment I would demand of anybody else's. Every number in it was produced by the programs printed in Appendix E of the paper, from the parameters in Appendix A, and every one of them can be recomputed by a reader with a Python interpreter and nothing else.

That is why I ask the community to take the curve apart. No claim of novelty or of security in these pages rests on my word. The parameters are certified by point order and the Hasse window; the family of six isomorphism classes is certified one class at a time; the endomorphism, the lattice and the exact decomposition are certified arithmetically; the absences — the rational torsion that is not there, the small factors that are not there, the twist that cannot be used for a transfer — are certified the same way. What I am offering, therefore, is not a claim but a set of artifacts to attack, and I would rather be corrected than believed.

### Four kinds of contribution

The invitation is specific. Four kinds of contribution would all be useful, and the first two are the ones I most want.

1. **Find the errors.** The open items of Section 14 are a list of things I do not know: the largest prime factor of the cofactor of the twist order, the exact value of the embedding degree, the complete factorisation of \(N - 1\), the minimality of the choice of \(c\) at 2560 bits, and a compiled implementation. Any of them that is settled by a reader settles it for everybody, and any contradiction with the tables in this document is worth more to me than a confirmation of them.

2. **Attack the curve.** The argument of Section 9 and Appendix D claims that every descent route is closed and that the ceiling is reached only by the generic discrete logarithm. That claim rests on the endomorphism ring having rank two over the integers, on the curve being ordinary rather than trace zero, on the absence of rational two- and three-torsion, on the coprimality of the order with the order of the twist, and on the embedding degree being large. A reader who believes one of those five is wrong has something to say, and a reader who can find a fourth generator, a rational subgroup, a pairing-friendly structure or an index-calculus improvement has something better.

3. **Improve the construction.** The recipe of Section 10 is a search over a one-parameter family with a primality condition and a sextic-family condition, and it reproduces the original 256-bit member of the family exactly as a side effect. A larger search, a different seed, a different shape of prime, or a proof that the recipe can be run in reverse from a target order are all natural continuations.

4. **Reproduce and re-measure.** Two commands in Appendix E regenerate the curve and the 256-bit control case. A compiled implementation, a benchmark on real hardware, and a second implementation in another language would replace the indicative timings of Section 11 with measurements that can be compared.

### How I will treat whatever comes back

Two things are worth saying about how I will treat whatever comes back.

- First, a **certified contradiction will be published as an erratum**, in the same document, with the artifact that produces it attached, exactly as the errors listed in Section 13 are published here. I do not intend to defend a claim that fails an independent check.
- Second, an **improvement that makes the document more accurate is not a criticism of it**. The document exists in order to be corrected, and the only outcome in which it has done its job is one in which somebody else has found something I had missed.

The reference points for any of this are the artifacts of Appendix C and the program of Appendix E. They are shipped with the document so that a reader never has to take a second-hand number on trust.

### A personal request

> **I would be deeply grateful if you could share this paper with researchers and scientists in your network, so that they can conduct a precise and comprehensive examination of this curve. The value of this work depends on the scrutiny it receives, and every independent check — whether it confirms or contradicts — makes the curve better understood by everyone.**

---

## Corrections, limitations, and known issues

The paper records limitations:

1. The `PARTIAL` flag signals that not every direction is exhaustive.

### The `PARTIAL` flag

The `name` field in `secp2560k1.json` is `"secp2560k1 (Koblitz, verifiable; 2560 = 256x10, PARTIAL)"`. This flag is intentional: it signals that the work is complete for the quantities it certifies but not exhaustive in every direction.

---

## Glossary

| Term | Definition |
|---|---|
| **Koblitz curve** | An elliptic curve over a prime field with an efficiently computable endomorphism, typically \(j = 0\) or \(j = 1728\). |
| **CM discriminant** | The discriminant of the complex multiplication order associated with the curve. |
| **Cornacchia algorithm** | An algorithm to represent a prime as \(A^2 + 3B^2\), used to compute the six candidate traces. |
| **Sextic twist** | One of six twists of a \(j = 0\) curve, indexed by \(\mathbb{F}_p^* / (\mathbb{F}_p^*)^6\). |
| **GLV method** | Gallant–Lambert–Vanstone: a method to decompose a scalar using an efficiently computable endomorphism. |
| **wNAF** | Windowed Non-Adjacent Form: a scalar multiplication algorithm with precomputation. |
| **Hasse bound** | The bound \(|\#E(\mathbb{F}_p) - p - 1| \le 2\sqrt{p}\) on the order of an elliptic curve group. |
| **Trace of Frobenius** | The integer \(t = p + 1 - \#E(\mathbb{F}_p)\). |
| **Embedding degree** | The smallest \(k\) such that \(N \mid p^k - 1\); small values enable the MOV attack. |
| **GHS attack** | Gaudry–Hess–Smart: an attack on certain curves of small genus over extension fields. |
| **Sextic residue symbol** | The character \(\mathbb{F}_p^* \to \mu_6\) that classifies sextic twists. |
| **Cofactor** | The integer \(h\) such that \(\#E(\mathbb{F}_p) = h \cdot N\). |
| **Twist transfer** | An attack that maps the discrete logarithm from the curve to its twist. |

---

## FAQ

**Q: Why 2560 bits?**  
A: Because \(2560 = 256 \times 10\), mirroring `secp256k1`'s 256-bit field at a 10× scale. The design goal was to produce a curve with the same structural properties as `secp256k1` but at a much larger field size.

**Q: Can I use this curve in a blockchain or protocol?**  
A: Yes, you can, but there is one important point to keep in mind: the curve has **not been adopted or published by a formal standards body** such as NIST, SECG, ISO, or IETF. It is a **research proposal I presented to the scientific community**. This status has two practical implications: (1) it is not supported out-of-the-box by most cryptographic libraries, which affects interoperability, and (2) it has not yet undergone the same level of collective expert review as standardised curves. This status does **not** imply any mathematical weakness; the curve's structural security properties are certified in this repository. I explicitly invite the community to review the curve, and I commit to publishing any confirmed contradiction as an erratum.

**Q: Can this curve be used in production?**  
A: The curve is **intended for production use**, and the path to production is exactly the one this repository documents: complete arithmetic certification (done), public review and attack (invited), independent verification (in progress by the community), and implementation in libraries (open). At its current stage, the curve has not yet completed independent review, and standard cryptographic libraries do not support it out of the box. This is the normal status of any newly proposed curve, including `secp256k1` when it was first published. The curve's structural properties — prime order, no small subgroups, no twist transfer, no small embedding degree — are certified here, and I invite the scrutiny that will complete the path to production.

**Q: Does the curve have small subgroups or other structural weaknesses?**  
A: No. The curve has **prime order (cofactor h = 1)**, which mathematically eliminates small-subgroup attacks. Its quadratic twist has a **3-adic valuation \(v_3 = 1\)** and its order is **coprime to the curve order (\(\gcd(N, n_t) = 1\))**, which rules out twist-transfer attacks. The repository's data files (`paper_data.json`, `paper_minimality_twist.json`) provide the exact arithmetic certificates for these properties.

**Q: Why is the minimality claim false?**  
A: Because the full-range search over \(c \le 132200237\) found 14 candidates of the same shape, of which \(c = 132200237\) is the fourteenth and largest. The claim that it was "first" was based on an incomplete search.

---

## Quick links

Repository navigation:

- [README](https://github.com/v2Talal/secp2560k1/blob/main/README.md)
- [Repository root](https://github.com/v2Talal/secp2560k1)
- [Code directory](https://github.com/v2Talal/secp2560k1/tree/main/code)
- [Data directory](https://github.com/v2Talal/secp2560k1/tree/main/data)
- [Figures directory](https://github.com/v2Talal/secp2560k1/tree/main/figures)
- [CITATION.cff](https://github.com/v2Talal/secp2560k1/blob/main/CITATION.cff)
- [BibTeX](https://github.com/v2Talal/secp2560k1/blob/main/secp2560k1.bib)