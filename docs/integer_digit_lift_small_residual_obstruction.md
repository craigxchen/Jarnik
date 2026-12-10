# Small integer residuals need not give small digit-polynomial degree

The ordinary base-expansion lift does not turn a small imaginary value
into a small imaginary polynomial degree. This failure occurs for two
conjugate-primitive Gaussian factors with coprime norms and asymptotically
equal logarithmic sizes. It therefore precedes the harder compatibility
questions in a full Boolean profile.

Here a **signed base-`B` digit lift** means the ordinary digits
`0,...,B-1` of the absolute value of each integer coordinate, with its
overall sign retained. It does not mean a balanced-digit expansion.

## Exact integer family

Choose integers `B>=5`, `5|B`, and `d>=1`. Put `A=B^d` and

```text
H_1=A+i(A-1),
H_2=(3A-1)-i(3A-4).
```

Then

```text
H_1 H_2=(6A^2-8A+4)+i,                              (1)
n_1=N(H_1)=2A^2-2A+1,
n_2=N(H_2)=18A^2-30A+17.                            (2)
```

Both factors are conjugate-primitive. The coordinates of `H_1`
are consecutive. The coordinate gcd of `H_2` divides `3`, while
`3A-1` is not divisible by `3`. In both factors the coordinates
have opposite parity. Coprime coordinates exclude common odd
Gaussian prime factors with the conjugate, and opposite parity
excludes `1+i`.

Their norms are coprime as well. Write `u=3A-2`. Directly,

```text
n_2-9n_1=-4u,
9n_1=2u^2+2u+5.
```

Since both norms are odd, their gcd divides `u`, and the second
identity makes it divide `5`. But `5|A` gives `n_1=1 mod5`, so
`gcd(n_1,n_2)=1`. Thus no shared rational-prime norm accounts for
the cancellation in (1). The product itself is conjugate-primitive,
because its imaginary coordinate is `1` and its real coordinate
is even.

As `A` tends to infinity,

```text
log n_1=2 log A+log2+o(1),
log n_2=2 log A+log18+o(1).
```

For `w=(log n_1+log n_2)/2`, both relative errors
`|log n_j-w|/w` tend to zero. The numerical factors are therefore
balanced in the logarithmic sense used in profile extraction.

## The canonical digit lift

Let

```text
S_B,d(X)=(B-1)(1+X+...+X^(d-1)).
```

The canonical signed digit polynomials of the two factors are

```text
h_1(X)=X^d+i S_B,d(X),
h_2(X)=2X^d+S_B,d(X)-i(2X^d+S_B,d(X)-3).             (3)
```

Indeed, `S_B,d(B)=A-1`; the last imaginary coordinate has constant
digit `B-4`, intermediate digits `B-1`, and leading digit `2`.
All displayed absolute-coordinate digits lie in `0,...,B-1`.
Both Gaussian polynomials have degree exactly `d`.

Nevertheless,

```text
Im(h_1(X)h_2(X))
 =-2X^(2d)+(S_B,d(X)+3)X^d+S_B,d(X)^2               (4)
```

has degree exactly `2d`, with leading coefficient `-2`, while its
value at `X=B` is `1`. Thus the imaginary polynomial has the
largest degree the product permits, despite the constant numerical
residual.

This failure persists with fixed radix `B=5` and unbounded `d`.
The block coefficients are bounded by an absolute constant, and
the coefficients in (4) are `O(d)`. In particular, even logarithmic
coefficient height `O(log d)` does not turn the small evaluated
residual into a degree saving. Polynomial division only says
that (4) minus `1` is divisible by `X-B`; it does not remove its
high-degree terms while preserving the chosen factors.

## Scope of the obstruction

This is an obstruction to the specified canonical lift, not to the
existence of every useful polynomial lift. In fact this particular
family has the alternative, noncanonical lift

```text
g_1(X)=X^d+i(X^d-1),
g_2(X)=(3X^d-1)-i(3X^d-4),
```

whose product has imaginary part identically `1`. Choosing and
controlling carries simultaneously across an entire profile is
therefore an additional requirement; small values alone do not
justify it.

The family has two factors and one thin product. It is **not** a
full Boolean profile, does not contradict the
[Kummer polynomial theorem](boolean_section_kummer_uniform_bound.md),
and does not refute an arithmetic residual-height gap for the
[exact nested class](exact_nested_profile_residual_extraction.md).
No lattice-point counting consequence is asserted.

The [dependency-free checker](check_integer_digit_lift_small_residual_obstruction.py)
verifies the integer identities, primitivity, norm coprimality,
canonical digits, full imaginary degree, and the alternative lift
for `B=5,10,...,100` and `d=1,...,20` (400 cases).
