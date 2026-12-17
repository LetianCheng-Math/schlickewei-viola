# A degree-nine counterexample to the Schlickewei–Viola conjecture

**Letian Cheng · Research draft · 17 December 2026**

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Exact checks](verify.py)

Schlickewei and Viola asked whether a fixed nondegenerate generalized Vandermonde determinant can vanish at infinitely many normalized integer exponent tuples if deleting any row or any column leaves full rank. They conjectured finiteness in [Acta Arithmetica 95 (2000), p. 124](https://matwbn.icm.edu.pl/ksiazki/aa/aa95/aa9522.pdf#page=2). Waldschmidt listed the question as [Conjecture 1.5 in *Open Diophantine Problems* (2004)](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/odp.pdf#page=7).

## The construction

Let $u_i$ be the three roots of $X^3-2X^2+4X-4$ and $v_j$ the three roots of $Y^3-206Y+6$. The nine products $u_i v_j$ are conjugate algebraic integers, and no quotient of two distinct products is a root of unity.

For every nonnegative integer $m$, set $n=4+198m$. Use the nine products as column bases and take the row exponents

$$
T_n=(0,1,3,n,n+1,n+4,n+6,n+13,n+52).
$$

The matrix with entries $(u_i v_j)^t$ for $t$ in $T_n$ has determinant zero and **all 81 cofactors nonzero**. The proof combines a shift of [Berstel's cubic recurrence, recorded by Picon in 1974](https://www.numdam.org/item/ITA_1974__8_3_47_0.pdf#page=4), with a second cubic recurrence. Reduction modulo 199 certifies the cofactor condition for the entire progression.

The authors state the conjecture immediately after Theorem 1.1. That theorem assumes every proper minor is nonzero. A three-by-three minor vanishes in this construction, so the theorem remains intact.

## Reproduce the finite checks

Run the following command with Python 3.10 or later. The script uses only the standard library.

```sh
python verify.py
```

The script checks every cofactor modulo 199 and independently verifies the polynomial, determinant and nine row deletions for the first example using exact integer arithmetic. The paper supplies the number-field and infinite-family arguments. To build the manuscript, run `pdflatex paper.tex` twice.

## Draft status

OpenAI Codex constructed the example and prepared the proof, literature search and verification code for review by Letian Cheng. The manuscript awaits independent review. No priority claim is made.
