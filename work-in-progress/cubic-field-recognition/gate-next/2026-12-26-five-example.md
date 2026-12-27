# A primitive five-output gate over the order of discriminant minus 431

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The split-two order](2026-12-26-split-two.md#an-exact-minimum-at-discriminant-minus-431) · [Exact checks](check_five_example.py)

Let $y^3-y+8=0$, $z=(y^2-y)/2$, and $\mathcal O=\mathbb Z+\mathbb Zy+\mathbb Zz$. This is the maximal order of discriminant $-431$ in which two splits completely. Write $\sigma$ for the real embedding and $\tau$ for a nonreal embedding.

**Proposition.** Over $\mathcal O$, the five-by-two matrix $R=(a,b)$ below is lossless at $\tau$, has $a+2b=\mathbf 1$, and has both entries nonzero in every row. It forces the scalar Born rule on $\mathcal O$ and its fraction field, and the tomographic Born rule from every coordinate root $I_r$.

## The gate

Put $a_i=1-2b_i$. In the basis $(1,y,z)$ the coefficients of $b$ and their cubic adjugates are

| $i$ | $b_i$ | $\widetilde b_i$ |
| --- | --- | --- |
| 1 | $(-3,1,-2)$ | $(-4,-2,0)$ |
| 2 | $(-9,3,-5)$ | $(-8,1,3)$ |
| 3 | $(13,-4,7)$ | $(6,-2,-3)$ |
| 4 | $(-66,21,-36)$ | $(-81,-9,18)$ |
| 5 | $(67,-21,36)$ | $(88,12,-18)$ |

The column sums give $\sum_i b_i=2$ and $\sum_i\widetilde b_i=1$. Applying $\sigma$ to the adjugate sum gives $\sum_i|\tau b_i|^2=1$. The marked cross term is $\sum_i\tau b_i-2\sum_i|\tau b_i|^2=0$, and the first squared column norm is $5-4\Re\sum_i\tau b_i+4\sum_i|\tau b_i|^2=1$.

All the $b_i$ are nonzero. A zero $a_i$ would require $b_i=1/2$, which is outside $\mathcal O$. The relation $a_i+2b_i=1$ makes each row primitive. The real root $\sigma(y)$ is negative, so $\sigma(z)>0$ and $\sigma(a_3)=-25+8\sigma(y)-14\sigma(z)<0$. The [primitive-row theorem](2026-12-26-primitive-rows.md#a-test-on-the-coefficients) gives all the forcing assertions. $\square$

## Trace denominators at the split prime

Let $Z$ have the coefficient rows of $b$ in the table, $e=(1,0,0)^{\mathsf T}$, and $H=Z^{\mathsf T}Z-ee^{\mathsf T}$. In the same basis, writing its elements as $m_0,m_1,m_2$, we have
$$
 H=\begin{pmatrix}9103&-2875&4930\\-2875&908&-1557\\4930&-1557&2670\end{pmatrix},\qquad
 H^{-1}=\frac1{17}\begin{pmatrix}-111&-240&65\\-240&-110&379\\65&379&101\end{pmatrix}
       =\bigl(\operatorname{Tr}(s^{-1}m_i m_j)\bigr)_{ij},
$$
where $s=\sum_i b_i^2-1=(32239,-10182,17460)$. In fact $N(s)=7327=17\cdot431$ and $\widetilde s=(-18863,5142,8748)$, so $s^{-1}=\widetilde s/7327$. Both denominators are odd, and $s\equiv1\pmod{2\mathcal O}$, so the trace multiplier is a unit at each of the three primes above two. The reductions of $b$ at $(y,z)=(0,0),(1,0),(1,1)$ are respectively $(1,1,1,0,1)$, $(0,0,1,1,0)$, and $(0,1,0,1,0)$. In the cross identities each has even dot product with the common all-ones reduction of $a$, and any two distinct reductions of $b$ have binary dot product one.
