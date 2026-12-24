## 2. A deterministic way to isolate hidden characters

For background on deterministic sparse Walsh-Hadamard recovery see [Cheraghchi and Indyk](https://arxiv.org/abs/1504.07648). We give the interpolation argument needed here over a ternary domain with characteristic-two values. They also specify a polynomial procedure for jointly encoded answers. Consider a function
$$
                        P(x)=\sum_{u\in U}C_u\chi_u(x)
$$
with at most $s$ frequencies and nonzero vector coefficients over $\mathbb F_4$. A known upper bound $s\ge1$ suffices. A vector can be a single bit viewed in this field.

Choose an extension $E$ of $\mathbb F_3$ of size $Q>2ns^2$ with the smallest such positive degree $d$. This is a hashing alphabet, independent of $\mathbb F_4$. By enumerating monic polynomials of degree $d$ and testing all possible monic divisors through degree $\lfloor d/2\rfloor$ we find an irreducible in time polynomial in $Q$. For $z\in E$ use the linear map
$$
                  h_z(u)=\sum_{i=0}^{n-1}u_i z^i\in E\simeq\mathbb F_3^d.
$$
Two distinct frequencies collide at at most $n-1$ values of $z$. For more than half the maps all true frequencies are separated simultaneously. Use the transpose with respect to the chosen coordinate bases.

Query $P(h_z^t y+v)$ for every $y\in\mathbb F_3^d$ and each shift $v=0,e_0,\ldots,e_{n-1}$. The transform over $y$ at bin $b$ equals
$$
               \sum_{h_z(u)=b} C_u\chi_u(v).
$$
Orthogonality holds because $3^d$ is invertible in characteristic two. For every nonempty unshifted bin with nonzero sum take a nonzero component. Divide the corresponding shifted components by it. If all ratios are cube roots of unity, their exponents give a candidate vector. Keep all such candidates. A separating map supplies every true vector. Spurious candidates caused by collisions are harmless.

For **each candidate** $v$ take the strict majority of the unshifted bin values at $h_z(v)$ over all $z$, counting zero bins too. For at most $s(n-1)$ maps it collides with a true frequency different from itself. Thus the majority is precisely its coefficient, zero for a false candidate. This proof works also for candidates chosen after seeing every bin. It costs at most $(n+1)Q^2$ vector evaluations and polynomial field work, even by naive transforms. The zero function causes no exception.

In fact $Q>2ns$ suffices. For each true frequency separately, more than half the maps isolate it from every other true one. A single map good for all was unnecessary. This reduces the evaluation bound to $O(n^3s^2)$ for positive $n,s$.
