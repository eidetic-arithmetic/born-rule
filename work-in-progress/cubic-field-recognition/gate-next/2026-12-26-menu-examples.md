# Separate obstructions and a connected three-input gate

**Eidetic Arithmetic research programme: Jason Gray and Nick Etz.**

26 December 2026 · [The menu theorem](2026-12-26-all-menus.md#a-decision-procedure) · [Exact arithmetic](check_menus.py)

Let $\theta^3=2$ and work over $\mathbb Z[\theta]$. Write an element by its three coordinates on $1,\theta,\theta^2$. For any such element $s=(a,b,c)$, the quantity $\nu(s)=|\tau s|^2$ is the real embedding of its cubic adjugate
$$
 \widetilde s=(a^2-2bc,\ 2c^2-ab, b^2-ac).
$$

## A holds and B fails

Use the [four-output difference gate](2026-12-26-difference-gates.md#an-example-where-every-single-prime-passes)
$$
 R_A(x,y)=(ax+by,\ bx+ay,\ d_1(x-y),\ d_2(x-y))
$$
with $a=1+e$, $b=-e$ and
$$
 e=(2846,2259,1793),\qquad d_1=(6659,5285,4195),\qquad d_2=(10399,8254,6551).
$$
Select $a$ in the first row for column one and $a$ in the second row for column two. Under $\theta\mapsto7$ over $\mathbb F_{31}$, the entries $b,d_1$ vanish and $a=1$. Under $\theta\mapsto3$ over $\mathbb F_5$, the entries $b,d_2$ vanish and $a=1$. Lying over supplies primes in the maximal order with the same vanishing and unit conditions. These certify A. All rows are mixed, which rules out B.

## B holds and A fails

Take
$$
 u=(1,1,1),\qquad w=(13,10,8),\qquad h=(30,24,19).
$$
The gate $R_B$ has two pure copies of $u$ and three pure copies of $w$ for each input, followed by the two mixed rows $(h,h),(h,-h)$. Its columns are orthogonal by cancellation. The adjugates
$$
 \widetilde u=(-1,1,0),\quad \widetilde w=(9,-2,-4),\quad \widetilde h=(-12,2,6)
$$
give $2\widetilde u+3\widetilde w+2\widetilde h=1$, proving normalization. The respective field norms are $1,5,4$.

Mark the two $u$ positions in each column. Both mixed rows vanish at a prime over the reduction $\theta\mapsto0$ over $\mathbb F_2$, where $u$ reduces to one. The homomorphism $v(s)=\log|N(s)|$ vanishes on $u$ and is positive on $w$. The elements $u,w$ are independent in their multiplicative group. Indeed, if $u^i w^j=1$, the field norm gives $j=0$ and $\sigma u>1$ gives $i=0$. Hence there is a positive character with $\chi(u)=1/2$ and $\chi(w)=1$. The marked sum in each column is one. This proves B.

Any A selection using a mixed row would need a prime at which one of $h,\pm h$ is a unit and the other vanishes. Such a prime cannot exist, and there is always an unselected row requiring a prime. If both selected rows are pure, at least one copy of the global unit $u$ in each column is in an unselected row, so that row cannot vanish at a prime. This rules out A.

## The two gates force jointly

An A selection for the menu would restrict to an A selection for $R_B$, because each unselected row of $R_B$ still needs a prime. A B marking for the menu would require a pure letter in each column of $R_A$. The [menu theorem](2026-12-26-all-menus.md#a-decision-procedure) therefore gives scalar Born probabilities over the order and field and a unique Hermitian density matrix for each law on the arrays reachable from $I_r$, for every $r\ge1$. Each gate alone admits the counterlaw of its own obstruction.

## Every pair of columns can fail in a connected gate

Define the single three-input gate
$$
 T(x,y,z)=\bigl(R_A(x,az),\ R_B(y,bz),\ d_1z,\ d_2z\bigr).
$$
The first column of $R_A$ has squared marked norm one, so
$\nu(a)+\nu(b)+\nu(d_1)+\nu(d_2)=1$. The two constituent isometries now give losslessness of $T$. Its mixed rows join $x$ to $z$ and $y$ to $z$, so it has no nontrivial block decomposition by permutations of rows and columns.

Obstruction A fails for $T$ because the two pure copies of $u$ in column $y$ leave at least one unselected unit row. Obstruction B fails because column $x$ has no pure letters. Thus $T$ forces the scalar and tomographic laws by the [menu theorem](2026-12-26-all-menus.md#a-decision-procedure).

Each proper pair fails the forcing test.

* With $z=0$, all rows are pure. This rules out scalar forcing and tomography for $r\ge2$ by the [case without mixing](2026-12-26-all-menus.md#menus-with-no-mixing). For $r=1$, mark just $a$ for $x$ and the two $u$ positions for $y$. On the pure letters use the homomorphism that sends $s$ to $\operatorname{ord}_2|N(s)|+\operatorname{ord}_{31}|N(s)|+\operatorname{ord}_5|N(s)|-2\operatorname{ord}_{227}|N(s)|$. It is zero on $a,u$ and strictly positive on $b,d_1,d_2,w,h$. The character with $\chi(a)=1$ and $\chi(u)=1/2$ exists by independence and gives marked sums one. Its probability for the $a$ output of a first-column split is one, whereas $\nu(a)<1$.
* With $y=0$, select $a$ for $x$ in the first row of $R_A$ and $a^2$ for $z$ in its second row. At both test primes above $b$ vanishes, so the selected letters are units, the other entries in the selected rows vanish and every row from $R_B(0,bz)$ vanishes. Each remaining unselected row contains only multiples of $d_1$ or only multiples of $d_2$, so use the corresponding prime above. This is A.
* With $x=0$, the two mixed rows are $(h,bh)$ and $(h,-bh)$ in columns $y,z$. They vanish at the prime over $\theta\mapsto0$ in $\mathbb F_2$. Take $v(s)=\operatorname{ord}_2|N(s)|$ and mark every odd-norm pure letter, which is a unit there. The marked positions for $y$ are two copies of $u$ and three of $w$. Those for $z$ have letters $a^2,-ad_1,-ad_2,d_1,d_2$, each once. In particular $N(b)=-310$ is even. The elements $u,w,a,d_1,d_2$ are multiplicatively independent. Their norms are $1,5,5^2\cdot227,31\cdot109,5\cdot811$, so the primes $227,109,811$ and then $5$ force all exponents except the one on $u$ to vanish in any relation. Finally $\sigma u>1$ forces that exponent to vanish. Assign $\chi(u)=1/4$, $\chi(w)=1/6$ and $\chi(a)=\chi(d_1)=\chi(d_2)=1/3$. Divisibility extends this character to $K^\times$, where $\chi(-1)=1$. The marked sums in $y,z$ are $2/4+3/6=1$ and $3/9+2/3=1$. This is B.

## A direct sum also has failing pairs

The single four-input gate $R_A\oplus R_B$ is lossless and forces the same scalar and tomographic probabilities. Padding either pair of inputs by two zeros lets it run the corresponding constituent gate with zero rows discarded. Conversely one application of the four-input gate can be made by applying the two original gates to the disjoint pairs in succession. This gives the same reachable arrays.

There are six two-column restrictions. The restrictions to the first two and last two columns are the individual gates and fail as above. Each of the other four restrictions has only pure rows and admits the same marking as the $z=0$ restriction of $T$. Thus none forces the scalar or tomographic probabilities, including the experiment with $r=1$.
