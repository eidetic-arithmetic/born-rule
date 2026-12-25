# Archived mathematical context excerpts

The original sections retain links to earlier private mathematical manuscripts. The following exact line-range extracts supply the cited field-recognition, Gram descent, wire and clock context. These are quoted TeX fragments, not standalone compilable documents, and retain their historical theorem labels. All source references use the pinned upstream snapshot `9b8dc427324b9c5f60026239be0b0ad6ccf931ab`. Earlier arguments may cite other sections not reproduced here; no full upstream proof audit is claimed.

## Quantum-Kinematics-from-Cubic-Arithmetic.tex

Source path: `research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/quantum-and-foundations/quantum-kinematics-from-cubic-arithmetic/Quantum-Kinematics-from-Cubic-Arithmetic.tex`  
Git blob: `093249a5951265c3f5a3ce64c0265d73dbef6210`

### Original lines 450–474

```latex
A laboratory can recognize the same source from the way substitutions act, before deciding that any one of them is a clock. Take a finitely generated free group of additive labels $L$ and an additive readout $\pi:L\to V$ with dense image in a real signal plane. The plane carries its ordinary topology; neither an inner product nor a multiplication on it is prescribed. Extend $\pi$ real-linearly. A stable substitution is an additive native gate for which convergent differences of signals tending to zero have output differences tending to zero. By additivity and density it extends to a real-linear map on the signal plane. A coarser one-dimensional linear record $\ell$ can be retained through a substitution $T$ when the output record is determined by the input record, equivalently $\ell T=c_T\ell$ on the plane for some real $c_T$. Here determination is tested on the whole plane, or by a continuous decoder on the dense native readings. With arbitrary set-theoretic decoding, a generic real functional is injective on the countable native labels: the excluded functionals form only countably many lines. Such a record would vacuously retain every substitution. This is the substitution test of Section~\ref{sec:obs-dual} on an additional quotient.

\Needspace{3.25\baselineskip}\begin{theorem}[Recognition by the absence of a stable one-dimensional record]\label{th:blind-line-recognition}
Three counters are the least number which can have dense readout in a real plane. At this rank write $W=\ker(\pi_{\mathbb R})$. The following three properties of the labelled source are equivalent.
\begin{enumerate}
\item No nonzero one-dimensional real linear record can be retained through every stable native additive substitution.
\item At some $w\ne0$ in $W$ a rational polynomial of degree at most three is locally nonnegative and its entire local zero set is $W$.
\item Some stable reversible native substitution contracts lengths by a constant factor strictly between zero and one in some positive quadratic calibration of the plane.
\end{enumerate}
Whenever one holds, the rational algebra of stable substitutions is a field $K$ of degree three and signature $(1,1)$. A choice of any nonzero rational label as unit identifies the native labels with a full lattice in $K$. The positive stationary cubic at a chosen positive blind reference is unique up to positive scale. In the field coordinates it is the determinant of multiplication, and its transverse quadratic response supplies the plane's distinguished intensity up to scale. Even a restricted menu suffices for recognition if it contains one certified stable additive gate whose induced plane map has no real eigenline.
\end{theorem}
\begin{proof}
Two independent vectors spanning a plane generate a discrete lattice. To calculate the entire substitution algebra at the next rank, first allow a real quotient of dimension $n-1$ of $\mathbb Z^n$ with dense image and blind line $\mathbb R w$. The coordinates $w_1,\ldots,w_n$ are rationally independent. Otherwise a nonzero integral row annihilating $w$ would factor through the quotient as a nonzero continuous linear functional integer-valued on a dense subgroup. Put
\[
 E=\sum_i\mathbb Qw_i\subset\mathbb R,\qquad
 K=\{a\in\mathbb R:aE\subset E\}.
\]
The second set is a field: every nonzero multiplier is an injective endomorphism of the finite-dimensional rational space $E$ and is therefore onto. Its degree divides $n$, since $E$ is a $K$-space. A rational matrix $M$ acts stably after clearing denominators exactly when $Mw=a w$ for some real $a$. Indeed a continuous additive action extends real-linearly to the quotient and preserves the kernel; conversely that preservation is enough to descend the real-linear action. The equations $Mw=aw$, in the indicated rational basis of $E$, specify one and only one $M$ for each $a\in K$. Thus the full algebra is $K$, described intrinsically by the rational relations in the blind direction. A change of integral basis or rescaling of $w$ preserves this description.

At rank three the two possibilities are $K=\mathbb Q$ and $[K:\mathbb Q]=3$. Scalars preserve every line record. In degree three the rational label space becomes one-dimensional over $K$: evaluation $a\mapsto M_a v$ at any nonzero rational seed $v$ is injective and the dimensions agree. In embedding coordinates the multiplication matrices act separately on the three embeddings, by the Vandermonde change of basis. The real embedding $a\mapsto a$ acts on the blind line by construction. For a totally real field the remaining two real embeddings give two plane-coordinate records retained by every substitution. For a mixed field every nonrational element acts on the observed plane by a nonreal scalar: its three conjugates are distinct and there is only one real one. Such a gate has no real eigenline even after a denominator has been cleared. This proves the equivalence between the first property and mixed cubic arithmetic. Given plane coordinates, $({\rm tr}\,T)^2-4\det T<0$ tests the required single gate, in any basis. Its sign needs no intensity calibration.

Write $I$ for the lattice of labels in these field coordinates. The multiplier order $O_I=\{a:aI\subset I\}$ is a full order: a common integer multiple of a rational basis of $K$ acts integrally. It contains a contracting unit. For completeness its embedding in $\mathbb R\times\mathbb C$ is a lattice by the same invertible change of basis. For each large $N$ a box of real side proportional to $N^2$ and two transverse sides proportional to $1/N$ contains a nonzero lattice point $x_N$, all constants independent of $N$. Indeed choose the constants so the half-sized box has volume larger than a fundamental parallelepiped. Two of its points then coincide modulo the lattice by translating its pieces into the parallelepiped and comparing volumes. Their difference is the required point. The nonzero integer norms of $x_N$ stay bounded, while $|\tau x_N|$ tends to zero. Infinitely many distinct $x_N$ therefore have the same signed norm $m$ and the same residue modulo $mO_I$. For two such elements $x,y$, one has $m/y\in O_I$ by the integral characteristic polynomial of multiplication by $y$. Hence $x/y=1+[(x-y)/m](m/y)\in O_I$, and the inverse is obtained by switching $x,y$. Choosing unequal marked moduli yields a unit with $0<|\tau(x/y)|<1$. The calibration $|z|^2$ gives the third property. Conversely Theorem~\ref{th:inverse-clock-source} applied to the pullback of the proposed plane calibration gives a mixed cubic field and its stable substitution algebra.

In that field description the norm has an integral multiple in native coordinates and reads $r|z|^2$. On a neighborhood with $r>0$ its zero set is precisely $W$. Conversely, suppose the second property holds. Every first derivative and the value vanish on an interval of $W$; polynomial identity extends this to the line. In the decomposition into homogeneous degrees, the constant and linear parts vanish, and the rational Hessian of the quadratic part annihilates $w$. Rational independence of its coordinates forces the matrix to be zero. What remains is a homogeneous ternary cubic. A nonzero rational direction along which its derivative vanishes identically would translate the local zero set off $W$, since $W$ contains no nonzero rational vector. The recognition theorem of Chapter~\ref{ch:ar-atom} now gives a mixed cubic field with the stated blind line; its multiplication operators are stable. Finally, in the three embedding coordinates, stationarity of any rational polynomial of degree at most three on the blind line propagates by Galois symmetry to stationarity on each conjugate axis. At most three factors are available, and each axis needs at least two factors outside it. This leaves only the norm monomial. Local positivity orients its sign. Its transverse Hessian is a positive multiple of the marked modulus square. This completes the equivalence.
\end{proof}
```

### Original lines 665–677

```latex
\label{ch:ar-atom}

At a cheapest integer triple of fixed sum, compare the cost of opposite displacements. We first classify the cubics for which an isolated irrational equilibrium is possible, then compute the limit of this comparison without asking the apparatus to evaluate an embedding.

\Needspace{3.25\baselineskip}\begin{theorem}[Recognition at a ternary singularity]
Let $P$ be a homogeneous rational ternary cubic, nonnegative in a neighborhood of a singular direction $d=(1,\alpha,\gamma)$ in $\mathbb R^3$. Suppose $1,\alpha,\gamma$ are linearly independent over $\mathbb Q$ and $v\mapsto D_vP$ is injective on $\mathbb Q^3$. Then $K=\mathbb Q+\mathbb Q\alpha+\mathbb Q\gamma$ is a field. It has one real embedding and two conjugate nonreal embeddings. After a rational invertible change of coordinates, $P$ equals a positive rational multiple of its field norm. On a positive real longitudinal coordinate $s$ its transverse reading has the form $s|z|^2$, up to this common factor.
\end{theorem}

\begin{proof}
Write $b=(1,\alpha,\gamma)$. The map $(v,w)\mapsto D_vP+X_1(w\cdot X)$ from two copies of $\mathbb Q^3$ to the six-dimensional space of quadrics is injective. Evaluation at $b$ forces $w\cdot b=0$ and hence $w=0$; the assumed injectivity then forces $v=0$. Surjectivity by dimension shows that each $b_i b_j$ lies in $K$ upon evaluation. Thus $K$ is closed under multiplication. Multiplication by a nonzero member is an injective endomorphism of a finite-dimensional vector space, hence surjective, giving its inverse in $K$.

For the three embeddings $\sigma_i$ of $K$, the vectors $b^{(i)}=(\sigma_i b_j)_j$ form a basis over the splitting field. Indeed a nonrational element generates the prime-degree field, and for the power basis the assertion is the Vandermonde determinant at its three distinct conjugates. Each $b^{(i)}$ is singular, since the gradient has rational coefficients. In coordinates $X=\sum_i t_i b^{(i)}$, vanishing of the gradient at each coordinate axis kills $t_i^3$ and $t_i^2 t_j$. The sole remaining monomial is $c t_1t_2t_3$ with $c\ne0$. The rational isomorphism $a\mapsto (\operatorname{Tr}_{K/\mathbb Q}(ab_j))_j$ has coordinates $t_i=\sigma_i(a)$, so $c=P((\operatorname{Tr}(b_j))_j)$ is rational. If all three embeddings were real, the real points with coordinates $(1,h,h)$ and $(1,h,-h)$ would approach $b$ with opposite nonzero scores. Thus two embeddings are conjugate and real inputs have coordinates $(s,z,\bar z)$. Local positivity at $b$ gives $c>0$.
\end{proof}
```

### Original lines 1050–1103

```latex
The probability experiment can also be specified without naming a splitter. Its input is the rational norm cubic of a field $K$ of signature $(1,1)$ and a list of scalar outputs in $K$. The readings of separated labels are classical counts. For an unresolved block we declare a linear refinement lossless if it preserves the entire cubic difference for every reference and every input. This can be tested by comparing finitely many rational coefficients. The declaration that grouped probabilities are preserved under these replacements is the operational hypothesis. The list of allowed replacements is then calculated.

Write $\sigma,\tau,\bar\tau$ for the three embeddings and define
\[
 B(s,x)=\tfrac12\{N(s+x)+N(s-x)-2N(s)\}.
\]
For a rational linear map $R:K^h\to K^k$ test the identity
\begin{equation}
 \sum_{j=1}^k B(s,(Rx)_j)=\sum_{i=1}^h B(s,x_i) \quad\text{for all }s,x .
 \label{eq:rawloss}
\end{equation}
Every appearance of $R$ here is in rational coordinates. Integral experiments test the identity because a polynomial vanishing on an integer lattice vanishes identically, by successive univariate interpolation. Maps with denominators may be tested on a common finite-index input lattice.

\Needspace{3.25\baselineskip}\begin{theorem}[Recognition of all lossless wires]\label{th:wiresfromcubic}
A rational-linear map passes \eqref{eq:rawloss} precisely when it is $K$-linear and satisfies $\tau(R)^*\tau(R)=I_h$. In particular, all square lossless wires over the field are rational orthogonal matrices. A one-input splitter with multipliers $a_1,\ldots,a_k\in K$ passes the test exactly when $\sum_j|\tau a_j|^2=1$.
\end{theorem}
\begin{proof}
In real coordinates $s=(t,w)$, $x=(r,z)$ one has $B(s,x)=t|z|^2+2r\operatorname{Re}(\bar w z)$. Evaluating at $(1,0)$ shows that the transverse squared norm is preserved. In particular the real longitudinal subspace maps into the output longitudinal subspace. Over the splitting field this is the subspace belonging to the real embedding in the decomposition into three embedding summands. Its inclusion is an equality of zero matrix blocks over that field. Galois conjugation and rationality of $R$ transport the inclusion to each of the other two corresponding summands. A map preserving the matching summands intertwines multiplication by all field elements, since each element acts by its corresponding scalar on each summand. Hence $R$ is $K$-linear, and the transverse test yields the matrix identity.

Conversely, let $R$ be $K$-linear with the stated matrix identity. The splitting group is $S_3$: it acts transitively on the three embeddings by irreducibility, and complex conjugation interchanges the two nonreal embeddings. Transporting $\bar\tau(R)^t\tau(R)=I$ through this group gives $\sigma(R)^t\tau(R)=I$ as well. The two identities conserve both terms of $B$, giving \eqref{eq:rawloss}. If $h=k$, the inverse belongs to $\tau(K)$ and equals the adjoint; the entries thus belong to $\tau(K)\cap\bar\tau(K)=\mathbb Q$. Indeed the two distinct cubic conjugate fields have prime degree and cannot coincide: equality would make the stabilizers of two different embeddings in $S_3$ identical. The remaining assertion follows for $h=1$.
\end{proof}

There is no exceptional nonreal setting on which the probability argument depends. Consider permutation-equivariant probabilities on every finite nonzero list in $K$. Suppose that rational orthogonal mixing and zero padding inside an unresolved block preserve its total probability and every probability outside it, as in Section~\ref{sec:ar-splitter}. Consider any additional menu of lossless one-input splitters.

\Needspace{3.25\baselineskip}\begin{theorem}[Exact criterion for choosing a probability law]\label{th:anysplit}
The squared-amplitude probabilities are the only invariant rule exactly when the menu contains a splitter with at least one multiplier outside $\mathbb Q$. A single such splitter suffices, regardless of the values of its coefficients.
\end{theorem}
\begin{proof}
Fix such a splitter. Write $s_j=\sigma(a_j)$, $z_j=\tau(a_j)$. The two identities in the preceding proof give $\sum |z_j|^2=1$ and $\sum s_jz_j=1$. Cauchy--Schwarz implies $\sum s_j^2\ge1$. Equality would give $z_j=s_j$ for all $j$, by $\sum_j|z_j-s_j|^2=0$. Then every $a_j$ would be rational. Consequently $\sum s_j^2>1$. Moreover $\operatorname{Re}\sum z_j^2=1-2\sum(\operatorname{Im} z_j)^2<1$, since any nonrational member of $\tau(K)$ is nonreal.

For clarity, the argument with positive total Gram matrices from Section~\ref{sec:ar-splitter} depends only on the rational dimension three and on the linear maps of the splitter. For each positive definite rational total $M$ the rational orthogonal equivalences identify grouped probabilities with the values of a positive functional on sub-Grams $0\le X\le M$. Refining labels of half the total and retaining the other half shows that functional is fixed by $X\mapsto\sum U_j X U_j^t$, where $U_j$ represents multiplication by $a_j$. On a rank-one input it is a nonnegative quadratic in $(r,z)$. The coefficient of $r^2$ must vanish since $\sum s_j^2>1$. Positivity then kills the $r,z$ cross terms. The anisotropic term $\operatorname{Re}(b z^2)$ must vanish since $\sum z_j^2\ne1$. The remaining coefficient of $|z|^2$ is determined by normalization at $M$.

At least two nonzero multipliers have nonrational ratio. Otherwise $a_j=q_j a$ for rationals $q_j$ and one $a\ne0$. Losslessness would give $|\tau a|^2=1/\sum q_j^2\in\mathbb Q$ and hence $\sigma(a)=N(a)/|\tau a|^2\in\mathbb Q$, a contradiction. Choose two with nonrational ratio $a/b$. On any nonzero input $x$ two rounds include $xa^2,xab,xb^2$. These span $K$ over $\mathbb Q$, since $1,a/b,(a/b)^2$ are a basis. Thus every singular total refines to a positive definite total, and grouping back proves uniqueness on all lists. If all multipliers are rational then the real-place probabilities $\sigma(x_i)^2/\sum_j\sigma(x_j)^2$ satisfy every invariance. They disagree with the transverse law on some $(1,x)$: equality for all $x$, including all rational translates of each $x$, would imply $\sigma x=\operatorname{Re}\tau x$ and $(\sigma x)^2=|\tau x|^2$, forcing $\tau(K)\subset\mathbb R$.
\end{proof}

\Needspace{3.25\baselineskip}\begin{corollary}[An explicit three-output splitter in every mixed cubic]\label{cor:threeout}
Choose a nonrational element of $K$ and subtract one third of its trace, obtaining a primitive element $t$ with minimal polynomial $X^3+pX+q$, $p,q\in\mathbb Q$. Put
\[
 U=t-q,\qquad V=t^2+1+p,\qquad D=1+p+q^2 .
\]
Then $D>0$. At any nonzero rational setting $h$, the list of three field coefficients
\[
 \frac{1}{1+Dh^2}\bigl(1-Dh^2,\ 2hU,\ 2hV\bigr)
\]
satisfies the whole cubic identity~\eqref{eq:rawloss} and forces the unique probability rule of Theorem~\ref{th:anysplit}.
\end{corollary}
\begin{proof}
Let $r=\sigma(t)$ and $z=\tau(t)$. The elementary symmetric functions of the three roots give $z+\bar z=-r$ and $z\bar z=r^2+p$. Expanding gives
\[
 |z-q|^2=q^2+qr+r^2+p,\qquad
 |z^2+1+p|^2=1-qr-r^2,
\]
where $r^4=-pr^2-qr$ in the second identity. Both quantities are nonnegative, the first strictly positive since $z$ is nonreal. Their sum is $D$. Now $(1-Dh^2)^2+4Dh^2=(1+Dh^2)^2$ proves losslessness by Theorem~\ref{th:wiresfromcubic}. The second coefficient is nonrational for every allowed $h$.
\end{proof}
```

### Original lines 2038–2052

```latex
\Needspace{3.25\baselineskip}\begin{theorem}[Composition recovered as the kernel of native comparisons]
\label{th:rev-tracebalance}
Allow finite signed sums of pairs $(x,y)$ with $x\in O^m$, $y\in O^n$. The scalar measurements on a pair are $J(x_i,y_j,h)$, where $i,j$ are selectable ports and $h$ runs over an integral basis of $O$. The readout of a sum is the sum of its readings. Modulo equality of all observed readings, this group of histories is canonically $O^m\otimes_O O^n$. Separate additivity and transfer of every $a\in O$ are consequences of observed equality. The $3mn$ displayed integer measurements are jointly sufficient, and no smaller collection of additive rational-valued scalar measurements separates all classes.
\end{theorem}
\begin{proof}
The truncated power series $\log(1+v)=v-v^2/2+v^3/3$ through degree three identifies $2J$ with the mixed third logarithmic derivative of the translated norm. Over a splitting field the norm is the product of the three linear embedding factors. Its logarithmic derivative is therefore the sum of the three scalar logarithmic derivatives, giving
\[
              J(a,b,c)=\sum_{\gamma:K\hookrightarrow\mathbb C}
                                   \gamma(a)\gamma(b)\gamma(c)
                       =\operatorname{Tr}_{K/\mathbb Q}(abc).
\]
This calculation proves the meaning of the readout from the polynomial. No wire for multiplying the two signals enters its definition.

For a signed sum with signs $s_k$, form the array $w_{ij}=\sum_k s_k x_{ki}y_{kj}$. The trace pairing on $K$ is nondegenerate: for $v\ne0$, taking $h=v^{-1}$ gives $\operatorname{Tr}(vh)=3$. An integral basis spans $K$ over $\mathbb Q$, so the readings at that basis determine each $w_{ij}$. Conversely it determines them. Every array occurs because the pair $(a e_i,e_j)$ deposits $a$ in the indicated cell only. Hence the observational quotient is the additive group of all these arrays. Its generating map is separately additive and obeys $(ax,y)=(x,ay)$ in the quotient. Conversely in the abstract balanced tensor module these relations reduce every history to the sum of its cell generators $w_{ij}e_i\otimes e_j$. The two constructions are inverse. Any $s$ additive rational-valued measurements on the quotient extend to a rational linear map on a space of dimension $3mn$ into $\mathbb Q^s$. For $s<3mn$ a nonzero rational kernel vector can be cleared into the integral lattice.
\end{proof}
```

### Original lines 2360–2405

```latex
\Needspace{3.25\baselineskip}\begin{theorem}[The missing circle in a clock record]\label{th:phase-clock-observer}
For any \(\eta\in S^1\), an exact calibration on \(X\) exists, even measurably almost everywhere, if and only if \(\eta^{r_j}=1\) at some finite level. Then it exists continuously. On a finite clock of period \(r\), the smallest possible maximum angular error is \(d(\eta^r,1)/r\), where \(d\) is shortest arc length on the unit circle. Equivalently, writing \(\eta=e^{i\alpha}\), the least maximum chord error is \(2\sin(\operatorname{dist}(r\alpha,2\pi\mathbb Z)/(2r))\). For the cubic unit above and unbounded periods, continuous calibrations therefore have arbitrarily small uniform edge error while no exact measurable calibration exists.

Every nonempty compact clock extension with a continuous exact calibration maps continuously onto \(X\times S^1\) over \(X\), with advance \((t,w)\mapsto(Tt,\eta w)\), if \(\eta\) has infinite order. This product itself admits the exact calibration \(g(t,w)=\bar w\).
\end{theorem}
\begin{proof}
A finite-level calibration is \(g(t)=\eta^{-t}\) when the indicated power is one. Conversely, average a measurable exact \(g\) on each residue class of each clock. Invariance of the measure makes the resulting function \(g_j\) satisfy \(g_j(t+1)=\eta^{-1}g_j(t)\). After \(r_j\) steps all its values must vanish unless \(\eta^{r_j}=1\). If every average vanished, \(g\) would be orthogonal in \(L^2\) to every finite cylinder function. Such functions are dense: the cylinders generate the Borel sets, and the class of sets whose indicators can be approximated in \(L^2\) contains the cylinder algebra and is closed under increasing unions and decreasing intersections. This contradicts \(|g|=1\).

On a finite cycle the product of the residual phases is \(\eta^r\), so the angular triangle inequality gives the lower bound. Take a root \(\delta^r=\eta^r\) of smallest absolute argument and put \(g(t)=(\delta/\eta)^t\). It is periodic and has the constant residual \(\delta\), attaining the bound. In particular the minimum is at most \(\pi/r\).

On a compact extension with projection \(\pi\) and exact frame \(g\), the map \(y\mapsto(\pi(y),\overline{g(y)})\) intertwines the advances. Its image is closed and contains a forward orbit. Every orbit meets each product of a finite residue cylinder and an angular arc: after choosing the required residue, successive visits rotate by \(\eta^{r_j}\), whose powers are dense on the circle. Hence the map is onto.
\end{proof}

The circle in this theorem can be observed using integer comparisons. Let \(a_n\) be the constant coefficient of \(v^n\) in the power basis. Since the other two basis elements have zero trace,
\[
       3a_n=\sigma(v)^n+2|\tau(v)|^n\operatorname{Re}(\eta^n).
\]
Here \(\sigma(v)/|\tau(v)|<1\). Record the finite clocks together with the future signs \(\boldsymbol1_{a_{n+k}\ge0}\), \(k\ge0\), and form the recurrent completion, the intersection of the closures of these records for \(n\ge N\) over all \(N\). Along any sequence of times tending to infinity and converging to a record, every limit point \(w\) of \(\eta^n\) predicts each sign for which \(\operatorname{Re}(w\eta^k)\ne0\). Distinct angles \(w,w'\) predict strictly opposite signs at some \(k\): there is an open arc of rotations placing them strictly on opposite sides of the imaginary axis, and the powers of \(\eta\) enter that arc. There is consequently a unique possible \(w\) for each recurrent record. Taking the joint recurrent closure with the angles gives a compact graph projecting bijectively onto the record space, hence a continuous angle reading. Its image over each completed residue clock is the entire circle by the same cylinder argument as above. An observer with a history of this single integral facet can supply the missing calibration. A clock that retains every finite congruence and drops these signs cannot.

\section{A fixed integer comparison}
Take \(m\) signals \(a_j\in K=\mathbb Q(\theta)\). Write \(z_j=\tau(a_j)\), \(r_j=|z_j|\). A single common rational attenuation of the inputs ensures \(r_j<1/(5m)\); it cancels in all normalized outputs. Label \(j\) has rational offset \(c_j=(j-1)/m\). Choose a fixed integer \(N_0\ge1\) such that \(N_0(1+\theta+\theta^2)>\max_j(|\sigma a_j|+c_j)\). For every integer \(n\ge N_0\) consider the integer lifts \(n\le p,q\le 2n\). At such a lift use \(X=n\theta^2+p+q\theta-c_j\) and compare two costs
\[
   S_{\rm alt}=N(X-a_j)+N(X),\qquad
   S_{\rm rest}=\tfrac12\{N(X+a_j)+N(X-a_j)\}.
\]
The label fires if some lift has \(S_{\rm alt}<S_{\rm rest}\). Both costs are fixed rational cubics in the coordinates of the lift and signal. Denominators can be cleared once for a fixed list, and feasibility at any given time is checked on a finite integer box. For all sufficiently large times the real embeddings of \(X,X+a_j,X-a_j\) are positive, even on the real box; hence all constituent norms are nonnegative there.

\Needspace{3.25\baselineskip}\begin{theorem}[Frequencies of a fixed comparison detector]\label{th:detector}
After finitely many initial times at most one label fires on each trial. The fraction of all exposures on which \(j\) fires, and its fraction among the recorded firings for a nonzero list, tend respectively to
\[
             \frac{\pi |z_j|^2}{A},\qquad
             \frac{|z_j|^2}{\sum_i |z_i|^2}.
\]
A zero signal never fires. For a fixed lag \(h\), the limiting frequency of a firing at \(i\) and a firing \(h\) steps later at \(j\) is the normalized area of \(D_i\cap(D_j-h\beta^2)\), where \(D_i\) denotes the open torus disk with center \(c_i+z_i\) and radius \(r_i\).
\end{theorem}
\begin{proof}
For a single label set \(s=\sigma X\), \(y=\tau X\), \(b=\sigma a_j\), \(z=z_j\), \(r=|z|\). A direct expansion using \(N(X)=s|y|^2\) gives
\[
  \frac{S_{\rm alt}-S_{\rm rest}}s
     = |y-z|^2-r^2-\frac bs\bigl(|y|^2+r^2\bigr).
\]
On the given box \(s\ge n\) for large \(n\). For \(a_j=0\) the raw difference is \(N(X)\), nonnegative on the allowed operating domain; the device starts at a time when all real factors are positive. For \(r>0\) and \(|b|/s\le1/2\), any winning lift satisfies
\(\tfrac12|y|^2-2r|y|-\tfrac12r^2<0\), hence \(|y|<5r\). On all potential winners the error term has modulus at most \(26|b|r^2/n\). In particular, for any fixed \(0<\epsilon<r\), the disk of radius \(r-\epsilon\) about \(z\) eventually consists of winning lifts, and every win lies inside the disk of radius \(r+\epsilon\). A lift within either disk has \(p=n\theta^2+O(1)\), \(q=n\theta+O(1)\) by independence over \(\mathbb R\) of \(1,\beta\) in the plane. Because \(1<\theta,\theta^2<2\), such a lift is in the permitted box for all sufficiently large \(n\).

Thus a clock visit to the inner torus disk for label \(j\) always fires it, and every firing requires a visit to its outer disk. The offset distances are at least \(1/m\) for distinct labels modulo \(\Lambda\). Any point in the unexpanded disk lies within \(2r_j<2/(5m)\) of its offset, so the finitely many outer disks are disjoint for sufficiently small \(\epsilon\). Apply area sampling and let \(\epsilon\) tend to zero. Dividing a label count by the sum of all counts gives the conditional law. The same sandwiches apply at two fixed times separated by \(h\); intersection boundaries have zero area. This proves the joint formula.
\end{proof}
```

## Arithmetic-Origins-of-Hermitian-Response-Cones-and-Their-Composition.tex

Source path: `research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Arithmetic-Renormalization/flagships/quantum-and-foundations/hermitian-response-cones-and-composition/Arithmetic-Origins-of-Hermitian-Response-Cones-and-Their-Composition.tex`  
Git blob: `2ab02daa33d9198114089634096ad27e95344f3e`

### Original lines 135–180

```latex
The denominator is nonzero since \(a>1>|\lambda|\). This readout retains the whole response on native test vectors while canceling the carrier phase.

\section{Which matrices occur exactly?}\label{exact}
Write \(E_v=v^*v\) for a row in \(F^m\), now in complex coordinates. Let \(\cG_m\) denote the finite sums \(\sum_j q_j E_{v_j}\), with \(q_j\in\Q_{>0}\), including the empty sum. Clearing denominators gives exactly the external responses of Section~\ref{construction}. This is a cone over the nonnegative rationals. In particular, referring to it as matrices with entries in \(F\) would be incorrect: the entries involve two distinct cubic fields.

\begin{lem}[Three conjugate blocks]\label{three}
Complex conjugation \(c\) and the automorphism \(g:\theta\mapsto\beta,\ \omega\mapsto\omega\) generate \(\operatorname{Gal}(L/\Q)=S_3\). With \(g\) acting entrywise,
\[
 \Her_m(L)\otimes_\Q\R\ \longrightarrow\
 \Her_m(\C)\oplus\Mat_m(\C),\qquad H\longmapsto(H,gH)
 \label{slots}
\]
is a real-linear isomorphism, with the displayed formula on rational tensors. Under this identification \(E_{\tau(v)}\) has coordinates
\((\bar z^{\,t}z,\ t^{\,t}\bar z)\), for the real and complex rows \(t=\sigma(v)\), \(z=\tau(v)\).
\end{lem}
\begin{proof}
The cubic is Eisenstein at 2 and its real field has degree three. Adjoining \(\omega\) doubles the degree; all three roots are then present. The automorphisms permute the roots as a transposition and a three-cycle, with \(cgc=g^{-1}\). The fixed field of \(c\) is \(\Q(\theta)\). A diagonal entry belongs to this field, and recording its real embedding and one nonreal embedding gives the usual real Minkowski isomorphism. For an upper off-diagonal entry \(h\in L\), the two output matrices record \(h,gh,g(ch)\); conjugating the last gives \(g^{-1}h\). These three embeddings of \(L\) are representatives modulo postcomposition by \(c\). They identify \(L\otimes_\Q\R\) with \(\C^3\), by separability (or the Vandermonde determinant for a primitive element). This proves the isomorphism entry by entry. Finally \(g\) cycles \(t,z,\bar z\), giving the formula.
\end{proof}

\begin{thm}[Exact Gram descent]\label{gram}
For a positive semidefinite \(H\) the following are equivalent: \(H\in\cG_m\); its entries lie in \(L\) and its row space is defined over \(F\). If these conditions hold, \(3\rank H\) integral rows suffice with positive rational weights. For inputs in \(L\) membership and construction are effective.
\end{thm}
\begin{proof}
A positive sum vanishes on a vector exactly when every summand row kills it. Taking annihilators proves the row-space necessity; entries are visibly in \(L\).

We first prove sufficiency for \(H>0\). Regard \(K^m\) as a \(3m\)-dimensional rational space of coefficient rows. Polarizing \(v\mapsto E_{\tau(v)}\) defines a rational linear map \(\Phi\) on its symmetric square, taking \(v^tv\) to \(E_{\tau(v)}\) in a rational basis. We will lift the rational target \(H\) to a \emph{positive definite} rational symmetric matrix in the fiber of \(\Phi\).

Over \(\R\), use coordinates \(t,x,y\) with \(z=x+iy\). Write \(\langle u_i v_j\rangle\) for the \((u_i,v_j)\) entry of an unknown real symmetric matrix of second moments; no probability measure is required. Let \(H=A+iB>0\), \(A^t=A,\ B^t=-B\), and \(G=gH\). By Lemma~\ref{three}, the only constraints are
\[
 \langle\bar z_i z_j\rangle=H_{ij},\qquad
 \langle t_i\bar z_j\rangle=G_{ij}.
\]
For the \(x,y\) principal block and the cross block with \(t\), choose
\[
 W=\tfrac12\begin{pmatrix}A&B\\-B&A\end{pmatrix},\qquad
 D=\begin{pmatrix}\operatorname{Re}G&-\operatorname{Im}G\end{pmatrix}.
\]
Then \(\langle x_ix_j+y_iy_j\rangle=A_{ij}\) and
\(\langle x_i y_j-y_i x_j\rangle=B_{ij}\), as required. The real matrix \(W\) is positive definite: twice its quadratic form on \((u,v)\) equals the Hermitian form of \(H\) on \(u-iv\). The unconstrained block \(\langle t_i t_j\rangle\) can be set to \(I+DW^{-1}D^t\). Completing the square now gives a positive definite real lift of both blocks at once. In particular even very large conjugate entries of \(G\) impose no further positivity condition.

Return by invertible real congruence to power-basis coordinates. The fiber of \(\Phi\) over \(H\) is an affine linear system over \(\Q\). Real solvability implies rational solvability by row reduction, and its rational points are dense in its real points by a rational nullspace basis. Positive definiteness is open, so a rational positive definite lift exists. Rational \(LDL^t\) elimination has positive rational pivots and at most \(3m\) columns. Applying \(\Phi\) gives the required positive rational sum; multiply each rational field row by an integer denominator and divide its weight by the square of that integer.

For rank \(k<m\) choose a full row-rank matrix \(V\in\Mat_{k,m}(F)\) spanning \(\row H\), and a right inverse \(J\) over \(F\). Since the rows of \(H\) are fixed by right multiplication by \(JV\), Hermitian symmetry gives \(H=V^*H_0V,\ H_0=J^*HJ\). This matrix is positive definite: \(Jw\in\ker H=\ker V\) implies \(w=VJw=0\). Its entries belong to \(L\). Apply the full-rank result in size \(k\) and multiply the resulting rows by \(V\). The zero case uses no rows.

For membership compute reduced row echelon form over \(L\): it is unique and has coefficients in \(F\) precisely for an \(F\)-defined row space. Positivity is decidable by algebraic sign tests. Enumerating rational points of the affine lift until all leading minors are positive terminates by the interior argument. This exact construction makes no polynomial running-time assertion.
\end{proof}
```

### Original lines 1328–1346

```latex
\begin{prop}[Finite observation time]\label{scansize}
Let \(N_T(B)\) count visits in any \(T\) successive steps to any embedded open disk \(B\) of radius \(r\). For \(E=\sigma(e)^k,\ k\ge0,\ \eta=2/\sqrt E\), one has
\[
 \frac{(T-4E)_+\,\pi(r-\eta)_+^2}{A}
 \ \le\ N_T(B)\ \le\
 \frac{(T+4E)\,\pi(r+\eta)^2}{A}.
\]
In particular every such disk is hit if \(T>144/r^2\) and \(T\ge8\). The exponent two is optimal uniformly over centers. For \(Tr^2\to\infty\) the count divided by \(T\pi r^2/A\) differs from one by \(O((Tr^2)^{-1/3})\), uniformly in the starting time and the center.
\end{prop}
\begin{proof}
Embed \(O\) in \(\R\oplus\C\) by all its places. The third power-basis coefficient is the linear functional
\[
            \nu(t,y)=\tfrac13\left(t/\theta^2+
                                  2\operatorname{Re}(y/\beta^2)\right),
\]
as follows by applying the trace to \(x/\theta^2\). In the coordinates \((\nu,y)\) a fundamental cell has volume \(A\), since the ordinary power basis projects to \(1,\beta,\beta^2\) and has \(\nu\)-coordinates \(0,0,1\). Fix one lift of the disk. The number of lattice points in the cylinder with that base and an interval \((N,N+T]\) in the \(\nu\)-coordinate is exactly the count: at most one lift for each index lies in the disk. Center a half-open fundamental parallelepiped at each point, using the basis \(e^k(1,\theta,\theta^2)\) of the same lattice. Each cell differs from its center by less than \(2E\) in the longitudinal embedding and \(2/\sqrt E\) in the complex embedding. Consequently its difference in the \(\nu\)-coordinate is bounded by \((2E+4/\sqrt E)/(3\theta^2)<2E\). Shrinking and expanding the cylinder by these widths sandwiches the volume of all cells with centers inside. Cell boundaries have zero volume. Division by \(A\) yields both bounds.

For the hitting estimate take the greatest power \(E\le T/8\), so \(E>T/32\). Then \(T-4E>0\) and \(\eta<12/\sqrt T\). Conversely the union of radius-\(r\) neighborhoods of \(T\) readiness points has area at most \(T\pi r^2\); some center is missed whenever this is less than \(A\). For the relative estimate choose a power within a factor four below \((T/r)^{2/3}\). Both \(E/T\) and \(1/(r\sqrt E)\) are \(O((Tr^2)^{-1/3})\). Expanding the two bounds proves the estimate.
\end{proof}
```

## Supercritical_Cubic_Arithmetic.tex

Source path: `research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Cubic-Integer-Optimization/Arithmetic-Rigidity-and-Semilinearity/Supercritical-Cubic-Arithmetic/Supercritical_Cubic_Arithmetic.tex`  
Git blob: `c69da1486c81174dfcaef92650904e760b0c3301`

### Original lines 1410–1525

```latex

The preceding results can be combined with a structural classification of
the leading cubic.  In this section the relevant rank is the rank of the
Hessian of the leading cubic at the specified direction.  It is not the
number of variables, the recession dimension, or the rational-hull dimension.
The ambient dimension and the Hessian corank are unrestricted.

\begin{lemma}[The real singular flat]\label{lem:rt-real-singular}
Suppose a nonzero real homogeneous cubic $C$ has a local minimum of value
zero at a nonzero point $d$.  Put $R=\ker H_C(d)$.  Then the entire real
singular locus of $C$ is $R$.  In particular, $C$ and its gradient vanish
identically on $R$, and the complexification of $R$ is a complex singular
linear space.
\end{lemma}
\begin{proof}
Local minimality gives a positive semidefinite Hessian and zero gradient.
For $r\in R$, the cubic expansion at $d$ gives $C(d+tr)=t^3C(r)$.
Both signs of small $t$ show $C(r)=0$.  Differentiating the identity of
stationary points $d+tr$ gives $\nabla C(r)=0$.  If $p$ is any other real
singular point, Euler's identity gives $C(p)=0$.  The restriction of $C$
to the line joining $d$ and $p$ has double zeros at both endpoints and
degree at most three, and hence is zero identically.  Its second derivative
at $d$ gives $(p-d)^{\mathsf T}H_C(d)(p-d)=0$.  Positive semidefiniteness
implies $p-d\in R$, and $d\in R$ by Euler's identity, so $p\in R$.
Polynomial identities on the real linear space extend to its complexification.
\end{proof}

\begin{theorem}[Classification at Hessian rank at most two]
\label{thm:rt-classification}
Let $C\in\mathbb Q[X_1,\ldots,X_n]$ be homogeneous cubic, and let $d$ be
a nonzero real algebraic local minimum with $C(d)=0$.  Suppose
$\operatorname{rank}H_C(d)\le2$.  Exactly the following alternatives are
needed.  Either $R=\ker H_C(d)$ is rational, or the rank is two and
\begin{equation}\label{eq:rt-norm-leading}
 C(X)=\kappa\,N_{E/\mathbb Q}(B X),
\end{equation}
where $E$ is a cubic field of signature $(1,1)$, $\kappa\in\mathbb Q_{>0}$,
and $B:\mathbb Q^n\longrightarrow E$ is a surjective rational linear map.
In the second case $\ker B$ is rational of dimension $n-3$, and $R$ is
the inverse image of the real-embedding axis in $E\otimes\mathbb R$.
The alternatives and the displayed data are effectively computable.
\end{theorem}
\begin{proof}
If the rank is zero, the preceding local cubic argument gives $C=0$ and
$R=\mathbb R^n$.  If the rank is one, the singular hyperplane $R$ forces
the square of its defining linear form to divide $C$.  An algebraic
nonrational hyperplane would have a distinct Galois conjugate whose square
also divides $C$, impossible in degree three.  Thus $R$ is rational.

Suppose the rank is two and $R$ is not rational.  Work over a finite normal
extension containing equations for $R$, and let $R_1=R_{\mathbb C},R_2,
\ldots,R_D$ be its distinct Galois conjugates.  Each is a singular linear
space of codimension two.  Complex conjugation fixes exactly one member:
a second conjugation-fixed member would be defined over $\mathbb R$,
and its real points would contradict Lemma~\ref{lem:rt-real-singular}.
The remaining members occur in pairs.  Hence $D$ is odd and at least three.

For distinct $R_i,R_j$, the double-zero argument on every joining line
shows that $C$ vanishes on their linear sum.  That sum has dimension at
least $n-1$ and cannot be all of $\mathbb C^n$, since $C\ne0$.  It is
therefore a hyperplane $H_{ij}$, whose defining linear form divides $C$.
Choose three distinct members.  If their three pairwise sums are all the
same hyperplane $H=\{\ell=0\}$, write $C=\ell Q$.  Singularity along
each $R_i\subset H$ forces $Q|_{R_i}=0$.  The quadratic $Q|_H$ vanishes
on three distinct hyperplanes of $H$, so it vanishes identically.  Thus
$\ell^2$ divides $C$.  Reality of $C$ forces $H$ to be real: otherwise
the distinct conjugate squared factor makes the degree at least four.
The real singular hyperplane $H$ contradicts the codimension-two real
singular locus.  Consequently the three pairwise sums are distinct, and
their linear equations are the three factors of $C$.

These linear forms are independent.  Dependence would make all their
pairwise intersections equal, whereas these intersections contain the
three distinct codimension-two spaces $R_i$.  The three singular
components are exactly these intersections, so the Galois action on them,
and equivalently on the three factors, is transitive.  Normalize one
factor by setting a nonzero coefficient to one.  Its coefficient field
has degree three, and the product of its conjugates gives
\eqref{eq:rt-norm-leading}.  The unique real singular component corresponds
to the conjugate pair of nonreal factors.  Thus the field has signature
$(1,1)$.  Independence of the factors makes $B$ surjective.  Replacing $B$ by $-B$ if necessary makes $\kappa>0$ and the real embedding of $Bd$ positive.  Factorization
over algebraic extensions and exact linear algebra compute the data.
\end{proof}

The classification concerns the leading form.  The next result controls
all lower terms at an active end, including positive levels above contact.
It also allows an arbitrary number of flat variables.

\begin{theorem}[Normal form at an active irrational rank-two end]
\label{thm:rt-active}
Let $f=C+Q+L+c\in\mathbb Q[X]$ be bounded below on the integer points of
a rational polyhedron $P$ with full-dimensional recession cone $K$.  Let
$d\in\operatorname{int}K$ be a specified nonzero algebraic direction
with $C(d)=0$, Hessian rank two, and nonrational Hessian kernel.
There is an effective alternative.  Either every fixed sublevel has
an effective cutoff in a sufficiently narrow conical end about $d$,
or an invertible rational affine change of coordinates gives the global
polynomial identity
\begin{equation}\label{eq:rt-active-normal}
 f=\kappa N_{E/\mathbb Q}(v)+q(w)+h,
\end{equation}
where $q$ is a positive-definite rational quadratic form, $h\in\mathbb Q$,
and the remaining coordinates $z$ do not occur.  Zero $w$ or $z$
dimensions are allowed.  The transformed direction has the form
$(d_E,0,z_d)$, where $d_E$ lies on the real-embedding axis and
$\kappa>0$ and $\sigma_1(d_E)>0$.
\end{theorem}
\begin{proof}
Boundedness below on integer points implies $C\ge0$ on $K$, so
Theorem~\ref{thm:rt-classification} applies.  Choose rational coordinates
$(y,z)$ with $C=\kappa N(y)$, and write $d=(d_E,z_d)$.  The three
rational-basis coordinates of $d_E$ are linearly independent over
$\mathbb Q$.  One way to see this is to apply Galois conjugation to a
rational linear relation: the conjugate embedding axes span the full
three-dimensional space.

```

## When-a-Flat-of-Cubic-Zeros-Forces-a-Number-Field.tex

Source path: `research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Cubic-Integer-Optimization/19-When-a-Flat-of-Cubic-Zeros-Forces-a-Number-Field/When-a-Flat-of-Cubic-Zeros-Forces-a-Number-Field.tex`  
Git blob: `8fcb35ce6008fc8f57afc3cddeb8a2a1a89ef407`

### Original lines 1–99

```latex
\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage{lmodern,amsmath,amssymb,amsthm,mathtools,microtype,geometry,booktabs,array,xcolor,hyperref}
\geometry{letterpaper,margin=.94in}
\definecolor{ink}{RGB}{27,65,83}
\hypersetup{colorlinks=true,linkcolor=ink,citecolor=ink,urlcolor=ink,pdftitle={When a Flat of Cubic Zeros Forces a Number Field},pdfauthor={Jason Gray}}
\setlength{\emergencystretch}{2em}
\newtheorem{thm}{Theorem}[section]
\newtheorem{lem}[thm]{Lemma}
\newtheorem{prop}[thm]{Proposition}
\newtheorem{cor}[thm]{Corollary}
\newcommand{\Q}{\mathbb Q}\newcommand{\R}{\mathbb R}\newcommand{\C}{\mathbb C}
\newcommand{\Z}{\mathbb Z}\newcommand{\OO}{\mathcal O}
\newcommand{\Tr}{\operatorname{Tr}}\newcommand{\rec}{\operatorname{rec}}
\newcommand{\diag}{\operatorname{diag}}\newcommand{\dist}{\operatorname{dist}}
\newcommand{\Span}{\operatorname{span}}\newcommand{\Gal}{\operatorname{Gal}}
\newcommand{\rk}{\operatorname{rank}}\newcommand{\im}{\operatorname{im}}
\newcommand{\sL}{\mathcal L}
\title{\bfseries When a Flat of Cubic Zeros Forces a Number Field}
\author{Jason Gray\thanks{Research and verification assistance from OpenAI.}}
\date{December 1, 2026}
\begin{document}
\maketitle
\begin{abstract}
A rational cubic in $3k$ variables can determine the number field needed to minimize it. Suppose its singular locus contains a real algebraic $k$-plane with positive definite normal Hessian at one point. If the plane has a distinct Galois conjugate and distinct conjugates meet only at zero, there are exactly three. They recover a cubic field $F$ of signature $(1,1)$, an action of $F$ on the original rational space, and a Hermitian pencil $C(t,z)=z^*H(t)z$. On any rational polyhedron whose cubic recession zeros lie in the positive regular part of such a plane, every rational quadratic and linear perturbation has decidable exact integer minimum, with an optimizer or a verdict of emptiness or unboundedness. For a bounded-below objective, each entire sublevel is effectively a finite union of points and affine rank-one unit orbits, yielding an exact logarithmic counting coefficient. The proof handles indefinite axial quadratics by bounding the distance to a facet. In the remaining case the whole polynomial is a rational translate of the leading cubic. We also determine the entire algebra of bounded polynomial observations on a shifted full-width half-power tube in this geometry. An explicit nine-variable example has a smooth plane cubic as its Hessian discriminant and cannot be transformed into three independent norm blocks.
\end{abstract}

\setcounter{section}{70}
\section{Recognition from the singular locus}\label{s:recognition}
The cubic playbook \cite{play} and the ensuing cutoff papers separate several issues that once looked identical. The correlated supercritical $b=173$ trace slice has an effective last height \cite{trace}. The shifted septic benchmark has a global stopping rule, and prescribed-shift results extend to generic directions with enough independent observations \cite{handoff}. An independent three-field trace and certain six-coordinate nonic directions still lead outside those theorems. In the norm-block strand, one-field decisions, compatible auxiliary cubic observations and the signed universality constructions \cite{tensor,axes,aux} all start with arithmetic coordinates. Universality on signed cones is a reason to keep the geometric hypothesis in the recognition problem. Here the input can be just the rational coefficients and the rational polyhedron.

Write $c$ for the symmetric polarization of a homogeneous cubic $C$, with $C(x)=c(x,x,x)$. A \emph{singular flat} is a vector space $U$ with $c(U,U,V)=0$. All dimensions in this paper are vector dimensions. The word \emph{regular} at $d\in U_\R$ means that $B_d=c(d,\cdot,\cdot)$ has kernel $U_\R$ and is positive definite on $V_\R/U_\R$. Galois intersections are taken after extension to $\overline{\Q}$, with a fixed embedding into $\C$. An algebraic plane means a plane given by algebraic coefficients. We use $U$ also for its scalar extensions.

\begin{lem}[Dimension budget]\label{l:budget}
Suppose a real algebraic $k$-dimensional singular flat in $n$ variables is regular at one point $d$. It is a geometric irreducible component of the singular locus. For any conjugate $W$,
\[
      2\bigl(k-\dim(U\cap W)\bigr)\ \le\ n-k .
\]
In particular a disjoint conjugate costs at least $3k$ ambient coordinates.
\end{lem}
\begin{proof}
The tangent of the scheme cut out by the first derivatives at $d$ is the kernel of the Hessian. The flat has the same dimension as this tangent. A component containing the flat has dimension at most $k$ at $d$, so it is the flat. In $V_\C/U_\C$ the image of $W$ is isotropic, because $c(d,W,W)=0$. Its dimension is at most half the dimension of a nondegenerate symmetric space. This proves the inequality.
\end{proof}

\begin{thm}[Intrinsic cubic field at equality]\label{t:recognition}
Let $n=3k$ with $k\ge1$. Suppose $U$ is regular somewhere, its Galois orbit has more than one member, and any two different members of that orbit intersect trivially. The orbit consists of three complementary $k$-planes. Its stabilizer field is a real cubic field $F$ of signature $(1,1)$. The three planes determine, inside $\operatorname{End}_{\Q}(V)$, the algebra of all rational endomorphisms acting by a scalar on each plane. It is $F$, and $V$ is free of rank $k$ over it. In $F$-linear coordinates the real polynomial has the form
\[
              Y\in F^k,\qquad (t,z,\bar z)=(Y^0,Y',\overline{Y'}),\qquad
              C(Y)=z^*H(t)z,                                      \tag{71.1}
\]
where $H$ is a real-linear Hermitian pencil. At a regular positive point $H(d)>0$. Conversely, a rational cubic in the form (71.1) with $H(d)>0$ at a real-slot point has such a flat and this orbit. The recognition and change of coordinates are effective.
\end{thm}
\begin{proof}
Take $W\ne U$. Its image in the $2k$-dimensional normal space is maximal isotropic. There the real positive form gives $B_d(w,\bar w)>0$ for $w\ne0$. The image of $W$ consequently meets its complex conjugate trivially. Thus
\[
                  V_\C=U\oplus W\oplus\bar W.
\]
In the three groups of coordinates the cubic contains at most one factor from each, since all three planes are singular. Every monomial has degree $(1,1,1)$. The connected torus which rescales the three planes with product one therefore fixes $C$. It fixes each individual geometric component of the singular locus: the induced permutation of a finite set by a connected algebraic group is trivial. In particular every conjugate $S$ of $U$ is stable under this torus. Choose a torus element with three distinct eigenvalues. Its spectral projections are polynomials in it, so $S$ splits into its intersections with the three summands. If $S$ differed from all three these intersections would all vanish.

In a finite normal field of definition the stabilizer of $U$ has index three. Complex conjugation fixes $U$ and exchanges the other two. The corresponding field has the asserted signature. Over the normal closure all blockwise scalar maps form the diagonal algebra $\overline\Q^3$. Galois invariance identifies its entries as the three embeddings of a single $a\in F$. These invariant maps have rational ordinary matrices. Choosing an $F$-basis gives (71.1): reality of the cubic exchanges the second and third slots, hence its coefficients give a Hermitian matrix for real $t$. The normal quadratic at $(d,0)$ is a positive constant multiple of $z^*H(d)z$.

Conversely the rational $F$-action has exactly its three embedding eigenspaces, which are complementary and transitively permuted. Trilinearity and normal positivity give singularity and regularity. For recognition, geometrically decompose the gradient ideal, test the linear components and their Galois conjugates by row reduction, and test positivity over the real algebraic numbers. Alternatively recover the algebra by solving for rational matrices scalar on the three conjugates. A nonrational element generates it. Its real embedding and an $F$-basis follow by polynomial factorization and linear algebra. These are finite operations.
\end{proof}

For a repeated slope $U=p\otimes\R^k\subset\R^3\otimes\R^k$ with $p=(1,p_1,p_2)$ algebraic, distinct slopes give disjoint conjugate planes. If the field generated by $p_1,p_2$ has degree greater than one, regularity forces that degree to equal three, with a single real embedding. Thus a higher-degree repeated slope in exactly $3k$ ordinary coordinates cannot be the regular flat of a rational cubic. A rational plane can already occur in a split cubic. For instance $t\sum_j z_j^2$ has a rational regular singular line.

\begin{prop}[One disjoint conjugate, allowing overlaps]\label{p:atoms}
Keep regularity and $n=3k$, and assume that some conjugate is disjoint from $U$. Let $\Omega$ be the orbit of flats. There is a simultaneous direct sum decomposition indexed by subsets $I\subseteq\Omega$, on which the site $s$ contains exactly the summands with $s\in I$. Every occurring $I$ has size $|\Omega|/3$. The summands are intersections $\bigcap_{s\in I}U_s$ and are permuted by Galois. Every nonzero cubic coefficient on three summands has support sets partitioning $\Omega$.
\end{prop}
\begin{proof}
The first part of the preceding proof still produces a complementary triple. Every translate of this triple gives a new decomposition and its product-one torus. Each of its three projections preserves \emph{every} site, by the component argument. It therefore commutes with the projections for any other such triple, since it preserves all three summands there. Commuting idempotents with the same image agree: each composition equals the projection applied first. This gives a canonical idempotent for every site. Simultaneous eigenspaces give the asserted decomposition. A support $I$ chooses precisely one site from every translated triple. Count this identity over all elements of the finite Galois group, using transitivity, to get $3|I|=|\Omega|$. Equal size precludes strict inclusions between occurring supports, proving the intersection formula. In each triple a monomial uses each slot exactly once. As every site occurs in a triple, each site occurs in precisely one of the three supports of that monomial.
\end{proof}


\section{All polynomial observations on a shifted half-power tube}\label{s:ring}
Once the three slots are known, one can ask the converse to finding a bounded norm: which rational polynomials of \emph{any} degree can stay bounded? Fix an algebraic $u\in\C^k$ (real and imaginary parts algebraic), a bounded nonempty open set $S\subset\R^k$, and $B>0$. The real tube is
\[
       t=Ts,\quad s\in S,\qquad z=u+T^{-1/2}v,\quad \|v\|<B,\quad T\ge1.
                                                                    \tag{72.1}
\]
Here the $k$ parameters in $s$ are independent. A trace slice or a single stationary ray in $k>1$ has fewer parameters.
Write $a^0,a'$ for the two chosen embeddings of $a\in F$. Define
\[
  L_u=\{\lambda\in(F^k)^*:\lambda' u\in F'\},\qquad e=\dim_F L_u.
\]
Choose an $F$-basis $\lambda_1,\ldots,\lambda_e$ and the unique $a_j\in F$ with $a_j'=\lambda_j' u$. Set $Y_j=\lambda_j X-a_j$.

\begin{thm}[The algebra of bounded observations]\label{t:ring}
The algebra of rational polynomials uniformly bounded on (72.1) is generated by rational linear combinations, in ordinary coordinates, of
\[
                 Y_i^0\,Y_j'\,\overline{Y_l'},\qquad 1\le i,j,l\le e,
                                                                    \tag{72.2}
\]
where combinations are taken over a normal splitting field and retained precisely when Galois invariant. Equivalently this is the rational descent of the homogeneous coordinate ring of the affine cone over the triple Segre embedding in the corrected rows. If $e=0$ it consists of constants. When $e>0$ the space of homogeneous cubic leading parts of the generators has rational dimension $e^3$. The linear rank $e$ and the generators are effective.
\end{thm}
\begin{proof}
Work over a finite normal field containing the embeddings, the coordinate maps, $u$ and $\bar u$. Write $x_0,x_1,x_2$ for independent slot variables after scalar extension. For a rational polynomial $P$ translate by $v_0=(0,u,\bar u)$ and separate its slot multidegrees. A monomial of total degree $d$ and slot-zero degree $a$ acquires power $T^{(3a-d)/2}$. Every positive-weight coefficient vanishes if $P$ is bounded: take the largest power and use the polynomial identity on the real open set of $(s,v)$, then descend through the finitely many weights. The locus $(s,v,\bar v)$ is Zariski dense. Conversely, the nonpositive weights give boundedness for bounded $S,v$. Galois conjugation gives the corresponding tests on $P(x+v_i)$ at each distinguished slot $i$, for suitable transported shifts $v_i$.

Let $m>0$ be the total degree and $P_m$ the top form. Shifts do not change it. Each slot degree of an occurring monomial is at most $m/3$, so $m=3h$ and $P_m$ has pure multidegree $(h,h,h)$. Write $D_b$ for the ordinary directional derivative. At degree $m-1$, the terms of $P_{m-1}+D_{v_i}P_m$ of slot-$i$ degree at least $h$ vanish. All derivatives of $P_m$ have degrees obtained by decreasing one of $(h,h,h)$ by one. Every other profile of total degree $3h-1$ has a coordinate at least $h$, hence vanishes in $P_{m-1}$. For the profile deficient at $j$, choose $i\ne j$. Its coefficient is minus the derivative of $P_m$ in the $j$ component of $v_i$. The three profiles are distinct and the direction vectors in the three slots can be chosen independently. Consequently the rational linear system
```

## Cubic-Norm-Certificates-and-Higher-Rank-Descent.tex

Source path: `research/relational-possibility/Arithmetic-Geometry-of-Independently-Dilated-Polytopes/Cubic-Integer-Optimization/Higher-Rank-Lean/Short-Certificates-and-Higher-Rank-Descent/Cubic-Norm-Certificates-and-Higher-Rank-Descent.tex`  
Git blob: `9c5eae405f1f1caf547f4e7a717cb36046b978e1`

### Original lines 348–371

```latex
\begin{theorem}\label{th:galois}
Under the irreducibility hypothesis of Theorem~\ref{th:joins}, suppose $U$ consists of singular vectors and $n\le\dim_K U+2$. Then the entire $K$-singular vector locus is $U$. If $K/\Q$ is finite Galois, $U$ is spanned over $K$ by vectors in $U\cap\Q^n$. More generally, any $K$-linear subspace of $K^n$ stable under every coordinatewise automorphism of $K/\Q$ is spanned by its rational vectors.
\end{theorem}
\decl{CubicGaloisDescent.maximal_locus, conjugate, rational_span, singular_span}
\begin{proof}
A singular vector spans a singular line. Joining it to $U$ cannot enlarge $U$ by the dimension bound. Since the coefficients of $C$ are rational, coordinatewise field automorphisms preserve singularity, so the entire locus is stable. For the descent assertion choose a rational basis $b_i$ of $K$ and its trace-dual basis $d_i$. For $x\in U$ each vector $z_i=(\operatorname{Tr}(x_j b_i))_j$ is rational. Viewed over $K$ it is the sum of the Galois conjugates of $b_i x$, hence lies in $U$. The dual basis formula gives $x=\sum_i d_i z_i$ coordinate by coordinate.
\end{proof}

\begin{theorem}\label{th:planes}
A nonempty family of vector two-planes meeting pairwise in dimension at least one, with total span of dimension at least four, has a common vector line. Now let the leading form of a rational cubic in five variables be irreducible over a characteristic-zero field $K$. If a family of its singular two-planes over $K$ spans $K^5$, the bounded rational-radical search on the original sparse input succeeds. It returns $v\in\Z^5$ with a positive coordinate, in the rational kernel of the cubic tensor, with $|v_i|\le 2^{\textnormal{lengthBound}(f)}$ as in Theorem~\ref{th:rad}, and with the affine identity $f(x+v)-f(x)=A_v(x)$ for every integer $x$. Consequently a failed radical search excludes this entire configuration. More precisely, if $K/\Q$ is finite Galois, each singular two-plane $U$ then lies in a proper rationally spanned subspace of $K^5$, and some nonzero integer linear form vanishes on $U$.
\end{theorem}
\decl{CubicPlanePencils.concurrency, common_radical, rank_five_radical}
\decl{CubicGeometricRadical.rows, descend, rank_five_direction, no_full_span}
\decl{CubicRationalEnvelope.contains, stable, dimension, quintary, integer_normal, quintary_normal}
\begin{proof}
Choose distinct members $P,Q$. Their intersection $L$ is a line and their sum $J$ has dimension three. For a member $R$ outside $J$, the space $R\cap J$ has dimension at most one. It contains $R\cap P$ and $R\cap Q$, both nonzero, hence equals $L$. Such an $R$ exists by the span assumption. Every member inside $J$ meets it in $L$, so all members contain $L$.

For the cubic, Theorem~\ref{th:joins} gives the pairwise intersections. Take $0\ne v\in L$. On each singular plane containing $v$, the mixed polar with arguments $v,u$ vanishes for every $u$ in that plane: subtract the polars at $v$ and $u$ from the polar at $v+u$. Linearity in $u$ extends this to the span, giving $DC(x)[v]=0$ for all $x$. The formal bridge identifies these equations with the actual rational coefficient rows used by the bounded radical search via third finite differences. Apply a rational linear functional $K\to\Q$ nonzero on some coordinate of $v$ to the row equations. This gives a nonzero rational null vector. The bounded search now produces the stated integer direction and the affine difference for the full input, including its lower-degree terms. Conversely, on a failed search apply the exclusion to the whole Galois orbit of $U$. Its span is proper, stable and rationally spanned by Theorem~\ref{th:galois}. A nonzero form on the quotient annihilates that span. Taking a rational linear functional on its coefficients, nonzero on at least one of them, preserves vanishing on the rational spanning vectors. Clearing denominators gives the integer normal.
\end{proof}

\begin{theorem}\label{th:contact}
In any positive dimension let $f=C+Q+L+c$ denote the real evaluation of the original rational sparse cubic with homogeneous parts of the indicated degrees. Suppose
\[
 C(d)=0,\quad DC(d)=0,\quad Q(d)=0,\quad
```
