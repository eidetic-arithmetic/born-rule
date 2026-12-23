# A uniform on-shell expansion away from the first three orbital harmonics

The [large-impact theorem](BFSS-Fixed-Speed.md#theorem-1-a-fixed-speed-phase-with-a-norm-remainder) measures a line integral, with the wave missing the collision core. Here we send the momentum itself to zero **on an energy sphere**. We control the operator norm on an infinite-dimensional angular space. The omitted modes will be determined from the sixteen charges.

## 1. Energy normalization and statement

Work with $H,h,\mathbb S_2$ and the slow spin module $\mathcal S$ as in [the supersymmetric scattering theorem](BFSS-Supersymmetric-Scattering.md#theorem-1-one-phase-per-even-orbital-harmonic). The angular Hilbert space is
$$
\mathcal C=\{f\in L^2(S^8,d\Omega;\mathcal S):f(-n)=\Pi f(n)\},
$$
with ordinary area measure. Denote by $S(k)$ the scattering operator at momentum length $k>0$ in these variables, before the spin change. Denote by $P$ projection onto the ordinary spherical harmonics of degree at least three, acting on each component, before or after imposing exchange. With $E=k^2/2$ the free extension from the energy sphere is
$$
(\Gamma_k^* f)(c)=(2\pi)^{-9/2} k^{7/2}\int_{S^8} e^{ikn\cdot c}f(n)\,d\Omega(n).
\tag{1}
$$
Indeed $dp=k^7\,dE\,d\Omega$. Use the inner product linear in its second argument.

### Theorem 1. High orbital compression at threshold

There is a norm-continuous representative of $S(k)$ for all sufficiently small $k>0$. Uniformly as $k\downarrow0$ on $\mathcal C$,
$$
\boxed{\quad
P(S(k)-1)P=-2\pi i k^9\,\mathcal B+O_{\rm op}(k^{11}),
\qquad
\langle f,\mathcal B g\rangle=
 \int_{\mathbb R^9}\langle\Gamma_1^*P f,V\Gamma_1^*P g\rangle_{\mathcal S}\,dc .
\quad}
\tag{2}
$$
Here $V$ is the **uncut** homogeneous operator of weight eleven from [the exterior charge theorem](BFSS-Exterior-Charges.md#theorem-1-the-first-possible-exterior-force). The integral converges absolutely. In particular its meaning on this compression is independent of distributional extension choices of the same scaling degree at the origin.

## 2. Bounds on spherical waves and the source

Use the differential lift $I$ there and put $Z=HI-Ih$, $Z_k=Z\Gamma_k^*$. In the tube use the flat density and scaled normal variables as in [the expansion](BFSS-Exterior-Charges.md#2-the-expansion-in-the-tube). A coefficient of $I$ at derivative order $l$ and weight $m$ has fiber norm bounded by $C r^{l-m}$ for $r\ge1$. Its weights are $m=3j/2$, $0\le j\le8$, $l\le\lfloor j/2\rfloor$. The leading term is $J$. For $Z$, the leading term is $JV$ away from the compact radial cutoff, with weight eleven and order at most four. The remainder has the pointwise coefficient bounds of [the final truncation argument](BFSS-Exterior-Charges.md#5-from-the-cancellation-to-an-operator-estimate). Each bound persists after one physical dilation derivative on the coefficient. Indeed in the flat scaled tube that derivative is a linear combination of $r\partial_r$, the normal dilation generator and a constant. It preserves scaled polynomial moment bounds on the Gaussian and the smooth Taylor estimates. The cutoff derivatives on the side of the tube decay faster than every power. All coefficients vanish for $r$ sufficiently small and are bounded on their remaining compact radial range. Use these same bounds for arbitrary angular data after the exchange extension in color.

For a dyadic annulus $r\asymp R$ in nine dimensions write $\|\cdot\|_R$ for the norm there. For $g=\Gamma_k^* f$ and $kR\ge1$,
$$
\|\nabla^l g\|_R\le C_l k^{7/2+l} R^{9/2}(kR)^{-4}\|f\|.
\tag{3}
$$
In the squared norm majorize the annulus indicator by a scaled smooth bump. Its Fourier transform gives a kernel bounded by $C_N k^{7+2l}R^9(1+kR|n'-n|)^{-N}$. The integral in either direction costs $(kR)^{-8}$ for $N>8$, proving (3). For $kR\le1$ and $f=P f$, Taylor expansion and orthogonality to polynomials of degree at most two give
$$
|\nabla^l g|\le C_l k^{7/2+l}(kR)^{(3-l)_+}\|f\|
                  \le C_l k^{13/2}R^{3-l}\|f\|.
\tag{4}
$$
For general $f$ omit the factor $(kR)^{(3-l)_+}$ in the first bound. Both inequalities apply also to the derivative $c\cdot\nabla$ on the left with at most an additional factor $C(1+kR)$, by using the next derivative order.

Let $A$ denote physical dilation as in [the threshold resolvent theorem](BFSS-Threshold-Resolvent.md#theorem-1-scaled-limiting-absorption). These bounds give
$$
\|\langle A\rangle Z_k P\|\le C k^{13/2},\qquad
\|\langle A\rangle Z_k\|\le C k^{7/2},\qquad 0<k\le k_0 .
\tag{5}
$$
In fact for $1\lesssim R\le1/k$ a term of weight $m\ge11$ in $Z$ on the restricted inputs costs $C k^{13/2}R^{9/2+3-m}$ in annular norm, also with one dilation. Without $P$ use $C k^{7/2} R^{9/2+l-m}$, where $m-l\ge7$. For $R\ge1/k$ put $y=kR$ in (3). The bound including the dilation is $C k^{m-1} y^{3/2+l-m}$ and is summable with ample room. Here and below the estimates for Taylor tails use the first omitted weight at each order. In particular $Z_k$ is continuous into $D(A)$ in operator norm at every fixed positive $k$ by annular truncation. The domain follows by the derivative bounds and radial cutoff approximation.

Use also the position weight $w=1+|X|$ on the physical space. On this tube $w\asymp\langle c\rangle$. On compact subintervals of $k>0$, $w^{-1}I\Gamma_k^*$ and $w Z_k$ are bounded and norm-continuous by the same calculation. This defines the first pairing in the next section even on the full angular space.

## 3. Exact stationary identity

For all small $k>0$ the formula for the continuous representative is
$$
\begin{split}
\langle f,(S(k)-1)g\rangle=-2\pi i\big(&
       \langle I\Gamma_k^* f,Z_k g\rangle\\
       &-\langle Z_k f,(H-k^2/2-i0)^{-1} Z_k g\rangle\big).
\end{split}
\tag{6}
$$
We justify the formula for the differential identification. Take free packets $a,b$ smooth in momentum on compact annuli of positive small radii and satisfying exchange. For $b_t=e^{-ith}b$ the integral of $\|Z b_t\|$ over both time directions is finite: inside a small velocity ball use repeated integrations by parts in free momentum, and outside it use the coefficient decay at least $\langle r\rangle^{-7}$ and bounded free derivative norms. The same proof gives $(I-J)b_t\to0$ in norm, so the incoming and outgoing limits are unchanged. The uncorrected $J$ has the [wave operators in this representation](BFSS-Supersymmetric-Scattering.md#3-passing-from-the-half-line-to-free-relative-position), since the change from a normalized cut Gaussian is negligible on the escaping packets.

Duhamel and intertwining give
$$
\begin{split}
\langle a,(\mathbb S_2-1)b\rangle
   &=-i\int_{\mathbb R}\langle W_+a_t,Z b_t\rangle\,dt,\\
W_+a_t &= I a_t+i\int_0^\infty e^{i\tau H} Z a_{t+\tau}\,d\tau .
\end{split}
$$
In the first pairing after substitution use time Plancherel on $w^{-1} I a_t$ and $w Z b_t$ by the bounds after (5), with energy density $dE$. This gives the first term of (6) integrated against the free energy data. In the double integral insert $e^{-\epsilon\tau}$. Its removal is justified by the product of the two integrable norms of the sources. For $\epsilon>0$ apply Plancherel in $t$ first and then
$$
\int_0^\infty e^{-\epsilon\tau}e^{-i\tau(H-E)}\,d\tau
                          =-i(H-E-i\epsilon)^{-1}.
$$
The sign uses conjugation of $i$ in the first argument. By (5) and [scaled limiting absorption](BFSS-Threshold-Resolvent.md#theorem-1-scaled-limiting-absorption) the limit under the energy integral is valid and norm continuous on each of these compact intervals. Thus (6) gives a representative by density. Unitarity and the exact rotation, charge and exchange identities hold everywhere there by continuity. On the compression by $P$, (5) and the same bound make the second pairing of (6) at most $C k^{13} k^{-2}=C k^{11}$ in operator norm.

## 4. The first pairing and the homogeneous coefficient

We show that on this compression the first pairing in (6) is $k^9\langle f,\mathcal B g\rangle+O(k^{12})\|f\|\|g\|$. We retain the extra half-integer cancellation explicitly. Away from the compact radial cutoff, integrate over the scaled normal space in the product of the coefficient of $I$ on the first input and that of $Z$ on the second. Keep the slow derivatives on their respective inputs. The leading pairing is the identity lift paired with the lifted $V$, giving $V$ up to Gaussian tail errors. In the next weight $25/2$, the two possible terms have odd total parity in the normal variable by [the reflection count (4)](BFSS-Exterior-Charges.md#2-the-expansion-in-the-tube). Indeed the index-one lift is odd, and the index-nine remainder in $Z$ is odd. Both pairings vanish. Radial cutoff effects have compact support and normal cutoff errors at large $r$ have every power of decay. The Taylor remainder bounds thus give total weight $m\ge14$ on the other products of order $l$ on the first input and $j$ on the second, with $m-l-j\ge7$. For the latter inequality observe that the lift has nonnegative coefficient decay and the source has decay at least seven at every derivative order. These estimates can be used together at each pair of orders by taking the larger lower bound on the weight.

On $1\lesssim R\le1/k$ the bound (4) yields, for unit high inputs, an error per shell of at most
$$
C k^{13} R^{15-m}\le C k^{13}R .
$$
On $R\ge1/k$ the bound (3) gives at most $C k^{m-2}(kR)^{1+l+j-m}$. The sums are $O(k^{12})$. On the compact radial range the cutoff terms cost $O(k^{13})$. Extending the leading term to the origin is legitimate because for $m=11$ the bound $C k^{13}R^{15-m}$ is summable there. It also yields the stated independence of extension, since contact derivatives of total order at most two annihilate the product of the two vanishing waves at this order. At infinity (3) gives absolute integrability of the leading term by Cauchy–Schwarz on each annulus.

Finally change variable $x=kc$ in that leading integral. The two energy factors give $k^7$, the volume gives $k^{-9}$, and the homogeneous operator gives $k^{11}$. This proves the first pairing estimate, and (6) now proves Theorem 1. $\square$
