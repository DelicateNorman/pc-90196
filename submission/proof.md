# Why deleting a flag defeats the maximally entangled test

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90196, 17 December 2026

The question [1] asks for the least output dimension permitting strict subadditivity of minimum output von Neumann entropy. The status challenge [2] already identifies the constructions of Fang [3] and Cheng, Lovitz and Wu [4] in output dimension 30. We prove a restricted optimality statement about **reducing their output size**. Neither a new unrestricted record nor additivity for all inputs to the reduced channels is claimed.

## 1. Statement

Use natural logarithms. Each channel here has a 25-dimensional input, written as two five-level systems. Let $\omega=\exp(2\pi i/5)$, use arithmetic modulo five, and put
$$
 T=\{(a,b):a^2-2b^2=2\},\qquad
 F_t[j,y]=\omega^{ay^2+byj+2aj^2}/\sqrt5,\quad t=(a,b)\in T.
$$
There are six labels, all with $b\ne0$. Apply $I\otimes F_t$ and then the permutation
$(x,j)\mapsto(2x-j,2(j-x))$. Call this unitary $U_t$ and denote the channel keeping the first output by $N_t$. For **any** probability vector $p$ on $T$ set
$$
 N_p(X)=\bigoplus_{t:p_t>0}p_t N_t(X),\qquad
 s(p)=S_{\min}(N_p)-H(p)
     =\min_{\psi}\sum_t p_t S(N_t(\psi)).
$$
Here $\psi$ ranges over pure states; the last formula follows by concavity and the entropy of a direct sum. These are the splittings in [3, (2)–(4)], allowing deletion and arbitrary reweighting. Section 2 identifies [4]'s labeled construction as well.

**Theorem.** Take two such channels, with independently chosen $p,q$, each supported on at most five labels. No pure input across the two copies can witness
$$
 S((N_p\otimes N_q)(\psi)) < S_{\min}(N_p)+S_{\min}(N_q)          \tag{1}
$$
if **any one** of these conditions holds:

* its entropy of entanglement $E$ across uses is at least $3.182$ nats (in particular any maximally entangled input in any bases);
* it is a four-qudit stabilizer state, with local dimension five;
* on either side the local support lies in a single eigenspace of a nonidentity two-qudit Weyl operator. This last obstruction needs neither a support bound on the flags nor any assumption on the partner channel.

More generally set $\mu(p)=\min_{t\in T}p_t$ (zero for a deleted flag) and
$$
 L(p,q)=1.591+0.3255(\mu(p)+\mu(q)).
$$
In the first two bullets one can allow all six flags if $\mu(p)+\mu(q)\le0.056$, replacing the threshold on $E$ by $2L(p,q)$ in the first bullet. In particular every maximally entangled test for a violating **square** in this family requires each flag to have probability above $0.028$.

This makes 30 sharp for the maximum of the two output dimensions in this family with maximally entangled tests: dimensions below 30 allow at most five labels each, whereas [3, Proposition 4.1 and Theorem 3.2] gives a violation with all six and such a test. We use the published preprint result for attainability; our exclusions do not depend on its computer-assisted SOS bound. We work with the stated 25-dimensional inputs, not arbitrary pre-processings or coherent combinations of flags.

## 2. Two descriptions of the branches

Use [3, (5)–(7)]. The unitary $C[k,y]=\omega^{k^2+ky+y^2}/\sqrt5$ advances the flags:
$$
 F_t C\ \sim\ F_{\sigma(t)},\qquad
 \sigma(a,b)=((a+2)/(a+1),2b/(a+1)).
$$
Here $\sim$ means equality up to a global phase. Indeed completing the square in the summation index gives exponent $2aj^2+y^2-(bj+y)^2/(4(a+1))$, as required on the conic. The remaining Gaussian factor is constant of unit modulus by unitarity. Starting from $(0,2)$ the next five labels are
$(2,-1),(-2,1),(0,-2),(2,1),(-2,-1)$.
Consequently a witness ensemble for one omitted flag can be transported to any other.


Let $F=F_{(0,2)}$ and $J[k,y]=\omega^{2(k^2+ky+y^2)}/\sqrt5$ as in [4, (2)]. Then $FC\sim JF$: in the $(j,y)$ entry the two sums, after the respective squares are completed, have exponents $y^2-(2j+y)^2/4$ and $2j^2-(2j+2y)^2/8$, equal modulo five. Thus $F_{\sigma^i(0,2)}\sim J^i F$. This is [4, (11)] after a common change of the second input register and relabeling the discarded symbol by multiplication by two. It also preserves the stabilizer setting: the Fourier change interchanges shifts and phases up to nonzero rescalings. The extra seven levels of [4, (4)] do not change the achievable outputs, even for pairs of channels, by the stated preprocessing and inclusion of the labeled space. The input restrictions of our theorem refer to the labeled space.

## 3. Single-use upper certificate

The necessary direction is an **upper** bound on both individual minima. We prove
$$
 s(p)<0.7955+0.3255\mu(p).                                       \tag{2}
$$
The supplementary file witness.json has four records. Take the first array of each record as 25 Gaussian integers in order $5x+y$, given by real and imaginary parts. Normalize each vector separately. Use probabilities $(1264,2568,3084,3084)/10000$. The following are strict upper bounds on the mean of the four pure-state entropies in each branch (not the entropy of the mixture):


$$
\begin{array}{c|r}
 t & \text{upper bound in nats}\\\hline
 (0,2)&1.120770213\\
 (2,-1)&0.795206503\\
 (2,1)&0.795209895\\
 (0,-2)&0.795247378\\
 (-2,1)&0.795359292\\
 (-2,-1)&0.795303310
\end{array}
$$
Thus by cyclic transport we can put the lone bound above $0.7955$ on a least likely flag. Average over this ensemble and use that the minimum is at most the mean. This gives (2), since $1.121-0.7955=0.3255$. No single member has to achieve all six bounds.

### Verification of the table

Run verify.py with Python 3 and assertions enabled; it uses only integer and rational arithmetic. We spell out the details so that the bounds can be checked independently.

1. Approximate each phase $\omega^k$ directly by a Gaussian integer divided by $D=10^{18}$. The real and imaginary parts of $\omega,\omega^2$ are
$$
 ((\sqrt5-1)/4,\sqrt{10+2\sqrt5}/4),\qquad
 (-(\sqrt5+1)/4,\sqrt{10-2\sqrt5}/4).
$$
Use $\lfloor D\sqrt5\rfloor/D$ for $\sqrt5$ and floor to the grid $1/D$ as in the code, using conjugates for $k=3,4$. Each component error is below $2/D$ by the mean value theorem, hence the complex error is below $3/D$. The operator error in $F_t$ is bounded by its Frobenius error, at most $\delta=3\sqrt5/D$. The pure vector error is at most $\delta$, so the reduced density matrix error in operator norm is at most $2\delta+\delta^2<10^{-12}$. Indeed expand the difference of outer products in trace norm and trace out the other system. This also bounds the ordered eigenvalue errors by the min-max principle.


2. For each integer vector $v$, compute the unnormalized amplitude array $M$ by the formula of Section 1, using the integer phase numerators. The approximate reduced matrix is $A/d$ for $A=MM^\dagger$, $d=5D^2\|v\|^2$. For each of the five integer centers $c$ supplied in the second array of the record for this flag (in table order), verify opposite strict signs at $r=c-2,c+2$ of
$$
 \det(rd I-10^{12}A).
$$
The code expands all 120 permutation terms. Five disjoint intervals force five roots, one each, of the degree-five polynomial. Enlarging to $[(c-3)10^{-12},(c+3)10^{-12}]$ covers the true eigenvalues. These intervals are verified disjoint inside $(0,1)$.

3. For such an interval $[l,u]$, bound $-x\ln x\le u\ln(1/l)$. To bound a log use factors of two to reduce to $1\le y\le2$, put $z=(y-1)/(y+1)$, and sum $2z^j/j$ for odd $j$ from 1 through 19. The tail lies between zero and $2z^{21}/(21(1-z^2))$ by the geometric series. Sum, weight and round upward as in the table. The same log check gives
$$
 1.591+0.3255\cdot0.056=402307/250000<\ln 5 .
$$

## 4. Two complementary branch algebras

Use Weyl operators $W_{r,s}|x\rangle=\omega^{s(x+r/2)}|x+r\rangle$, and products of these on several registers. Distinct labels give trace-orthogonal matrices. The retained algebra on the input is
$\mathcal A_t=U_t^\dagger(M_5\otimes I)U_t$.
As in [3, (51)], a basis consists, up to phases, of
$$
 W_z\otimes W_{G_t z},\qquad
 G_t=b^{-1}\begin{pmatrix}a&2\\1&a\end{pmatrix},\quad z=(r,s)^{\mathsf T}.
$$

Indeed $W_{r,3s}$ on the retained leg pulls back through the permutation to $W_{r,s}\otimes W_{r,2s}$, and through $F_t$ the latter factor becomes $W_{R,S}$ up to phase. Matching the linear terms of the kernel gives $bR=2s-4ar$, $S=-br-2aR$, which is the stated formula using $a^2-2b^2=2$. For distinct flags, $G_t-G_u$ is a nonzero matrix of form $\left(\begin{smallmatrix}g&2h\\h&g\end{smallmatrix}\right)$. Its determinant is nonzero because 2 is nonsquare. Thus the two traceless algebra parts are orthogonal.

Let $\mathcal E_t$ be the trace-preserving conditional expectation onto $\mathcal A_t$, i.e. in the splitting $U_t$ trace out the second leg and replace it by $I/5$, then undo $U_t$. It is the Hilbert–Schmidt projection onto that algebra. For $u\ne t$, $\mathcal E_u\mathcal E_t$ is complete depolarization.

For any joint state $\rho_{RA}$ with the 25-dimensional input $A$ and a reference $R$ we have
$$
 S(RB_t)+S(RB_u)\ \ge\ S(RA)+S(R),                              \tag{3}
$$
where $B_t$ means applying $N_t$ on $A$, and the two left terms are from separate experiments. To see this, tensor the expectations with the reference identity, suppressing it in notation. By relative entropy data processing [5],
$$
 S(\mathcal E_t\rho)-S(\rho)
 =D(\rho\|\mathcal E_t\rho)
 \ge D(\mathcal E_u\rho\|\rho_R\otimes I/25)
 =S(R)+2\ln5-S(\mathcal E_u\rho).
$$
The first equality uses the projection property against the log in the algebra. One may first mix in a small identity for full rank and pass to the entropy limit. Since $S(\mathcal E_t\rho)=S(RB_t)+\ln5$, this proves (3).


## 5. Joint lower bound

For a pure two-use input of entanglement entropy $E$, put $h_{ij}=S((N_i\otimes N_j)(\psi))$. Fix $i$, perform $U_i$ on the first input, and call the two legs $B_i,D_i$. Apply (3) with $R=B_i$ and $A$ the entire second input. Purity before discarding $D_i$, then subadditivity, give
$$
 h_{ij}+h_{ik}\ \ge\ S(D_i)+S(B_i)\ \ge\ E\qquad(j\ne k).
$$
The same relation holds on each column.


For a probability law $q$, nonnegative entries with pair sums at least $E$ have $q$-average at least $E\min(1/2,1-\max q)$. Indeed, if the smallest entry is $a<E/2$ the others are at least $E-a$. With $P=\max p$, $Q=\max q$, taking the stronger direction gives
$$
 \sum_{ij}p_iq_jh_{ij}\ge E\,\max\{\min(1/2,1-P),\min(1/2,1-Q)\}.   \tag{4}
$$
If either $P$ or $Q$ is at most $1/2$, this gives at least $L(p,q)>s(p)+s(q)$ under the stated entanglement condition by (2).

If both exceed $1/2$, we use a second single-use bound. **Any two flags admit a common pure input yielding a pure state in each of those branches.** Choose a nonidentity Weyl from the first retained algebra, then a nonidentity Weyl in the second commuting with it: commutation with a fixed Weyl imposes just one homogeneous linear equation over $\mathbb F_5$ on the two free coordinates in that algebra. A common eigenvector exists. On a single five-level system any nonidentity Weyl has simple spectrum: all its powers one through four have zero trace and its fifth power is the identity. Hence in each splitting the common eigenvector lies in a one-dimensional output eigenspace tensored with the discarded system. This proves the claim.

The second largest weight is at least $(1-P)/5$, so taking the top two flags gives
$s(p)\le(4/5)(1-P)\ln 5$, and similarly for $q$. Now $E\ge 3.182>(8/5)\ln5$, and (4) is at least
$$
 (4/5)\ln5\,[(1-P)+(1-Q)]\ \ge\ s(p)+s(q).
$$
This includes deterministic flags. The classical flag entropies $H(p)+H(q)$ cancel in (1), proving the high-entanglement statement.


There is an exact interpretation of (4) at maximal entanglement: when $\min(P,Q)\le1/2$, the minimum of $\sum p_iq_j h_{ij}$ over maximally entangled inputs is $\ln5$. The lower bound follows from (4), and the single input $5^{-1}\sum_{x,y}|y,2x\rangle\otimes|x,y\rangle$ attains it for **all** such weights by [3, Proposition 4.1], which gives five equal nonzero eigenvalues for every flag pair.

## 6. Local Weyl support and stabilizers

Let the local support on the first input be in one eigenspace $K$ of a nonidentity product Weyl. Let $M$ be **any** finite partner channel. Each $U_i$ takes that Weyl to a product Weyl up to phase: invertible linear basis permutations transform shifts linearly and phase labels by inverse transpose; $F_i$ is a composition of quadratic phases and a Fourier transform with nonzero rescaling, each preserving Weyls up to phase by direct substitution.

Each splitting therefore presents $K$ in one of three ways, according to the two Weyl factors:

* Only the retained factor is nonidentity: the output is fixed pure.
* Only the discarded factor is nonidentity: the channel on $K$ is isometric.
* Both are nonidentity: the eigenvalue fixes a bijective pairing between their two eigenbases, by simplicity and the fifth-root spectra. The subspace is spanned by the five paired product vectors. Tracing out the second system measures in that basis of $K$ and returns the result in an orthogonal basis.


For a pure joint input supported as stated, write $\rho$ for its first marginal. The first case gives joint entropy at least $S_{\min}(M)$. In the second case the joint entropy equals the entropy of the complementary output of $M$ on the second marginal by purification. This again is at least $S_{\min}(M)$: a channel and its complement have the same minimum by the identical nonzero spectra on pure inputs and concavity. In the third case the joint entropy is at least $S_{\min}(M)$ **plus** the Shannon entropy of the corresponding measurement of $\rho$, by conditioning on that orthogonal record.

Average over branches. The weighted measurement entropies from the third case sum to a concave function of $\rho$ on $K$. Its minimum is attained on a pure state, where it is exactly the average of the branch entropies (the first two cases then give zero). It is therefore at least $s(p)$. Restoring $H(p)$ proves the local-support assertion without restrictions on the weights.

Finally a pure stabilizer input is a common eigenstate of a maximal commuting Weyl family. Its projector is the normalized sum over that stabilizer group with eigenphases removed: averaging projects onto the joint fixed space, of trace one by trace orthogonality. Tracing out the second side leaves the maximally mixed state on the first unless a nontrivial stabilizer acts only on the first. The latter case forces the required local support; in the former case $E=2\ln5>2L(p,q)$ for the stated weights. This proves the remaining assertion.

The argument does not rule out general nonstabilizer inputs further from maximal entanglement, other choices of branch unitaries or nonorthogonal flags. In particular it gives no unrestricted lower bound of 30 for the problem.

## Sources

1. [PC-90196, proposal #2003](https://github.com/OpenRSI-Foundation/physics-commons/issues/2003).
2. [Status challenge #2306](https://github.com/OpenRSI-Foundation/physics-commons/issues/2306).
3. K. Fang, [Holevo nonadditivity: a five-qubit needle in a haystack](https://arxiv.org/pdf/2612.21033v1), Sections 2–4 and Appendix A.1.
4. H.-C. Cheng, B. Lovitz and P. Wu, [Low dimensional constructions to superadditivity of classical communication over quantum channels](https://arxiv.org/pdf/2612.22733v1), (2)–(4), (11), Theorem 1.
5. J. Watrous, [The Theory of Quantum Information, Chapter 5](https://cs.uwaterloo.ca/~watrous/TQI/TQI.5.pdf), Theorem 5.35.
