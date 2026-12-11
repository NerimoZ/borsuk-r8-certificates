# Nine smaller-diameter parts for structured sets in eight dimensions

**Abstract.** A positive-diameter set in real affine dimension at most eight with at most two positive distances can be partitioned into at most nine sets of strictly smaller diameter. The bound is sharp for this class. A critical-graph argument and an eigenvalue calculation reduce the proof to squared distances proportional to two and four. An exact enumeration then covers 8,210 affine basis types. A second implementation reconstructs the bases and their candidate points from bordered distance matrices. We also give nine-part partitions for subsets of the first $E_8$ root shell of positive diameter, for nonconstant unitary conjugacy orbits of traceless Hermitian $3\times3$ matrices, and for two classes of three-distance extensions of regular simplices. The unrestricted eight-dimensional problem remains unresolved here.

Throughout, a partition may use fewer than nine nonempty parts. Every strict diameter assertion assumes that the set has positive diameter. In particular the zero Hermitian matrix has a singleton orbit and falls outside this convention. The root-shell result permits arbitrary deletions and a newly computed diameter. For a full unitary orbit the diameter refers to that orbit. The ambient Euclidean norm on Hermitian matrices is the Frobenius norm.

Two-distance sets can have a large Borsuk number in higher dimensions, as Bondarenko demonstrated in dimension 65 [1]. In 2025 Musin [9] described the two-distance problem as open for $4\le d\le63$. The result here concerns dimension eight and makes no priority claim. The proof includes Gallai's critical-graph argument [2] and the matching criterion of Tutte [3]. Two integer configurations on 28 points have exact nine-part diameter ratios exceeding 0.9260. The refined configuration reaches 0.9261115059. Its diameter graph is two-colorable. The second finite census uses nauty's generator [4] and an independent graph isomorphism implementation [5].

## Diameter graphs and the uniform gap

Let $D$ be the diameter of a bounded set $X\subset\mathbb R^8$ with at least two points. Borsuk’s question in this dimension asks whether nine parts of strictly smaller diameter always suffice. When $X$ is finite, join two points if their distance equals $D$. Each independent set has diameter strictly less than $D$, since a finite set attains its diameter. A finite counterexample is therefore exactly a configuration whose diameter graph requires at least ten colors.

Equivalently, a finite solution can be given by a symmetric hollow matrix $M$ with entries in $[0,1]$, with at least one entry equal to $1$. Write $H=I-\mathbf 1\mathbf 1^\top/n$. The two conditions to certify are

$$
 B=-\tfrac12 HMH\succeq0,\qquad \operatorname{rank}B\le8,
 \qquad\text{and}\qquad
 \chi\bigl(\{ij:M_{ij}=1\}\bigr)\ge10 .
$$

Indeed, $B$ is the centered Gram matrix of a realization when $M$ contains squared Euclidean distances. Conversely, if $B$ satisfies the displayed matrix conditions, factor it as a Gram matrix in at most eight coordinates. Expanding the row means in $HMH$ gives $B_{ii}+B_{jj}-2B_{ij}=M_{ij}$.

For infinite $X$, use the graph $G_r$ with edges at distances greater than $r$. Failure of a nine-part partition is equivalent to $\chi(G_r)\ge10$ for every $0\le r<D$. A partition into nine smaller parts has a largest part diameter below $D$. Conversely a nine-coloring of $G_r$ gives parts of diameter at most $r$. In fact, a counterexample would give a finite ten-chromatic subgraph of $G_r$ for each such $r$. Choose a finite $\varepsilon$-net from $X$ with $2\varepsilon<D-r$. A nine-coloring of the induced graph on that net, with edges at distances greater than $r$, would extend to $X$ by assigning each point its nearest net point's color, giving part diameters at most $r+2\varepsilon<D$. This argument keeps the uniform gap required for infinite sets.

## Every two-distance set in eight dimensions admits nine parts

**Theorem.** If the distances between distinct points of a positive-diameter set in real dimension at most eight take at most two values, its diameter graph is nine-colorable. Such a set is finite, so the nine parts have strictly smaller diameter. The result allows arbitrary diameter graphs, noncospherical configurations, and arbitrary deletions that leave at most two distances.

For a set with two squared distances, scale them to $t-1,t$, with $t>1$, and write $H$ for the near-distance graph and $G=\overline H$ for the far-distance graph. We first give the size and critical-graph arguments. Then we check the one remaining ratio using a finite enumeration entirely in dimension eight or below. Larman, Rogers and Seidel [6] obtained an integrality condition on the ratio of squared distances for sufficiently large two-distance sets.

**Size bound.** Every finite subset of such a set has at most 45 points. Otherwise there are nonzero real coefficients $c_i$ with $\sum_i c_i f(x_i)=0$ for every polynomial of degree at most two, a space of dimension $\binom{10}{2}=45$. Use the bivariate polynomial
$$
F(x,y)=(\|x-y\|^2-t)(\|x-y\|^2-t+1).
$$
Each term has total degree at most four and therefore degree at most two in at least one of its arguments. Summing $c_i c_jF(x_i,x_j)$ gives zero by the moment conditions, but also $t(t-1)\sum c_i^2>0$ since the off-diagonal entries vanish. This proves the bound and rules out infinite two-distance sets. An equidistant set has at most nine members because a regular simplex is affinely independent. The bound of 45 is the eight-dimensional case of Blokhuis’s cardinality bound [7]. Lisoněk attained it with an explicit two-distance set [8, Theorem 4.5].

**Critical-graph lemma (Gallai).** If a finite vertex-critical $k$-chromatic graph has connected complement, then it has at least $2k-1$ vertices. Here vertex-critical means that deleting any one vertex reduces the chromatic number. We include a proof to specify the only graph decomposition used below.

The only vertex-critical one-chromatic graph is a singleton. In a vertex-critical two-chromatic graph every vertex must meet every edge, so the graph is a single edge and its complement is disconnected. These observations also cover the component cases below. For $k=3$ the argument under the contrary hypothesis is applied only to $n\le4$.

In the complement $H$, coloring means partitioning into cliques. Write $\theta(H)$ for the minimum number of cliques. Suppose $n\le 2k-2$. Choose a minimum clique partition with as few singleton classes as possible. It has at least two singletons. Let $L$ be the union of its classes of size at least three. The remaining graph $F=H-L$ has a maximum matching consisting of the pair classes. A larger matching would improve the partition. Replacing this matching by any maximum matching preserves the number of singletons. Consequently every vertex that some maximum matching of $F$ can expose has no neighbor in $L$. If it had one, moving that neighbor out of its large clique to pair with the exposed vertex would decrease the number of singletons at the same total cost.

If there are $s_0$ singleton classes then $n\ge 2k-s_0$, so $s_0\ge2$. The argument allows $L=\varnothing$. A clique of size three from which one vertex is removed leaves a pair and creates no singleton.

We recall the needed matching fact with proof. Write $o(K)$ for the number of odd-order connected components of a graph. An even-order graph $K$ has a perfect matching if and only if $o(K-S)\le |S|$ for every vertex subset $S$. Necessity counts the odd components needing a partner in $S$. For sufficiency, enlarge a graph with no perfect matching by adding edges until it is maximal with that property. Let $S$ be the universal vertices of this enlarged graph. Its components outside $S$ are cliques. Indeed, a nonclique component would have an induced path $x,y,z$, with missing edge $xz$. There is also a vertex $w$ nonadjacent to $y$. The distinct missing edges $xz,yw$, added separately, yield perfect matchings using the respective added edge. Their union is a union of alternating even cycles (common edges may be doubled). If the two added edges are on different cycles, choosing the other matching on each of those cycles avoids both. If they are on one cycle, deleting them splits it into two even-length paths. Each path has an endpoint from each deleted edge. Leave $y$ exposed on its path and whichever of $x,z$ lies on the other path exposed there. Join them by their existing edge and match the remaining vertices consecutively along the paths. Either case contradicts the absence of a perfect matching. With clique components outside $S$, if at most $|S|$ are odd we can pair one vertex from each odd component with a distinct member of $S$, then pair inside each remaining clique and among the remaining universal vertices. Thus $o(K-S)>|S|$ in the enlarged graph, and the same inequality holds in the original graph because subdividing an odd component leaves at least one odd component.

It follows that the smallest possible number of vertices exposed by a matching in any graph $F$ is
$$
\delta=\max_{S\subseteq V(F)}\bigl(o(F-S)-|S|\bigr).
$$
Every matching exposes at least this many. For the reverse inequality add $\delta$ universal mutually adjacent vertices. The enlarged graph has even order by parity. When a removed set contains all the new vertices, the perfect-matching criterion follows from the definition of $\delta$. Otherwise the remaining graph is connected and has at most one odd component, which satisfies the criterion as well (for the empty removed set its order is even). Removing the new vertices from a perfect matching proves the formula.

For every $S$, $o(F-S)-|S|\equiv |V(F)|\pmod2$. The maximum is nonnegative by the empty choice. Thus adding exactly $\delta$ vertices gives even order, including when $\delta=0$. The empty graph has the empty perfect matching.

Take a maximizing $S$ of largest cardinality. Every component of $F-S$ is odd. Otherwise moving one vertex of an even component into $S$ attains at least the same maximum with larger cardinality. Each odd component $Q$ has a perfect matching after deleting any of its vertices $v$. Otherwise the criterion gives a set $T\subseteq Q-v$ with $o(Q-v-T)\ge |T|+2$ by parity. Moving $T\cup\{v\}$ into $S$ again preserves or increases the maximizing expression.

In a maximum matching, each member of $S$ is matched into a different odd component of $F-S$. Equality in the formula for $\delta$ forces this, since at most $|S|$ components can receive such an edge, and every component receiving none has an unmatched vertex. Regard these links as a bipartite matching between $S$ and the components. Begin at the unmatched components and follow alternating paths, first a nonmatching link to $S$, then a matching link to a component. Let $\mathcal D$ be all reached components and $A$ the reached vertices of $S$. All links out of $\mathcal D$ go to $A$, and every member of $A$ is matched to a reached component. Each reached component $Q$ can be left unmatched by flipping one of these paths. Inside $Q$ any specified vertex can then be exposed, by the preceding deletion property. In every other component match internally after reserving either its link endpoint or an exposed vertex. This gives a maximum matching of $F$. In particular no reached component has an edge to $L$.

Write $p_Q=(|Q|+1)/2$. The partition exposing $Q$ spends $p_Q$ classes internally on it, and is globally optimal, so $\theta(Q)=p_Q$. In the original maximum matching, each reached component costs exactly $p_Q$ classes together with its linked vertex of $A$, if there is one. The remaining classes optimally cover $C=H-(A\cup\bigcup\mathcal D)$, since an improvement there would improve the whole partition. The reached components are separate from one another and from $C$ in $H-A$. Thus $\theta(H-A)=\sum_{Q\in\mathcal D}p_Q+\theta(C)=k$. Criticality forces $A$ empty. At least two components were unmatched by the original matching, because there were at least two singletons. They are now distinct components of $H$, a contradiction. This proves the critical-graph lemma.

Here the empty graph has clique-cover number zero. In the last step, any nonempty deleted set lowers the clique-cover number of a vertex-critical complement, since deleting its first vertex already lowers it. If $A=\varnothing$, no reached component can meet an unreached vertex, either in $F$ or in $L$. The two originally unmatched components therefore witness disconnection even when $L$ or $C$ is empty.

**Spectral restrictions.** For an $n$-point subset of affine dimension $d$, let $P=I-J/n$ and use $H$ also for the near adjacency matrix. The squared-distance matrix is $t(J-I)-H$, so twice the centered Gram matrix is $P(tI+H)P$. On the $(n-1)$-dimensional space perpendicular to the constants its nullity is at least $n-d-1$. The linear map $tI+H$ sends that nullspace into the line of constants. Thus the multiplicity of $-t$ as an ordinary adjacency eigenvalue is at least $n-d-2$ when this number is positive. If all points lie on an intrinsic sphere of squared radius $R^2$, their Gram matrix $K$ about its center satisfies $tI+H=2K+(t-2R^2)J$. The multiplicity bound improves to $n-d-1$.

Select $m>0$ such eigenvalues, reserve a largest adjacency eigenvalue $\rho$, and denote the number of remaining eigenvalues by $r=n-m-1>0$. Their sum is $mt-\rho$ because the trace is zero. Their sum of squares is at least $(mt-\rho)^2/r$. Also $\operatorname{tr}H^2=2|E(H)|\le n\rho$ by the Rayleigh quotient of the constant vector. The resulting quadratic inequality in $\rho$ implies that its discriminant is nonnegative:
$$
(rn/t+2m)^2\ \ge\ 4(r+1)m(n-1).
$$
For an arbitrary configuration with $n\ge17$, take $m=n-10, r=9$. If $t\ge3$ the left side is at most $(5n-20)^2$, less than the right side by $15n(n-16)>0$. For a spherical component of dimension $r\in[1,8]$, take $m=n-r-1$ when $n\ge2r+1$. At $t\ge3$ the necessary inequality, after multiplying by nine, fails by
$$
36(r+1)m(n-1)-(rn+6m)^2=nr\bigl((24-r)n-24(r+1)\bigr)>0.
$$
Indeed the last factor is at least $r(23-2r)>0$.

Before taking the discriminant the inequality is $(r+1)\rho^2-(rn+2mt)\rho+m(n-1)t^2\le0$. Cauchy–Schwarz equality and regular graphs are included. At $n=16$ the first strict contradiction disappears, so that bound is never used there. An ambient dimension below eight only increases the available nullity. In the spherical formula $r$ is the intrinsic dimension, and $r=0$ is handled as a singleton.

**Reduction to $t=2$.** Suppose there is a counterexample. Choose an induced vertex-minimal graph of chromatic number at least ten. Its chromatic number is exactly ten, since removing one vertex drops the number by at most one. Criticality also implies minimum far degree at least nine. A connected nontrivial near graph has a positive, simple largest eigenvalue $\rho$ bounded by its maximum degree, with equality only for a regular graph. These elementary adjacency facts follow by maximizing the Rayleigh quotient with a nonnegative vector. Connectivity then gives a positive eigenvector and makes it unique up to scale (subtract an extremal multiple of the positive vector from any other eigenvector for the same eigenvalue). The maximum entry of the positive eigenvector gives the degree bound, with equality propagating to every neighbor.

If $H$ is connected, the critical-graph lemma gives $n\ge19$. The trace bound excludes $t\ge3$. If $t$ is not an integer, $-t$ is an irrational algebraic integer, since it is a root of the monic integral characteristic polynomial. Each algebraic conjugate has the same multiplicity, at least $m=n-10\ge9$, and none can equal the simple largest eigenvalue. Thus $2(n-10)\le n-1$ and $n=19$. There must be exactly two conjugates, each of multiplicity nine, besides $\rho$. Their sum is an integer by their monic quadratic minimal polynomial. The zero trace forces $\rho$ to be a positive multiple of nine. The maximum near degree is at most $19-10=9$, so $H$ would be nine-regular on nineteen vertices, impossible by parity. The sole remaining value is $t=2$.

The connected case automatically excludes every $n\le18$, including $n\le16$. At the equality endpoint $n=19$, simplicity of $\rho$ leaves exactly eighteen slots. A minimal polynomial of degree at least three would require at least twenty-seven. Degree two with multiplicity nine saturates the bound. A rational algebraic integer is an integer. An all-far critical ten-clique would already have affine dimension nine.

If $H$ is disconnected, let its components have vertex sets $S_i$, sizes $n_i$, affine dimensions $d_i$, and far chromatic numbers $k_i$. All cross pairs are far, hence $\sum k_i=10$, and each far graph on $S_i$ is vertex-critical. A singleton has $k_i=1,d_i=0$. Every nontrivial component has $k_i\ge3$, because the only vertex-critical two-chromatic graph is a single edge, whose complement is disconnected.

The singleton argument also rules out $k_i=1$ in a nontrivial component. In particular orders two, three and four cannot occur for a nontrivial near component of this critical graph, since Gallai gives $n_i\ge2k_i-1\ge5$. Thus $n_i\ge2k_i-1$ for nontrivial components. They are spherical: the orthogonal projection of any outside point onto their affine span is equidistant from all their points, hence is their unique intrinsic circumcenter $o_i$. Use $R_i$ for the radius, zero for singletons.

Consider a nontrivial component with $d_i\le k_i-1$. For $t\ge3$ the spherical trace inequality excludes it because $n_i\ge2d_i+1$. For nonintegral $t$, the multiplicity bound $m=n_i-d_i-1\ge k_i-1\ge2$ applies. Counting two conjugates and the distinct simple largest eigenvalue gives $n_i\le2d_i+1$. Thus $n_i=2k_i-1=2d_i+1$. As above, the two conjugates have multiplicity $k_i-1$. The largest eigenvalue is a positive multiple of $k_i-1$, and the maximum near degree is at most $n_i-k_i=k_i-1$. The component is regular. Its squared-distance matrix has constant row mean strictly below $t$, since its diagonal is zero. For the centroid $b$, that row mean equals $\|x-b\|^2+n_i^{-1}\sum_y\|y-b\|^2$. It follows that $b=o_i$ and $2R_i^2<t$. For every $t\ne2$, each component therefore has either $d_i\ge k_i$ or $d_i=k_i-1$ and $2R_i^2<t$, including the singleton case.

The component direction spaces are orthogonal, by subtracting the equal cross squared distances first in one component and then in the other. All center differences are orthogonal to each component direction space: each outside point projects onto that component's circumcenter, and so does every affine combination of points of another component. Consequently $\|o_i-o_j\|^2=t-R_i^2-R_j^2$ for $i\ne j$. Let $E$ index the components with $d_i=k_i-1$. Their centers are affinely independent. Indeed, for coefficients supported on $E$ with $\sum z_i=0$,
$$
\left\|\sum_i z_i o_i\right\|^2=-\tfrac12\sum_{i,j}z_i z_j\|o_i-o_j\|^2
=\sum_i (t/2-R_i^2)z_i^2 .
$$
When $E$ is nonempty the affine dimension is therefore at least $\sum_i d_i+|E|-1\ge\sum_i k_i-1=9$. With empty $E$ it is at least $\sum_i d_i\ge10$. Both contradict affine dimension at most eight. This completes the reduction for arbitrary near graphs.

For a third component, the projections of both centers onto its affine span coincide with its own center; their difference is orthogonal to that third direction space as well. Hence all center directions counted above are independent of the direct sum of the component direction spaces. If $|E|=1$ its affine center-span has dimension zero. If all components are singletons, their centers themselves form the forbidden nine-dimensional simplex.

**Exact enumeration at the remaining ratio.** Rescale the short and far squared distances to $2,4$. A triangle-free far graph needs fewer than ten colors on at most 45 vertices. In fact in a vertex-critical triangle-free $k$-chromatic graph, a vertex $v$ has at least $k-1$ independent neighbors. After deleting the neighbors at least $k-1$ colors are still needed, and for $k\ge3$ deleting the now isolated $v$ does not change that lower bound. Starting from two vertices for $k=2$, the minimum order for $k=10$ is at least $2+3+4+\cdots+10=54$.

Indeed the deleted neighbors use a single additional color. For $k\ge3$ the remaining chromatic lower bound is at least two, so deleting the isolated vertex preserves it. Taking a vertex-minimal subgraph of chromatic number $k-1$ inside the remainder gives the recurrence $n_k\ge k+n_{k-1}$. Since $54>45$, the skipped bases cannot support a counterexample.

Choose an affine basis $B\subset X$ first maximizing its far-clique size $k$ and then maximizing its number of far edges. Every far clique is affinely independent and extends to an affine basis, so $k=\omega(G)$. Only $k\ge3$ needs checking. If the ordered basis has $b$ vertices, encode its short edges by bit $j(j-1)/2+i$ for $0\le i<j<b$. An encoded basis is feasible precisely when its $(b-1)$-square difference Gram matrix $T_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$ is positive definite, where $D$ denotes squared distances. The verifier starts at the singleton and attaches a vertex with every possible mask of short edges to a smaller basis. It suffices to attach a vertex of minimum short degree, since any feasible basis has such a vertex and deleting it leaves a feasible basis. Positivity is checked by the Schur complement against the smaller positive definite Gram matrix.

Relabelings are removed by ordered partition refinement using neighbor counts into each current cell. When refinement stops, individualize each possible first member of the first cell containing nontwins, refine again, and take the minimum resulting code. Vertices of one cell whose adjacency to every other vertex outside the pair is identical are interchangeable, so one representative of each twin class suffices. A final cell consisting of twins may be ordered arbitrarily. This procedure is invariant under isomorphism, and every output is a relabeling of the input. Hence it neither loses nor conflates nonisomorphic feasible graphs.

| Basis vertices $b$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Feasible types | 2 | 4 | 10 | 28 | 94 | 366 | 1,566 | 6,140 |

For each basis, put the origin at its first vertex. Let $a_0,\ldots,a_{b-1}$ indicate which basis points are short from a proposed additional point. Its squared norm is $s=4-2a_0$ and its dot products with the basis differences are $w_i=D_{0i}/2+a_i-a_0$. Writing $A=\operatorname{adj}(T)$ and $\Delta=\det T>0$, the point lies in the affine span with precisely those distances if and only if $w^\top A w=s\Delta$. Its barycentric coordinates multiplied by $\Delta$ are $(\Delta-\sum_i(Aw)_i,Aw)$. Reject a point whose far neighbors in the basis contain a $k$-clique. Also reject it if replacing a basis vertex with nonzero barycentric coefficient preserves a $k$-clique and increases the number of far edges. The nonzero coefficient ensures the replacement is a basis. Both rejection rules follow from the choice of $B$.

Fix one maximizing basis in the actual configuration. A far clique is a regular simplex and is affinely independent, so a maximum clique extends to a basis even in lower dimension. For any point outside the fixed basis, replacing vertex $i$ preserves affine independence exactly when its barycentric coefficient at $i$ is nonzero: in homogeneous affine coordinates the replacement multiplies the basis determinant by that coefficient. The replacement deletes exactly the old far degree of $i$ and adds exactly the number of the new point's far neighbors in the remaining basis. Its largest clique is the maximum of the old remaining clique number and one plus the clique number among those neighbors. An actual point may produce neither a clique larger than the global maximum nor an equal-clique replacement with more edges. Ties in either optimization leave the argument valid for each maximizing basis separately. A relabeling of a basis permutes its distance words; the distance-preserving correspondence extends to an isometry of the two affine spans. Thus all points of the same actual configuration survive together for one fixed representative.

The vertices of $B$ are included in the pool separately. Each has squared distance zero to itself, so the words over $\{2,4\}$ enumerate only additional points. If $X$ has no pair at squared distance four, all its nonzero squared distances equal two. Its points then form a regular simplex with at most nine vertices, and singleton parts suffice. The surviving pool includes every point that can coexist in $X$ with this optimal basis. Color the whole pool, even when some candidate pairs cannot coexist. Only an edge of squared length exactly four receives a color constraint. For records $(s,w)$, $(s',w')$ that length test is $(s+s')\Delta-2w^\top A w'=4\Delta$. Passing this stronger coloring test suffices for every admissible selection of points from the pool.

For example, the 144 candidates for the regular nine-vertex basis have pairwise squared distances 1, 2, 3 and 4, with respective counts 1,800, 5,112, 2,520 and 864. The 59-candidate pool even contains pairs at squared distance six. These are ambient candidate pools. A subset with squared distances two and four inherits the coloring on its distance-four edges; distinct same-colored points within that subset have squared distance two. A pool of more than 45 vertices could not itself be a two-distance set in this dimension by the size bound.

Of the 8,210 bases, 198 have clique size at most two, 846 give a pool of size at most nine, and a deterministic greedy coloring succeeds on 7,162 others. Four nine-vertex bases use explicit coloring strings embedded in the verifier. Their near-edge codes are 35992002560, 37624766464, 52756236800, and 52765395712, and their pool sizes are 49, 59, 49, and 49 respectively. The largest pool contains 144 points. The program checks every color against the actual distance edges, including those in the greedy colorings. All arithmetic is integral. This proves the theorem.

In particular, every subset of the entire $E_8$ lattice of squared diameter four, in its usual normalization of minimum squared norm two, admits nine parts. Its squared distances are even integers, hence only two or four can occur. This includes subsets drawn from different shells or translated away from the origin.

The lattice is additive. For an integral lattice vector the sum of the squares has the parity of the coordinate sum. For a half-integral lattice vector $x_i=z_i+1/2$, its squared norm is $2+\sum_i z_i(z_i+1)$, also even. The argument therefore covers every positive squared diameter at most four. A counterexample in dimension eight must use at least three distinct positive distances.

## Subsets of the first $E_8$ root shell

Use eight coordinates indexed by the three-bit strings $i\in\mathbb F_2^3$. Take the 16 vectors $\pm2e_i$. For each of the 14 affine planes $P=\{i:a\cdot i=b\}$, $a\ne0$, take all 16 sign assignments to the four coordinates in $P$, with zeros elsewhere. These 240 vectors have squared norm four. Section 2 uses the usual $E_8$ normalization with minimum squared norm two. The coordinate map below multiplies lengths by $\sqrt{2}$ and squared lengths by two, so the roots here have Euclidean norm two (squared norm four). In the usual coordinates with roots $\pm e_i\pm e_j$ and even-parity half-sign vectors, the map on each coordinate pair is $(x,y)\mapsto(x+y,x-y)$. The verifier compares the two entire sets.

Let $S$ be any selection of at least two roots. Its diameter is determined by its smallest inner product $m$, since $\|r-s\|^2=8-2r\cdot s$. The unordered inner products on the full shell have the following exact multiplicities.

| Inner product | $-4$ | $-2$ | $0$ | $2$ |
|---|---:|---:|---:|---:|
| Number of pairs | 120 | 6,720 | 15,120 | 6,720 |

When $m<0$, one coloring of all 240 roots suffices for every selection. Its nine color classes have only nonnegative internal inner products. The 240 color labels are embedded in the verifier, which checks all 28,680 unordered pairs. When $m=2$, the Gram matrix on $S$ is $2I+2J$, where $J$ is the all-ones matrix. It has rank $|S|$, so $|S|\le8$.

It remains to cover $m=0$. All inner products in $S$ are nonnegative. Choose an inclusion-maximal set of mutually orthogonal roots in $S$. It can be sent to positive coordinate axes by symmetries of the root system. To see this, suppose the axes chosen so far have already been fixed. A new root orthogonal to them vanishes on their coordinates. For a four-entry root $s$, choose one occupied coordinate $j$ and reverse just that sign to obtain $a$. Then $s\cdot a=2$, and reflection in $a^\perp$ takes $s$ to $s-a=2s_j e_j$ while fixing the preceding axes. A coordinate sign change makes the new axis positive. For a root already on an axis only its sign needs attention. All these reflections preserve the shell, as checked on every ordered pair of roots in the verifier.

Write $T$ for the chosen axis indices after this transformation. Every root in $S$ is nonnegative on $T$ and positive on at least one index in $T$. The first assertion follows from the signs of its inner products with the chosen roots. The second follows from maximality. Let $V_T$ be the pool of all roots satisfying these two conditions. The 1,344 invertible affine permutations of $\mathbb F_2^3$ preserve the planes. Their orbits on the 255 nonempty axis index sets give the following complete list. The second type of four indices is essential.

| Representative $T$ (indices in decimal) | $\lvert V_T\rvert$ | Coloring certificates at leaves |
|---|---:|---:|
| 0 | 57 | 1 |
| 01 | 78 | 3 |
| 012 | 77 | 3 |
| 0123 | 53 | 1 |
| 0124 | 68 | 2 |
| 01234 | 50 | 1 |
| 012345 | 37 | 1 |
| 0123456 | 28 | 1 |
| 01234567 | 22 | 1 |

Each leaf provides a nine-coloring of its entire pool in which orthogonal roots have different colors. An internal node specifies a root $u$ and uses the current group of signed coordinate permutations preserving the pool. A selection either misses the orbit of $u$, so that whole orbit can be deleted, or meets it. In the latter case an inverse symmetry moves the selection to contain $u$. Every root having negative inner product with $u$ can then be deleted, and subsequent symmetries may be restricted to those fixing $u$. The initial group consists of affine coordinate permutations preserving $T$ together with all sign choices outside $T$. This proves by induction that the two children cover every possible selection. The verifier checks all five splits and all 14 leaf colorings, including which vertices each symmetry preserves. It uses the supplied labels directly and needs no coloring solver.

This completes the $m=0$ case. The conclusion applies to arbitrary signs and deletions of first-shell roots, even when deleting points changes the diameter.

**Corollary for arbitrary binary codes.** Every subset of the ordinary Euclidean cube $\{0,1\}^8$ can be partitioned into at most nine smaller-diameter parts when its diameter is positive. Its squared distances are Hamming distances. If the largest Hamming distance is odd, parity of Hamming weight gives two colors. If it is even, every diameter edge stays within a parity class. After translation by $-\tfrac12\mathbf1$, the even vertices are half-sign $E_8$ roots. Flipping the first coordinate sign sends the odd vertices into the same shell by an isometry. Within each parity class, a subset attaining the global diameter can be colored by the root result. A parity class of smaller diameter takes one color. Reuse the same palette across both classes. The verifier checks the two embeddings and parity on all 32,640 pairs of cube vertices. Ziegler [11] proved the cube result through $d=9$. Batmanov and Voronov [12] treated $d=10$ in 2025 and extended their result to $d=11$ in the 2026 revision.

## The complex projective plane in eight real coordinates

The real vector space of traceless Hermitian $3\times3$ matrices has two independent real diagonal coordinates and three complex off-diagonal coordinates. Its dimension is eight. With the inner product $\operatorname{tr}(AB)$ it is a Euclidean space. For a unit $z\in\mathbb C^3$, put $P_z=zz^*$ and $Q_z=P_z-I/3$. Direct expansion gives

$$
 \|Q_z-Q_w\|_F^2=2(1-|\langle z,w\rangle|^2).
$$

OpenAI [10] used the real rank-one projectors on $\mathbb R^4$, a copy of $\mathbb{RP}^3$ in a nine-dimensional affine space with the Frobenius norm, to disprove the ten-part bound there. Here the complex projector orbit has diameter $\sqrt2$, attained exactly at orthogonal lines. The following explicit nine caps cover all the lines with a uniform diameter gap.

Let $\omega=e^{2\pi i/3}$, use indices modulo three and set

$$
 v_{ik}=\frac{21e_i+20\omega^k e_{i+1}}{29},
 \qquad i,k\in\{0,1,2\}.
$$

The denominator is $29=\sqrt{21^2+20^2}$. For every unit $z$, at least one of the nine numbers $|\langle v_{ik},z\rangle|^2$ exceeds $1/2$.

**Proof of the cover.** Put $x_i=|z_i|$, $\alpha=41/841<1/20$ and $\beta=840/841>99/100$. Let $\theta_i\in[-\pi/3,\pi/3]$ be the phase difference from coordinate $i$ to $i+1$, reduced modulo $2\pi/3$. A zero coordinate may be assigned any phase. Maximizing over $k$ gives

$$
 F_i=\max_k 2|\langle v_{ik},z\rangle|^2-1
 =\alpha(x_i^2-x_{i+1}^2)+2\beta x_ix_{i+1}\cos\theta_i-x_{i+2}^2.
$$

Write $s\ge m\ge n$ for the ordered amplitudes. At an index $i$ attaining $s$, let the other two amplitudes be $u=x_{i+1}$ and $v=x_{i-1}$. Because $\cos\theta_j\ge1/2$,

$$
 F_i+F_{i-1}\ \ge\ \beta s(u+v)-(1+\alpha)(u^2+v^2)
 \ \ge\ [\beta s-(1+\alpha)m](u+v).
$$

There is an explicit margin. Divide the amplitudes by the largest, so that the three amplitudes are now $1,u,v$. Divide every $F_i$ by the original $s^2$. In the following bounds $m=\max(u,v)$ and $n=\min(u,v)$.

| Amplitude range | Lower bound on the largest normalized excess |
|---|---:|
| $m\le1/5$ | $\alpha(24/25)-1/25=143/21025$ |
| $1/5<m\le9/10$ | $[\beta-(1+\alpha)9/10]/10=231/42050$ |
| $m>9/10,\ n\le9/10$ | $-1/20+(99/100)(9/10)-81/100=31/1000$ |
| $n>9/10$ | $-1/20+2(99/100)(81/100)(7/10)-1=3633/50000$ |

For the first row use the outgoing pair at the largest amplitude and discard its nonnegative mixed term. For the second, the two-term bound above uses $u+v>1/5$; at least one term is at least half their sum. For the third take the cyclic pair consisting of amplitudes $1,m$, in whichever order they occur. For the last row the three reduced phase differences sum to a multiple of $2\pi/3$. If all have absolute value between 45 and 60 degrees, three equal signs give a sum of absolute value from 135 to 180 degrees. Mixed signs give a value from 30 to 75 degrees. Neither interval contains a multiple of 120 degrees. Some cosine is consequently at least $1/\sqrt2>7/10$.

Each row exceeds $1/200$. The original $s^2$ is at least $1/3$, so a winning excess exceeds $1/600$. This proves the uniform overlap bound $\max_{i,k}|\langle v_{ik},z\rangle|^2>601/1200$, including coordinate axes, tied maxima and phase-boundary choices. Compactness gives the same strict lower bound for the minimum $L$ over unit vectors. Color each line by a maximizing center, breaking ties in a fixed order. For two lines with the same center, projection onto that center and the triangle inequality give $|\langle z,w\rangle|\ge L-(1-L)=2L-1$. Each class thus has squared projector diameter at most $2[1-(2L-1)^2]<2$.

**Other full unitary orbits.** The same nine-part upper bound holds for the full conjugacy orbit of any nonzero traceless Hermitian $3\times3$ matrix. A repeated eigenvalue makes the orbit a translate and uniform rescaling of the projector orbit. For three distinct eigenvalues write $A=\lambda_2 I+aP-bQ$ with $a,b>0$, where $P,Q$ project onto its top and bottom eigenlines. Write $B=\lambda_2 I+aR-bS$ in the same orbit. The portion of $\operatorname{tr}(AB)$ that varies is

$$
 a^2\operatorname{tr}(PR)+b^2\operatorname{tr}(QS)
   -ab[\operatorname{tr}(PS)+\operatorname{tr}(QR)]\ \ge -2ab .
$$

The minimum occurs precisely at $P=S,\ Q=R$, by the bounds $0\le\operatorname{tr}(UV)\le1$ on these rank-one overlaps. It is attained, giving $D^2=2(a+b)^2$. The continuous map $A\mapsto(P-Q)/\sqrt2$ takes values in the unit sphere $S^7$ and sends diameter partners to antipodes. Continuity follows also from the polynomial formulas for spectral projections at fixed distinct eigenvalues.

Explicitly the projection at eigenvalue $\lambda_i$ is $\prod_{j\ne i}(A-\lambda_j I)/(\lambda_i-\lambda_j)$. The denominators are fixed and nonzero. This defines a global map even where choices of eigenvectors are discontinuous. The orbit is compact as the continuous image of the compact unitary group.

Take the nine unit vertices of a centered regular simplex in $\mathbb R^8$. Its nine closed regions of maximum scalar product cover $S^7$. A region cannot contain $x$ and $-x$, since that would make all nine scalar products equal, and their sum is zero while the vertices span $\mathbb R^8$. The inverse image of each region is compact and contains no diameter pair. Its diameter is therefore strictly less than $D$. A fixed rule for ties yields a partition. This argument also covers subsets retaining their parent orbit's diameter.

**A verified lower bound of nine.** A selection with a smaller diameter can behave differently. Take the nine projectors $Q_z$ with $z=(e_i-\omega^k e_{i+1})/\sqrt2$. Distinct vectors on the same support have squared overlap $1/4$ by $1+\omega+\omega^2=0$. Vectors on different supports share exactly one coordinate and also have squared overlap $1/4$. All 36 squared distances are $3/2$. The centered Gram matrix is $\tfrac34(I-J/9)$ of rank eight. This regular simplex requires exactly nine parts. All overlaps are checked by integer arithmetic in $\mathbb Z[\omega]$.

## Three-distance extensions of a regular diameter simplex

**Theorem.** Start with the nine vertices of a regular eight-dimensional simplex of squared side $T=D^2$. They force all nine colors. Add points at two possible shorter distances and at the diameter, seeking to force a tenth color. The shorter distances may be any real values between zero and $D$. In fact every such extension still has an explicit nine-coloring, regardless of how many points are added.

Use the eight-dimensional Euclidean subspace $\sum_i x_i=0$ in nine barycentric coordinates. An orthonormal identification with $\mathbb R^8$ is obtained by using the vectors $(e_1+\cdots+e_j-je_{j+1})/\sqrt{j(j+1)}$ for $1\le j\le8$. Place the simplex at $a_i=\sqrt{T/2}(e_i-\mathbf 1/9)$. For an additional point $x$, put $u_i=T-\|x-a_i\|^2$, $s=\sum u_i$, and $q=\sum u_i^2$. Each entry is zero or one of two common positive values $L<U<T$. One unused value may be supplied if necessary.

A point equal to an anchor already has its prescribed color; its own deficiency would be $T$, outside this list. If two short levels coincide, or a deficiency becomes zero, merge equal levels and use an arbitrary unused interior value if needed. The sign argument below is pointwise on the open cone and requires no uniform lower bound as its rays approach the boundary. The all-zero profile would force $x$ to be the circumcenter, whose squared distance from every vertex is $4T/9<T$.

Subtracting the nine squared distances gives $x=(u-s\mathbf 1/9)/\sqrt{2T}$. Taking their mean then gives
$$
10T^2-2sT+s^2-9q=0,\qquad
h(u)=\frac{s-T}{3}=\frac{3s-\sqrt{10q-s^2}}{10}.
$$
The choice of square root follows from $10T>s$; also $s^2\ge q$ gives $h(u)\ge0$.

Equality $h=0$ with a nonzero profile forces a single positive entry; the equation for $T$ then gives that entry equal to $T$, which is the corresponding anchor. Keeping such multiplicities in the algebraic check is harmless. For two additional points one obtains the exact distance formula
$$
\|x-y\|^2=T+\frac{h(u)h(v)-u\cdot v}{T}.
$$
Give each simplex vertex its own index as color. Color an additional point by an index of a maximal entry of its profile, with the special choice below for profiles with five equal positive entries. Every added point is short from its own color's simplex vertex.

List a profile by the multiplicities $(a,b)$ of the entries $L,U$, with $1\le a+b\le9$. There are 54 possibilities. For two profiles assigned the same color, place a maximum of each at that shared index. A lower bound $M$ for their dot product is the product at that index plus the dot product of the remaining eight entries in opposite sorted orders. Interchanging an out-of-order pair proves this elementary rearrangement bound. For all 1,485 unordered pairs of profile types and all $0<L<U$, the verifier proves $M>h(u)h(v)$, apart from the three pairs in which both profiles have exactly five equal positive entries.

Here are the algebra and the exact finite certificate for this universal strict inequality. The two roots $10h(u)$ and $3s+\sqrt{10q-s^2}$ have sum $p=6s$ and product $a=10(s^2-q)$; both are nonnegative. Denote the corresponding sum and product for $v$ by $p',a'$. Form the four products of one root from each pair. Their elementary symmetric functions are
$$
E_1=pp',\quad E_2=a'p^2+a(p')^2-2aa',\quad E_3=aa'pp',\quad E_4=(aa')^2.
$$
The minimum product is $100h(u)h(v)$. Subtract $z=100M$ from all four products. If any elementary symmetric function of the shifted numbers is negative, some shifted number is negative, proving the desired strict inequality. These four test functions, obtained by expanding $\prod_j(w+\lambda_j-z)$, are homogeneous integer polynomials in $(L,U)$ of degrees $2,4,6,8$, respectively.

Start with the open cone between $(0,1)$ and $(1,1)$. For endpoints $a,b$, evaluate each polynomial on $a+j b$ at the integers $0\le j\le\deg$. Newton forward differences recover its ordinary monomial coefficients up to a positive factorial; an extra evaluation checks the interpolation. When all coefficients of one test polynomial are nonpositive and at least one is strictly negative, it is negative at every real $j>0$. Homogeneity covers the whole open cone. Where needed, check the ray $a+b$ directly and recurse on the two new cones. In the 1,482 nonexceptional cases this finishes after 2,445 certified open intervals in total, at maximum subdivision depth six. No floating-point root estimates enter the proof.

For a profile supported on five indices with constant positive value $c$, the formula gives $h=c$. Order the nine indices cyclically. Some two consecutive indices belong to its support, because five nonconsecutive indices would require at least ten positions. Choose as its color any $i$ such that both $i$ and its successor belong to the support. Two such profiles of the same color overlap at least twice, so $u\cdot v\ge 2cc'> h(u)h(v)$. The program also checks this choice on all 126 five-subsets. The other pairs were already strictly short at any shared maximal coordinate. Thus every color class has diameter strictly below $D$. Finiteness follows either from the positive minimum interpoint distance in a bounded set or directly from the finite number of profiles.

As a concrete instance, at squared distances $2,4,6$ take $\ell_i=(6-\|x-a_i\|^2)/2$. A prospective additional point has entries $0,1,2$ satisfying $9\sum\ell_i^2=81+(\sum\ell_i-3)^2$. Its possible counts of ones and twos are $(2,2),(5,2),(6,3)$, accounting respectively for 756, 756, and 84 individual possible positions. The proof covers every compatible selection even though these positions need not coexist.

## Three squared distances with eight diameter anchors

We next removed one vertex from the forced nine-clique and attempted extensions into the perpendicular dimension, with squared distances $2,4,6$. **Every such set containing eight mutually diametral points also admits nine parts.** This test includes configurations of affine dimension eight even when the original anchors span only seven dimensions.

Realize the eight anchors as $a_i=(\sqrt3(e_i-\mathbf1/8),0)$ inside $\mathbf1^\perp\oplus\mathbb R$, of real dimension eight. If an additional point is far from every anchor there is a nine-clique and the preceding theorem applies. Otherwise give it a nonzero word $u\in\{0,1,2\}^8$ with $u_i=(6-\|x-a_i\|^2)/2$. Put $s=\sum u_i$ and $q=\sum u_i^2$. The in-plane projection and the perpendicular height satisfy
$$
p=\frac{u-s\mathbf1/8}{\sqrt3},\qquad
24 h^2=\Delta=81-6s-8q+s^2.
$$
The first identity follows by differencing the anchor distances. Their mean is $6-s/4=\|p\|^2+h^2+21/8$, yielding the second. Include both height signs when $\Delta>0$. An anchor itself is represented by $u=3e_i,h=0$.

If two points have nonzero heights, all contributions to their squared distance except the cross term $-2hh'$ are rational. The allowed squared distances are integers, so $\sqrt{\Delta\Delta'}$ must be rational. Unique factorization implies that every nonzero $\Delta$ used in a single set has the same squarefree part $f$. Thus there are only the following possible pools. Each nonzero layer is combined with the 624 in-plane candidates (including anchors).

| Layer | Points | Layer | Points | Layer | Points |
|---|---:|---|---:|---|---:|
| In-plane | 624 | 1 | 3,872 | 2 | 752 |
| 3 | 736 | 5 | 1,200 | 17 | 1,312 |
| 33 | 682 | 41 | 780 | 57 | 680 |

For $f=1,2$ the verifier contains explicit color labels. In the other pools, color a word by its first largest coordinate. For $f=33$ the two all-ones words receive the ninth color. Write $h=k\sqrt{f/24}$ using a signed integer $k$, with $k=0$ in the plane. To check the certificates directly from the coordinates, for every same-color pair compute
$$
24\|x-y\|^2=8\sum_i(u_i-v_i)^2-(\sum_i u_i-\sum_i v_i)^2+f(k-k')^2 .
$$
This is never 144 for any same-color pair in the appropriate pool. Distances exceeding six in a pool cannot occur in an admissible subset. The verifier generates all $3^8-1$ nonzero words, checks the pool sizes, and tests every monochromatic pair exactly.

These results leave three-distance sets with other ratios and at most eight mutually diametral points as candidates. The next construction removes a second anchor for the ratio $2:4:6$. Sets with more than three distances are also available.

## Seven diameter anchors at squared distances 2, 4 and 6

We also tested all extensions of seven mutually diametral points at squared distances $2,4,6$. Their orthogonal complement is a plane, so points may have arbitrary heights and angles before imposing their mutual distances. Every such extension still admits nine parts. The construction now has no eight-clique assumption. The preceding result disposes of extensions which happen to contain an eight-clique, so assume the largest clique has size seven.

Place the anchors at $(\sqrt3(e_i-\mathbf1/7),0)$ in $\mathbf1^\perp\oplus\mathbb R^2$, of real dimension eight. Each additional point has a nonzero trit word $u_i=(6-\|x-a_i\|^2)/2$; the zero word would complete an eight-clique. Write $s=\sum u_i$, $r=s-3$, and $H=\sqrt{21}$ times the perpendicular component. Subtracting anchor distances gives the in-plane projection $(u-s\mathbf1/7)/\sqrt3$, and taking the mean of these distances gives
$$
\|H\|^2=\Delta=63+r^2-7\,u\cdot u.
$$
For two candidates, a shortfall $j=(6-\|x-y\|^2)/2\in\{0,1,2\}$ is equivalent to
$$
H_x\cdot H_y=r_xr_y-7u_x\cdot u_y+21j .
$$
These identities hold for anchors encoded by $u=3e_i$, $r=0$, $H=0$ as well.

When all perpendicular components vanish, all possible points lie in a single 42-point pool and its diameter graph has a verified seven-coloring. Otherwise choose a point $x_0$ with $d_0=\|H_0\|^2>0$. Among such points choose the least pair (number of nonzero trits, number of twos) in lexicographic order. By a coordinate permutation arrange the twos first, followed by the ones. There are exactly twenty possible types of this distinguished point. For each candidate word and each possible shortfall to $x_0$, compute $a=H_0\cdot H$ by the displayed formula. If the shortfall is zero and the two words share at least six zero entries, the points and those six anchors form an excluded eight-clique. Other necessary restrictions are nonnegative $W=d_0\Delta-a^2$ and the minimal-type condition on every point with $\Delta>0$.

Choose the first perpendicular coordinate axis along $H_0$. The perpendicular vector $H$ now has coordinates $(a,\pm\sqrt W)/\sqrt{d_0}$. All mutual dot products of such vectors are integers by the shortfall identity. Nonzero $W$'s in a single set consequently have a common squarefree part $f$. Represent each perpendicular vector as $(a,k\sqrt f)/\sqrt{d_0}$ with signed integer $k$, and include the zero-$W$ candidates in each pool. In these records the test for a diameter pair is exactly
$$
d_0(7u\cdot v-r_u r_v)+a_u a_v+f k_u k_v=0.
$$
This lists all possible points for every actual extension, up to the choice of the two coordinate axes.

The trit order is used only among points with nonzero perpendicular vector. A tied least type permits any tied point to be distinguished. Coordinate permutations preserve all seven anchors as a set and sort that one word; no sorting condition is imposed on a second point. The distinguished point itself has shortfall three from itself, so it is inserted separately. The seven anchors and every zero-residual candidate are also retained explicitly. For two nonzero residuals, integrality of the perpendicular inner product implies $\sqrt{WW'}$ is rational. Positive integral $W,W'$ have this property exactly when every prime exponent in their product is even, which is equality of squarefree parts. Both height signs are present, including for a repeated trit word. A configuration with only one nonzero residual is covered by its own squarefree class. The all-zero-residual case has its own pool. It is sufficient to color all the distance-six edges in each pool, including configurations with incompatible candidate pairs.

The program generates 262 pools containing a total of 58,467 positions counted separately across pools. Their largest size is 2,213. Greedy coloring uses seven colors on 249 pools, eight on five pools, and nine on seven pools. For the remaining pool, the distinguished word is $(2,2,0,0,0,0,0)$, $f=7$, and the verifier gives nine color labels on all 1,651 positions. The verification rebuilds the graph from squared Euclidean coordinate differences. On a pair of records it independently tests whether $d_0[7\|u-v\|^2-(r_u-r_v)^2]+(a_u-a_v)^2+f(k_u-k_v)^2=126d_0$, then checks the coloring against every diameter edge. This rules out a counterexample with squared distances proportional to $2,4,6$ and a diameter clique of size at least seven. The surviving cases for these distances have clique number at most six.

## A quaternionic Clifford-torus slice

Take unit quaternions in real coordinates $q=(\cos\alpha,\sin\alpha,\cos\beta,\sin\beta)/\sqrt2$, and set $M=qq^\top-I/4$. The constraints $M_{00}+M_{11}=M_{22}+M_{33}=0$ give an explicit eight-coordinate Euclidean realization

$$
 \big(\sqrt2 M_{00},\,\sqrt2 M_{22},\,(\sqrt2 M_{ij})_{0\le i<j\le3}\big).
$$

Distances here equal Frobenius distances of the matrices. The squared distance between two points is $2[1-(q\cdot q')^2]$, with maximum two, attained for instance by adding $\pi/2$ to both angles. Set $\gamma=(\alpha+\beta)/2,\ \delta=(\alpha-\beta)/2$, taking both modulo $\pi$. They give well-defined circle coordinates of the projectors because replacing $q$ by $-q$ adds $\pi$ to both original angles. The cosine sum identity gives

$$
 |q\cdot q'| =
 |\cos(\gamma-\gamma')\,\cos(\delta-\delta')|.
$$

Divide each circle of circumference $\pi$ into three consecutive half-open arcs of length $\pi/3$. Two points in the same one of the nine rectangles have $|q\cdot q'|\ge(1/2)^2$. Thus every part has squared diameter at most $15/8<2$. The verifier checks the underlying Laurent-polynomial identity and the exact diameter bound.

## Weighted binary and ternary linear codes

Embed each binary coordinate as two points on a line or each ternary coordinate as the three vertices of an equilateral triangle. Use orthogonal summands and arbitrary positive coordinate weights. Squared distance in an affine linear code is the weighted Hamming weight of a difference in its underlying linear code $C$. Eight binary or four ternary coordinates use at most eight real dimensions.

If $b\in C$ is nonzero with support $T$, color by the coordinate values on $T$. A difference $h$ within a color class vanishes on $T$. The disjoint support of $b$ makes the weight of $h+b$ strictly greater than the weight of $h$. Thus $h$ cannot realize the global maximum. This gives $2^{|T|}$ or $3^{|T|}$ colors.

For binary length eight, dimension at most three gives at most eight points. A word of weight at most three gives at most eight colors by the support argument. Otherwise choose a four-dimensional subcode of minimum weight at least four. Delete one coordinate. The punctured code has dimension four and minimum weight at least three. The seven columns of a three-row parity-check matrix of full row rank are all nonzero and distinct, since a zero or a repeat would give a codeword of weight one or two. They are therefore all the nonzero three-bit vectors. Their sum is zero, so the all-ones word of length seven lies in the punctured code. Its lift has weight seven or eight. A lift $c$ of weight seven is impossible. The subcode vanishing at its zero coordinate has dimension at least three, so it contains $y\notin\{0,c\}$. The weights of $y$ and $y+c$ sum to seven although both are at least four. Consequently the all-ones word of length eight is present. It uniquely maximizes every positively weighted Hamming weight and any one coordinate separates the resulting diameter partners.

For ternary length four, dimension at most two gives at most nine points. In dimension at least three the kernel of the projection to any two coordinates contains a nonzero word, of weight at most two. The support argument gives at most nine colors. Shorter codes can be padded with zero coordinates in either proof. The verifier enumerates the 200,787 four-dimensional binary subspaces of length eight in reduced row echelon form. Exactly 30 have minimum weight at least four and all 30 contain the all-ones word. It also checks all 212 ternary subspaces of length four.

## The limit of the usual antipodal argument

Let $A,B$ be two finite point sets inside a set of diameter $D$ in $\mathbb R^8$. If their convex hulls meet, at least one cross distance is at most $2D/\sqrt5$. To prove this, choose convex combinations on the two sides with the same barycenter and with minimum total support $p+q$. Their coefficients solve eight coordinate equations and two normalization equations. If $p+q>10$, a nonzero homogeneous variation on the support preserves all ten equations. Vary until a positive coefficient first vanishes, contradicting minimality. Hence $p+q\le10$.

Write $s_i,t_j$ for the two sets of coefficients. Expanding squared distances about the common barycenter gives

$$
\begin{aligned}
 \sum_{i,j}s_it_j\|a_i-b_j\|^2
 &=\tfrac12\sum_{i,k}s_is_k\|a_i-a_k\|^2+
   \tfrac12\sum_{j,l}t_jt_l\|b_j-b_l\|^2\\
 &\le D^2\!\left[1-\tfrac12\!\left(\sum_i s_i^2+\sum_j t_j^2\right)\right]\\
 &\le D^2\!\left[1-\tfrac12(1/p+1/q)\right]\le \tfrac45D^2 .
\end{aligned}
$$

The last step uses $1/p+1/q\ge4/(p+q)$. The constant is attained by two unit-edge regular four-simplices centered at zero in orthogonal four-planes. Each has squared circumradius $2/5$, so all 25 cross distances have square $4/5$. Their block-diagonal Gram matrix has two blocks $(I-J/5)/2$ of rank four. This realizes the example in exactly eight dimensions. The verifier checks all 45 pairs and the shared center.

For a finite graph $G$ on the points with edges only at distances greater than $2D/\sqrt5$, consider the space $\operatorname{Hom}(K_2,G)$. Its cells are products of probability simplices on nonempty sets of vertices whose cross pairs are all edges. The involution interchanges the two sides. The difference of the two weighted barycenters never vanishes, by the preceding inequality. Dividing by its norm gives a continuous map to $S^7$ intertwining the involution and the antipodal map. It agrees on cell faces because zero coefficients have no effect.

In the usual Borsuk–Ulam chromatic argument, a $k$-coloring gives such a map to $S^{k-2}$ by subtracting the two color-distribution vectors and normalizing. The vectors have disjoint supports and their difference lies in the coordinate-sum-zero hyperplane. For $k=9$ the target is $S^7$. Geometry already gives a map to that target, even on the near-diameter graphs above. In particular there can be no equivariant map from $S^8$ into this space, since the composite to $S^7$ would contradict Borsuk–Ulam. This limits precisely the standard two-sided antipodal obstruction. A different combinatorial lower bound could still reach ten.

## Three pentagons and a 90-point extension attempt

**A nine-chromatic starting configuration.** Take an orthogonal direct sum of four real planes $U_1,U_2,U_3,W$, giving exactly eight coordinates. In each $U_i$, write $u_{ik}$ for the unit vector at angle $2\pi k/5$, $0\le k<5$. In $W$ choose the three points $c_i$ at angles $2\pi i/3$ and radius $h/\sqrt3$. Define

$$
 a=\frac{5-\sqrt5}{10},\qquad h^2=\frac{\sqrt5}{5},\qquad
 p_{ik}=c_i+\sqrt a\,u_{ik},\qquad
 T=\|p_{ik}\|^2=\frac12-\frac{\sqrt5}{30}.
$$

The 15 points are centered. Differences within each pentagon span its plane, and its mean is $c_i$, so their affine dimension is eight. Their squared distances within a pentagon are $s=(3-\sqrt5)/2$ for a side and $1$ for a diagonal, by the cosine formula. All squared distances across pentagons are $h^2+2a=1$. The diameter graph is the complete join of three five-cycles. A five-cycle requires three colors and has clique number two. The complete join uses disjoint palettes, so it has chromatic number **nine** and clique number **six**. Removing any one vertex drops the chromatic number to eight. The verifier independently checks that the centered Gram matrix is positive semidefinite of rank eight by exact elimination over $\mathbb Q(\sqrt5)$.

**An attempted tenth color.** For each diameter edge $e=\{p,q\}$, adjoin $y_e=z(p+q)$, where $z>0$ solves

$$
 (4T-1)z^2+(2-4T)z+T-1=0 .
$$

There are 90 such edges. The scale makes every common diameter neighbor of $p,q$ a diameter-distance neighbor of $y_e$. In fact, every old point $x$ satisfies $x\cdot p,x\cdot q\ge T-1/2$, and $\|p+q\|^2=4T-1$. Substitution proves $\|x-y_e\|\le1$, with equality precisely at the common neighbors. Each of the 75 cross-pentagon sums has nine old contacts. Each of the 15 within-pentagon sums has ten. The polynomial has opposite signs at $5/7$ and $18/25$ and has just one positive root. These rational bounds imply $2z^2>1$ and $z^2(1+s)<1$. They also give $\|y_e\|^2=(4T-1)z^2<T$.

For two distinct edges $e,f$, expansion gives

$$
 \|y_e-y_f\|^2=z^2\left(\sum_{p\in e,\,q\in f}\|p-q\|^2-2\right).
$$

If all four cross distances are one, the new squared distance is $2z^2>1$. Otherwise it is at most $z^2(1+s)<1$. This yields a conclusion for **every** selection of the 90 additional points.

* If the original diameter persists, the added points form an independent set. For a within-pentagon edge, its two endpoints have no common neighbor in that pentagon. For a cross-pentagon edge, there are only two common neighbors in either endpoint's pentagon. At least one color from such a pentagon is available at each added point, so a nine-coloring extends.
* If the diameter increases, it becomes $\sqrt2\,z$. The original points are then isolated in the diameter graph. An edge between two new points requires four pairwise adjacent old endpoints. The 90-label certificate in the verifier gives six colors for this entire new diameter graph, and restricts to every selection. In the full 105-point configuration, 1,350 pairs attain the new diameter. All 4,005 pairs of added points are checked.

**Allowing a different edge position at every point.** The same obstruction persists on a whole family of curves. More generally, take any finite spherical seed of diameter one and squared radius $T$, centered at the origin. First assume all squared distances below one are at most $s\le2T<1$. On each diameter edge $\{p,q\}$ allow arbitrary additional points $Y=\lambda p+\mu q$ with $0<\lambda,\mu<1$ and

$$
 u=\lambda+\mu-1>0,\qquad \lambda\mu=u+Tu^2 .
$$

These include the scale used above. Unequal choices are available throughout each curve. For $t>1$, take $\lambda=(T+t-1)/(T+t(t-1))$ and $\mu=t(t-1)/(T+t(t-1))$. As $t$ increases from one to infinity, these points run from the first endpoint to the second. A set may choose different coefficients on different edges or infinitely many points on a single edge.

Let $d_{ij}$ denote squared distances between seed points. For $Y$ supported on $e$ with coefficients $a_i$, and $Z$ supported on $f$ with coefficients $b_j$, write $v=\sum_{j\in f}b_j-1$. Since $\|Y\|^2=T+(2T-1)u$, expansion gives

$$
 \begin{split}
 \|Y-Z\|^2
 &=1+(1-2T)uv-
     \sum_{i\in e,j\in f}a_i b_j(1-d_{ij}),\\
 \|x-Y\|^2&=1-\sum_{i\in e}a_i(1-d_{xi})
 \qquad (x\text{ in the seed}).
 \end{split}
$$

Each $a_i>u$ and each $b_j>v$, since the other coefficient on the same edge is less than one. Thus the new-new distance exceeds one precisely when all four cross pairs have squared distance one. In every other case even a single term of the sum exceeds $uv(1-2T)$, since $1-s\ge1-2T>0$. There are no new-new distances equal to one. The mixed distances are at most one.

Take the whole seed together with any selection of these additional points. If its diameter exceeds one, color the supports so that edges whose four endpoints form a clique get different colors. Any proper $k$-coloring of the seed supplies at most $k$ such colors by assigning each edge an endpoint's color. For the pentagon seed six suffice by the checked certificate. Within each resulting class every distance is at most one, giving a uniform strict bound.

If the diameter equals one, the selected supports contain no pair whose four endpoints form a clique. Fix one representation per new point and give it the seed color of its endpoint with the larger coefficient, with a fixed rule at equality. This also gives strict part diameters for an infinite selection. On each support the coefficient pairs lie in a bounded set. Its only possible boundary points outside the open coefficient range are $(1,0)$ and $(0,1)$, as follows by substituting into the coefficient equation when $u=0$ or a coefficient is zero or one. A piece colored by one endpoint can approach only that endpoint. Each color-class closure is therefore contained in the union of finitely many closed coefficient pieces and old points. Two interior points in that closure have distance less than one by the support condition. An endpoint in the closure and an interior point of the same color have distance less than one because the latter's chosen endpoint has that same seed color, and its positive term in the mixed-distance formula gives a strict inequality. Two same-colored endpoints also have distance less than one. The compact closure attains its diameter, proving strictness. Thus these edge curves cannot raise the required number of parts above the seed coloring, even when all edge positions are chosen independently.

**Consequence for every spherical two-distance seed in eight dimensions.** If such a seed already admits nine colors, this operation on any of its diameter edges cannot produce a ten-part obstruction. The preceding argument handles $s\le2T<1$. When $2T\ge1$, the new-new distance formula is at most one. It is strictly smaller within a dominant-endpoint color because the two selected endpoints have the same color and hence a positive weighted deficit. The closure argument applies again. Finally, if $2T<s<1$ and there are only two distances, every two distinct seed vectors have negative scalar product. An affine dependence would equate two positive combinations on disjoint supports. Their mutual inner product would be negative although it is a squared norm. Thus the seed is affinely independent and has at most nine points. Give each seed point its own color and each new point the identity of its dominant endpoint. For two interior points of the same color, the deficit from their common endpoint alone exceeds $uv$, hence exceeds $(1-2T)uv$. This again gives a uniform strict diameter bound by closure. A seed capable of evading these arguments must therefore use at least three distinct positive distances if it begins with at most nine colors. For $T<1/2$ it must also have a subdiametrical squared distance greater than $2T$.

**Extensions with arbitrary coordinates.** Suppose finitely many points are added while keeping diameter one, and each new point is at unit distance from every vertex of at least two of the three original pentagons. Even with arbitrary coordinates these extensions admit nine colors. Allocate each new point to the remaining pentagon, choosing any eligible group when needed.

For group $i$, all allocated points and all five of its original points are at unit distance from both other pentagons. Subtracting their distance equations within each of those pentagons makes the projection to its internal plane zero. Subtracting between the two centers places the $W$-projection on their perpendicular bisector. Relative to the midpoint of those centers, the common locus is a two-sphere in the remaining three-dimensional space, of squared radius

$$
 R^2=1-a-h^2/4=a+3h^2/4=\tfrac12+\tfrac{\sqrt5}{20}.
$$

On this sphere, any finite set of chord diameter at most one has a three-coloring of its unit-distance edges. For completeness, take such a nonempty set. Any two of its radius vectors have inner product at least $R^2-1/2>0$, so the entire set lies in an open hemisphere. If unit-distance edges exist, their angular length $\theta$ is less than $\pi/2$. Every endpoint is an extreme point of the spherical convex hull. In the spherical cap of angular radius $\theta$ centered on its opposite endpoint, it is on the boundary. Every nontrivial normalized positive combination of distinct points of that cap lies strictly inside, since their scalar products with the cap center are positive and normalization strictly increases the lower bound.

Central projection of the hemisphere onto a tangent plane takes great-circle arcs to segments and preserves this convex order. Two unit-distance edges on four distinct endpoints must cross. If they were opposite sides of their convex quadrilateral, the two diagonals would cross instead. Strict spherical triangle inequalities at the intersection would make the sum of the diagonal lengths exceed $2\theta$, an impossibility. In a convex drawing with this crossing property, every nonempty subgraph has a vertex of degree at most two. If $v$ has three neighbors $b_1,b,b_2$ in that order around the boundary starting at $v$, another edge from $b$ would have to meet both $vb_1$ and $vb_2$. Its other endpoint would have to lie on both of the disjoint outer arcs from $v$ to $b_1$ and from $b_2$ to $v$, which meet only at $v$. Thus $b$ has degree one. Deleting a vertex of degree at most two and coloring in reverse order gives three colors. Applying this proof in each of the three allocated groups proves the stated nine-color bound.

Consequently, an extension of this seed that keeps diameter one and forces a tenth color must contain a new point that misses at least one unit-distance contact in each of two different pentagons.

## A 124-point test beyond the two-distance case

Replace the pentagons in the four-plane construction by regular 31-gons, using the same notation $p_{ik},c_i,u_{ik}$, now with angle $2\pi k/31$. Set $\theta=\pi/62$, $a=1/(4\cos^2\theta)$, $h^2=1-2a$ and $T=(1+a)/3$. The longest chord is a 15-step chord, of length one. The 14-step chord has squared length $s=\cos^2(3\theta)/\cos^2\theta=(1-4\sin^2\theta)^2$. The three old diameter cycles again need disjoint palettes of three colors.

Here the small-gap hypothesis $s\le2T$ fails, and new points can have a unit contact even when their dominant endpoints are below diameter. To produce that contact exactly, put

$$
 K=\sqrt{(1-s)/(1-2T)},\quad t=1+\frac{TK}{1-K},\quad
 \lambda=\frac{T+t-1}{T+t(t-1)},\quad \mu=\frac{t(t-1)}{T+t(t-1)} .
$$

Indeed $\sin^2\theta<4/961$ by $\pi<4$. This gives $a<1/3,\ T<4/9$ and
$$
 1-s<32/961<1/25<(1-2T)/(1+\sqrt T)^2 .
$$
Hence $0<K<1/(1+\sqrt T)$, $1<t<1+\sqrt T$ and $\lambda>\mu>0$. With $u=\lambda+\mu-1$ these coefficients satisfy the edge-curve equation and $u/\lambda=K$.

Call the first two groups $A,B$, and add the 31 points
$$
 Y_j=\lambda p_{A,14j}+\mu p_{B,15j},\qquad j\in\mathbb Z/31 .
$$
Their old contacts are exactly the common neighbors of their endpoints. For two $Y$'s the cross-group deficits vanish, so the new squared distance is $1+(1-2T)u^2-\lambda^2(1-d_A)-\mu^2(1-d_B)$, where $d_A,d_B$ are the corresponding squared chords. At index difference $\pm1$, $d_A=s,\ d_B=1$, and the distance equals one by construction. If the $A$-step is at most 13, the $\lambda^2$ deficit alone forces a strict inequality. An $A$-step of 14 occurs only at $\pm1$. An $A$-step of 15 occurs only at index differences $\pm10$, where the $B$-step is five. That five-step chord has square $4a\sin^2(5\pi/31)<a<2T$, and $\mu>u$, so the $\mu^2$ deficit forces a strict inequality. This accounts for every new-new pair. The 31 new points are distinct since their projections onto $A$'s plane are distinct, and their nonzero projections onto two internal planes distinguish them from all old points.

The 31 new unit contacts form an odd cycle whose adjacent dominant endpoints are 14 steps apart. Nevertheless the color of the smaller-coefficient $B$ endpoint works throughout this particular cycle. For mixed old-new pairs of that color, the $B$ endpoint supplies a positive deficit. For two unit-adjacent new points their $B$ endpoints are 15 steps apart and have distinct colors. The 124-point set therefore has diameter one and chromatic number exactly nine. The verifier checks all 7,626 pair classifications and the coloring. An extension that defeats this assignment must also obstruct coloring by these secondary endpoints.

## All strongly regular diameter graphs for two-distance sets

Let $G$ be the diameter graph of a finite set in $\mathbb R^8$ with exactly two positive squared distances $u<v$. Suppose $G$ is strongly regular, with $n$ vertices, degree $k$, $\lambda$ common neighbors for adjacent vertices and $\mu$ for distinct nonadjacent vertices. We prove $\chi(G)\le9$ without assuming a classification of strongly regular graphs.

A disconnected strongly regular graph is a union of cliques. Indeed $\mu=0$, which excludes an induced path on three vertices. The complement of a strongly regular graph is strongly regular by counting nonneighbors. Thus a disconnected complement gives a complete multipartite graph. In both cases the chromatic number equals the clique number, which is at most nine since an equilateral simplex of $t$ points has affine dimension $t-1$. The cases $n\le9$ and $k\le8$ follow by assigning distinct colors or by greedy coloring. Hence assume $G$ and its complement are connected, $n\ge10,\ k\ge9$.

For adjacency matrix $A$, the squared distance matrix is $u(J-I)+(v-u)A$. It has constant row sum, so its centered Gram matrix has constant diagonal and the points lie on a sphere about their centroid. A spherical two-distance set spanning $d\le8$ dimensions has at most $d(d+3)/2\le44$ points. To see this, for each point take the product of the two affine functions of its scalar product with a variable point that vanish at the two off-diagonal scalar products. The resulting quadratics restrict to independent functions on the set, since their evaluation matrix is diagonal with nonzero diagonal. The space of quadratics of degree at most two on the sphere has dimension at most $\binom{d+2}{2}-1$ by the sphere equation.

Counting two-step walks gives

$$
 k(k-\lambda-1)=(n-k-1)\mu,\qquad
 A^2=(k-\mu)I+(\lambda-\mu)A+\mu J.
$$

Here $0<\mu<k$ and $0\le\lambda\le k-2$. Equality $\mu=k$ would make nonadjacent vertices have identical neighborhoods, giving a complete multipartite graph. On $\mathbf1^\perp$ the eigenvalues are $r,s=(\lambda-\mu\pm\sqrt{(\lambda-\mu)^2+4(k-\mu)})/2$, with $s<0<r$. Both occur, since a single restricted eigenvalue would make all off-diagonal entries of $A$ equal. The centered Gram eigenvalues there are $[u-(v-u)r]/2$ and $[u-(v-u)s]/2$. The latter is positive. Since $n-1>8$, the former must vanish and the multiplicity $m_s$ is at most eight. The trace of $A$ gives $m_s=[k+(n-1)r]/(r-s)$. For an irrational root the two conjugate multiplicities must be equal.

Enumerating these exact necessary conditions for $10\le n\le44$ leaves the following rows. Feasibility is unnecessary for the bound.

| $n$ | $k$ | $\lambda$ | $\mu$ | $r$ | $m_s$ |
|---:|---:|---:|---:|---:|---:|
| 16 | 9 | 4 | 6 | 1 | 6 |
| 21 | 10 | 3 | 6 | 1 | 6 |
| 25 | 16 | 9 | 12 | 1 | 8 |
| 27 | 10 | 1 | 5 | 1 | 6 |
| 28 | 9 | 0 | 4 | 1 | 6 |
| 28 | 15 | 6 | 10 | 1 | 7 |
| 36 | 21 | 10 | 15 | 1 | 8 |

Let $H=\overline G$. For the five rows with $m_s\le7$, the matrix $2I+A_H$ is positive semidefinite of rank $1+m_s\le8$. On the constant vector its eigenvalue is $2+n-1-k$. On the restricted eigenspaces its eigenvalues are $1-r=0$ and $1-s>0$. As a Gram matrix it gives norm-squared-two vectors with inner product one at the edges of $H$ and zero at the edges of $G$. The following argument embeds the whole configuration into the $E_8$ first shell, so the nine-color certificate already proved applies.

**Root embedding in rank at most eight.** Generate a lattice $L$ by these vectors. It is discrete because scalar products with any independent spanning list of generating vectors are integers and give injective linear coordinates. Its norm-squared-two vectors form a finite set $\Phi$. Choose a linear functional nonzero on every member of $\Phi$, and call the roots on its positive side positive. The positive roots that are not sums of two positive roots generate every positive root by recursive decomposition with decreasing positive functional values. Between two distinct such generators the inner product is zero or minus one. A positive inner product would be one, making their difference a root and decomposing the generator with larger functional value. The generators are linearly independent. In any dependence, move the terms with negative coefficients to the other side. If both sides are nonempty, their mutual inner product is nonpositive, whereas the squared norm of either side is positive by the functional. A one-sided relation also contradicts positivity.

The generator Gram matrix therefore has the form $2I-A_T$ and is positive definite. Its graph $T$ is connected. In fact each component lattice is even integral, so a norm-squared-two vector occupies a single component. The nonorthogonality graph $H$ of the original generators is connected and these vectors generate $L$.

The graph $T$ is a tree, since the indicator of any cycle would have nonpositive quadratic form. A vertex with four neighbors is excluded by giving it weight two and those neighbors weight one. Two trivalent vertices are excluded by giving weight two along the entire connecting path and weight one on the four adjacent off-path vertices. In each case the quadratic form is zero. Thus $T$ is a path or a tripod. A tripod with arm lengths $p,q,r$ is positive definite only if $1/(p+1)+1/(q+1)+1/(r+1)>1$. The tridiagonal path matrix on $\ell$ vertices has determinant $\ell+1$ by its elementary determinant recurrence, and endpoint inverse entry $\ell/(\ell+1)$. Its three Schur contributions at the center give the stated condition.

The verifier lists three explicit bases of conventional $E_8$ roots. It checks their Gram matrices, every connected induced subdiagram, and that these contain each path and every tripod allowed by the rank and reciprocal inequality. Sending the abstract generators to a matching list is an isometry. Their integer combinations lie in the additive lattice of integer or half-integer eight-tuples with even coordinate sum (all coordinates have the same fractional part). Its norm-squared-two vectors are exactly the conventional $E_8$ roots. This completes the embedding in dimension at most eight.

**The 25-vertex row.** The complement $H$ has parameters $(25,8,3,2)$. Its neighborhood at any vertex $x$ is a cubic graph on eight vertices. Two nonadjacent vertices in that local graph have at most one local common neighbor, since $x$ is already another common neighbor. From any local vertex there are six nonbacktracking two-step walks. At most four end at its four nonneighbors, so it belongs to a triangle. Two triangles through a vertex force a $K_4$, since otherwise two nonadjacent vertices would have two local common neighbors. A $K_4$ is an entire cubic component and leaves four vertices forming another $K_4$. Without a $K_4$ the eight vertices would partition into triangles. Consequently each neighborhood consists of two $K_4$'s. Each vertex belongs to exactly two five-cliques and there are $25\cdot2/5=10$ of these in total. Any nine cover all vertices, giving nine colors of $G$. Independently, the verifier checks all 19,355 labeled cubic graphs on eight vertices. Exactly 35 satisfy the local common-neighbor bound, all of the required form.

**The 36-vertex row.** Here $H$ has parameters $(36,14,7,4)$. Three pairwise nonadjacent vertices in a neighborhood would have seven local neighbors each. Their pairwise intersections have size at most three, since they also share the central vertex. Their union would have size at least $21-9=12$ inside the eleven remaining vertices. Thus the complement of a neighborhood is triangle-free, six-regular and has 14 vertices.

This local complement is bipartite. Otherwise take a shortest odd cycle of length $g\ge5$. It has no chord. An outside vertex has at most two neighbors on it. If it had at least three, the gaps between consecutive neighbors around the cycle are at least two, and one gap is odd. That odd gap has length at most $g-4$, yielding a shorter odd cycle through the outside vertex. Counting incidences with the cycle now gives $6g\le2g+2(14-g)=28$, impossible. A six-regular bipartite graph on 14 vertices has parts of size seven, with one missing opposite neighbor per vertex. The neighborhood in $H$ therefore consists of two seven-cliques connected by a matching. Each vertex lies in exactly two eight-cliques, giving $36\cdot2/8=9$ cliques that cover $H$. They are nine independent sets in $G$. This finishes all parameter rows.

The strongly regular calculation gives a separate structural proof for this subclass. The pentagon join illustrates why regular degree alone does not give the strongly regular reduction. Within-pentagon diameter edges have ten common neighbors and cross-pentagon diameter edges have nine.

## A 28-point construction with an exact nine-part bottleneck

For a finite set $X$ let $b_9(X)$ be the minimum, over partitions into at most nine parts, of the largest part diameter. A counterexample needs $b_9(X)=\operatorname{diam}X$. The following integer configuration in $\mathbb R^8$ has
$$
\operatorname{diam}(X)^2=1{,}000{,}001{,}796{,}601,\qquad
b_9(X)^2=857{,}606{,}308{,}611.
$$
Thus every nine-part partition has a part of diameter at least $0.9260695264\,\operatorname{diam} X$. A partition attaining the displayed squared value is given below. The tuple named `PARTITION_POINTS` in the verifier is the full coordinate definition, in row order starting at zero.

The construction started from a ten-chromatic graph. On the seven indices modulo seven, take the 28 labeled edges $\{t-h,t+h\}$, with $t\in\mathbb Z/7$ and four labeled choices $h=1,1,2,3$. Join two labeled edges when they share an endpoint. Each independent set is a matching on seven vertices and therefore has size at most three. Nine independent sets cover at most 27 vertices. The seven midpoint colors cover one copy of each of the three distinct edge types. Color the extra seven edges as an odd cycle with three new colors. This gives an exact ten-coloring. A coordinate search first tried to realize all those adjacencies at the diameter, then allowed the pairs enforcing the ten-color lower bound to change. The certificate below uses the resulting integer coordinates alone.

Write $B=857{,}606{,}308{,}611$. In the threshold graph $G$, a pair is an edge when its integer squared distance is at least $B$. An independent class has every internal squared distance strictly less than $B$. To list all such classes, begin with the empty set and insert points in order. Keep every existing class, and also insert its union with the new point exactly when every existing member is short from that point. Induction on the number of points processed proves completeness. Discard a class if another point can still be added. Exactly 50 maximal classes remain, 43 triples and seven quadruples.

The following exhaustive argument decides whether nine of those classes cover the vertices. A cover is equivalent to a partition, since overlaps can be assigned to any one of their covering classes. For the still uncovered set $S$ and $k$ remaining classes, let $m$ be the largest size of $C\cap S$ among the 50 classes $C$. Every class used in a cover of $S$ with $k$ classes must cover at least $|S|-(k-1)m$ of its vertices. Pick an uncovered vertex $v$, and try every distinct $P=C\cap S$ containing $v$ that meets this bound. A cover exists exactly when at least one of the residual sets $S\setminus P$ can be covered with $k-1$ classes. The test accepts if $|S|\le k$ and rejects a nonempty set when $k=0$. The code chooses the vertex giving the fewest branches and caches identical subproblems. It rejects a nine-class cover after 1,627 distinct states. The independent verifier generates the maximal classes as cliques of the complementary graph and repeats the exact cover test without the cardinality pruning rule. An integer-programming cross-check gives the same minimum.

The row-index partition attaining $B$ is
$$
\begin{gathered}
\{8,12,19,26\},\quad\{0,14,22\},\quad\{1,15,23\},\quad\{7,11,16\},\quad\{5,21\},\\
\{3,4,18,25\},\quad\{2,9,10\},\quad\{6,13,27\},\quad\{17,20,24\}.
\end{gathered}
$$
The verifier checks all 378 squared distances, the affine rank of eight, and every within-class upper bound. The pair $3,18$ uniquely attains $B$ among all pairs. Splitting off vertex 18 gives a proper ten-coloring of $G$, so $\chi(G)=10$. The only pair attaining the actual diameter is $1,6$, so the diameter graph itself has chromatic number two. This configuration certifies a quantitative lower bound on the nine-part diameter and leaves the equality $b_9(X)=\operatorname{diam}X$ open.

**Fractional chromatic number.** Consider the threshold graph $G$ just certified and allow all 28 labeled points to move. Its fractional chromatic number is exactly $121/14<9$. In particular it has clique number at most eight, despite requiring ten colors. The verifier supplies nonnegative integer weights on the 50 maximal independent classes, of total 121, covering each vertex with weight at least 14. It also supplies nonnegative integer vertex weights of total 121, with weight at most 14 on every maximal independent class. Dividing both certificates by 14 gives matching upper and lower fractional bounds. For the lower bound, sum the weighted coverage requirements over vertices, then reverse the order of summation. Thus an obstruction based only on this fractional bound cannot explain the integral tenth color.

## Five cyclic cliques cannot realize the prescribed diameter edges

A second construction started from five nonempty cliques $C_0,\ldots,C_4$, with every pair between consecutive cliques also joined. Use indices modulo five. Assume that the five cliques have nineteen vertices in total. Ten colors are then necessary because an independent set has size at most two. Any larger total contains a nineteen-vertex selection meeting every clique. For example, the sizes $(3,4,4,4,4)$ give no individual clique larger than eight when only the specified edges are used. We tested whether a different distance could be chosen freely for every unspecified pair. The prescribed edges cannot all be diameter pairs in $\mathbb R^8$, even with that freedom.

Normalize the diameter to one. Use the auxiliary bilinear form with nine positive squares and one negative square. To an eight-dimensional point assign
$$
\xi(x)=(\sqrt2\,x,\ 1-\|x\|^2,\ \|x\|^2).
$$
Its square for this form is one, and $\langle\xi(x),\xi(y)\rangle=1-\|x-y\|^2\ge0$. Diameter pairs are orthogonal. This form records the original eight-dimensional distances. Let $E_i$ be the span of the lifted clique $C_i$. Its lifts are an orthonormal basis of a positive subspace of dimension $m_i=|C_i|$. Adjacent subspaces are orthogonal. In particular $m_i+m_{i+1}\le9$.

Since $E_i,E_{i+2}\subset E_{i+1}^{\perp}$, their intersection contains a subspace $L_i$ of dimension
$$
a_i=m_i+m_{i+1}+m_{i+2}-10=9-m_{i+3}-m_{i+4}\ge0.
$$
Each $L_i$ is orthogonal to every $E_j$ except for $j=i,i+2$, because every other clique is adjacent to at least one of those two. The five $L_i$ are therefore mutually orthogonal positive subspaces. Their dimensions add to seven. Each $E_i$ contains $L_{i-2}\oplus L_i$, of codimension one in $E_i$. Complete it with a unit vector $v_i$. All five $v_i$ lie in the common orthogonal complement of the $L_j$, a space of signature $(2,1)$, and consecutive $v_i$'s are orthogonal.

Put $\gamma_i=\langle v_i,v_{i+2}\rangle$. Both vectors are spacelike unit vectors in $v_{i+1}^{\perp}$, a plane of signature $(1,1)$. Their Gram determinant gives $|\gamma_i|\ge1$, with equality only for proportional vectors. Equality would make $v_{i+3},v_{i+4}$ two mutually orthogonal spacelike vectors in $v_i^\perp$, which has only one positive direction. Thus $|\gamma_i|>1$ for all five indices.

Write $u_i$ for the coefficient vector of $v_i$ in the lifted vertex basis of $E_i$. The cross Gram matrix $M_i$ for $E_i,E_{i+2}$ has nonnegative entries. As a map between these two bases its singular values consist of $|\gamma_i|$, units from their shared $L_i$, and zeros from the remaining directions. Its unique top left singular line is spanned by $u_i$. A nonnegative matrix with simple largest singular value has a nonnegative top left singular vector: taking coordinatewise absolute values of a maximizer for the nonnegative quadratic form $M_i M_i^\top$ preserves maximality. Orient every $v_i$ so that $u_i$ is nonnegative. Now $M_i u_{i+2}=\gamma_i u_i$ gives $\gamma_i>0$.

The Gram matrix of the five residual vectors is $I+A$, with $A$ the adjacency matrix of a five-cycle with positive weights $\gamma_i$ on the nonconsecutive index pairs. The determinant of $A$ equals $2\prod_i\gamma_i>0$ because the only nonzero permutation terms are the two directed five-cycles. A principal four-vertex path submatrix has two positive and two negative eigenvalues, since it is invertible, bipartite, and has eigenvalues in opposite pairs. Interlacing and the positive determinant give three positive eigenvalues of $A$, hence at least three of $I+A$. A Gram matrix in signature $(2,1)$ has at most two positive eigenvalues. This contradiction excludes the five-clique construction at diameter one. Python checks the dimension identities for every allowed ordered size pattern and both weighted determinant expansions.

## Necessary identifications and an edge-critical graph on 28 labels

The 28-point threshold graph has 272 edges. Requiring every one of them to be a diameter pair forces an algebraic contradiction in eight dimensions. This remains true if previously different, nonadjacent vertex labels are allowed to coincide. A smaller graph on the same labels still supplies the ten-color obstruction.

Use the auxiliary vectors $\xi(x)=(\sqrt2 x,1-\|x\|^2,\|x\|^2)$ with bilinear form of signature $(9,1)$, as above. Let $q=(0,\ldots,0,1,-1)$. Then $\langle q,q\rangle=0$ and $\langle q,\xi(x)\rangle=1$. For a clique of required diameter pairs let $e_a=\xi(x_a)$ be its orthonormal lifts. Every other lifted vertex has the unique decomposition
$$
\xi(x_v)=\sum_a u_{va}e_a+r_v,\qquad
u_{va}=1-\|x_v-x_a\|^2\in[0,1],\qquad r_v\perp e_a.
$$
Only anchors in the list $S_v$ of prescribed nonneighbors can have a positive coefficient. If $r_v=0$, pairing the decomposition with $q$ and with itself gives $\sum_a u_{va}=\sum_a u_{va}^2=1$. Exactly one coefficient is one. The vertex therefore coincides with that listed anchor.

With nine anchors, nonzero residuals lie on one negative line. Indeed, if $w$ is the projection of $q$ onto that line, then $\langle w,w\rangle=-9$. Write $r_v=t_v w/3$. For a nonzero residual, $\sum_a u_{va}^2=1+t_v^2>1$, so nonnegativity gives $\sum_a u_{va}>1$, and $1=\sum_a u_{va}-3t_v$ gives $t_v>0$. A list of size at most one cannot have such a residual. For two vertices with disjoint lists and nonzero residuals, their scalar product would be $-t_vt_z<0$, contradicting the diameter bound.

With eight anchors the residual plane has signature $(1,1)$. If $S_v$ has just one member and $v$ has not coincided with that anchor, its possible coefficient is strictly below one and $\langle r_v,r_v\rangle>0$. On the outside vertices, join $v,z$ when they are required to be far and their lists are disjoint. Such an edge forces $r_v\perp r_z$. Along any walk of nonzero residuals starting from a vector of positive square, the squares alternate in sign because the orthogonal complement of a positive line in this plane is a negative line and conversely. An odd-length walk between singleton-list vertices must therefore contain a zero residual, including the case in which the endpoints are the same vertex.

Each rule gives a finite set of possible identifications. Try each indicated vertex with each of its listed anchors, transfer all its required edges to that anchor, and remove the identified label. Every realization must survive at least one branch. A ten-clique is impossible because its ten mutually orthogonal lifts would all have positive square. The Python proof finds applicable cliques and odd walks afresh in each graph and checks that every branch ends in this contradiction. It reaches 719 distinct labeled graph states, with no unresolved leaf. For this particular threshold graph, moving the coordinates alone cannot turn all 272 long edges into diameter edges.

**A smaller graph retaining all ten colors.** The 28 masks in `SPARSE_TARGET_ROWS` define a graph $H$, with bit $j$ of row $i$ indicating the required edge $ij$. Its 234 edges belong to the 272-edge graph. Its largest cliques have size seven, with four such cliques. Its maximal independent sets consist of six pairs, 102 triples and eight quadruples. The exhaustive nine-class cover test rejects after 15,012 distinct states. A ten-coloring is inherited from the threshold graph. For every one of the 234 edges, the verifier also checks a supplied nine-coloring after that edge alone is deleted. Thus every prescribed edge is essential to this ten-color certificate.

The deletion witnesses give exact diameter realizations with coincident labels. In explicit eight coordinates let $s_a$ for $0\le a\le8$ have coordinate $k$, for $1\le k\le8$, equal to
$$
(s_a)_k=\frac{\mathbf1_{a<k}-k\mathbf1_{a=k}}{\sqrt{2k(k+1)}}.
$$
These are the nine vertices of a regular unit simplex. Indeed the eight columns, multiplied by $\sqrt 2$, are mutually orthonormal and have coordinate sum zero, so the row Gram matrix is $(I-J/9)/2$. Python also checks the 36 distances by rational arithmetic. For a deleted edge $e$ assign label $i$ to $s_{c(i)}$ using the supplied nine-coloring of $H-e$. All 233 remaining edges have distance one and both ends of $e$ coincide. This holds for each choice of the omitted edge.

A further construction attempts all 234 requirements simultaneously and keeps all 28 points distinct. The 28 rows of eight integers in `REFINED_POINTS` are its exact coordinates. The shortest prescribed squared distance $B'$ and the largest squared distance anywhere in the configuration $M'$ are
$$
B'=8{,}576{,}825{,}376{,}162{,}369,\qquad M'=10{,}000{,}000{,}189{,}461{,}839.
$$
In every nine-part partition at least one edge of $H$ is monochromatic. Consequently $b_9^2\ge B'$. Equality holds by the following partition in zero-based row order,
$$
\begin{gathered}
\{5,12,19,26\},\quad \{0,14,21\},\quad \{7,11,16\},\quad \{4,18,25\},\quad \{2,10,23\},\\
\{1,15,22\},\quad \{3,17,24\},\quad \{8,9,13\},\quad \{6,20,27\}.
\end{gathered}
$$
Thus $b_9/D=\sqrt{B'/M'}=0.9261115059\ldots$. The verifier checks the affine rank, every squared distance and the partition using integers. Only rows 0 and 11 attain the full diameter, so this particular diameter graph has chromatic number two.

A complete solution would follow from a symmetric matrix $F$ with diagonal one, entries in $[0,1]$, and $F_{ij}=0$ on the 234 edges of $H$, for which $PFP$ is positive semidefinite of rank at most eight, $P=I-J/28$. The squared-distance matrix would be $J-F$ and its centered Gram matrix would be $PFP/2$. The graph already supplies the ten-part lower bound even if several nonadjacent labels coincide, because any nine-coloring pulls back to the labels. An eight-dimensional realization meeting these constraints remains open here. Direct optimization in eight coordinates also tested a perturbation of each of the 234 single-edge-deletion simplex assignments. Those exploratory trials and a separate search projecting squared-distance matrices onto rank-eight Euclidean constraints produced no exact realization. The strict gap for the displayed coordinates gives no upper bound on what other positions can achieve.

## Reproduction and verification

The accompanying primary verifier uses the Python standard library. Its optional export records the proposed points by their distances to the ordered basis, the proposed colors and the complete lower triangle of each distance-four adjacency matrix. The independent verifier treats these as untrusted data. It uses all nonisomorphic graphs from orders two through nine, tests exact positivity, and compares graph classes using Bliss. For each eligible basis it solves a bordered distance-matrix system on every two/four distance word, performs each proposed basis exchange literally, and reconstructs a rational Gram matrix. Every candidate set and every distance-four edge set agrees. The audit report identifies the numerical stress tests and optimization cross-checks.

The accompanying Lean file proves the spectral polynomial identities and endpoint arithmetic, the restriction of a pool coloring to compatible subsets, and the normalized real cap inequalities and degree bounds for the phases. It kernel-checks the four exceptional pool colorings and the 144-vertex pool in explicit weighted Euclidean coordinates. The full classification of configurations, Gallai's graph argument, the geometric reductions, and the full finite census have their proofs in this article and the Python certificates. The audit report gives the precise formal coverage and source versions. The accompanying README gives the reproduction commands.

**Acknowledgment and license.** I developed this work together with Astra 6.2, an AI language model. This article is licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). Credit: NerimoZ. The verification code is available under the MIT License at <https://github.com/NerimoZ/borsuk-r8-certificates>.

## References

[1] A. Bondarenko, *On Borsuk’s conjecture for two-distance sets*, Discrete & Computational Geometry 51 (2014), 509–515. <https://doi.org/10.1007/s00454-014-9579-4>

[2] T. Gallai, *Kritische Graphen II*, Publ. Math. Inst. Hungar. Acad. Sci. 8 (1963), 373–395. <https://real.mtak.hu/201455/>

[3] W. T. Tutte, *The factorization of linear graphs*, Journal of the London Mathematical Society s1-22 (1947), 107–111. <https://doi.org/10.1112/jlms/s1-22.2.107>

[4] B. D. McKay and A. Piperno, *nauty and Traces*. The independent enumeration uses the graph generator distributed with nauty 2.8.9. <https://pallini.di.uniroma1.it/>

[5] The igraph development team, *Isomorphism*, C library reference manual, section on Bliss canonical permutations. <https://igraph.org/c/html/main/igraph-Isomorphism.html>

[6] D. G. Larman, C. A. Rogers and J. J. Seidel, *On two-distance sets in Euclidean space*, Bulletin of the London Mathematical Society 9 (1977), 261–267. <https://doi.org/10.1112/blms/9.3.261>

[7] A. Blokhuis, *A new upper bound for the cardinality of 2-distance sets in Euclidean space*, Annals of Discrete Mathematics 20 (1984), 65–66. <https://doi.org/10.1016/S0304-0208(08)72809-3>

[8] P. Lisoněk, *New maximal two-distance sets*, Journal of Combinatorial Theory, Series A 77 (1997), 318–338. <https://doi.org/10.1006/jcta.1997.2749>

[9] O. R. Musin, *Borsuk’s conjecture for two-distance sets and its equivalent formulation for graphs*, [arXiv:2511.03668v2](https://arxiv.org/abs/2511.03668v2) (2025).

[10] OpenAI, [*A nine-dimensional counterexample to Borsuk’s covering assertion*](https://github.com/openai/math/blob/main/preprints/A-nine-dimensional-counterexample-to-Borsuks-covering-assertion-September-23-2026/paper.pdf), preprint (September 23, 2026). <https://github.com/openai/math>

[11] G. M. Ziegler, *Coloring Hamming graphs, optimal binary codes, and the 0/1-Borsuk problem in low dimensions*, Computational Discrete Mathematics, Lecture Notes in Computer Science 2122 (2001), 159–171. <https://doi.org/10.1007/3-540-45506-X_12>

[12] I. Batmanov and V. Voronov, *The Borsuk problem for subsets of the vertices of the Boolean cube in dimensions 10 and 11*, [arXiv:2504.01233v2](https://arxiv.org/abs/2504.01233v2) (2025, revised November 2026).
