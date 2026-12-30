# A qubit lower bound for weight-four Pauli encodings on the cubic lattice

**Farzad Jafarihonar** · Åbo Akademi University

December 2026

## Abstract

Consider a periodic encoding with $M$ fermionic modes and $Q$ qubits per cell, one-qubit vertex parities and nearest-neighbor bond operators of Pauli weight at most four. If $T$ bonds per cell act on a parity qubit outside their endpoints, then $Q\ge 2M-T/2$. When $T=0$, the bound of two qubits per mode is sharp for the stated weight and commutation conditions. In this case the six bonds at any site must split between the two possible endpoint letters in groups of sizes $3+3$ or $2+4$. The proof reduces the commutation relations to a problem about weight-two Pauli words on the edges of a bipartite graph. A finite enumeration of neighborhoods of one and two qubits gives three integer certificates, independent of the period and the sizes of the connected components.

## 1. Setting and result

Put one mode at each vertex of the simple cubic lattice. Consider a finite-range Pauli assignment, periodic under a finite-index translation lattice, with vertex operators $V_i$ and one bond operator $E_e$ for each unoriented nearest-neighbor edge $e$. We ignore scalar phases. Write $[P,R]$ for the bit equal to one if $P$ and $R$ anticommute and zero otherwise. The relations used here are

$$
[V_i,V_j]=0,\qquad
[V_i,E_e]=\mathbf{1}_{i\in e},\qquad
[E_e,E_f]=\mathbf{1}_{e\cap f\ne\varnothing}\quad(e\ne f).
$$

Assume each $V_i$ has weight one. Their qubits are distinct. Indeed, commuting nonidentity Pauli letters on the same qubit coincide up to phase, whereas a bond incident to just one of two sites distinguishes their parities. Choose local bases so that $V_i=Z_i$. Call these qubits *data* and all others *auxiliary*. A bond acts by $X$ or $Y$ at each endpoint. Its only possible nonidentity letter on any other data qubit is $Z$, which we call a *spectator*.

With one-qubit parities, multiplying a bond by either or both endpoint parities only exchanges endpoint letters up to phase. The product of two neighboring parities has weight two. Thus the bound on bond weight also controls the physical terms in Problem 4. The proof needs only the local commutations above, so any additional constraints on the encoded space can only restrict the class further.

**Theorem 1.** Suppose $\operatorname{wt}(E_e)\le 4$ for every bond. Let $T$ be the number of bonds per cell with at least one spectator. Each such bond counts once. Then

$$
Q\ge 2M-\frac{T}{2}.
$$

If $T=0$, the six endpoint letters at every site consist of three of each kind or two of one kind and four of the other.

For example, $Q/M=3/2$ would require spectators on at least $M$ of the $3M$ bonds per cell. The theorem gives a necessary condition, with no restriction on cancellations of commutation signs among the bonds counted by $T$. For $T=0$ the [ratio-two example](example.md) attains the bound.

### Relation to earlier work

The [Problem 4 record](https://openrsi.foundation/openrsi-physics/tasks/fermion-encoding-lattice-v2/) lists the ratio-two construction D33. Titov's [contribution #267](https://github.com/OpenRSI-Foundation/physics-commons/issues/267) establishes a physical weight floor of four and the general bound $Q\ge M+2$. His [supplement on arbitrary splits](https://github.com/DTitovAI/physics-commons-research/blob/aab0efaa1aaab53af708a547e7ea3b7bfba9d057/problem-4/ratio-bounds/auxiliary.md) uses incidence rank and degree charges without a weight-two restriction on the auxiliary words. His [contribution #5169](https://github.com/OpenRSI-Foundation/physics-commons/issues/5169) and [accompanying proof](https://github.com/DTitovAI/physics-commons-research/blob/43af16ce6d00fd3335f16cbb5a78d645d1132c7b/problem-4-balanced-split-density/proof.md) give the two-qubit bound for balanced splits and refinements involving squares. The argument here uses the weight restriction to treat arbitrary splits, including finite components. It does not derive the square-dependent refinements.

## 2. From bonds to a graph

Take the quotient by $L$ times the period lattice for a sufficiently large even integer $L$. Evenness preserves the bipartition. Finite range lets us choose $L$ so that every neighborhood needed to check the commutations and the common neighbors of sites embeds in the quotient. The torus has $N=ML^3$ sites and $A=(Q-M)L^3$ auxiliary qubits.

Omit the $R=TL^3$ spectator-bearing bonds. Split each site into two vertices labeled $X$ and $Y$, retaining both even if one has degree zero. Attach each remaining bond to the vertex specified by its letter at each end. The resulting graph $H$ is simple and bipartite, with maximum degree at most six. Distinct vertices have at most two common neighbors. This holds on the cubic lattice, and each original edge occurs only once, so splitting cannot duplicate a common neighbor. The two copies of one site have none in common.

Label each retained edge $e$ by the auxiliary restriction $P_e$ of $E_e$. Its weight is at most two. Two bonds meeting at a site require an anticommutation sign. Different endpoint letters already supply that sign, while equal letters require it from the auxiliaries. Vertex-disjoint original bonds have disjoint data support. Thus for distinct edges $e,f$, the words $P_e,P_f$ anticommute exactly when $e,f$ meet in $H$.

## 3. Three graph inequalities

**Lemma 2.** Let $H$ be any finite simple bipartite graph of maximum degree at most six in which each pair of distinct vertices has at most two common neighbors. Suppose its edges carry Pauli words of weight at most two on $A$ qubits, with anticommutation exactly at incidence. Write $d_v$ for the degree of $v$. Each row of the table gives an inequality

$$
\sum_{v\in V(H)}d_v c_{d_v}\le BA,
$$

where a degree-zero vertex contributes zero.

| Certificate | $c_1$ | $c_2$ | $c_3$ | $c_4$ | $c_5$ | $c_6$ | $B$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| [Full graph](certificate.json) | −9 | −3 | 1 | 3 | 3 | 1 | 6 |
| [Structure](structure.json) | −30 | −12 | 0 | 6 | 6 | 0 | 0 |
| [Omitted edges](partial.json) | 0 | 30 | 40 | 45 | 48 | 40 | 240 |

### Deducing Theorem 1

When $T=0$, the two degrees at a site sum to six. For the first row the vertex contributions in degree order from zero through six are

$$
(0,-9,-6,3,12,15,6).
$$

Every complementary pair sums to six. Hence $6N\le 6A$, giving $Q\ge 2M$ whatever the split.

For the second row divide the contributions by six to obtain

$$
\bigl(F(0),\ldots,F(6)\bigr)=(0,-5,-4,0,4,5,0).
$$

Writing $n_d$ for the number of degree-$d$ vertices, this gives the structural inequality

$$
5n_5+4n_4\le 5n_1+4n_2.
$$

Every complementary pair has total $F$ equal to zero. If any degree were one or six, delete an edge incident to that vertex. The graph and its remaining labels still satisfy Lemma 2. At the chosen end the contribution increases by five. At the other it can decrease by at most four, since the changes $F(k-1)-F(k)$ are $5,-1,-4,-4,-1,5$. This contradicts the zero upper bound. Thus $1+5$ and $0+6$ are impossible in either order.

For arbitrary $T$, divide the third row's contributions and bound by forty. The resulting vertex weights are

$$
\bigl(G(0),\ldots,G(6)\bigr)=(0,0,3/2,3,9/2,6,6).
$$

If a site loses $m$ bonds, its remaining degrees $a,b$ sum to $6-m$. For $m=0$ the pair contributes six. Otherwise both degrees are at most five, where $G(k)\ge 3(k-1)/2$. Thus in all cases $G(a)+G(b)\ge 6-3m/2$. Each omitted bond counts at two sites, so

$$
6A\ge 6N-3R.
$$

Adding the $N$ data qubits to the resulting lower bound on $A$ and dividing by $L^3$ proves Theorem 1.

## 4. Proof of Lemma 2

Regard $c_d$ as the charge for each incidence at a degree-$d$ vertex. We recover both charges of each edge by examining the qubits in its word. The central observation is that every anticommuting neighbor of the word must touch at least one of those qubits.

### Reductions and reconstruction

Erase each isolated edge. Both endpoints have degree one, so this weakly increases the charge in every row of the table. Remove qubit columns with at most one distinct nonidentity letter. They contribute no sign. Call the remaining qubits active. Each remaining edge has an anticommuting neighbor and hence a word of weight one or two. No word occurs more than twice. Equal words label pairwise disjoint edges, yet a neighbor of any one must meet them all, and an edge has only two ends.

For any subset of word occurrences, form the anticommutation graph $J$. It must be the line graph of the subgraph on those edges. For adjacent vertices of $J$, take the pair together with all their common neighbors. This set consists precisely of the edges at their common endpoint in the subgraph. An edge meeting both elsewhere would create a triangle.

Consequently each such set must be a clique of size at most six. Deduplicate these sets, called stars. An occurrence belongs to at most two stars. Give it a fresh degree-one endpoint for each missing star. Check the reconstructed graph for simplicity, bipartiteness and the common-neighbor bound. For any actual subset this recovers all endpoints up to renaming, apart from isolated vertices. In particular, whenever all neighbors of a word are present, both reconstructed endpoint degrees of its edge are the full degrees in $H$.

### One qubit

At an active qubit $q$ collect all words using it. Encode each as a row $(a,b,c)$ giving the letter at $q$, the partner qubit and its letter. A singleton has $b=c=0$. The commutation bit of two rows is

$$
\mathbf{1}_{a\ne a'}+\mathbf{1}_{b=b'\ne 0}\mathbf{1}_{c\ne c'}\pmod 2.
$$

Start with both kinds of one-row list. The first two rows must have different first letters, an ordering possible at every active qubit. Extend by trying every first letter and either no partner, an existing partner or a fresh partner. At a partner try all previously used letters and the next unused letter if available. Allow each row at most twice. Apply reconstruction to every prefix. These tests are necessary even when some neighbors are still absent.

Keep one representative under row and partner permutations and independent letter permutations at each qubit. For each of the six center permutations sort the singleton letters. At each partner group rows by partner letter and sort the center letters in each group. Sort the groups and then the partners, retaining separators. Take the least resulting key. Equal keys exhibit a renaming, so every continuation of either list transfers to the retained representative.

The nonempty layers, starting at one row, have sizes

$$
2,\ 5,\ 29,\ 83,\ 127,\ 125,\ 69,\ 30,\ 8,\ 2,\ 1.
$$

The next layer is empty. No length cutoff is imposed. For a completed neighborhood require at least two rows and reject any singleton without a neighbor, since its entire neighborhood is visible. This leaves 479 types. Call all rows shared with one specified partner a *slot*. The types have 917 slots altogether.

### Two qubits

Try each unordered pair of slots, including two copies of one slot. To represent the same group of words on $q,r$, their multisets of letter pairs must agree after reversing the order at one end and renaming letters. Try all $6^2$ independent permutations and every distinct matching they induce. Identical repeated words have identical adjacencies, so ties may be matched in a fixed order.

Identify the shared rows and retain both neighborhood graphs. The only undetermined adjacencies join rows exclusive to opposite sides. Such rows can anticommute only through a common third qubit. Enumerate all partial one-to-one matchings of the remaining partners and all relative letter permutations at each coincidence. A coincidence producing no cross adjacencies can be dropped, since subsequent tests use only the graph and the shared row indices.

Every neighbor of a shared row is now present. Reject isolated shared rows and apply reconstruction to the union. Record the two slots $s,t$ and the vector $m$ whose entry $m_d$ counts incidences of shared rows at endpoints of full degree $d$. Call this triple a *link*. For singleton rows obtain the analogous vector $m_U$ within their one-qubit type $U$.

Of 613,266 unions tested, 16,735 pass reconstruction, giving 9,325 distinct links. Repeatedly delete types with a slot in no link and links using a deleted type. This leaves 389 types and 8,665 links. No realized type can disappear at any step, since each actual slot has its actual partner as a witness.

### Summation

For each certificate put $C(m)=\sum_{d=1}^6 m_dc_d$. The corresponding file assigns an integer $p_s$ to each slot in enumeration order. The [verifier](verify-bound.js) checks

$$
C(m_U)+\sum_{s\in U}p_s\le B
\qquad\text{and}\qquad
C(m)\le p_s+p_t
$$

for every surviving type $U$ and link $(s,t,m)$, respectively. All arithmetic in these tests is exact.

Choose any identification of each actual neighborhood with its representative. Every partner pair gives a surviving link for the chosen slots, even if a symmetry exchanges two slots, since every slot pair and relative naming was tested. Sum the first inequalities over active qubits. Each slot occurrence belongs to exactly one physical pair. The second inequalities therefore cover the charges of all two-qubit words, and the singleton terms already count all one-qubit words. There are at most $A$ active qubits and the erased edges contribute nonpositively. This proves Lemma 2.

## 5. A sufficient condition for larger parity supports

Suppose the commutation relations of Section 1 hold and the parities may have arbitrary weight. For each site $i$ suppose we can periodically select a distinct qubit $p_i$ in the support of $V_i$ on which every other parity acts trivially. Assume $E_{ij}$ touches no selected qubit outside $p_i,p_j$. We now require weight at most four for **all four variants**

$$
E_{ij},\quad E_{ij}V_i,\quad E_{ij}V_j,\quad E_{ij}V_iV_j
$$

of every bond. Under these assumptions $Q\ge 2M$.

Choose bases so that $V_i$ acts by $Z$ at $p_i$. For each bond $e=ij$ choose $u_{ie},u_{je}\in\{0,1\}$ so that $W_e=E_eV_i^{u_{ie}}V_j^{u_{je}}$ has letter $X$ or $Z$ at both selected endpoints. Multiplication by $Z$ exchanges $I,Z$ and exchanges $X,Y$ up to phase. The choices at the two ends are independent. This leaves weight at most two on the unselected qubits.

Let $b_{ie}$ indicate whether $W_e$ has letter $X$ at $p_i$. For bonds $e,f$ meeting at $i$, their full commutation bit is $1+u_{ie}+u_{if}$ and their selected qubits contribute $b_{ie}+b_{if}$, all modulo two. Hence their remaining words anticommute precisely when $u_{ie}+b_{ie}=u_{if}+b_{if}$ modulo two. Disjoint bonds still commute on the remainder. Splitting by these adjusted bits gives the graph of Section 2 with no omissions. Lemma 2 gives the bound, allowing a larger common period for the selection. This argument assumes the selection exists.

## 6. Reproduction

Run the following from the repository root with Node.js and Python 3.10 or later.

~~~sh
node verify-bound.js
node audit-joins.js
python -I -B verify.py
~~~

The [second JavaScript calculation](audit-joins.js) uses the first program's ordering and checks the links by a separate enumeration. The [Python implementation](verify.py) independently enumerates the types, checks the supplied representative index, reconstructs the links and verifies the same integer arrays. Neither verification requires an optimizer. The numbers of inequalities attaining equality after pruning are

| Certificate | Types | Links |
|---|---:|---:|
| Full graph | 268 | 1,289 |
| Structure | 249 | 2,945 |
| Omitted edges | 184 | 4,837 |
