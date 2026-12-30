# A periodic example with four X and two Y endpoints

The [weight and commutation hypotheses](proof.md) admit a
strictly unbalanced split at every site, with $Q/M=2$. Place a data qubit
and an auxiliary qubit at each site of $\mathbb Z^3$. Use $V_v=Z_v$ on
the data qubit. Call an endpoint high if its data letter is $X$ and low
if it is $Y$.

Write $t(v)=\sum_j v_j\bmod 3$ and take axis indices modulo three. For
$t=t(v)$ put

$$
s(v)=v+e_t,\qquad p(v)=v-e_{t-1},\qquad w_v=v+e_t-e_{t-1}.
$$

The functions $s,p$ are inverses. The sites form directed chains
under $s$. The map $v\mapsto w_v$ translates each color class bijectively
onto itself. The four sites $p(v),v,s(v),w_v$ form a unit square.

For each link $u\to v=s(u)$ assign three bonds by the following table.
The data letters follow the listed order of the endpoints. The auxiliary
letters always refer to $u,v$, respectively. Set $E_{ba}=-E_{ab}$.

| Bond | Data | Auxiliary | Sign |
|---|---|---|---|
| $u\to v$ | $XX$ | $XY$ | $+$ |
| $u\to w_v$ | $XY$ | $XX$ | $-$ |
| $w_u\to v$ | $YX$ | $YY$ | $+$ |

For $t=t(u)$ the three displacements are $e_t,e_{t+1},e_{t-1}$.
All three tails have color $t$. Bijectivity of $u\mapsto w_u$ therefore
gives each positive cubic bond exactly once. The links into and out of
$v$ each use the high endpoint at $v$ twice and the low endpoint at $w_v$
once. Thus every site has split $4+2$, and the two low incidences at
$w_v$ belong to the unique designated square indexed by $v$.

## Commutations and weights

Within one link, the first auxiliary word anticommutes with the other
two, which commute with one another. These are precisely the signs of
incidence at a common high or low endpoint. For consecutive links at
$v$, the incoming auxiliary letter at $v$ is $Y$ for high at $v$ and
$X$ for low at $w_v$. The outgoing assignments are reversed. The letters
therefore anticommute exactly when both bonds use the same split endpoint.
Nonconsecutive links share neither an auxiliary nor a split endpoint.

Two incident bonds with different endpoint letters acquire their minus
sign from the data qubit instead. Thus distinct bonds anticommute exactly
at ordinary incidence. Each bond anticommutes with precisely its two
endpoint parities. It has weight four, unchanged by multiplication by
either or both of those parities. The assignment has finite range and is
periodic under every translation preserving the color.

## Sign convention and finite check

Use $i^k$ times the ordered edge product around a cycle of length $k$.
Around $u,v,s(v),w_v,u$, the data letters cancel in pairs. The auxiliary
product at $v$ is $YXYX=-I$, and the other auxiliaries cancel. Two edge
reversals and the one negative table entry supply a second minus sign,
so every designated square gives $+I$.

Run [witness.py](witness.py) with Python 3.10 or later.

~~~sh
python -I -B witness.py
~~~

On the side-six torus the script checks all 648 bonds, all pairs of
bonds, all parity incidences and all 216 designated squares. A separate
signed elimination on this torus gives rank 214 for the elementary
plaquettes and 217 after adding the three coordinate windings, with no
relation yielding $-I$. These ranks are finite checks only. The example
establishes the local hypotheses and makes no claim about the full
encoded space.
