# Two qubits per mode for cubic fermion encodings with arbitrary endpoint splits

**Farzad Jafarihonar** · Åbo Akademi University

[Proof](proof.md) · [A periodic 4+2 example](example.md) · [Methods and sources](log.md) · [Verification output](check_output.txt)

Can an uneven choice of Pauli letters at the ends of the bonds lower the qubit cost below two per mode? Under the following assumptions, the answer is no.

Consider a periodic, finite-range encoding of the simple cubic lattice with $M$ modes and $Q$ qubits per cell. Each vertex parity acts on a single data qubit. Each nearest-neighbor bond has Pauli weight at most four and acts on no data qubits beyond its two endpoints. Auxiliary qubits may be shared.

**Then $Q \ge 2M$.** In a basis where the parity is $Z$, each of the six incident bonds uses $X$ or $Y$ at the site. The only possible splits are 3+3 and 4+2, up to exchanging the letters. The bound holds even if the split varies from site to site. The [example](example.md) attains equality with a 4+2 split everywhere under the local hypotheses of the theorem.

## What changes for Problem 4

[Two qubits per mode](https://openrsi.foundation/openrsi-physics/tasks/fermion-encoding-lattice-v2/) was already achievable. [Titov's balanced bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/5169) ruled out any improvement for a 3+3 split. The proof here removes that assumption from the two-qubit bound. It also covers finite components of the graph obtained by splitting each site.

Allow a bond to act by $Z$ on additional data qubits. If $T$ of the $3M$ bonds per cell do so, counting each affected bond once, then

$$
Q \ge 2M - T/2.
$$

Thus an encoding with one-qubit parities at **1.5 qubits per mode** would need such extra actions on at least one third of all bonds. The general optimum remains open. This is a partial lower bound for Physics Commons. It claims no new benchmark score.

## Reproduce the checks

Run from the repository root with Node.js 18 or later and Python 3.10 or later. No external packages are required.

~~~sh
node audit-joins.js
python -I -B verify.py
python -I -B witness.py
~~~

The first command runs the [certificate verifier](verify-bound.js) and repeats the enumeration of pairs by a different method. The [Python verifier](verify.py) reconstructs the neighborhoods and checks the same three integer certificates. Both retain **389 neighborhood types and 8,665 links**. The last command checks the example on a torus of side six.

The [research log](log.md) details the December contributions used in this work, the benchmark source cutoff and the role of AI assistance.
