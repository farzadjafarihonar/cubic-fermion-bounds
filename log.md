# Research and verification log

30 December 2026 · Farzad Jafarihonar

This account reconstructs the method and checks from the working files. The [proof](proof.md) contains the argument, and [check_output.txt](check_output.txt) records the local verification runs.

## Scope and sources

The [Problem 4 statement](https://openrsi.foundation/openrsi-physics/tasks/fermion-encoding-lattice-v2/) asks how few qubits suffice at physical Pauli weight four. [Derby and Klassen, §7](https://arxiv.org/abs/2101.10735) give the earlier cubic construction. The [OpenPhysics-Bench paper, Appendix B.2](https://arxiv.org/abs/2612.18501), discovery D33 on the problem page, and the discussions in [#53](https://github.com/OpenRSI-Foundation/physics-commons/issues/53) and [#913](https://github.com/OpenRSI-Foundation/physics-commons/issues/913) establish context for the ratio-two constructions.

The [task rules](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/fermion-encoding-lattice-v2/environment/task/task.md#source-cutoff) and [benchmark instructions](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/blob/main/tasks/fermion-encoding-lattice-v2/instruction.md#source-cutoff) set a source cutoff of **26 November 2026**. This work builds on results published in December. In particular, the balanced case was known during the research and motivated the question of removing the balance assumption. This is a Physics Commons extension. No claim is made to a cutoff-compliant benchmark run.

- Denis Titov, [#267](https://github.com/OpenRSI-Foundation/physics-commons/issues/267), proved the physical weight floor of four and $Q\ge M+2$. His [separate supplement](https://github.com/DTitovAI/physics-commons-research/blob/aab0efaa1aaab53af708a547e7ea3b7bfba9d057/problem-4/ratio-bounds/auxiliary.md) already treats arbitrary endpoint splits using incidence rank and degree charges. It gives $Q\ge\lfloor 3M/2\rfloor+1$ without a bound on auxiliary weight, and a stronger result when all split vertices are active and all components lift to infinite components.
- Titov, [#5169](https://github.com/OpenRSI-Foundation/physics-commons/issues/5169) and its [proof](https://github.com/DTitovAI/physics-commons-research/blob/43af16ce6d00fd3335f16cbb5a78d645d1132c7b/problem-4-balanced-split-density/proof.md), proved $Q\ge 2M$ for the 3+3 split and stronger inequalities depending on squares. Those refinements remain specific to that analysis. Here the weight constraint gives $Q\ge 2M$ for arbitrary splits, including finite components. For eight modes the supplement's general inequality gives 13 qubits and the weight-four theorem gives 16, assuming one-qubit parities and endpoint-only data support in both comparisons.

A separate study of stabilizer weights examined three public encoding files from December ([input for #267](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/problem-4/submission/encoding.json), [input for #913](https://raw.githubusercontent.com/bochencs/opb-p4-cubic-fermion-encoding-l3/943166dcce0c185035810ca7292a795aae16f1c7/submission/encoding.json), [input for #5169](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/43af16ce6d00fd3335f16cbb5a78d645d1132c7b/problem-4-balanced-split-density/submission/encoding.json)). No construction file from that study is an input to the lower-bound calculation or the example check.

## Method

1. **Split the lattice.** Splitting a site by its two possible endpoint letters identifies the pairs of auxiliary words that must anticommute. Rank counting can lose a contribution for each finite component. It does not by itself give the desired bound for every split.
2. **Count neighborhoods.** A count based on one shared qubit can misidentify neighbors because a second shared qubit can cancel an anticommutation. The weight limit leaves at most two auxiliary qubits per word. Joining their full neighborhoods recovers both endpoint degrees. All compatible identifications of the remaining partners must be tested, even when an earlier identification fails.
3. **Find charges.** The enumeration gave 479 one-qubit neighborhood types and 917 slots. Eliminating types without compatible partners left 389 types and 8,665 links. Linear programming with SciPy's `linprog` (HiGHS) was used to search for charges. The proof checks integer inequalities directly, so it requires no tolerance or optimizer.
4. **Test the limits of the bound.** A second set of charges restricts the allowed splits. A third gives a penalty for omitted bonds. Dropping every bond that touches an extra data qubit gives the term $T/2$. This step discards information about how those bonds commute, leaving open the case of many such bonds.
5. **Check a nonbalanced example.** The periodic 4+2 assignment meets the local commutation and weight conditions at equality. The additional signed checks on the side-six torus concern that size alone.

## Reproduction

The commands below ran with Node.js 24.22.3 and Python 3.14.4.

~~~sh
node audit-joins.js
python -I -B verify.py
python -I -B witness.py
~~~

[verify-bound.js](verify-bound.js) tests 613,266 unions. The second enumeration in [audit-joins.js](audit-joins.js) tries 1,615,878 before deduplication. Both produce 9,325 distinct links before pruning. [verify.py](verify.py) reconstructs the types independently and checks that each appears exactly once in [representatives.txt](representatives.txt). The JavaScript and Python implementations share the three certificate arrays. Agreement checks the enumeration and the inequalities, while the mathematical reduction is given in Sections 2–4 of the proof.

[witness.py](witness.py) checks 648 bonds and 216 designated squares. The plaquette rank is 214, increasing to 217 when the three winding checks are included. Signed elimination finds no relation giving $-I$.

OpenAI Codex (GPT-6) assisted with the mathematical search, code, literature comparisons, verification and writing. All checks reported here were run locally. The benchmark checker evaluates proposed encodings and gives no verdict on this lower bound.
