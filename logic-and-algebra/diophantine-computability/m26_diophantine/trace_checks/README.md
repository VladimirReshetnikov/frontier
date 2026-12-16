# Finite witnesses for Stair26

The literal table in `machine.tm` starts in row 0 on the empty two-sided binary tape. The marked arm is row 11 reading 0. Its move writes 1, goes left and enters row 2. Time 0 precedes the first move. A mark at time $t$ therefore belongs to move $t+1$. Event ranks start at 1.

The source is Mira Cult’s [machine table](https://github.com/Mira-Cult/math/blob/6fddf84c6226bd97000bea7c78d4a815349c88b9/turing-machines/pa-independent-beepers/machines/M26/machine.tm). The SHA-256 digest of the 313 bytes, including the final newline, is `4a83bbd1deb4e2a7d264c001c9a55857c7e83ffbb8674df8aa6ce3ae0ad4d291`. Both programs verify the digest before running. The eight example pairs of times and head positions can also be checked in the [upstream replay](https://github.com/Mira-Cult/math/blob/6fddf84c6226bd97000bea7c78d4a815349c88b9/turing-machines/pa-independent-beepers/machines/M26/REPLAY.txt).

## Reproduce the checks

From this directory, run the following commands with Python 3.8 or later. The programs use only the standard library.

```sh
python3 verify_events.py --self-test
python3 verify_events.py --list 1200
python3 horizon_polynomial.py --self-test
python3 horizon_polynomial.py 1 11 --read witness_1_11.json
```

To generate and check a fresh witness for the eighth event, run

```sh
python3 horizon_polynomial.py 8 1161 --dump > witness.json
python3 horizon_polynomial.py 8 1161 --read witness.json
```

`verify_events.py` compares a sparse two-sided tape with two binary stacks, step by step through time 1161. It checks all eight event ranks and head positions and encounters the silent arm in state 11. The rank predicate in `--check K T` says that the configuration at time T marks and that exactly K configurations mark among times 0 through T inclusive. A false check returns exit status 1.

`horizon_polynomial.py` builds assignments by simulating a sparse tape. Its evaluator takes any supplied assignment of the indicated dimensions, including one read from a JSON file, and computes an integer polynomial. The self-test obtains an exact zero for each of the eight published events. It changes the requested rank and corrupts an internal counter separately, checking that each modified case has positive residual.

| Rank | Time | Head position | Polynomial variables, with rank and horizon fixed |
| ---: | ---: | ---: | ---: |
| 1 | 11 | 3 | 93 |
| 2 | 15 | 5 | 125 |
| 3 | 55 | 7 | 445 |
| 4 | 59 | 9 | 477 |
| 5 | 187 | 11 | 1,501 |
| 6 | 191 | 13 | 1,533 |
| 7 | 1,157 | 15 | 9,261 |
| 8 | 1,161 | 17 | 9,293 |

## The finite-horizon polynomial

Fix a horizon T and rank K. At each time from 0 through T, a row $x_i=(q,L,R,c)$ records the literal state, the tape left of the head in reverse order, the tape from the head rightward, and the number of marks strictly before $i$. In either stack the nearest cell is the least significant bit. In each of the T steps, variables $u,v,s,a$ express $L=2u+v$ and $R=2s+a$ with $v,a$ binary. The variable $e$ at the final row represents half the terminal right stack.

The polynomial is the sum of four nonnegative contributions.

1. The sum of squares of all four entries of the initial row.
2. At each step, $(L-2u-v)^2+(R-2s-a)^2+[v(v-1)]^2+[a(a-1)]^2$.
3. At each step, the product of 52 arm factors, one for each state and scanned symbol. For a table arm with source $p$, read bit $b$, replacement bit $w$, and target $d$, the factor is the sum of squares of the differences in the six identities
   $$
      q=p,\quad a=b,\quad q'=d,\quad L'=L_*,\quad R'=R_*,\quad
      c'=c+\mathbf 1_{(p,b)=(11,0)}.
   $$
   For a right move, $(L_*,R_*)=(2L+w,s)$. For a left move, $(L_*,R_*)=(u,v+2w+4s)$. The indicator and direction depend on the selected table arm and therefore supply constants to the polynomial.
4. At the final row, $(q-11)^2+(R-2e)^2+(c+1-K)^2$.

All $8T+5$ coordinates range over the nonnegative integers. The total degree is at most 104. If the total is zero, all depth-T transitions hold. Indeed each product must vanish, and a vanishing arm factor certifies the scanned bit, source, state change, stack update and count update simultaneously. The initial constraints, uniqueness of quotient and remainder by 2, and determinism of the literal table force every coordinate, by induction. The terminal constraints then force precisely the K-th marked move at time T. Conversely the real run up to a marked move of that rank supplies all coordinates, including the unique terminal half. This gives exactly one complete assignment at every accepted pair for this finite-horizon family. Its dimension grows with T. The fixed-arity polynomial in the main report uses a separate construction.

## Link to the PA sentence

Write $x_i=(q_i,L_i,R_i,c_i)$ for the primitive recursive trajectory given by the update above. Each update uses quotient and remainder by 2, linear expressions and a finite table. Peano arithmetic proves the existence and uniqueness of a finite trajectory through any time by primitive recursion. Its three state-and-tape columns correspond to the source’s numerical trace columns $(q_i+1,L_i,R_i)$. The shift reserves the source’s code 0 for a halted control state. The row bound in the source formula bounds the values of Gödel remainders for each column. Its final row tests state code 12 and an even right stack. [Upstream formula and definitions](https://github.com/Mira-Cult/math/blob/6fddf84c6226bd97000bea7c78d4a815349c88b9/turing-machines/pa-independent-beepers/lean/BeeperPA/MarkedPA.lean#L178-L236)

Here is the internal coding argument. For any finite list $x_0,\ldots,x_T$, choose a positive $d$ divisible by every integer from 1 through $T+1$ and larger than every $x_i$. A suitably large factorial suffices. The integers $1+(i+1)d$ are pairwise coprime. Any common divisor of a pair is coprime to $d$, divides the difference $(j-i)d$, hence divides $j-i$ and then $d$. By the finite Chinese remainder theorem there is $b$ whose remainders modulo these respective numbers are the $x_i$. PA proves this finite coding lemma by induction using the Euclidean algorithm, also for lists produced by primitive recursion. Apply it to each of the three columns. The bounds on the local variables in the upstream formula hold because every remainder is smaller than its modulus. Its local steps are precisely the two stack updates, with the state offset. Conversely, division-with-remainder uniqueness makes each decoded column unambiguous, and induction along the decoded rows equates them with the trajectory. Thus PA proves that the upstream event formula at $t$ is equivalent to $q_t=11$ and $R_t$ even. The source separately gives the semantic exactness theorem for its finite trace formula. [Upstream exactness results](https://github.com/Mira-Cult/math/blob/6fddf84c6226bd97000bea7c78d4a815349c88b9/turing-machines/pa-independent-beepers/lean/BeeperPA/MarkedPA.lean#L1122-L1158)

The fourth column counts prior marks. PA proves by induction that $c_i$ is the sum of the event indicators at indices strictly less than $i$. If every cutoff has a later event, then for every positive $k$ the $k$-th event exists, by induction and least-number search after the preceding event. Conversely, the time of the $k$-th mark is at least $k-1$. Taking $k=N+1$ supplies an event at or beyond $N$. Taking $k=N+2$ gives a strictly later one. These elementary arguments identify the exact-rank formulation with the source’s closed arithmetic sentence in PA. The executable checks concern specific finite traces. A proof for all cutoffs is provided by the [upstream ordinal argument](https://github.com/Mira-Cult/math/blob/6fddf84c6226bd97000bea7c78d4a815349c88b9/turing-machines/pa-independent-beepers/lean/BeeperPA/Stair26/PublicTable.lean#L162-L174).
