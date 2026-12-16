# Which classification applies?

[Logic, order and algebra](README.md) · [Library](../README.md)

## Linear orders and growth

The [rational-segment theorem](foundations/rational_initial_segments/rational_initial_segments.pdf) allows the last two points of a countable order to be adjacent. In η + 2 the proper initial segment omitting the last point is η + 1. Any further point would expose η + 2 as a forbidden proper segment. In the uncountable case the cuts in a continuous filtration agree on a club under any isomorphism. Restricting the code to nonzero limit ordinals therefore loses nothing. The Ulam matrix argument works *inside any prescribed stationary set*. Even if the code is fixed everywhere else, that set supports $2^{\aleph_1}$ types.

For the [exponential order](growth-orders/constant-free-exponential-order/constant-free-exponential-order.pdf), compare the first unequal Cantor summands. Their ratio eventually exceeds every fixed integer, absorbing the shorter tail. This gives the lower embedding independently of the imported Skolem upper bound. The ratio calculation has a separate use. If $f/g\to L$, then $(ng+f)^n/(ng)^n\to e^L$. Iteration yields $e^e$ without any assertion of transcendence.

| Growth problem | What the argument supplies |
| --- | --- |
| [Single tetration base](growth-orders/tetration-eventual-domination/tetration-eventual-domination.pdf) | Ordinary powers may have varying bases. The tower height escapes each fixed exponential iterate. Entire interpolation on integers is possible, but it gives no definable extension in the structure used for comparison. The additive fixed-base fragment omits multiplication. |
| [Fixed-base powers and tetration](growth-orders/tetration_domination_article/tetration_domination_order.pdf) | This fragment includes multiplication. Its cofinality in binary tetration gives upper witnesses for growth. Cofinality alone does not prove trichotomy or transfer the order type to the ambient class. |
| [Higher arrows](growth-orders/hyperoperators_domination_article/hyperoperators_domination_order.pdf) | The argument embeds labelled trees to prove a well-quasi-order. The arrow label can be part of the syntax or an argument. For strict increase with depth one must avoid the persistent equality at base and argument two. |

## Computability and the shape of the conclusion

The [ranked trace](diophantine-computability/m26_diophantine/m26.pdf) records the exact time of beep number $n$. The [universal polynomial](diophantine-computability/m26_diophantine_universal/m26_diophantine.pdf) asks for a beep after an arbitrary cutoff. Infinitely many events give both totality statements because times are strictly increasing. Unknown multiplicity of auxiliary witnesses prevents inferring infinitely many events from infinitely many full polynomial solutions alone. The two explicit polynomials answer different questions.

[Jump ideals](foundations/jump_ideal_rigidity/jump_ideal_rigidity.pdf) compares cones, using closure under jump. [Beyond ZFC](foundations/beyond_zfc/beyond_zfc.pdf) asks which reals and sets of reals are captured in models. A quantifier over countable models cannot be exchanged with an assertion in the ambient universe without the stated correctness assumptions.

## Algebraic encodings

The [field construction](factorization-lattices/effective_fields_undecidable_lattices/paper.pdf) and [cover construction](factorization-lattices/hurwitz_dessin_undecidability/paper.pdf) use finite subgroup intervals. In the latter the output includes fixed padding and a new top. A reduction must recover the interval after those operations. The announced undecidability conclusions depend on the external inputs identified in each paper.

The [nilpotent dimension gap](group-representations/nilpotent_representation_gap/paper.pdf) transfers rational solvability to dimension three versus four. A solution over each completion does not supply one over the rationals. The [simple-group dichotomy](group-representations/simple_group_dichotomy_research/paper.pdf) concerns direct and stable finiteness over a field, conditional on the embedding and group-algebra inputs. Its characteristic split is a different invariant.

The detailed checks here concern the two order classifications, the ratio operation and the interpolation claim. The remaining comparisons identify premises and reductions. They do not independently validate the external realization theorems or the machine-independence result.
