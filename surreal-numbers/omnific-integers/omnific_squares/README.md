# Sums of squares of omnific integers

[Omnific integers and Hahn series](../README.md) · [Paper](omnific_squares.pdf) · [LaTeX](omnific_squares.tex) · [Original notes](README.txt)

Does every element that is a sum of squares admit a representation with four squares? The paper gives examples requiring exactly $n$ squares for each positive integer $n$. It also studies when positivity alone can certify a representation.

- **Theorems A and B** separate the integer constant term from the series calculation. In the polynomial substitution of Theorem B, a polynomial with integer constant term has length in the omnific integers equal to the maximum of its real polynomial length and the integer length of that constant. The zero-constant examples give unbounded lengths.
- **Theorem C** distinguishes the cases four and infinity for integer parts of Hahn fields. **Theorem D** treats polynomials in one positive power of $\omega$ and uses Abramov’s polynomiality theorem. **Theorem E** gives three for the Gaussian extension.
- [Section 9 and the appendix](omnific_squares.tex) describe the external inputs and the germ calculation. For related methods see [polynomial towers](../omnific_towers/README.md) and [evaluation of Hahn series](../../SurrealNumbers/docs/surreal/hahn-evaluation-at-omega/README.md).

The supplied [Python checks](check_squares.py) and [recorded output](check_output.txt) cover examples, polynomial identities and finite tests. The general claims are manuscript results.

## Follow-up

[Square lengths at finite support](../square-lengths/README.md) takes up the questions in Section 9. See its [question index](../square-lengths/README.md#questions-from-the-squares-paper) for the Fermat sums, the Motzkin example, denominators and the remaining definability question.
