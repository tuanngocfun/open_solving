# Markdown mathematics checks

GitHub uses MathJax for LaTeX in Markdown. Follow the [official syntax guide](https://docs.github.com/en/get-started/writing-on-github/working-with-advanced-formatting/writing-mathematical-expressions).

- Use inline dollar delimiters or GitHub's dollar-backtick variant when Markdown syntax overlaps with math.
- Use a separate fenced math block for long equations, with blank lines before and after it. Avoid legacy backslash-parenthesis/bracket delimiters and nested dollar delimiters inside display math.
- In a table, avoid bare vertical bars in formulas: use commands for divisibility, absolute values and conditional probabilities.
- Keep code samples as code, and preserve the original numbers, quantifiers and proof scope.

Example:

````markdown
Let $e\mid L$ and $G_e=\gcd(2^e-1,3^e-1)$.

```math
G_e\mid G_L.
```
````

Run from the repository with Pandoc 3.x installed:

```sh
python3 erdos-203/tools/check_markdown_math.py --self-test
```

The checker parses every tracked Markdown file through GFM and renders its math to MathML. It reports unparsed math-like tokens, failed conversions and count mismatches. Legitimate literal dollar signs should use the documented GitHub literal syntax (e.g. an inline HTML span) or code formatting. This local check is not the actual GitHub renderer, and neither rendering nor checksum verification establishes mathematical correctness.

The December 23 presentation-only maintenance refreshes affected SHA-256 manifests, deepest first; numeric artifacts and program-level proof/ledger pins remain unchanged. The original Wave 38 snapshot is available at commit [0d72a7b](https://github.com/tuanngocfun/open_solving/commit/0d72a7b74b937fecb026b08ffb7806bc2fff3417).
