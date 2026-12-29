# Wave 85 Markdown formatting review

**Scoped static PASS.** Checked 17 derived Markdown documents and 116 inline/display math spans. Excluded code fences, indented code and inline-code spans when checking math delimiters, then checked braces in recognized math spans. No unbalanced dollar delimiters or braces, no unexpected low control characters, no unclosed fenced code blocks, and no private absolute environment paths were found. Temporary scratch paths in portable replay commands are intentional.

Formatting-only improvements in `integer/REVIEW.md` (subgroup, projection, sum and directional-mass notation) and `council/EXTRA_PEER.md` (GCD and finite-field formula notation) use properly delimited and escaped GitHub-compatible math. No numerical claims, source bytes, certificates or replay commands changed. GitHub server-side rendering itself was not exercised; this is static source inspection, not a live-render claim.
