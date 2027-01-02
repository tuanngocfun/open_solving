# Wave 105 Track 8 — actual Lean kernel audit
**Stock HOLD; independently repaired appendix PASS, finite conditional scope.**

- Official Lean 4.19.0 x86-64, commit `6caaee842e94`. Used standalone `lean` against the source (imports only Std; project lake environment not needed).
- Original SHA-256 `36175d9af7fed8d2046181adbff91a57d1e80ca41179c62b843203cb1b1cc5cc` matches manifest. Its first 38,309 bytes exactly equal previous repaired W104 source (SHA `ebec61f211c9860243c404dc3e248fd47a5656264525a34315fe31c04fd54280`).
- Stock compilation exited 1 with one actual error at line 979, in `witness_le_insufficient_for_upper_bound`: omega cannot normalize the identity lambda applied to 2. Static master check cannot detect this.
- Separate repaired file, one proof-term substitution: `by omega` → `by change 1 < 2; decide`. No theorem headers or earlier source changed; original package untouched. SHA-256 `90376482d80265a8122a2782244df236a567b333fbd2f28663d4ca87b188ab1b`. Kernel compilation exited 0, no diagnostics.
- A second independently invoked compile on this repaired source appended with `#print axioms` for every theorem exited 0. All 63 active declarations audited (56 prior including the one earlier repair helper; 7 added; the commented-out theorem is not a declaration). Only standard axioms propext, Classical.choice and Quot.sound; no sorryAx or custom axioms.
- Receipt theorems prove only general list-max logic: a witness with a score above B falsifies a universal upper bound for that exact score function, a single below-B witness is insufficient, and one local prefix inferiority may coexist with equal overall maxima. They do not formalize a receipt parser, authentication, complete prime support, an independent K ceiling, or actual coverability.
- Inherited TopK theorem explicitly requires the all-center bound, Q distinct, every q∈Q drawn from E, and |Q|≤k; its Erdős specialization requires positive p. The concrete 4x4 theorem is scoped to P12 plus at most two members of E=[11,31,41,61]. No argument here verifies unrestricted candidate pools or solves Erdős #203.

Evidence: stock/repaired compilation logs and return codes, version/hash logs, minimal patch, source and comprehensive axiom log, audit.json.
