# Council vote: Track 5 PASS (modular obstruction only)

Independent weighted signature-bucket oracle, not stock nested loops. Both Python modes give identical JSON. For p=11, 910 first-moment hits, 720 nontrivial, individual higher zero counts 0/80/40/200 and joint all zero. Harmonic reciprocal residues 0 at r=1..9, -1 at r=10. The two nontrivial pair counts follow Newton identities: invertible 2 and equal first and second power sums determine pair sum/product. General full-support sum follows geometric series in the cyclic multiplicative group.

Recomputed independent p=23 quadratic-residue and complementary denominator sets, both size11. Their reciprocal power sums agree for r=1..10, differ by -1 at r=11; exact rational first-moment difference 9508453/5173168. Thus the bridge cannot assume arbitrary agreement on a short modular prefix determines integer/rational sums, even for equal cardinalities. It also cannot assume a complete modular signature suffices when denominators exceed p: 1 and 12 agree on *every* moment modulo11, but not over Q.

## Conditional rigorous bridge options

* For t distinct nonzero residue nodes, first t signed moments imply all coefficients vanish modulo p by invertibility of the Vandermonde matrix multiplied by the invertible diagonal of nodes. If each signed integer multiplicity has magnitude <p, they vanish exactly, provided input denominators reduce injectively. This requires actual H3 bounds, not merely testing selected roots.
* For a fixed moment r with positive integer denominator support E, signed integer coefficients c_d, and L=lcm(E), exact numerator N_r= sum c_d (L/d)^r. If distinct primes p_i have gcd(p_i,L)=1 and inequalities/identities establish that the *same integer* N_r vanishes modulo each p_i, then M=product p_i divides N_r. Prove M > L^r sum |c_d|/d^r (or integer upper bound thereof), and N_r=0 follows. This CRT/height argument is an alternative that requires exact uniform denominator and coefficient bounds and coherent identities across primes; local H3 arithmetic does not currently supply these.
* For equal size s<p, Newton's first s moments determine the monic root polynomial over F_p; this cannot reconstruct global integers without injection or CRT height information.

These counterexamples are abstract algebra models, not actual admissible H3 covers. They disprove unrestricted modular inference, not an H3-specific theorem with additional proved hypotheses. Verified finite H3 moment exclusions remain valuable but cannot alone close global H3, issue #4, or Erdős #203. **HOLD global.**

Replay: python3 -B council_bridge.py; python3 -BO council_bridge.py; compare JSON outputs.
