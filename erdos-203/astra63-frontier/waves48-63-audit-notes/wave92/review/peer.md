# Batch 1A: independent endpoint replay

Run `python -BO peer.py /path/to/census.tsv` with fold.tsv and direction.json adjacent to the script. Adapted from W91 direction_peer.py; this checks certificates against the pinned folded GCDs, not completeness of the GCD computation itself.

PASS 8/8, 768 known occurrences, 6 residual primes across 6 bins. Worst bound 209171/234600 at L=10322400, margin 25429/234600. All eleven single-field mutations rejected, including normal, selected prime, tail, capacity, first progression term and strict endpoint.

The replay trial-divides each bin, checks their product against the stripped residual and reconstructs bins by least joint order via divisor enumeration. Every prime valuation is checked against both powers. The tangent (b,-a) is tested by counting kernel hits among its q multiples, independently of discrete-log normal construction. Removing k stripes containing the selected cosets leaves transverse mass unchanged; parallel mass can grow by at most q/(q-k). Exact residual directional mass is strictly below the charged tail for L=10225800 (11/3408600 vs 11/2272400) and L=10867500 (1/217350 vs 1/72450), equal otherwise. These are finite-period checks only.
