"""Exact finite check of the forest overlap lemma; no solver dependency."""
import itertools
import json
from math import comb


def is_forest(n, edges):
    parent = list(range(n))
    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x
    for u, v in edges:
        pu, pv = find(u), find(v)
        if pu == pv:
            return False
        parent[pu] = pv
    return True


def graph_oracle():
    counts = {}
    for n in range(1, 6):
        all_edges = tuple(itertools.combinations(range(n), 2))
        graphs = forests = membership_checks = violations = cyclic_counterexamples = 0
        for edge_mask in range(1 << len(all_edges)):
            edges = [edge for i, edge in enumerate(all_edges) if edge_mask >> i & 1]
            forest = is_forest(n, edges)
            graphs += 1
            forests += int(forest)
            any_failure = False
            for point_mask in range(1 << n):
                redundancy = max(0, point_mask.bit_count() - 1)
                overlap = sum(bool(point_mask >> u & 1 and point_mask >> v & 1)
                              for u, v in edges)
                membership_checks += 1
                any_failure |= overlap > redundancy
                if forest and overlap > redundancy:
                    violations += 1
            if any_failure:
                cyclic_counterexamples += 1
            if any_failure == forest:
                raise ValueError("graph universal validity must equal forest property")
        if graphs != 1 << comb(n, 2) or violations:
            raise ValueError("forest check failed")
        counts[str(n)] = {
            "graphs": graphs, "forests": forests,
            "membership_checks": membership_checks,
            "forest_violations": violations,
            "cyclic_graphs_with_counterexample": cyclic_counterexamples,
        }
    return counts


def l36_coupled():
    # Exact independently obtained residue rows for first two primes in the
    # canonical nine-point set (cf. cnf.md); remaining four have capacity one.
    r5 = (1,4,4,1,2,3,2,3,2)
    r7 = (6,1,2,5,4,4,1,3,2)
    masks = lambda row: [0] + [sum(1 << i for i, x in enumerate(row) if x == r)
                                for r in sorted(set(row))]
    a, b = masks(r5), masks(r7)
    h5, h7 = max(map(int.bit_count,a)), max(map(int.bit_count,b))
    minimum = min(h5 - x.bit_count() + h7 - y.bit_count() + (x & y).bit_count()
                  for x,y in itertools.product(a,b))
    if (h5,h7,minimum)!=(3,2,1):
        raise ValueError("L36 coupled check failed")
    return {"choices": len(a)*len(b), "h5":h5,"h7":h7,
            "min_deficit_plus_overlap":minimum,
            "other_prime_capacity":4, "upper_bound_on_union":h5+h7+4-minimum}

if __name__ == "__main__":
    print(json.dumps({"status":"PASS","graph_oracle":graph_oracle(),
                      "L36_forest_edge":l36_coupled()}, indent=2, sort_keys=True))
