"""Exact conditional pairing improvement to the fan upper bound, finite windows only."""
import itertools, json, functools
from large_jtree_independent import prime_pool, masks, require

def adaptive_bound(m, centers, shortlist_size):
    leaves=[p for p in m if p not in centers]
    small=leaves[:shortlist_size]
    H=sum(max(a.bit_count() for a in t.values()) for t in m.values())
    best=-1
    plain=-1
    example=None
    adaptive_triples=-1
    combined=-1
    shortlist_triples=small[:4]
    for rr in itertools.product(*(m[p] for p in centers)):
        U=0
        for p,r in zip(centers,rr): U|=m[p][r]
        outside={p:set(a&~U for a in m[p].values()) for p in leaves}
        single={p:max(a.bit_count() for a in t) for p,t in outside.items()}
        base=U.bit_count()+sum(single.values())
        plain=max(plain,base)
        weights={}
        for i,j in itertools.combinations(range(len(small)),2):
            p,q=small[i],small[j]
            maximum=max((a|b).bit_count() for a in outside[p] for b in outside[q])
            loss=single[p]+single[q]-maximum
            require(loss>=0,"negative pair penalty")
            weights[i,j]=loss
        @functools.lru_cache(None)
        def best_matching(subset):
            if not subset: return 0,()
            i=(subset&-subset).bit_length()-1
            rest=subset^(1<<i)
            ans=best_matching(rest)
            for j in range(i+1,len(small)):
                if rest>>j&1:
                    v, pairs=best_matching(rest^(1<<j))
                    cand=(v+weights[i,j],((small[i],small[j]),)+pairs)
                    if cand[0]>ans[0]: ans=cand
            return ans
        penalty,pairs=best_matching((1<<len(small))-1)
        val=base-penalty
        third_upper=[]
        for q in shortlist_triples:
            qmax=-1
            for A in m[q].values():
                V=U|A
                qmax=max(qmax,V.bit_count()+sum(max((a&~V).bit_count() for a in m[p].values()) for p in leaves if p!=q))
            third_upper.append((qmax,q))
        conditional_triple=min(third_upper)
        adaptive_triples=max(adaptive_triples,conditional_triple[0])
        combined=max(combined,min(val,conditional_triple[0]))
        if val>best:
            best=val
            example={"center_residues":rr,"unpaired_upper":base,"matching_penalty":penalty,"pairs":pairs}
    return {"centers":centers,"shortlist":small,"H":H,"plain_max_upper":plain,"paired_max_upper":best,"adaptive_triple_max_upper":adaptive_triples,"combined_max_upper":combined,"combined_min_cost":H-combined,"combined_gap":combined-400,"min_cost":H-best,"gap":best-400,"binding_example":example}

def main():
    res={}
    for L in (55440,65520):
        m=masks(prime_pool(L),400)
        res[str(L)]=adaptive_bound(m,(5,7),12)
    print(json.dumps(res,sort_keys=True,indent=2))
if __name__=="__main__": main()
