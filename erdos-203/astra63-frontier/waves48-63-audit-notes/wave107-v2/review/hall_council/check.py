from itertools import combinations
def matching(g):
    match={}
    def aug(i,seen):
        for j in g[i]:
            if j in seen: continue
            seen.add(j)
            if j not in match or aug(match[j],seen):
                match[j]=i
                return True
        return False
    return sum(aug(i,set()) for i in range(len(g)))
def graph(q,m,A):
    return [set((c+(m-1)*a)%q for a in A if (c-a)%q not in (0,1)) for c in range(q)]
def test(q,m):
    roots=[c for c in range(2,q-2) if ((1-m)**2*c*c-(1-m)*(1+3*m)*c+2*m*m)%q==0]
    n=0;bad=0;def4=0
    for a,b in combinations(range(1,q),2):
        g=graph(q,m,(0,a,b));n+=1
        if matching(g)!=q:bad+=1
        for X in combinations(range(q),4):
            if len(set.union(*(g[k] for k in X)))<4:
                def4+=1
    print(q,m,roots,n,bad,def4)
test(13,12)
test(17,16)
# independent selected q229 cases (no symmetry needed)
q=229;m=228
roots=[c for c in range(2,q-2) if ((1-m)**2*c*c-(1-m)*(1+3*m)*c+2*m*m)%q==0]
A=[(0,1,2),(0,1,3),(0,2,3),(0,8,189),(0,42,101)]
print(q,m,roots,[(a,matching(graph(q,m,a))) for a in A])
