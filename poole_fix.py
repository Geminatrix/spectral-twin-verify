import itertools
from fractions import Fraction
U = [(1,2,8),(2,4,6),(7,8,9),(3,5,9),(1,8,9),(5,6,7),(3,6,7),(2,3,4),(1,4,5)]
def build(clauses):
    return [[1 if (j+1) in c else 0 for j in range(9)] for c in clauses]
AU=build(U)
# Theorem 4 with t allowed negative rational: exists t: all v_j in {2t, -t}
vS_paper=(-1,-1,-1,-1,-1,2,2,-1,2)
vU=(2,2,-1,-1,-1,-1,2,-4,2)
def crit(v):
    nz=[x for x in v if x!=0]
    if not nz: return None
    # t rational: from a coord pair: if v_j=2t and v_k=-t then t = v_j/2 = -v_k
    for t in {Fraction(x,2) for x in nz} | {Fraction(-x) for x in nz}:
        if all(x == 2*t or x == -t for x in v): return t
    return None
tU, tS = crit(vU), crit(vS_paper)
print(f"Theorem 4: U criterion t = {tU}  (paper: fails -> must be None)  {'PASS' if tU is None else 'FAIL'}")
print(f"Theorem 4: S criterion t = {tS}  (paper: t=1)  {'PASS' if tS==1 else 'FAIL'}")
# uniqueness: exactly one UNSAT 6-subset among all 84, and it is {2,3,4,6,7,8}
def sat_subset(idxs):
    for bits in itertools.product([0,1],repeat=9):
        if all(sum(AU[r][j] for j in range(9) if bits[j])==1 for r in idxs): return True
    return False
unsat6=[]
for c in itertools.combinations(range(9),6):
    if not sat_subset(c): unsat6.append(tuple(sorted(x+1 for x in c)))
print(f"UNSAT 6-subsets found: {unsat6}  (paper: unique {{2,3,4,6,7,8}})  {'PASS' if unsat6==[(2,3,4,6,7,8)] else 'FAIL'}")
# sanity: witness uniqueness via Theorem 4 logic re-verified
print(f"v_S in {{2t,-t}} with t=1: {all(x in (2,-1) for x in vS_paper)}")
