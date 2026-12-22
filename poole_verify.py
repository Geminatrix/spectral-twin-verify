import itertools
from fractions import Fraction

def build(clauses):
    # rows = clauses, cols = variables (0-indexed)
    A = [[0]*9 for _ in range(9)]
    for r,(i,j,k) in enumerate(clauses):
        for v in (i,j,k): A[r][v-1] = 1
    return A

U = [(1,2,8),(2,4,6),(7,8,9),(3,5,9),(1,8,9),(5,6,7),(3,6,7),(2,3,4),(1,4,5)]
S = [(4,5,6),(1,3,7),(1,5,9),(2,3,9),(4,7,8),(2,7,8),(3,6,8),(2,5,9),(1,4,6)]

def structural(A,clauses,name):
    ok=[]
    ok.append(("3 distinct vars/clause", all(len(set(c))==3 for c in clauses)))
    colsum=[sum(A[r][j] for r in range(9)) for j in range(9)]
    ok.append(("each variable exactly 3x (cubic)", all(s==3 for s in colsum)))
    ok.append(("each clause 3 literals", all(sum(r)==3 for r in A)))
    # connectivity of bipartite incidence graph
    adj={}
    for r,(i,j,k) in enumerate(clauses):
        for v in (i,j,k):
            adj.setdefault(('v',v),[]).append(('c',r))
            adj.setdefault(('c',r),[]).append(('v',v))
    seen={('v',1)}; stack=[('v',1)]
    while stack:
        n=stack.pop()
        for m in adj[n]:
            if m not in seen: seen.add(m); stack.append(m)
    ok.append(("connected (18 nodes)", len(seen)==18))
    print(f"--- {name} structure ---")
    for lbl,v in ok: print(f"  [{'PASS' if v else 'FAIL'}] {lbl}")
    return all(v for _,v in ok)

def count_models(A):
    sols=[]
    for bits in itertools.product([0,1],repeat=9):
        if all(sum(A[r][j] for j in range(9) if bits[j])==1 for r in range(9)):
            sols.append(bits)
    return sols

def matmul(X,Y):
    return [[sum(X[i][k]*Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]

def trace(M): return sum(M[i][i] for i in range(len(M)))

def charpoly(B):
    # Newton's identities, exact integer traces of B^k
    n=len(B); P=[B]
    trs=[]
    for k in range(1,n+1):
        trs.append(trace(P[-1]))
        if k<n: P.append(matmul(P[-1],B))
    # e_k via Newton: k e_k = sum_{i=1}^k (-1)^{i-1} e_{k-i} s_i
    e=[Fraction(1)]
    for k in range(1,n+1):
        acc=Fraction(0)
        for i in range(1,k+1):
            acc += Fraction((-1)**(i-1)) * e[k-i]*trs[i-1]
        e.append(acc/k)
    # charpoly = sum (-1)^k e_k z^{n-k}, monic
    # coefficients c_j of z^j: c_n=1... build list index 0..n for z^0..z^n
    coef=[Fraction(0)]*(n+1); coef[n]=Fraction(1)
    for k in range(1,n+1):
        coef[n-k]=((-1)**k)*e[k]
    assert all(c.denominator==1 for c in coef), "non-integer charpoly?!"
    return [int(c) for c in coef]

def poly_mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): r[i+j]+=a*b
    return r

def det_frac(M):
    n=len(M); M=[[Fraction(x) for x in row] for row in M]; d=Fraction(1); sign=1
    for c in range(n):
        p=None
        for r in range(c,n):
            if M[r][c]!=0: p=r; break
        if p is None: return Fraction(0)
        if p!=c: M[c],M[p]=M[p],M[c]; sign=-sign
        d*=M[c][c]
        for r in range(c+1,n):
            f=M[r][c]/M[c][c]
            for k in range(c,n): M[r][k]-=f*M[c][k]
    return sign*d

def kernel_Q(A):
    n=len(A[0]); M=[[Fraction(x) for x in row] for row in A]
    piv=[]; r=0
    for c in range(n):
        p=None
        for rr in range(r,len(M)):
            if M[rr][c]!=0: p=rr; break
        if p is None: continue
        M[r],M[p]=M[p],M[r]; pv=M[r][c]
        M[r]=[x/pv for x in M[r]]
        for rr in range(len(M)):
            if rr!=r and M[rr][c]!=0:
                f=M[rr][c]
                M[rr]=[a-f*b for a,b in zip(M[rr],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    free=[c for c in range(n) if c not in piv]
    if len(free)!=1: return None  # only handle nullity-1
    f0=free[0]; v=[Fraction(0)]*n; v[f0]=Fraction(1)
    for i,c in enumerate(piv):
        v[c]=-M[i][f0]
    # normalize
    from math import gcd
    den=1
    for x in v: den=den*x.denominator//gcd(den,x.denominator)
    v=[int(x*den) for x in v]
    g=0
    for x in v: g=gcd(g,abs(x))
    if g: v=[x//g for x in v]
    # fix sign: make first nonzero positive
    for x in v:
        if x!=0:
            if x<0: v=[-y for y in v]
            break
    return v

print("========== STRUCTURE ==========")
ok_u=structural(build(U),U,"PST-009-U")
ok_s=structural(build(S),S,"PST-009-S")

print()
print("========== BOOLEAN MODEL COUNTS (brute force, 512 assignments) ==========")
su=count_models(build(U)); ss=count_models(build(S))
print(f"  N(A_U) = {len(su)}   (paper claims 0)  {'PASS' if len(su)==0 else 'FAIL'}")
print(f"  N(A_S) = {len(ss)}   (paper claims 1)  {'PASS' if len(ss)==1 else 'FAIL'}")
if len(ss)==1:
    w=ss[0]
    print(f"  witness = {w}  vs paper (0,0,0,0,0,1,1,0,1): {'PASS' if w==(0,0,0,0,0,1,1,0,1) else 'FAIL'}")

print()
print("========== CHAR POLY OF B = A*A^T (Newton, exact) ==========")
AU,AS=build(U),build(S)
BU=matmul(AU,[list(r) for r in zip(*AU)]); BS=matmul(AS,[list(r) for r in zip(*AS)])
cu=charpoly(BU); cs=charpoly(BS)
claimed=[0,648,-3609,7791,-8373,4871,-1591,289,-27,1]  # z^0..z^9
print(f"  charpoly_U == charpoly_S : {'PASS' if cu==cs else 'FAIL'}")
print(f"  == paper z9-27z8+289z7-1591z6+4871z5-8373z4+7791z3-3609z2+648z : {'PASS' if cu==claimed else 'FAIL'}")
print(f"  U: {cu}")
print(f"  S: {cs}")
# factorization cross-check: z(z-1)(z-3)(z-9)(z^2-6z+3)(z^3-8z^2+17z-8)
f=poly_mul([0,1],[-1,1]); f=poly_mul(f,[-3,1]); f=poly_mul(f,[-9,1])
f=poly_mul(f,[3,-6,1]); f=poly_mul(f,[-8,17,-8,1])
print(f"  factorized form == claimed : {'PASS' if f==claimed else 'FAIL'}")

print()
print("========== NAMED 8x8 MINORS (determinantal divisor d8) ==========")
def minor_del(A,dr,dc):
    return [[A[r][c] for c in range(9) if c!=dc] for r in range(9) if r!=dr]
mU=det_frac(minor_del(AU,0,2))   # delete row 1, col 3 (1-based)
mS=det_frac(minor_del(AS,1,0))   # delete row 2, col 1
print(f"  det(A_U minus r1,c3) = {mU}  (paper: +1)  {'PASS' if mU==1 else 'FAIL'}")
print(f"  det(A_S minus r2,c1) = {mS}  (paper: -1)  {'PASS' if mS==-1 else 'FAIL'}")
print(f"  => d8=1 => Smith factors all 1, rank 8 over EVERY field: {'PASS' if mU==1 and mS==-1 else 'FAIL'}")

print()
print("========== RATIONAL KERNELS (Theorem 4) ==========")
vU=kernel_Q(AU); vS=kernel_Q(AS)
pu=(2,2,-1,-1,-1,-1,2,-4,2); ps=(-1,-1,-1,-1,-1,2,2,-1,2)
def prop(v,p):
    if v is None: return False
    # proportional? ratios constant for nonzero coords
    nz=[(a,b) for a,b in zip(v,p) if b!=0]
    if any(b==0 for b in p if True) is False and not nz: return False
    if not nz: return False
    r0=Fraction(nz[0][0],nz[0][1])
    return all(Fraction(a,b)==r0 for a,b in nz) and all(b!=0 or a==0 for a,b in zip(v,p))
print(f"  v_U computed: {vU}")
print(f"  prop to paper (2,2,-1,-1,-1,-1,2,-4,2): {'PASS' if prop(vU,pu) else 'FAIL'}")
print(f"  v_S computed: {vS}")
print(f"  prop to paper (-1,-1,-1,-1,-1,2,2,-1,2): {'PASS' if prop(vS,ps) else 'FAIL'}")
def thm4(v):
    # exists t (rational, may be NEGATIVE): every coord in {2t,-t}
    # original session bug: only tested positive a -> failed on sign-normalized kernels
    nz=[x for x in v if x!=0]
    if not nz: return False,None
    cand={Fraction(x,2) for x in nz} | {Fraction(-x) for x in nz}
    for t in cand:
        if all(x==2*t or x==-t for x in v): return True,t
    return False,None
t4u=thm4(vU); t4s=thm4(vS)
print(f"  U fails criterion (must FAIL): {'PASS' if not t4u[0] else 'FAIL'}   coords distinct: {len(set(vU))}")
print(f"  S satisfies criterion (must PASS; t rational sign-free): {'PASS' if t4s[0] else 'FAIL'}   t={t4s[1]}")

print()
print("========== F2 KERNEL WEIGHT ENUMERATORS ==========")
def f2kernel(A):
    M=[row[:] for row in A]; n=9; piv=[]; r=0
    for c in range(n):
        p=None
        for rr in range(r,9):
            if M[rr][c]&1: p=rr; break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        for rr in range(9):
            if rr!=r and M[rr][c]&1:
                M[rr]=[(a^b) for a,b in zip(M[rr],M[r])]
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for f0 in free:
        v=[0]*n; v[f0]=1
        for i,c in enumerate(piv):
            if M[i][f0]&1: v[c]=1
        basis.append(v)
    return basis
def wt_enum(A):
    basis=f2kernel(A)
    from collections import Counter
    cnt=Counter()
    for mask in range(1<<len(basis)):
        v=[0]*9
        for i,b in enumerate(basis):
            if mask>>i&1:
                for j in range(9): v[j]^=b[j]
        cnt[sum(v)]+=1
    return dict(cnt)
eu,es=wt_enum(AU),wt_enum(AS)
print(f"  U: {eu}  (paper: {{0:1, 4:1}} = 1+z^4)  {'PASS' if eu=={0:1,4:1} else 'FAIL'}")
print(f"  S: {es}  (paper: {{0:1, 6:1}} = 1+z^6)  {'PASS' if es=={0:1,6:1} else 'FAIL'}")

print()
print("========== MINIMUM UNSAT CORE OF U ==========")
def sat_subset(A,idxs):
    for bits in itertools.product([0,1],repeat=9):
        if all(sum(A[r][j] for j in range(9) if bits[j])==1 for r in idxs): return True
    return False
core=[1,2,3,5,6,7]  # 1-based {2,3,4,6,7,8}; original session mistranscribed as [1,2,3,4,6,7]  # 0-based for clauses {2,3,4,6,7,8} (1-based)
core_sat=sat_subset(AU,core)
all5=all(sat_subset(AU,list(c)) for c in itertools.combinations(range(9),5))
print(f"  6-clause core {{2,3,4,6,7,8}} UNSAT: {'PASS' if not core_sat else 'FAIL'}")
print(f"  every 5-subset SAT (so core is minimum): {'PASS' if all5 else 'FAIL'}")

print()
print("========== VERDICT ==========")
checks=[ok_u,ok_s,len(su)==0,len(ss)==1,cu==cs,cu==claimed,f==claimed,mU==1,mS==-1,
        prop(vU,pu),prop(vS,ps),not t4u[0],t4s[0],
        eu=={0:1,4:1},es=={0:1,6:1},not core_sat,all5]
print(f"  {sum(checks)}/{len(checks)} checks PASSED")
print("  ALL CLAIMS VERIFIED INDEPENDENTLY" if all(checks) else "  *** SOMETHING FAILED — SEE ABOVE ***")
