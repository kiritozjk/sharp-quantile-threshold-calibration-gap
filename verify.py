"""Rational witness and global cancellation checks. Python 3 standard library."""
from fractions import Fraction as F
from itertools import product
def check(ok,msg):
    if not ok: raise ArithmeticError(msg)
def witness(K,a,kappa,reverse):
    rho=a/(1-a); delta=min(a,1-a)*(1-kappa)/2
    height=kappa*(1-a)
    slopes=(F(0),height/(a-delta),-height/(1-delta-a))
    eta=min(1+x for x in slopes)
    eta=min(eta,min(1-rho*x for x in slopes))
    check(eta>0,'strict slopes')
    # Cutoff: zero through K+1, ramp width B, plateau width 1, ramp down.
    B=2*K*max(height,rho*height)/eta+1
    L=K+2*B+3
    check(K*max(height,rho*height)/B<eta/2,'cutoff margin')
    def r(v):
        if v<=delta or v>=1-delta:return F(0)
        return height*(v-delta)/(a-delta) if v<=a else height*(1-delta-v)/(1-delta-a)
    def chi(t):
        return max(F(0),min(F(1),(t-K-1)/B,(L-1-t)/B))
    if reverse:
        scales=(F(1),K); pi=(K*a/(K*a+1-a),(1-a)/(K*a+1-a))
    else:
        scales=(K,F(1)); pi=(a,1-a)
    def means(v,t):
        pairs=[(p,s,v+chi(t)*c*r(v)) for p,s,c in zip(pi,scales,(F(1),-rho))
               if 0<t-s*v<L]
        if not pairs:return None
        check(all(0<=g<=1 for p,s,g in pairs),'valid conditional probabilities')
        C=sum(p*g for p,s,g in pairs)/sum(p for p,s,g in pairs)
        T=sum(p*s*g for p,s,g in pairs)/sum(p*s for p,s,g in pairs)
        return C,T
    # Independent CDF breakpoint evaluation: uniform forecast base, piecewise
    # quadratic true CDF along t. Positivity also follows from derivative bound.
    def G(m,s,c,t):
        v=min(F(1),max(F(0),(t-m)/s))
        return v+chi(t)*c*r(v)
    for m,s,c in product((F(0),K,L/2,L),scales,(F(1),-rho)):
        breaks=sorted(set([m,m+s,m+s*delta,m+s*a,m+s*(1-delta),K+1,K+1+B,L-1-B,L-1]))
        vals=[G(m,s,c,t) for t in breaks]
        check(vals[0]==0 and vals[-1]==1 and vals==sorted(vals),'CDF breakpoints')
    n=0
    for v,t in product([F(i,20) for i in range(1,20)]+[a],
                       [F(0),F(1,2),K/2,K+1,K+1+B/2,K+1+B,L-1-B,L-1,L+K/2,L+K]):
        out=means(v,t)
        if out is None: continue
        C,T=out
        check((T if reverse else C)==v,'global cancellation')
        b=C if reverse else T
        check(v/(v+K*(1-v))<=b<=K*v/(K*v+1-v),'pointwise odds bound')
        n+=1
    C,T=means(a,K+1+B)
    gap=(C if reverse else T)-a
    check(gap==kappa*(K*a/(K*a+1-a)-a),'sharp witness')
    return gap,n
if __name__=='__main__':
    n=0; cases=0
    for k,a,kappa,rev in product([F(2),F(4),F(9),F(81),F(9801)],
                                [F(1,10),F(1,3),F(1,2),F(4,5)],
                                [F(1,2),F(9,10),F(99,100)],(False,True)):
        gap,c=witness(k,a,kappa,rev); n+=c; cases+=1
    check(witness(F(81),F(1,10),F(99,100),False)[0]==F(99,125),'81 scale witness')
    for j in [2,3,9,99,999]:
        a=F(1,j+1); K=F(j*j); kappa=F(99,100)
        for rev in [False,True]:
            gap,_=witness(K,a,kappa,rev)
            check(gap==kappa*F(j-1,j+1),'maximal gap formula')
    print('PASS:',cases,'rational construction cases;',n,'interior fibre checks')
    print('K=81, nominal probability 1/10: exact gap 99/125 in both directions')
    print('Sharp limiting maximum checked at five square scale ratios.')
