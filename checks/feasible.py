"""Exact algebra for conditional local feasibility, EV-MA-005."""
from fractions import Fraction as F
import json

# Reported finite-certificate inputs; not separately solved by this program.
OLD = {6: ("-0.010840309650712", "-0.010840309650711"),
       7: ("-0.090839469723939", "-0.090839469723938")}
Q = F(43,432)
BETA = F(1,100)
GAP = F(1,1000)
QS = ((-2,-2),(-2,0),(0,-2))


def require(ok, label):
    if not ok:
        raise ValueError(label)


def bounds(values):
    return [str(x) for x in values]


def component_check(K, interval):
    L = 2*K-2
    labels = ((0,2*K,2*K),(0,2*K,2),(0,2,2*K))
    for (a,b),(x,y,z) in zip(QS, labels):
        require(max(abs(x),abs(y),abs(z))<=2*K,"reservoir labels")
        require(a+F(2,L)*(y-2)==b+F(2,L)*(z-2)==0,"symbolic cancellation")
    # Independent exact norm-weight example, not actual negative eigenvectors.
    a=(F(7,3),F(5,4),F(11,5))
    b=(F(1,3),F(1,4),F(6,5))
    rows=[]
    for q,r,s in zip(QS,a,b):
        for sign,weight in ((1,r),(-1,s)):
            for k in (-1,1):
                rows.append((1,k,1+sign*q[0],1+sign*q[1],weight/2))
    for r,s,(x,y,z) in zip(a,b,labels):
        rows.append((2,x,y,z,F(2,L)*(r-s)))
    totals=[sum((F(row[i],2)*row[4] for row in rows),F(0)) for i in range(4)]
    require(totals[1]==0 and totals[0]==totals[2]==totals[3],"momentum balance")
    u=F(1,10000)
    scale2=1-u*totals[0]/Q
    combined=[scale2*c+u*d for c,d in zip((Q,F(0),Q,Q),totals)]
    require(scale2>0 and combined==[Q,F(0),Q,Q],"exact four levels")
    lo,hi=map(F,interval)
    require(lo<hi<0,"old tilt control")
    bare=(lo+F(1,50)*2*L,hi+F(1,50)*2*L)
    excess=tuple(h/(2*L)-BETA for h in bare)
    require(excess[0]>0,"strict compensation excess")
    return {"K":K,"L":L,"normal_gap":str(GAP),
            "high_modes":[list(n) for n in labels],
            "norm2_per_imbalance":str(F(2,L)),
            "exact_Q_px_py_pz":bounds(combined),
            "bare_high_diagonal_interval":bounds(bare),
            "excess_over_tilt_interval":bounds(excess)}


if __name__=="__main__":
    print(json.dumps([component_check(k,OLD[k]) for k in (6,7)],sort_keys=True,indent=2))
