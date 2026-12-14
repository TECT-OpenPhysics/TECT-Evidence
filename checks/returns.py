"""Conditional certificate for EV-ST-013. Standard library, Python 3.12.
The inputs are interval hypotheses on a return spectrum, not field equations.
"""
from array import array
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path
import json


def require(ok,what):
    if not ok:
        raise ArithmeticError(what)


def grid_gap(phases, scale, radius=5, error=1):
    # Enumerate each integer vector with l1 norm <= radius exactly once.
    # Sorting in buckets keeps memory below that of a full Python-int list.
    bins = [array("Q") for _ in range(64)]
    def visit(j,r,x):
        t = x % scale
        bins[(64*t)//scale].append(t)
        if r:
            for i in range(j,len(phases)):
                for h in range(1,r+1):
                    y = h*phases[i]
                    visit(i+1,r-h,x+y)
                    visit(i+1,r-h,x-y)
    visit(0,radius,0)
    count = sum(map(len,bins))
    expected = sum(2**j*comb(len(phases),j)*comb(radius,j) for j in range(radius+1))
    require(count==expected,"signed vector inventory")
    gap, last = scale, -scale
    for bucket in bins:
        for x in sorted(bucket):
            gap = min(gap,x-last)
            last = x
    gap = min(gap,scale-last)  # the first residue is zero
    require(gap>2*radius*error,"unresolved frequency relation")
    return count,gap,gap-2*radius*error


def samples(rows,q,w,limit):
    # Exact integer complex powers with a separate disk error for the true units.
    out=[]
    p=[(1,0)]*len(rows)
    for n in range(limit+1):
        total,err = 0,F(0)
        for i,row in enumerate(rows):
            x,y=row["unit"]
            a,b=row["weight"]
            u,v=p[i]
            total+=a*u-b*v
            p[i]=u*x-v*y,u*y+v*x
            # |lambda|=1. For n*2/q < 1/2 the geometric bound is <= 4 n/q.
            require(4*n<q,"power error")
            err+=F(2,w)+F(abs(a)+abs(b),w)*F(4*n,q)
        mid=F(total,w*q**n)
        lo,hi=mid-err,mid+err
        digits=10**8
        out.append([int(lo*digits//1),int(-(-hi*digits//1))])
    return out


def analyze(data):
    q,w=data["turn_scale"],data["weight_scale"]
    groups=data["groups"]
    require(data["component_error_in_last_units"]==1 and q==10**17 and w==10**12,"grids")
    require({k:len(v) for k,v in groups.items()}==dict(zip("12345pq",[8,8,5,5,1,1,1])),"blocks")
    require(data["tail_multiplicity"]==4,"tail count")
    turns=[r["turn"] for block in groups.values() for r in block]
    require(all(type(x) is int and -q<2*x<q for x in turns),"angles")
    count,gap,lower=grid_gap(turns,q)
    rows=groups["1"]
    def chord(x,err):
        a=x%q
        result=F(4*(min(a,q-a)-err),q)
        require(result>0,"geometric denominator")
        return result
    def modulus(pair):
        a,b=pair
        t=isqrt(a*a+b*b)
        return F(t-2,w),F(t+3,w)
    weights=[modulus(r["weight"]) for r in rows]
    t=[r["turn"] for r in rows]
    A=sum(hi for lo,hi in weights)
    B=sum(2*hi/chord(x,1) for x,(lo,hi) in zip(t,weights))
    require(min(lo for lo,hi in weights)>0,"positive weight brackets")
    low=sum(lo*lo for lo,hi in weights)/2
    high=sum(hi*hi for lo,hi in weights)/2
    C=F(0)
    for i,(x,(_,a)) in enumerate(zip(t,weights)):
        for j,(y,(_,b)) in enumerate(zip(t,weights)):
            C+=a*b/chord(x+y,2)
            if i!=j:
                C+=a*b/chord(x-y,2)
    # The same bounds hold for arbitrary independent phase shifts of the weights.
    length=32768
    threshold=20
    require(A<268 and low-C/length>268*threshold+(268-threshold)*B/length,"window sign test")
    table=samples(rows,q,w,116)
    for i,(x,y) in enumerate(table[1:115],1):
        require((x>0 if i%2 else y<0),"alternation")
    require(table[115][1]<0 and table[116][1]<0,"break alternation")
    require(table[0][0]<=0<=table[0][1] and table[1][0]>233*10**8 and
            table[2][1]<-67*10**8 and all(a*b>0 for a,b in table[1:]),"early events")
    ceil=lambda x:int(-(-x//1))
    return dict(dimension_groups=len(turns),vectors=count,minimum_grid_gap=gap,
                certified_turn_gap_units=lower,nonresonance_order=10,
                envelope_ceiling=ceil(A),sum_ceiling=ceil(B),
                mean_square=[int(low),ceil(high)],squared_sum_error_ceiling=ceil(C),
                window=length,opposite_threshold=threshold,table_scale=10**8,coefficients=table[:33],
                alternating_through=114, later={str(i):table[i] for i in [114,115,116]})


if __name__=="__main__":
    inputs=json.loads(Path(__file__).with_name("turns.json").read_bytes())
    print(json.dumps(analyze(inputs),indent=2,sort_keys=True))
