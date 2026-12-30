"""EV-MA-016. Exact polynomial and interval checks, conditional on supplied boxes."""
from collections import Counter, defaultdict
from itertools import product
from math import prod
import json

# Open intervals, common denominator 10^9. These are inputs to this excerpt.
boxes={
    "a":[393478742,393478743],"b":[393396094,393396095],
    "r":[1755923,1755924],"E":[36425220086,36425220087],
    "O":[30914392810,30914392811],"direct":[60385236417,60385236418],
    "static":[-4113860113,-4113860112],"osc":[420892810,420892811],
    "phase":[10647343781,10647343782]
}


def check(ok):
    if not ok:
        raise ArithmeticError("endpoint control")


def key(word):
    return "".join(sorted(word))


def polynomial():
    # Rows give order, temporal indices (a,b), the factor, and its multiplicity.
    # For a monomial the transverse offset is (index_a-index_b)*q.
    field=[(0,0,0,"g",1),(1,1,0,"x",1),(1,-1,0,"y",1),
           (1,0,1,"u",1),(1,0,-1,"v",1),(2,0,0,"U",1),
           (2,1,1,"P",1),(2,-1,-1,"N",1)]
    bar=[(n,-a,-b,c,m) for n,a,b,c,m in field]
    # g is the background, U static, P and N are the two mixed components.
    out=defaultdict(Counter)
    for xx in product(field,field,bar):
        n,a,b=map(sum,list(zip(*xx))[:3])
        if n in (2,3) and abs(a-b)<=1 and max(t[0] for t in xx)<n:
            out[n,a,b][key(t[3] for t in xx)]+=prod(t[4] for t in xx)
    for n,a,b in list(out):
        if n==3 and abs(a)+abs(b)==1:
            label={(1,0):"x",(-1,0):"y",(0,1):"u",(0,-1):"v"}[a,b]
            out[n,a,b][key(label+"d")]-=2
    check({(a,b) for n,a,b in out if n==3}==
          {(1,0),(-1,0),(0,1),(0,-1),(2,1),(-2,-1),(1,2),(-1,-2)})
    def force(i,j,k,l,p,n):
        r=Counter()
        for value,word in [(-2,"d"+i),(4,"gU"+i),(2,"gU"+j),(2,"g"+p+k),
                           (2,"g"+p+l),(2,"g"+n+l),(1,i*3),(2,i+j*2),
                           (2,i+k*2),(2,i+l*2),(2,j+k+l)]:
            r[key(word)]+=value
        return r
    check(force(*"xyuvPN")==out[3,1,0] and force(*"yxvuNP")==out[3,-1,0])
    check(force(*"uvxyPN")==out[3,0,1] and force(*"vuyxNP")==out[3,0,-1])
    scalar=Counter()
    for a,b,c in [(1,0,"x"),(-1,0,"y"),(0,1,"u"),(0,-1,"v")]:
        for word,value in out[3,a,b].items():
            scalar[key(word+c)]+=value
    expect=Counter()
    for z in "xyuv":
        expect[z*4]=1
        expect[key("d"+z*2)]=-2
    for i,j in product("xyuv",repeat=2):
        if i<j:
            expect[key(i*2+j*2)]=4
    expect[key("xyuv")]=8
    for a,z,items in [(0,"U",("xx","xy","yy","uu","uv","vv")),
                      (1,"P",("xu","xv","yu")),(-1,"N",("yv","yu","xv"))]:
        source=Counter({key("g"+q):2 for q in items})
        check(source==out[2,a,a])
        for word,value in source.items():
            expect[key(word+z)]+=2*value
    check(scalar==expect)
    # Reversing both sine components reverses the angular reading only.
    check(all(sum(w.count(j) for j in "uvPN")%2==0 for w in scalar))
    return len(scalar)


def run():
    for sign in (-1,1):
        check(abs(1+sign*20)>15 and abs(2+sign*20)<=30 and abs(2+sign*40)>30)
    def add(*names):
        return [sum(boxes[k][i] for k in names) for i in range(2)]
    a,b=boxes["a"],boxes["b"]
    check(a[0]>b[1]>0 and min(2*b[0]+a[0],2*a[0]+b[0])>a[1])
    d=add("E","O")
    alt=add("direct","static","osc","phase")
    check(max(d[0],alt[0])<min(d[1],alt[1]))
    stripped=add("direct","static","osc")
    check(stripped[1]<d[0])
    sine=[-2*boxes["r"][i]*d[i] for i in (1,0)]
    check(-237*10**15<sine[0]<sine[1]<-236*10**15)
    # Integral of -omega*t*cos(omega*t) divided by T gives
    # -sin(omega*T) + (1-cos(omega*T))/(omega*T).
    return dict(terms=polynomial(),omega=add("a","b"),shift=d,scalar=alt,
                linear_denominator=10**9,sine=sine,sine_denominator=10**18,
                quarter_turn="negative",three_quarter_turn="positive")


if __name__=="__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
