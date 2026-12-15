"""Two translated Fourier packets with disjoint labels and opposite center zeros."""
from fractions import Fraction
from itertools import product
from math import comb
import json


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def mul(x,y):
    out={}
    for k,a in x.items():
        for l,b in y.items():
            out[k+l]=out.get(k+l,0)+a*b
    return {k:v for k,v in out.items() if v}


def conj(x):
    return {-k:a.conjugate() for k,a in x.items()}


def at(x,center):
    return sum((1 if center==0 or k%2==0 else -1)*a for k,a in x.items())


def packets():
    u={3+k:comb(3,k) for k in range(4)}
    v={-k:(-1)**k*a for k,a in u.items()}
    return u,v


def run():
    # Gaussian integer arithmetic. All intermediate products and sums are
    # exactly represented, since their absolute values are below 16**4.
    u,v=packets()
    norm=mul(conj(u),u)[0]
    M=at(u,0)
    need(norm==20 and M==8 and not set(u)&set(v),"disjoint labels")
    need(at(v,0)==at(u,1)==0 and at(v,1)==M,"opposite nodes")
    rows=[]
    for x,y in product((1,1j),repeat=2):
        a={**{k:x*c for k,c in u.items()},**{k:y*c for k,c in v.items()}}
        p=mul(conj(a),a)
        raw=mul(p,a)
        cut={k:c for k,c in raw.items() if abs(k)<=6}
        quartic=mul(p,p)[0]
        need(p[0]==2*norm and quartic==1928,"moments")
        need(at(raw,0)==M**3*x and at(raw,1)==M**3*y,"uncut centers")
        need(at(cut,0)==462*x+20*y and at(cut,1)==462*y+20*x,"cross terms")
        rows.append([int(z) for w in (at(cut,0),at(cut,1)) for z in (w.real,w.imag)])
    need(rows[0][2:]==[482,0] and rows[2][2:]==[462,20],"remote change")
    return dict(norm_squared=norm,center=M,pair_power=2,
                pair_fourth=str(Fraction(int(quartic.real),norm**2)),
                autocorrelation=[mul(conj(u),u)[k] for k in range(4)],
                projected_centers=rows,
                remote_per_center=str(Fraction(rows[2][-1],norm*M)),
                scope="Direct finite Fourier calculation. No actuator or time law.")


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
