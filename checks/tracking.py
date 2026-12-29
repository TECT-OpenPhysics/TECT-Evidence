"""EV-MA-013. Conditional arithmetic for the lifted texture position."""
from fractions import Fraction as F
import json

# Signed center witnesses use the grid 1e-18. The global minima are inputs.
rows=[
    (0,1432719,(-103688863247147243952,-103688863247148885075,2),
     (2420155408191707082544,2420541667239309139171,-386264236186634002,10)),
    (2,1589352,(-152300614982032733037,-152300614981318989871,9),
     (1358972701858179561970,1358586229187047391328,386479901820295705,11))]
def need(b,what):
    if not b:
        raise ArithmeticError(what)

def slack(*r):
    z=abs(r[0]-sum(r[1:-1]))-r[-1]
    need(z>0,"unresolved interval")
    return z

def rejected(f):
    try:
        f()
    except ArithmeticError:
        return
    raise ArithmeticError("bad input accepted")

def run():
    # h = 2e + s. Half-shift sign is (-1)^(e+1), reflection sign (-1)^s.
    choices=[]
    for h in range(4):
        for k in range(4):
            match=(h//2+k//2)%2==0 and (h+k)%2==1
            need(match==((h^k)==1)==((2^h^k)==3),"sector")
            if match:
                choices.append([h,k])
    candidates=[(slack(*p),slack(*t)) for _,_,p,t in rows]
    pair=min(v[0] for v in candidates)
    forced=min(v[1] for v in candidates)
    need(pair==1641121 and forced==5188584577365,"margins")
    rejected(lambda:slack(10**18,10**18,9))
    rejected(lambda:slack(23,11,9,3))
    rejected(lambda:slack(-40,-10,-30,0))
    R=F(1,10**23)
    amp=F("5.64e-10")
    lip=F("7.5")
    need(F(".45")+F(".64")*11+173*11*R<lip,"wedge")
    change=F(".00061")
    need((2*F(".00004")+lip*R)*lip<change,"detector")
    need(F("5.6486e-10")-change*R>amp and change/(2*amp)<550000,"lift")
    # The example has sqrt(3/2) times |s| as its leading displacement.
    s=F(1,10**27)
    q=F(43,432)
    need(F(3,2)+s*s/q**2<4 and 1-s*s*(1/q+15400000)>0,"probe")
    b=631000
    need(F("1.45")*16+F("2.26")*3*91100<b,"quadratic")
    e=333*10**11
    need(68*b+F("2.26")*(147*10**11+31*b)<e,"chart error")
    prim=194*10**17
    need(F(5,3)*F(11,2)**2*b*10**18/pair<prim,"primitive")
    cubic=224*10**23
    need(e+2*prim*576014<cubic,"remainder")
    G=F(22000,7)
    need(2*s*G<R,"window")
    c4=438*10**41
    tau=2*F(".07")**5/(3*c4)*(F(1,110**3)-F(1,220**3))
    safe=F("1.68e-56")
    need(safe<tau<F("1.69e-56"),"exit comparison")
    drift=F(8,3)*(2*550000*R+2*prim*R**2+cubic*G**3*safe)
    need(drift<F("3e-17"),"length bound")
    count=sum(r[1] for r in rows)
    return dict(sectors=choices,slacks=candidates,pairs=count,forced=count*76,
                angular_primitive="1.94e19",cubic_error="2.24e25",
                time_prefactor="1.68e-56",length_limit="3e-17",rejections=3)

if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
