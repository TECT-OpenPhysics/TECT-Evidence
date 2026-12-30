"""EV-MA-018. Exact controls and arithmetic conditional on the supplied bounds."""
from fractions import Fraction as F
from itertools import product
import json


def require(ok):
    if not ok:
        raise ArithmeticError("EV-MA-018 check")


def control(b):
    # F=(cos u, cos 3u), B given by sine amplitudes on those axes.
    # a and -i*c are Laurent coefficients. Suppress the common kappa^2.
    a={k:(F(abs(k)==1,2),F(abs(k)==3,2)) for k in (-3,-1,1,3)}
    c={s*k:tuple(F(s*v,2) for v in pair) for k,pair in b.items() for s in (-1,1)}
    def wedge(f,g):
        return f[0]*g[1]-f[1]*g[0]
    w,h={},{}
    for j in a:
        for k in a:
            w[j+k]=w.get(j+k,0)+k*wedge(a[j],a[k])
        for k in c:
            h[j+k]=h.get(j+k,0)+(k-j)*wedge(a[j],c[k])
    d=-sum(v*w.get(2-j,0) for j,v in w.items())
    n=-sum(v*h.get(2-j,0) for j,v in w.items())
    require(d==1)
    return n/d


def run():
    cases=[{}, {1:(1,0),3:(0,3)}, {5:(0,1)}, {1:(2,0),3:(0,6),5:(0,-1)}]
    controls=[control(b) for b in cases]
    require(controls==[0,1,2,0])
    # Unit indices in the two phases. Offset is i-j and reflection is (-1)^j.
    lines=[(1,0),(-1,0),(0,1),(0,-1)]
    labels=set()
    for seq in product(lines,repeat=4):
        i,j=map(sum,zip(*seq))
        if i==j:
            labels.add((j,"odd" if j%2 else "even"))
    require(sorted(labels)==[(-2,"even"),(-1,"odd"),(0,"even"),(1,"odd"),(2,"even")])

    # Supplied open intervals in units of 10^-12 and 10^-11 respectively.
    chart=[3511847644,3511847645]
    density=[14436935651,14436935652]
    a,b=[F(n,10**12) for n in chart]
    l,h=[F(n,10**11) for n in density]
    def enclose(lo,hi,d):
        return [int(lo*d),int(hi*d)+1]
    gain=enclose(l/b,h/a,10**5)
    shape=enclose(l-b,h-a,10**9)
    require(gain==[4110923,4110924] and shape==[140857508,140857509])
    # Bounds supplied for the two inverse norms, reduced zero gap and phase shift.
    require(33*136*F(1,10**242)<F(1,2) and 80*6*10**9<10**12)
    # Factor out K=10^120 exp(T), with A^2 <= K, A^3 <= 10^15 K.
    d=7*10**17
    h4=3*10**23*4*10**17*4+16*10**37
    err=(10**23*(10**15+48*d+3*4*10**17*6)+352*10**37+
         1280*10**50+4096*10**63)
    require(h4<10**42 and err<10**68)
    require(10**17*(10**14+6*10**7)+10**17<10**33)
    z=6*10**33+5*7*10**12*10**42+6*10**68
    require(z<10**70 and 1+6*48*10**23<10**26)
    axial=z+d+34*(4+6)
    require(axial<10**72)
    angular=(10**14+2*(7*2*10**19+48*2*10**36)+
             4*16*10**44/F("0.78")+352*10**44+1280*10**57+4096*10**70)
    require(angular<10**80)
    require(F("0.00061")/F("5.64e-10")<1100000)
    require(30/F("5.64e-10")+1100000**2<10**14)
    require(10**6*axial+4*10**14+angular<10**90)
    # K^2/10^30 times sigma^2 is at most 10^-32 on the entire window.
    require(2*l-2*F(1,10**32)-h*280**2*F(1,10**484)>F("0.288"))
    require(F(22,7)*(1/F("67.33")+F(1,10**242)/F("0.786"))<F(1,20))
    require(F(22,7)*68/F("0.786")<280)
    return dict(controls=list(map(int,controls)),labels=sorted(map(list,labels)),
                chart_pico=chart,density_1e11=density,deformation_nano=shape,
                gain_1e5=gain,angular_displacement_below="-0.288 s^2 at selected returns",
                relative_to_s_squared="error <= 1e-32",status="conditional arithmetic")


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
