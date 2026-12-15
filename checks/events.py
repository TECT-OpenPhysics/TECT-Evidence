"""Exact rational tests for two local event detectors. Frequencies are inputs."""
from fractions import Fraction as F
import json

def need(ok, what):
    if not ok:
        raise ArithmeticError(what)

def atan_bounds(q):
    # Alternating decreasing series at 1/q.
    lo = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(12))
    return lo, lo+F(1,25*q**25)

def run():
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    pi0,pi1 = 16*a-4*d,16*b-4*c
    minfreq = F(".38")
    amplitude = F(".09")
    radius = F(".00001")
    motion = F(".000001")
    error0 = 50*radius/amplitude
    error1 = (25*radius+50*motion)/(amplitude*minfreq)
    need(max(error0,error1) < F(".01"), "fixed probe budget")
    slope = F(".59")
    displacement = 2500
    need(50/(amplitude*minfreq*slope)<displacement, "time per angle")
    # Assumed angular frequencies, each with absolute tolerance 1.1e-8.
    # For the last case both readings have the very same frequency.
    bands = [
        ("late","0.387259665","0.392929041",".20",".202",".23409",".23411","1.064"),
        ("early","0.388556488","0.386692249",".34",".35","-.0780","-.0779","1.843"),
        ("common","0.387259665","0.387259665",".34",".35","0","0","1.843"),
    ]
    rows=[]
    for name,*params in bands:
        f,g,e,window,left,right,err=map(F,params)
        tol=F("0.000000011")
        need(min(f,g)-tol>minfreq and max(f,g)+tol<F(".40"),"band")
        need(window-window**3/6>e and 1-window**2/2-e>slope,"simple events")
        need(2*window/minfreq<err,"arrival bound")
        if name=="common":
            need(f==g and left==right==0,"same index")
            n=None
        else:
            x=1/(f+tol)-1/(g-tol)
            y=1/(f-tol)-1/(g+tol)
            values=[2*pi*z for pi in [pi0,pi1] for z in [x,y]]
            need(left<min(values)<=max(values)<right and left*right>0,"signed time")
            n=int(err/min(abs(left),abs(right)))+1
            need(n*min(abs(left),abs(right))>err,"finite test")
        rows.append(dict(case=name,lag_per_event=params[4:6],uniform_arrival_bound=params[6],
                         sufficient_index=n))
    # A phase error bounded by one sine amplitude can destroy the events.
    # sin(t)+1 has its only zero at the minimum, with zero slope.
    need(1-F(1)-F(1,3)**2/2 < 0,"large error must fail the slope criterion")
    return dict(cases=rows,max_time_per_angle=displacement,
                scope="Conditional event inequalities only. No preparation or physical calibration.")

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
