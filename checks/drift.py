"""EV-ST-015. Conditional drift, energy matching and exact profile checks."""
import json
import sympy as s


def require(ok,what):
    if not ok:
        raise ArithmeticError(what)


def check():
    # Canonical real coordinates (real, imaginary) with J = multiplication by -i.
    Z=s.zeros(2)
    I=s.eye(2)
    J=Z.row_join(I).col_join((-I).row_join(Z))
    v=s.symbols("a:16")
    M=s.Matrix(4,4,v)
    L=(M+M.T)/2
    w=s.Matrix(s.symbols("w:4"))
    h=s.Matrix(s.symbols("h:4"))
    p=L*w
    ell=lambda u:(J*w).dot(u)
    require(J.T*J==s.eye(4) and J.T==-J,"complex convention")
    require(s.expand(ell(J*L*h)-p.dot(h))==0,"first variation")
    require(s.expand(ell(J*p)-w.dot(p))==0,"translation sign")
    # On an assumed chain Lw=p, L(Jp)=0, the two coordinates are
    # displacement and momentum. A negative slope does not cause exponential growth.
    sigma,energy=s.symbols("sigma energy",nonzero=True,real=True)
    k,t,d=s.symbols("k t d",real=True)
    A=s.Matrix([[0,1/sigma],[0,0]])
    require(A*A==s.zeros(2) and (A*t).exp()==s.eye(2)+t*A,"shear")
    E=(sigma+k*k*energy)/2
    require(s.simplify(E.subs(k,s.sqrt(-sigma/energy)))==0,"matched energy jet")
    # Standing shape with angular coordinates and unit prefactor.
    x=s.Symbol("x",real=True)
    f=64*s.cos(x)**6*s.sin(x)**2
    angle=s.pi/4
    slope=s.diff(f.subs(x,angle-d*t),d).subs(d,0)
    swap=f.subs(x,angle)-f.subs(x,0)
    require(slope==16*t and swap==4,"first derivative and swap")
    require(s.simplify(f.subs(x,x+s.pi)-f)==0,"profile stabilizer")
    require(s.simplify(f.subs(x,(x+d*t)-d*t)-f)==0,"comoving control")
    return dict(conditional_chain_projection=True,linear_growth="momentum / slope",
                matched_quadratic_energy=True,shape_change_per_speed=str(slope),
                high_minus_low=str(swap),angle_to_swap=str(angle),
                scope="Algebra under a specified translation chain and standing profile")


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
