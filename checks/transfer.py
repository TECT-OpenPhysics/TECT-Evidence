"""Conditional two-frequency identities. No trajectory integration or physical units."""
import json
import sympy as S


def need(ok, name):
    if not ok:
        raise ArithmeticError(name)


def run():
    c,s,a,b,x,y,L,M = S.symbols("c s a b x y L M", real=True)
    i = S.I
    H = S.Matrix([[1,1],[1,-1]])
    mix = S.simplify(H*S.diag(c-i*s,c+i*s)*H.inv())
    swap = S.Matrix([[0,1],[1,0]])
    need(mix == c*S.eye(2)-i*s*swap,"transfer")
    need(mix.subs({c:0,s:1}) == -i*swap, "exchange at half a beat")
    need(S.simplify(mix.H*mix) == (c*c+s*s)*S.eye(2), "norm")
    # Aligned sites. Linear gains normalized to one. L,M are the
    # differences of self and cross profile responses between sites.
    diff = L*(x**3+y**3)+M*(x*y**2+y*x**2)
    rowdet = S.factor(diff.diff(y)-diff.diff(x))
    imagdet = S.factor(L*y*y+M*x*x-L*x*x-M*y*y)
    rank = S.factor(rowdet*imagdet)
    need(S.simplify(rank-(L-M)*(3*L-M)*(x*x-y*y)**2) == 0,"rank")
    need(rank.subs(y,x) == 0 and rank.subs(M,L) == 0,"rank losses")
    # Compare two conjugate preparations in local coordinates.
    u = S.Matrix([1,(1+i)/2])
    z = H.inv()*u
    powers = [S.expand(t*t.conjugate()) for t in z]
    imbalance = S.simplify(powers[0]-powers[1])
    need(H*z.conjugate() == u.conjugate() and imbalance == S.Rational(1,2),"two preparations")
    f = S.expand((mix*u)[0])
    g = S.expand((mix*u.conjugate())[0])
    ratio = S.expand(f*g.conjugate())
    need(ratio == c*c+i*s*s/2,"relative phase")
    need(S.arg(ratio.subs({c:0,s:1})) == S.pi/2,"late phase")
    jump = S.simplify(4*imbalance*S.im(z[0]))
    early = S.simplify(S.im(ratio).subs(s,imbalance/2))
    need(jump == S.Rational(1,2) and early == S.Rational(1,32),"early coefficients")
    # Under a frequency splitting C*(a^2-b^2), the possible loss of
    # positive phase speed stays finite as amplitudes coalesce.
    penalty = S.cancel((a*a-b*b)*b/(a-b))
    need(S.simplify(penalty-b*(a+b)) == 0,"small divisor")
    need(mix.subs({c:1,s:0}) == S.eye(2), "no splitting")
    return dict(initial_rank=2*H.rank(), transfer=str(mix[0,1]), aligned_determinant=str(rank),
                powers=list(map(str,powers)), relative_product=str(ratio), late_phase="pi/2",
                acceleration_factor=str(jump), early_time_factor=str(-early),
                cancellation=str(penalty),
                scope="Exact signal identities only. No existence, model input, apparatus or calibration check.")


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
