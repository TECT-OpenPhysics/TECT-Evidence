"""EV-ST-017. Conditional symbolic controls for the invariant-torus argument."""
import json
import sympy as s


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def check():
    z, y, a, b, omega = s.symbols("z y a b omega")
    # y denotes conjugate z and {z,y}=-i. Compute the Lie bracket directly.
    x=(z+y)/s.sqrt(2)
    H3=s.expand(a*x**3)
    F3=sum(s.I*coef*z**i*y**j/((i-j)*omega)
           for (i,j),coef in s.Poly(H3,z,y).terms())
    def bracket(u,v):
        return -s.I*(u.diff(z)*v.diff(y)-u.diff(y)*v.diff(z))
    require(s.expand(H3+bracket(omega*z*y,F3))==0,"elimination sign")
    K4=s.expand(b*x**4+bracket(H3,F3)/2)
    twist=2*K4.coeff(z,2).coeff(y,2)
    require(s.simplify(twist-(3*b-15*a*a/(2*omega)))==0,"quartic normalization")

    # Illustrative pair of characters. D is differentiation along the flow.
    u,v,f,g=s.symbols("u v f g",real=True)
    D=lambda p:f*p.diff(u)+g*p.diff(v)
    rhs=s.sin(2*u+v)+s.cos(u-3*v)
    primitive=-s.cos(2*u+v)/(2*f+g)+s.sin(u-3*v)/(f-3*g)
    require(s.simplify(rhs.subs(v,v+s.pi)+rhs)==0,"odd shift")
    require(s.simplify(D(primitive)-rhs)==0,"primitive")
    require(s.integrate(rhs,(v,0,2*s.pi))==0,"mean")
    # Radius and Diophantine threshold in original time.
    alpha=s.Rational(17,8)
    radius=s.Rational(1,2)
    small=3-alpha-radius
    frequency_lip=3-radius-alpha
    graph_lip=small+2-alpha
    residual=5-alpha
    require(min(small,frequency_lip,graph_lip)>0 and residual>2,"scaling")
    return dict(single_mode_twist=str(twist),odd_shift=True,zero_mean=True,
                smallness_power=str(small),parameter_lipschitz_power=str(frequency_lip),
                embedding_lipschitz_power=str(graph_lip),residual_primitive_power=str(residual),
                scope="Conditional normalization and Fourier controls. No model or KAM certificate.")


if __name__=="__main__":
    print(json.dumps(check(),indent=2,sort_keys=True))
