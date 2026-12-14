"""Standalone algebra for the polar-loop and matched-energy notes.
Python 3.12 and SymPy 1.14. No network requests or external files.
"""
import json
import sympy as S
from sympy import I, Matrix, Rational as R, diag, eye, sqrt, symbols


def verify(test, label):
    if not test:
        raise ValueError(label)


def polar_witness():
    # Independent graph construction at d=sqrt(3). This test concerns
    # geometry only and does not use the small-amplitude reservoir.
    z0, a, b, c = [Matrix(z)*sqrt(3) for z in ((0,0), (1,0), (0,1), (0,I))]
    def frame(z):
        normal = diag(*(1/sqrt(1+S.Abs(z[j])**2) for j in range(2)))
        return eye(2).col_join(-z.H)*normal  # sparse rays on the axes
    frames = [frame(z) for z in (z0,a,b,c)]
    for z,F in zip((z0,a,b,c),frames):
        verify(F.H*F == eye(2) and F.H*z.col_join(Matrix([1])) == S.zeros(2,1), "frame")
    X = Matrix([[4,3],[-3,4]])/5
    Y = Matrix([[4,-3*I],[-3*I,4]])/5
    links = {(0,1):eye(2),(1,2):X,(2,0):eye(2),(1,3):Y,(3,0):eye(2)}
    for (x,y),U in links.items():
        M = frames[x].H*frames[y]
        H = U.H*M
        verify(U.H*U == eye(2) and H==H.H and H[0,0]>0 and H.det()>0, "positive polar root")
    g = [diag(I,1),eye(2),Matrix([[0,1],[1,0]]),diag(1,-I)]
    for j,Z in [(2,X),(3,Y)]:
        loop = eye(2)
        for x,y in ((0,1),(1,j),(j,0)):
            loop = loop*g[x].H*links[x,y]*g[y]
        verify(loop==g[0].H*Z*g[0],"change of endpoint frames")
    comm = (X*Y-Y*X)
    D = S.simplify(S.trace(comm.H*comm)/4)
    half = S.simplify(S.trace(X*Y*X.H*Y.H)/2)
    verify(half==R(463,625) and D==1-half and D>0,"commutator")
    return {"half_trace":str(half),"D":str(D)}


def paired_profiles():
    # In three formal Fourier variables, integration is constant-term
    # extraction. A linear change of angles is never used to discard modes.
    x,y,z = symbols("x y z", nonzero=True)
    def mean(poly):
        return S.expand(poly).coeff(x,0).coeff(y,0).coeff(z,0)
    def sine(v):
        return (v-1/v)/(2*I)
    X,Y,Z = map(sine,(x,y,z))
    a = x*y*z
    f = sine(a**2)
    L = -X**2+(I*Y-Z+4*Y*Z)**2
    N = mean(X**2+Y**2+(-Z+4*Y*Z)**2)
    verify(N==R(11,2) and mean(L)==R(7,2),"Hermitian and bilinear means")
    verify(all(f.subs({x:j,y:k,z:l})==0 for j,k,l in
               [(1,1,1),(I,1,1),(1,I,1),(1,1,I)]),"corner samples")
    d = symbols("d",positive=True)
    r2 = 1+d**2*mean(f**2)
    rows = []
    for s in (-1,1):
        m = 1+s*d*f
        fourth = sum(S.binomial(4,n)*(s*d)**n*mean(f**n) for n in range(5))
        mixed = mean(m*(1+d**2*L/a**2))
        rows.append((mean(m**2), fourth, mixed))
    verify(rows[0][:2]==rows[1][:2]==(r2,1+3*d**2+3*d**4/8),"both self terms")
    verify(r2==1+d**2/2 and rows[0][2]==1+7*I*d**3/4 and
           rows[1][2]==S.conjugate(rows[0][2]),"matched interaction energy")
    verify(mean((a**2+a**(-2))*L/(2*a**2))==R(7,4),"cosine control")
    U,J,T,B,A = symbols("U J T B A",real=True)
    r = sqrt(r2)
    p = 1/((1+N*d**2)*r)
    velocity = Matrix([[U+(J+s*d*T)/r for s in (-1,1)],[-B*p*d**3,B*p*d**3]])
    det = velocity.det()
    verify(S.simplify(det-2*B*p*d**3*(U+J/r))==0 and det.diff(T)==0,"row cancellation")
    # Use an abstract nondegeneracy input. No Hamiltonian slope is fitted.
    test = det.subs({U:d**8*(A-J),J:d**8*J}, simultaneous=True)
    verify(S.series(test,d,0,12).removeO().expand()==2*A*B*d**11,"conditional coefficient")
    return {"order_norm":str(N),"bilinear_mean":str(mean(L)),
            "fourth_numerator":str(rows[0][1]),"pairing_minus":str(rows[0][2]),
            "pairing_plus":str(rows[1][2]),"conditional_degree_11":"2*A*B"}


if __name__=="__main__":
    print(json.dumps({"geometry":polar_witness(),"transfer":paired_profiles(),
                      "scope":"Exact identities. The common loop slope is an assumption."},
                     indent=2,sort_keys=True))
