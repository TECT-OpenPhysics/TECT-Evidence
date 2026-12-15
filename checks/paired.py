"""EV-ST-020. Finite-field proof of a nonzero paired obstruction.
Uses the normalized slow equation in the note, not a simulation of EXCH.
"""
from collections import defaultdict
from itertools import product
from functools import lru_cache
from math import isqrt
import numpy as np

def need(value,label):
    if not value:
        raise ArithmeticError(label)

def plus(a,b):
    return tuple(i+j for i,j in zip(a,b))

def minus(a,b):
    return tuple(i-j for i,j in zip(a,b))

def add(A,k,v,p):
    A[k]=(A.get(k,0)+int(v))%p

def mul(A,B,p):
    C={}
    for a,u in A.items():
        for b,v in B.items():
            add(C,plus(a,b),u*v,p)
    return {x:y for x,y in C.items() if y}

target=(6,6,6,3,7,7,7)
pair=(0,1,2,3,2,1,0,4,5,6,6,5,4)
opposite=(6,5,4,3,2,1,0,12,11,10,9,8,7)
unit=[tuple(int(j==i) for j in range(13)) for i in range(13)]
zero=(0,)*13
def fast(a):
    return tuple(a[j]-a[opposite[j]] for j in (0,1,2,7,8,9))

def paired(a):
    need(not any(fast(a)) and not a[3]%2,"paired")
    return (a[0],a[1],a[2],a[3]//2,a[7],a[8],a[9])

def root(p):
    need(p%112==1 and all(p%i for i in range(2,isqrt(p)+1)),"split prime")
    for i in range(2,p):
        t=pow(i,(p-1)//112,p)
        if pow(t,56,p)!=1 and pow(t,16,p)!=1:
            return t
    raise ArithmeticError("root")

def monomial(x,a,p):
    v=1
    for c,d in zip(x,a):
        if d:v=v*pow(c,d,p)%p
    return v

def data(p,power):
    z=pow(root(p),power,p)
    need(pow(z,112,p)==1 and pow(z,56,p)!=1 and pow(z,16,p)!=1,"root order")
    halfi=pow(2*pow(z,28,p),-1,p)
    modes=[]
    A=[];B=[];K=[[0]*13 for i in range(13)]
    for n,sign in [(7,1),(6,-1)]:
        start=len(A)
        r=56//(n+1)
        scale=next(i for i in range(1,p) if ((n+1)*i*i-2)%p==0)
        for j in range(1,n+1):
            a=(pow(z,r*j,p)+pow(z,-r*j,p))%p
            u={2*k-n-1:scale*halfi*(pow(z,r*j*k,p)-pow(z,-r*j*k,p))%p for k in range(1,n+1)}
            need(all((u.get(k-2,0)+u.get(k+2,0)-a*v)%p==0 for k,v in u.items()),"path")
            b=sum(u.get(k+4,0)*v*2 for k,v in u.items())%p
            need((b*(n+1)-2-n*(a*a-2))%p==0,"second neighbor")
            modes.append(u)
            A.append(sign*a%p)
            B.append(sign*b%p)
        for i in range(start,start+n):
            for j in range(start,start+n):
                need(sum(v*modes[j][k] for k,v in modes[i].items())%p==int(i==j),"unit modes")
                K[i][j]=sum(sign*k*v*modes[j][k] for k,v in modes[i].items())%p
                need(i!=j or not K[i][i],"momentum diagonal")
    det=[2*B[i]%p for i in (0,1,2,3,7,8,9)]
    need(not sum(x*y for x,y in zip(det,target))%p,"trace")
    D=defaultdict(dict)
    for i in range(7):
        for j in range(7,13):
            for k,u in modes[i].items():
                for l,v in modes[j].items():
                    add(D[k-l],plus(unit[i],unit[j]),u*v,p)
    Q={}
    for k in D:
        for a,x in mul(D[k],D[-k],p).items():
            add(Q,a,x*(-3 if abs(k)<=6 else 1),p)
    W={}
    # Check denominators also where a numerator may reduce to zero.
    quartets=paired_count=0
    for i,j,k,l in product(range(7),range(7),range(7,13),range(7,13)):
        if i>j or k>l:continue
        h=plus(plus(unit[i],unit[j]),plus(unit[k],unit[l]))
        resonant=not any(fast(h))
        need(((A[i]+A[j]+A[k]+A[l])%p==0)==resonant,"fast modular collision")
        need(not resonant or not Q.get(h,0),"forbidden transfer")
        quartets+=1
        paired_count+=int(resonant)
    need(quartets==588 and paired_count==12,"quartet coverage")
    S={}
    for a,x in Q.items():
        if not x:continue
        need(any(fast(a)),"fast pure quartic")
        f=sum(u*v for u,v in zip(A,a))%p
        s=-x*pow(f,-1,p)%p
        S[a]=s
        for i,u in enumerate(a):
            if not u:continue
            for j,v in enumerate(K[i]):
                if v:add(W,plus(minus(a,unit[i]),unit[j]),s*u*v,p)
    W={k:x for k,x in W.items() if x}
    mean={}
    square={}
    for a,x in W.items():
        if not any(fast(a)):add(mean,paired(a),-x,p)
        for b,y in W.items():
            c=plus(a,b)
            if not any(fast(c)):add(square,paired(c),x*y*pow(2,-1,p),p)
    # L(S) on a monomial X^a contributes K_ij (1+center_i) a_pair(i) x_j/x_i.
    # Average pairs of such factors with zero total fast character.
    terms=[(i,j,minus(unit[j],unit[i]),(1+(i==3))*v) for i in range(13)
           for j,v in enumerate(K[i]) if v]
    kernels=[{},{}]
    for i,j,t,u in terms:
        for k,l,r,v in terms:
            a=plus(t,r)
            if any(fast(a)):continue
            need((i<7)==(k<7),"separated")
            g=int(i>=7)
            sh=paired(a)[4:] if g else paired(a)[:4]
            add(kernels[g],(pair[i]-4*g,pair[k]-4*g,sh),u*v*pow(2,-1,p),p)
    # A second contraction groups unordered wave pairs, then pairs each
    # harmonic with its opposite partner before multiplication.
    alt=[{},{}]
    for i in range(13):
        for j in range(i,13):
            t=K[opposite[i]][j]
            need(t==K[opposite[j]][i],"mirror kernel")
            if not t:continue
            g=int(i>=7)
            for u in (i,j):
                for v in (i,j):
                    shift=[0]*7
                    for a in (i,j):shift[pair[a]]+=1
                    for a in (u,v):shift[pair[a]]-=1
                    coef=t*t*(1+(u==3))*(1+(v==3))*pow(2*(1+(i==j))**2,-1,p)
                    add(alt[g],(pair[u]-4*g,pair[v]-4*g,tuple(shift[4:] if g else shift[:4])),coef,p)
    need(alt==kernels,"second quadratic contraction")
    # Check the polynomial shear in the unrotated Fourier basis.
    for t in [3,13]:
        x=[pow(t,i*i+1,p) for i in range(13)]
        ev=lambda pol,q:sum(v*monomial(q,a,p) for a,v in pol.items())%p
        field={k:sum(x[i]*m.get(k,0) for i,m in enumerate(modes))%p for k in range(-6,7)}
        d=defaultdict(int)
        for k in range(-6,7,2):
            for l in range(-5,6,2):d[k-l]+=field[k]*field[l]
        need(sum((-3 if abs(k)<=6 else 1)*v*d[-k] for k,v in d.items())%p==ev(Q,x),"transfer energy")
        for J,goal in [(K,ev(W,x)),(np.diag(A).tolist(),-ev(Q,x)%p)]:
            dx=[sum(v*w for v,w in zip(row,x))%p for row in J]
            values=[ev(S,[(v+r*w)%p for v,w in zip(x,dx)]) for r in (1,-1,2,-2)]
            a,b,c,e=values
            need((8*(a-b)-c+e-12*goal)%p==0,"directional shear")
    return det,mean,square,kernels

@lru_cache(None)
def group(g,k):
    return [a for a in product(*(range(r+1) for r in (target[4:] if g else target[:4]))) if sum(a)==k]
def valid(p,power):
    det,mean,square,kernels=data(p,power)
    bad=[]
    for k in range(1,21):
        for a in group(0,k):
            for b in group(1,k):
                if sum(x*y for x,y in zip(det,a+b))%p==0: bad.append(a+b)
    return det,mean,square,kernels,bad

def table(g,i,j,p,kernel):
    out={v:a for a,v in enumerate(group(g,i+j))}
    left=group(g,i)
    right=group(g,j)
    ids=[];raw=[]
    for a,x in enumerate(left):
        for b,y in enumerate(right):
            z=plus(x,y)
            if z in out:raw.append((out[z],a,b))
            weights={}
            for (k,l,sh),t in kernel.items():
                if x[k]*y[l]:
                    c=plus(z,sh)
                    if c in out:add(weights,out[c],x[k]*y[l]*t,p)
            ids.extend((c,a,b,w) for c,w in weights.items() if w)
    return raw,ids

def contract(U,V,L,R,shape,p):
    ans=np.zeros(shape,dtype=np.int64)
    if not L or not R:return ans
    # First sum unweighted columns at each pair of row indices.
    ix,ia,ib,iw=np.array(L,np.int64).T
    jx,ja,jb=np.array(sorted(R),np.int64).T
    keys,starts=np.unique(jx,return_index=True)
    n=0
    while n<len(ix):
        part=slice(n,n+1024)
        vals=U[ia[part,None],ja[None,:]]*V[ib[part,None],jb[None,:]]
        sums=np.add.reduceat(vals,starts,axis=1)%p
        np.add.at(ans,(ix[part,None],keys[None,:]),iw[part,None]*sums)
        n+=1024
    return ans%p

def slow(p,power,reverse=False):
    det,mean,square,kernels,bad=valid(p,power)
    need(not bad,"proper detunings")
    sizes=[[len(group(g,k)) for k in range(22)] for g in (0,1)]
    bound=max(1+len(t) for t in kernels)*max(sizes[0])**2*p**2
    need(bound<2**63,"int64 bound")
    layers={}
    checkpoints=[]
    for k in range(1,22):
        E,O=group(0,k),group(1,k)
        src=mean if k==1 else square if k==2 else {}
        Z=np.array([[src.get(a+b,0) for b in O] for a in E],np.int64)
        for i in (range(k-1,0,-1) if reverse else range(1,k//2+1)):
            j=k-i
            if i%2 and j%2:continue
            left,T=table(0,i,j,p,kernels[0])
            right,U=table(1,i,j,p,kernels[1])
            M,N=layers[i],layers[j]
            val=(contract(M,N,T,right,Z.shape,p)+contract(M.T,N.T,U,left,Z.T.shape,p).T)%p
            if k<=4:
                naive=np.zeros_like(Z)
                for c,a,b,w in T:
                    for d,e,f in right:
                        naive[c,d]+=w*M[a,e]*N[b,f]%p
                for c,a,b,w in U:
                    for d,e,f in left:
                        naive[d,c]+=w*M[e,a]*N[f,b]%p
                need(np.array_equal(val,naive%p),"contraction")
            Z=(Z+(1+int(not reverse and i!=j))*val)%p
        checkpoints.append([k,Z.size,int(np.count_nonzero(Z)),int(Z.sum())%p])
        if k<21:
            layers[k]=np.array([[(-int(Z[i,j])*pow(sum(x*y for x,y in zip(a+b,det)),-1,p))%p
                           for j,b in enumerate(O)] for i,a in enumerate(E)],np.int64)
    need(E==[target[:4]] and O==[target[4:]],"target")
    need(0<int(Z[0,0])<p,"zero modular obstruction")
    return dict(p=p,power=power,ordered=reverse,z=pow(root(p),power,p),detuning=det,
                stages=checkpoints,obstruction=int(Z[0,0]))

def certificate():
    return dict(scope="Paired polynomial only. Residues are not physical drift rates.",
                pairs=list(target),tests=[slow(50513,1),slow(50849,5,True)])

if __name__=="__main__":
    import json
    print(json.dumps(certificate(),indent=2,sort_keys=True))
