"""Finite consistency checks for CORRELATIONS.  No solver output is a proof."""
import numpy as np
from scipy.linalg import block_diag
import cvxpy as cp
import itertools as it

def solve(program):
    val=program.solve(solver='CLARABEL',tol_gap_abs=2.e-9,tol_gap_rel=2.e-9,tol_feas=2.e-9)
    assert program.status in ('optimal','optimal_inaccurate')
    assert np.isfinite(val)
    return float(val)
def incidence(n,edges):
    A=np.zeros((len(edges),n))
    for j,(a,b) in enumerate(edges):A[j,a]=1;A[j,b]=-1
    return A
def direct(e,c,A):
    # The support in the primal objective via a trace multiplier.
    # Zero radii are absent from the covariance support.
    U=np.flatnonzero(e)
    n=len(e);m=len(U)
    if m==0:return 0.,0.
    bounds=np.outer(e[U],e[U])*c[np.ix_(U,U)]
    f=cp.Variable(n)
    Y=cp.Variable((m+1,m+1),symmetric=True)
    cost=Y[0,0]+cp.sum(cp.multiply(bounds,cp.abs(Y[1:,1:])))
    cond=[Y>>0,2*Y[0,1:]==f[U]]
    glob=solve(cp.Problem(cp.Minimize(cost),cond+[f==1]))
    loc=solve(cp.Problem(cp.Minimize(cost+cp.norm(A@f)),cond+[f[0]==1,0<=f,f<=1]))
    return glob,loc

def flow(e,c,A):
    U=np.flatnonzero(e)
    n=len(e);m=len(U)
    if m==0:return 0.,0.
    bounds=np.outer(e[U],e[U])*c[np.ix_(U,U)]
    W=cp.Variable((m+1,m+1),symmetric=True)
    G=W[1:,1:]
    cond=[W>>0,W[0,0]==1,cp.diag(G)==e[U]**2,cp.abs(G)<=bounds]
    glob=solve(cp.Problem(cp.Maximize(cp.sum(G)),cond))
    y=cp.Variable(len(A));a=cp.Variable()
    rhs=A.T@y+np.eye(n)[:,U]@W[0,1:]
    eq=[cp.norm(y)<=1,rhs==a*np.eye(n)[0]]
    loc=solve(cp.Problem(cp.Maximize(a),cond+eq))
    vals=W.value
    assert np.linalg.eigvalsh(vals).min()>-3e-7
    assert abs(np.linalg.norm(y.value))<=1+2e-7
    assert np.max(abs(rhs.value-loc*np.eye(n)[0]))<2e-7
    return np.sqrt(max(glob,0)),loc


def graph_tests():
    cases=[]
    for n in (2,3,6,9):
        A=incidence(n,[(i,i+1)for i in range(n-1)])
        e=np.full(n,.4)
        for c in [np.eye(n),np.ones((n,n)),1/(1+abs(np.subtract.outer(np.arange(n),np.arange(n))))]:
            cases.append((e,c,A,None))
    ind=np.array([[1,1,1],[1,1,0],[1,0,1.]])
    star=incidence(3,[(0,1),(0,2)])
    cases.append((np.full(3,.7),ind,star,[.7*(1+np.sqrt(2))]*2))
    cases.append((np.array([.1,.8]),np.array([[1,.34],[.34,1.]]),incidence(2,[(0,1)]),
                  [np.sqrt(.01+.64+2*.08*.34)]*2))
    cases.append((np.array([0.,0.,.5,1.]),np.eye(4),incidence(4,[(0,1),(2,3)]),[np.sqrt(1.25),0.]))
    cases.append((np.zeros(4),np.eye(4),incidence(4,[(0,1),(2,3)]),[0.,0.]))
    rng=np.random.default_rng(567702)
    for n in (4,5,7,10):
        for j in range(3):
            edges=[i for i in it.combinations(range(n),2) if rng.random()<.3 or i[1]-i[0]==1]
            c=np.triu(rng.choice([0.,.2,.5,.8,1.],size=(n,n)),1)
            cases.append((rng.uniform(.1,.9,n),c+c.T+np.eye(n),incidence(n,edges),None))
    worst=0.
    for i,(e,c,A,truth) in enumerate(cases):
        u=np.asarray(direct(e,c,A))
        v=np.asarray(flow(e,c,A))
        error=np.max(abs(u-v))
        if truth is not None:error=max(error,np.max(abs(u-truth)))
        worst=max(worst,error)
        assert error<3.e-6,(i,u,v,error)
    print('PASS',len(cases),'direct vs flow pairs, worst discrepancy',worst,flush=True)


def hyperplane(direction,weights):
    origin=np.sum(weights[:,None]*direction,axis=0)
    origin/=np.linalg.norm(origin)
    points=np.vstack((origin,direction))
    breaks=np.arctan2(points[:,1],points[:,0])
    angles=np.sort(np.r_[0.,(breaks+np.pi/2)%(2*np.pi),(breaks-np.pi/2)%(2*np.pi),2*np.pi])
    mass=np.diff(angles)/(2*np.pi)
    mid=(angles[:-1]+angles[1:])/2
    values=np.sign(points@np.stack((np.cos(mid),np.sin(mid))))
    keep=mass>1e-15
    mass=mass[keep];values=values[:,keep]
    z=values[0]
    x=direction@origin
    b=np.array([q/(2/np.pi*np.arcsin(q)) if abs(q)>1e-12 else np.pi/2 for q in x])
    y=weights[:,None]*b[:,None]*values[1:]
    s=weights*x
    residual=y-s[:,None]*z
    target=2/np.pi*np.arcsin(np.clip(direction@direction.T,-1,1))
    np.fill_diagonal(target,1.)
    assert np.allclose((values[1:]*mass)@values[1:].T,target,atol=1e-12,rtol=1e-12)
    assert np.linalg.norm(residual@(mass*z))<2.e-14
    assert np.linalg.norm(y@mass)<2.e-14
    return s,y,residual,mass

def spin_test():
    from functools import reduce
    def tensor(*x):
        return reduce(np.kron,x)
    E=np.eye(2)
    A=np.diag([1.,-1.]);Y=np.array([[0.,-1j],[1j,0.]])
    directions=np.array([[1.,0.],[.6,.8],[0.,1.]])
    e=np.array([.17,.23,.25])
    c=np.abs(directions@directions.T)
    s,y,r,w=hyperplane(directions,e)
    den=np.linalg.norm(np.sum(e[:,None]*directions,axis=0))
    assert abs(s.sum()-den)<1.e-14
    g=np.array([s[1]+s[2],s[2]])/4
    assert np.linalg.norm(g)<.25
    def T(x):return np.array([[0.,1.],[x**2,0.]])
    def state(sign):
        return tensor(*[np.array([1.,x*sign])/np.sqrt(1+x**2) for x in g])
    m=len(w);R=np.eye(m)
    psi=tensor(np.r_[state(+1),state(-1)]/np.sqrt(2),np.sqrt(w))
    flows=[tensor(E,T(g[0]),E,R),tensor(E,E,T(g[1]),R)]
    Z=tensor(A,E,E,R)
    mark=tensor(Y,E,E,R)
    add=[tensor(E,E,E,np.diag(u/4))for u in r]
    C=[den/4*Z-flows[0]+add[0],flows[0]-flows[1]+add[1],flows[1]+add[2]]
    assert np.linalg.norm(sum(C)-sum(C).T)<1e-13
    responses=np.stack([x@psi for x in C])
    assert np.linalg.norm(responses@psi)<1e-13
    target=(y*w)@y.T/16
    gram=responses@responses.T
    assert np.linalg.norm(gram-target)<1e-13
    cap=np.sqrt(np.diag(gram))
    assert np.all(abs(gram)<=c*np.outer(cap,cap)+2.e-14)
    assert abs(gram[0,2])<1e-14
    n=len(psi);I=np.eye(n);zeros=np.zeros_like(I)
    v=np.r_[psi,0*psi];scale=.15
    def opnorm(x):
        return np.linalg.norm(x,ord=2)
    max_leak=0.
    for j,b in enumerate(C):
        row=[np.hstack((b,I)),np.hstack((b,-I))]
        projectors=[L.T@np.linalg.solve(L@L.T,L) for L in row]+[block_diag(zeros,I)]
        coeff=[scale*.5*np.vstack((L,np.zeros_like(L))) for L in row]+[scale*block_diag(zeros,b)]
        assert sum(map(opnorm,coeff))<=1.
        for p in projectors:
            assert np.linalg.norm(p@p-p)+np.linalg.norm(p-p.T)<2.e-12 and np.trace(p)>.5
            max_leak=max(max_leak,np.linalg.norm(p@v)/e[j])
        rows=[b1@p for b1,p in zip(coeff,projectors)]
        assert np.linalg.norm(sum(rows)-scale*block_diag(b,b))<1.e-12
        assert np.linalg.norm((rows[0]-rows[1])@v)<1.e-13
    assert max_leak<=1
    t=1.65
    assert t*den<1
    H=scale*sum(C)
    evolved=np.exp(-1j*t*np.diag(H))*psi
    assert np.linalg.norm(H-np.diag(np.diag(H)))<1e-15
    beta=np.prod((1-g**2)/(1+g**2))
    signal=np.vdot(evolved,mark@evolved).real
    assert abs(signal-beta*np.sin(2*t*scale*den/4))<1.e-13
    print('PASS spin, flags, zero correlations. Leakage / cap',round(max_leak,8),
          'local change',round(signal,9),'records',m)
    for t in (.001,.125,1.,16.,500.):
        a=den
        coeff=.055*min(t,1/a)
        loss=1-abs(np.dot(w,np.exp(1j*coeff*y.sum(axis=0))))**2
        assert .0001*min(1,(t*a)**2) <= loss <= min(1,(t*a)**2)
    print('PASS global loss in five time regimes')


def signed_test():
    rng=np.random.default_rng(637701)
    low=1.
    for n in (3,5,7):
        A=incidence(n,[(i,i+1) for i in range(n-1)])
        signs=np.array(list(it.product((-1,1),repeat=n-1)),float)
        signs=np.c_[np.ones(len(signs)),signs]
        for trial in range(2):
            e=rng.uniform(.15,.8,n)
            c=(np.eye(n) if trial==0 else np.exp(-.6*abs(np.subtract.outer(np.arange(n),np.arange(n)))))
            _,a0=flow(e,c,A)
            for factor in (.3,1.15):
                delta=factor*a0
                W=cp.Variable((n+1,n+1),symmetric=True)
                G=W[1:,1:]
                y=cp.Variable(len(A));a=cp.Variable()
                cons=[W>>0,W[0,0]==1,cp.diag(G)<=e**2,cp.norm(y)<=1,
                      A.T@y+W[0,1:]==a*np.eye(n)[0],
                      cp.sum(cp.multiply(signs@G,signs),axis=1)<=delta**2]
                for i,j in it.combinations(range(n),2):
                    if c[i,j]==0:
                        cons.append(G[i,j]==0)
                    else:
                        cons.append(cp.SOC(G[i,i]+G[j,j],cp.hstack([G[i,i]-G[j,j],2*G[i,j]/c[i,j]])))
                loc=solve(cp.Problem(cp.Maximize(a),cons))
                low=min(low,loc/min(delta,a0))
                assert min(delta,a0)/4-1e-7<=loc<=min(delta,a0)+1e-6
                assert np.linalg.eigvalsh(W.value).min()>-2e-7
    print('PASS localized SDP with all signed constraints, 12 cases, minimum ratio',round(low,4))
    # Test the two Schur-power inequalities on exactly low-rank input arrays.
    worst=0.
    for n in (2,5,8):
        eps=np.array(list(it.product((-1.,1.),repeat=n)))
        for trial in range(60):
            u=rng.normal(size=(n,1+trial%4));u/=np.linalg.norm(u,axis=1)[:,None]
            d=rng.uniform(.01,1,n)
            G=(u@u.T)*np.outer(d,d)
            budget=np.max(np.sum((eps@G)*eps,axis=1))
            theta=np.clip(u@u.T,-1,1)
            np.fill_diagonal(theta,1.)
            H=(2/np.pi)*np.arcsin(theta)
            Q=H/np.where(theta==0.,1.,theta);Q[theta==0]=2/np.pi
            assert np.linalg.eigvalsh(Q).min()>-1e-7
            b=rng.uniform(1,np.pi/2,n)
            val=np.sum(Q*G*np.outer(b,b))
            assert val <= (np.pi/2)**3*budget+2e-10
            worst=max(worst,val/budget)
    print('PASS 180 signed sum bounds, largest ratio',round(worst,5))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    graph_tests()
    spin_test()
    signed_test()
