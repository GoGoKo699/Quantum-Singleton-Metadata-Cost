#!/usr/bin/env python3
"""Ten pure flag Bloch vectors, unrestricted per-syndrome POVMs.
Inner dual active sets match a primal optimal POVM; outer numerical
multistart L-BFGS-B does not certify global optimality.
Dependencies: numpy, scipy.
"""
import itertools,numpy as np
import argparse, json
from collections import Counter
gens=['XZZXI','IXZZX','XIXZZ','ZXIXZ']; log=['XXXXX','ZZZZZ']
def symp(a,b):return sum(x!='I' and y!='I' and x!=y for x,y in zip(a,b))%2
pairs=list(itertools.combinations(range(5),2)); cnt=np.zeros((16,4,10),dtype=int)
for k,(i,j) in enumerate(pairs):
 for a,b in itertools.product('IXYZ',repeat=2):
  s=['I']*5;s[i]=a;s[j]=b
  synd=sum(symp(s,x)<<l for l,x in enumerate(gens)); ll=sum(symp(s,x)<<l for l,x in enumerate(log))
  cnt[synd,ll,k]+=1
assert cnt.sum()==160 and np.all(cnt.sum(axis=1)==1)

from scipy.optimize import minimize
idx=[]
for s in [1,2,3,5,6]:
 a=cnt[s]; a=a[np.argsort(-a.sum(1),kind='stable')]
 idx.append(a)
group=np.array(idx)
assert np.all(group.sum(axis=2)==[4,2,2,2])
def canonical(a):
    return tuple(sorted(map(tuple,a)))
assert set(canonical(a) for a in group)==set(canonical(a) for a in cnt[1:])
assert all(sum(canonical(a)==canonical(b) for b in cnt[1:])==3 for a in group)

# Exact integer identities for the analytic global 17/32 upper bound.
D=group[:,0,None,:]-group[:,1:,:]
A3=D.sum(axis=1)
E3=(3*D-A3[:,None,:]).reshape(15,10)
assert np.array_equal(A3@A3.T,48*np.eye(5,dtype=int)-6*np.ones((5,5),dtype=int))
assert np.array_equal(A3@E3.T,np.zeros((5,15),dtype=int))
K=E3.T@E3
assert np.array_equal(K@K,36*K) and K.trace()==5*36
def solve(Q):
    A=Q[0]
    b=Q[1:]-A
    ds=np.linalg.norm(b,axis=-1); tol=2e-8
    if max(ds)<=2+tol:
      return 4.,np.zeros((4,3)),np.array([1.,0.,0.,0.]),A
    # start with largest distance; test 2 outcome.
    j=np.argmax(ds)
    R=(ds[j]-2)/2; u=R*b[j]/ds[j]
    if np.all(np.linalg.norm(b-u,axis=-1)<=R+2+tol):
      n=b[j]/ds[j];g=np.zeros((4,3));g[0]=-n/2;g[j+1]=n/2
      m=np.zeros(4);m[0]=m[j+1]=.5
      return R+4,g,m,A+u
    # compute 3 or 4 outcome.
    for k in (2,3):
      for js in itertools.combinations(range(3),k):
        bs=b[list(js)]; h=(np.sum(bs**2,1)-4)/2
        M=bs@bs.T
        try: p,q=np.linalg.solve(M,np.stack([h,np.ones(k)],axis=-1)).T@bs
        except np.linalg.LinAlgError:continue
        aa=4*q@q-1;bb=-4*p@q;cc=p@p; disc=bb*bb-4*aa*cc
        if abs(aa)<1e-12:
          roots=[] if abs(bb)<1e-12 else [-cc/bb]
        elif disc>=-1e-10:
          disc=max(0.,disc)
          roots=[(-bb-np.sqrt(disc))/(2*aa),(-bb+np.sqrt(disc))/(2*aa)]
        else:continue
        for R in sorted(roots):
          if R<=0:continue
          u=p-2*R*q
          if abs(np.linalg.norm(u)-R)>tol:continue
          if np.any(np.linalg.norm(b-u,axis=-1)>R+2+tol):continue
          inds=[0]+[j+1 for j in js]
          ns=(Q[inds]-A-u)/np.array([R]+[R+2]*k)[:,None]
          ms=np.linalg.lstsq(np.vstack([np.ones(k+1),ns.T]),[1,0,0,0],rcond=None)[0]
          if np.min(ms)<-tol or np.linalg.norm(ms@ns)>tol:continue
          g=np.zeros((4,3));g[inds]=ms[:,None]*ns
          m=np.zeros(4);m[inds]=ms
          return R+4,g,m,A+u
    print('FAILED',Q);raise ValueError('solve')

def calc(r,verbose=False):
    q=group@r
    t=0;G=np.zeros((10,3));ms=[]
    for i in range(5):
      v,g,m,u=solve(q[i])
      assert np.min(m-np.linalg.norm(g,axis=-1))>=-5e-8
      assert abs(m.sum()-1)<5e-8 and np.linalg.norm(g.sum(axis=0))<5e-8
      assert np.all(np.array([4,2,2,2])+np.linalg.norm(q[i]-u,axis=-1)<=v+5e-8)
      assert abs(v-(m@np.array([4,2,2,2])+np.sum(g*q[i])))<8e-8
      t+=v;G+=group[i].T@g;ms.append(m)
      if verbose:print(i,'value',v,'outcome weights',m)
    return (10+3*t)/160,3*G/160,np.array(ms)

def f(x):
    r=x.reshape((10,3));norms=np.linalg.norm(r,axis=1,keepdims=True);r=r/norms
    val,g,m=calc(r)
    grad=(g-r*np.sum(r*g,axis=1,keepdims=True))/norms
    return -val,-grad.ravel()

if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--starts',type=int,default=100)
 parser.add_argument('--seed',type=int,default=730127)
 parser.add_argument('--json')
 args=parser.parse_args()
 th=np.pi/5*np.array([0,3,1,4,6,9,7,2,5,8])
 r0=np.stack([np.cos(th),np.sin(th),np.zeros(10)],axis=-1)
 fixed,_,m0=calc(r0)
 assert abs(fixed-(47+9*np.sqrt(5))/128)<1e-12
 assert np.all(np.count_nonzero(m0>1e-7,axis=1)==2)
 rng=np.random.default_rng(args.seed)
 best=fixed;bestr=r0.copy();random_best=0.
 counts=Counter();success=0;maxres=0.
 for i in range(args.starts):
    r=rng.normal(size=(10,3))
    opt=minimize(f,r.ravel(),method='L-BFGS-B',jac=True,
      options={'maxiter':350,'gtol':1e-10,'ftol':1e-14})
    success+=int(opt.success)
    r=opt.x.reshape((10,3));r/=np.linalg.norm(r,axis=1,keepdims=True)
    val,g,m=calc(r)
    maxres=max(maxres,np.max(np.abs(g-r*np.sum(r*g,axis=1,keepdims=True))))
    counts[tuple(np.count_nonzero(m>1e-7,axis=1))]+=1
    random_best=max(random_best,val)
    if val>best+1e-12:best=val;bestr=r.copy()
 out={'seed':args.seed,'random_starts':args.starts,'optimizer_successes':success,
      'maximum_final_tangent_gradient':maxres,'best_random_fidelity':random_best,
      'best_including_given_angles':best,'best_bloch_vectors':bestr.tolist(),
      'given_angle_fidelity':fixed,
      'given_angle_outcome_counts_by_syndrome_class':np.count_nonzero(m0>1e-7,axis=1).tolist(),
      'analytic_global_upper_bound':17/32,
      'endpoint_support_counts_by_syndrome_class':{str(k):v for k,v in sorted(counts.items())}}
 print(json.dumps(out,indent=2))
 if args.json:
    with open(args.json,'w') as fp:json.dump(out,fp,indent=2);fp.write('\n')
