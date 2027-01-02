"""
m2_source_corrected.py -- model_v2, T4: the comparison of m2_source.py with the source factor of m2_first_order.py put into the prediction.  results_source_corrected.json
"""
import json,os,numpy as np,m2_source as S
R=json.load(open(S.OUT)); R['uniform']+=R['uniform2']; R['disc']+=R['disc2']; F=json.load(open(os.path.join(S.HERE, 'results_source_first_order.json')))
out={}
for L,n0,J,d in ((16,64,1.5,.12),(16,128,1.5,.12),(16,64,2.8,.3)):
    p,C,_=S.stiffness(R['uniform'],J); D=S.disc(L)
    a=np.array([b for r in F if r['J']==J for b in r['ratio']]).mean(0); q=np.array(F[0]['q2']); al,be=np.polyfit(q,a,1)
    w=2-2*np.cos(2*np.pi*np.arange(L)/L); q2=w[:,None]+w[None]; q2[0,0]=1
    g=np.clip(np.interp(q2,q,a,right=None),0,1); g=np.where(q2>q[-1],np.clip(a[-1]+al*(q2-q[-1]),.4,1),g)
    E=np.fft.fft2(1.*D)*g; E[0,0]=0
    P=-np.fft.ifft2(E/(p[0]*q2+p[1]/n0+p[2]*q2**2)).real*(S.energy(J,d)-S.energy(J,-d))/2
    N={}
    for s in (1,-1):
        n=np.array([r['blocks'] for r in R['disc'] if r['job'][:4]==[L,n0,J,s*d]]); N[s]=n.mean(1)/n.mean((1,2,3))[:,None,None]-1
    o=(N[1]-N[-1])/2
    A={k:np.array([S.slope(y,P,m) for y in o]) for k,m in (('disc',D),('outside',~D))}
    out['%g_%d'%(J,n0)]={k:[v.mean(),v.std(ddof=1)/len(v)**.5] for k,v in A.items()}
    print(J,n0,'slope of factor %.3f'%al,{k:'%.3f(%.3f)'%tuple(v) for k,v in out['%g_%d'%(J,n0)].items()})
json.dump(out,open(os.path.join(S.HERE, 'results_source_corrected.json'),'w'))
