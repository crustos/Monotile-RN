"""
m2_first_order.py -- model_v2, T4: the source of the lapse to first order in dJ, from uniform runs: <D_q n_q*> / (<|n_q|^2> D), D violated bonds for each cube.
"""
import sys,json; sys.path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)) + "/")
import numpy as np, m2_towers as T, multiprocessing as mp
def one(a):
    J,s=a
    r=T.simulate(16,16,64,J,1.,2000,12000,2,seed=100+s,mu=T.right_mu(J,1.,code="closed"),code="closed")
    n,u=r["n"],r["u"]; d=u.sum()/n.sum()
    fn,fu=np.fft.fft2(n),np.fft.fft2(u); w=2-2*np.cos(2*np.pi*np.arange(16)/16); h=np.round(w[:,None]+w[None],8); qs=np.unique(h)[1:9]
    c=(fu*fn.conj()).real; p=abs(fn)**2
    # share of the average cost per layer that a change of height really carries, by wave shell, in 20 blocks
    return J,s,d,qs.tolist(),[[float(c[b][:,h==q].mean()/p[b][:,h==q].mean()/d) for q in qs] for b in np.array_split(np.arange(len(n)),20)]
if __name__=="__main__":
    T.lib("closed")
    with mp.get_context("fork").Pool(2) as pool: R=pool.map(one,[(J,s) for s in (1,2) for J in (1.5,2.8)],chunksize=1)
    json.dump([dict(zip(("J","seed","D","q2","ratio"),r)) for r in R],open(__import__("os").path.dirname(__import__("os").path.abspath(__file__)) + "/"+"results_source_first_order.json","w"))
