
FZ=ns7['FEATS']+['eccentricity']
def choose(T0,C0,feats,emax=.25,grid=((.5,1),(.6,.7),(.6,1),(.75,.5),(.75,.7),(.75,1),(1,.5),(1,.35),(1,.7)),ncs=(1,2,3,5),show=False):
    T=T0[T0.eccentricity<emax].dropna(subset=feats).reset_index(drop=True); C=C0[C0.eccentricity<emax].dropna(subset=feats).reset_index(drop=True); sc=T[feats].std().values; rows=[]; keep={}
    for cal,ti in grid:
        w=np.array([cal*(ti if f in('colour','abs_g','eccentricity') else 1) for f in feats]); a=C[feats].values/(sc*w); b=T[feats].values/(sc*w); idx=cKDTree(a).query_ball_point(b,1,p=np.inf); order=[sorted(ix,key=lambda j:np.abs(a[j]-b[i]).max()) for i,ix in enumerate(idx)]; no=np.array([len(o) for o in order])
        for nc in ncs:
            rng=np.random.default_rng(42); used=np.zeros(len(C),bool); pr=[]
            for k in range(nc):
                for i in np.lexsort((rng.random(len(T)),no)):
                    fr=next((j for j in order[i] if not used[j]),None)
                    if fr is not None: used[fr]=True; pr.append((i,fr))
            if len(pr)<40: continue
            pr=pd.DataFrame(pr,columns=['t','c']); g=pr.groupby('t').c.apply(lambda j:C[feats].values[j.values].mean(0)); t=T[feats].values[g.index]; bl=pd.Series(np.abs((np.array(list(g))-t).mean(0)/t.std(0)),feats)
            rows.append((len(g),len(pr),bl.max(),bl.idxmax(),cal,ti,nc)); keep[(cal,ti,nc)]=pr
    G=pd.DataFrame(rows,columns=['nB','nC','worst','trait','cal','tight','nc']).sort_values(['nB','nC'],ascending=False); return T,C,G,keep
z=lambda x:x[(x.dec>-28)&(x.phot_g_mean_mag>13.5)]
Bn=z(GA[GA.n_sigma_dark>2]); Cz=z(cn)
for nm,T0,C0 in (('fresh B vs fresh controls',Bn[~Bn.in_tess_test],Cz[~Cz.in_tess_test]),('fresh B vs ALL controls',Bn[~Bn.in_tess_test],Cz),('all B vs all controls',Bn,Cz),('all A vs all controls',z(GA),Cz)):
    T,C,G,_=choose(T0,C0,FZ,ncs=(1,2,3)); okk=G[G.worst<.1]; OI.append(f'{nm}: targets {len(T0)} -> round {len(T)}; controls {len(C0)} -> round {len(C)}; best balanced: {okk.iloc[0].to_dict() if len(okk) else None}'); OI.append(G.head(6).round(3).to_string())



def kep(t,P,e,T0,om,K):
    M=2*np.pi*((t-T0)/P%1); E=M.copy()
    for _ in range(30): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return K*(np.cos(f+om)+e*np.cos(om))
def test(nm,ep,P,e,K,m1,Ps,srange,N=300):
    t,v,s=[np.array(x,float) for x in zip(*ep)]; rng=np.random.default_rng(0); w=1/s**2; w=w/w.sum()
    MM=np.array([kep(t,P,e,T0,om,K*k) for T0 in np.linspace(0,P,80,endpoint=False) for om in np.linspace(0,2*np.pi,18,endpoint=False) for k in (.8,.9,1,1.1,1.2)])
    def c2(d): r=d-MM; r=r-(r*w).sum(1,keepdims=True); return ((r/s)**2).sum(1).min()
    def sim(mi):
        out=[]
        for _ in range(N):
            d=kep(t,P,e,rng.random()*P,rng.random()*6.28,K*rng.uniform(.9,1.1))+rng.normal(0,s)
            if mi: si=rng.uniform(*srange); d=d+212.9*mi*si/(m1+mi)**(2/3)*Ps**(-1/3)*np.sin(2*np.pi*t/Ps*rng.uniform(.98,1.02)+rng.random()*6.28)
            out.append(c2(d))
        return np.array(out)
    ob=c2(v); n0=sim(0); thr=max(np.quantile(n0,.99),ob); OL_.append(f'{nm}: {len(ep)} speeds, wide orbit alone fits with chi2 {ob:.1f} (normal up to {np.quantile(n0,.99):.1f}); a hidden inner star at the spin period would have shown up: '+', '.join(f'{mi} Sun {np.mean(sim(mi)>thr):.0%}' for mi in (.03,.05,.1,.2,.3)))
test('B 0.55d (APOGEE+LAMOST)',[(56345.828,34.33,1),(56353.818,38.43,1),(56402.683,34.58,1),(59280.7,21.71,4),(59308.6,35.40,4)],164.654,.123,17.1,.627,.551,(.8,1))
test('B 0.55d (APOGEE only)',[(56345.828,34.33,1),(56353.818,38.43,1),(56402.683,34.58,1)],164.654,.123,17.1,.627,.551,(.8,1))
test('A 3.06d',[(57923.730,3.96,.3),(57933.755,-1.94,.3),(57934.711,-2.52,.3),(59011.6,8.6,2),(56062.6,-5,5)],222.337,.435,15.67,.728,3.062,(.8,1))
test('A 4.33d',[(57397.567,37.67,.5),(57392.7,29,6),(57444.6,40,6),(58836.93,24.53,.5)],164.66,.131,7.65,.705,4.33,(.8,1))
test('B 1.17d',[(57784.523,40.38,1),(56293.6,40,4)],1314.4,.039,5.67,.695,1.175,(.7,1))
import itertools
from scipy.stats import norm
for nB,nC in ((120,157),(207,299),(506,742),(3264,3833)):
    OL_.append(f'power {nB}/{nC}: '+', '.join(f'{a:.1%} vs {b:.1%}: {norm.cdf((a-b)/np.sqrt(a*(1-a)/nB+b*(1-b)/nC)-1.96):.0%}' for a,b in ((.095,.038),(.0475,.019),(.029,.0145))))
# how many of the 506 are fresh / and abs_g range kept
T,C,G,keep=choose(Bn,Cz,FZ,ncs=(1,2,3)) if 'choose' in globals() else nsP['choose'](nsP['Bn'],nsP['Cz'],nsP['FZ'],ncs=(1,2,3))
g0=G[G.worst<.1].iloc[0]; pr=keep[(g0.cal,g0.tight,int(g0.nc))]; tt=T.loc[pr.t.unique()]; OL_.append(f'chosen {g0.to_dict()}; fresh (not in TESS test) {int((~tt.in_tess_test).sum())}, TESS-tested {int(tt.in_tess_test.sum())}, G {tt.phot_g_mean_mag.quantile([.05,.5,.95]).round(1).tolist()}')
