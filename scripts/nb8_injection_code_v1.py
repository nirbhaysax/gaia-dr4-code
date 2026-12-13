
bp,cn_=ns7['bump'],ns7['con']; ref=ns7['ref']; sg,sc=ns7['sg'],ns7['sc']; treeK=cKDTree(np.c_[ref.abs_g/sg,ref.colour/sc]); refk=ref.abs_k.values; refid=ref.source_id.values
CT=np.array([(1.21,6.20),(1.34,6.53),(1.43,6.83),(1.53,7.02),(1.70,7.57),(1.73,7.74),(1.79,8.03),(1.84,8.16),(1.97,8.44),(2.09,8.82),(2.13,8.98),(2.23,9.29),(2.39,9.67),(2.50,10.05),(2.78,10.87),(2.94,11.21),(3.16,12.04),(3.35,12.45),(3.71,13.35),(4.16,14.26)])
mG=lambda M:np.interp(M,U_M[::-1],U_MG[::-1]); mK=lambda M:np.interp(M,U_M[::-1],K_MK_[::-1]); cG=lambda g:np.interp(g,CT[:,1],CT[:,0]); f_=lambda x:10**(-.4*x); m_=lambda x:-2.5*np.log10(x); GRP=lambda c:.25+.36*c
Q=np.linspace(.05,1.6,600)
def pair_mass(m1,A,w):
    """total mass of a pair split w : 1-w that gives wobble A, the smaller (dimmer) answer; if none can, the pair that comes closest"""
    out=np.empty(len(m1))
    for i,(a,b) in enumerate(zip(m1,A)):
        s=sum(f_(mG(Q*a*x)-mG(a)) for x in (w,1-w)); y=(1+Q)**(1/3)*(Q/(1+Q)-s/(1+s)); j=int(np.argmax(y)); k=np.flatnonzero(y[:j+1]>=b); out[i]=a*Q[k[0]] if len(k) else a*Q[j]
    return out
def kx_of(g,c,k,ban):
    _,ii=treeK.query(np.c_[g/sg,c/sc],k=51); v=refk[ii].copy(); v[refid[ii]==ban[:,None]]=np.nan; return np.nanmedian(v,axis=1)-k
hosts=cn_[~cn_.spot].reset_index(drop=True); hs=hosts[['abs_g','colour','log_dist']].std().values; treeH=cKDTree(hosts[['abs_g','colour','log_dist']].values/hs)
def inject(t,w,seed=1):
    rg=np.random.default_rng(seed); _,ii=treeH.query(t[['abs_g','colour','log_dist']].values/hs,k=30); h=hosts.iloc[ii[np.arange(len(t)),rg.integers(0,30,len(t))]].reset_index(drop=True); M=pair_mass(t.m1.values,t.amrf.values,w); G,R,Bf,K=f_(h.abs_g.values),f_(h.abs_g.values-GRP(h.colour.values)),f_(h.abs_g.values-GRP(h.colour.values)+h.colour.values),f_(h.abs_k.values)
    for x in (w,1-w):
        g=mG(M*x); c=cG(g); G=G+f_(g); R=R+f_(g-GRP(c)); Bf=Bf+f_(g-GRP(c)+c); K=K+f_(mK(M*x))
    return M,kx_of(m_(G),m_(Bf)-m_(R),m_(K),h.source_id.values),h.kx.values
say8('=== PART 1: can infrared see a red-dwarf pair? ===')
for lo,hi in ((.60,.65),(.65,.70),(.70,.75),(.75,.80)):
    t=bp[bp.m1.between(lo,hi)&bp.spot]
    for w in (.5,.7):
        M,k1,k0=inject(t,w); say8(f'visible star {lo}-{hi}, pair split {int(w*100)}/{100-int(w*100)}: typical pair mass {np.median(M):.2f}, K excess without pair {np.median(k0):+.3f}, with pair {np.median(k1):+.3f}, scatter {(np.quantile(k0,.84)-np.quantile(k0,.16))/2:.3f}; share under 0.05: {np.mean(k0<.05):.0%} -> {np.mean(k1<.05):.0%}; share under 0: {np.mean(k0<0):.0%} -> {np.mean(k1<0):.0%}')
def fshare(nm,t,c,flag,feats,sh=0.0):
    d=ns7['match'](t.sample(min(9000,len(t)),random_state=42),c,feats,.35); d=d[d['set'].isin(d[~d.target]['set'])]; a=d[flag].astype(bool).values; z=(d.kx<sh).values; d=d.assign(x=a.astype(float),y=(a&z).astype(float)); T=d[d.target].set_index('set')[['x','y']]; C=d[~d.target].groupby('set')[['x','y']].mean().loc[T.index]
    tt=t[t[flag]]; p1=np.mean(np.concatenate([inject(tt,.5,s)[1] for s in (1,2,3)])<sh+(0 if sh==0 else 0)); cs=d[~d.target&a]; p0=(cs.kx<sh).mean(); X=np.c_[T.x-C.x,T.y-C.y]; r=np.random.default_rng(1); ids=r.integers(0,len(X),(4000,len(X))); s=X[ids].mean(1); ratio=s[:,1]/s[:,0]; k0=cs.kx.values; pb=np.array([(r.choice(k0,len(k0))<sh).mean() for _ in range(4000)]); fb=(pb-ratio)/(pb-p1); lo,hi=np.quantile(fb,[.025,.975]); m=X.mean(0); f=(p0-m[1]/m[0])/(p0-p1)
    say8(f'{nm} [{flag}] yardstick {sh}: n={len(X)} extra {100*m[0]:.2f} points, of which infrared-faint {100*m[1]:.2f} ({m[1]/m[0]:.0%}); expected {p0:.0%} if dark, {p1:.0%} if pairs -> pairs are {f:.0%} of the extra ({lo:.0%} to {hi:.0%}) '+('MINORITY' if hi<.5 else 'MAJORITY' if lo>.5 else 'UNDECIDED'))
FT=ns7['F_TESS']; FE=ns7['FEATS']
for nm,t in (('0.60-0.80',bp[bp.m1>=.6]),('0.60-0.70',bp[bp.m1.between(.6,.7)]),('0.70-0.80',bp[bp.m1>=.7]),('0.60-0.80 > 2 sigma dark',bp[(bp.m1>=.6)&(bp.n_sigma_dark>2)]),('small 0.45-0.60',bp[bp.m1<.6])):
    for sh in (0.0,.02):
        for fl in ('spot','clean'): fshare(nm,t,cn_,fl,FE,sh)
        fshare(nm,t[t.in_tess_test],cn_[cn_.in_tess_test],'tess',FT,sh); fshare(nm,t[t.xray_known],cn_[cn_.xray_known],'xray',FE,sh)
say8('DONE INJ')
