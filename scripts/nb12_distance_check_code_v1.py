#zz5
OD1=['DC1']
try:
    from scipy.stats import rankdata, spearmanr
    rng=np.random.default_rng(5)
    X1=W[(W.grp!='control')&W.in_tess_test&W.hot&W.tess].copy(); X1['Pu']=X1.tess_period; X2=T_[T_.det.astype(bool)].copy(); X2['Pu']=X2.P; X1['s']=0; X2['s']=1
    def part(d,ctrl,n=20000):
        R=lambda c:rankdata(c); Mx=np.c_[np.ones(len(d)),*[R(d[c]) for c in ctrl]]; res=lambda v:v-Mx@np.linalg.lstsq(Mx,v,rcond=None)[0]; a,b=res(R(d.MF)),res(R(d.Pu)); r=np.corrcoef(a,b)[0,1]; pm=np.array([np.corrcoef(a,rng.permutation(b))[0,1] for _ in range(n)]); return r,(np.sum(abs(pm)>=abs(r))+1)/(n+1)
    for nm,d in (('TESS',X1),('ZTF',X2),('both',pd.concat([X1,X2]))):
        c0=['s'] if nm=='both' else []
        OD1.append(f'{nm} n={len(d)}: raw {spearmanr(d.MF,d.Pu)[0]:.2f}; M_FUV vs distance {spearmanr(d.MF,d.dist_pc)[0]:.2f}; period vs distance {spearmanr(d.Pu,d.dist_pc)[0]:.2f}; controlling distance {part(d,c0+["dist_pc"])}; distance+abs_g+colour {part(d,c0+["dist_pc","abs_g","colour"])}; +FUV exposure {part(d.dropna(subset=["fexp"]) if "fexp" in d else d,c0+["dist_pc","fexp"]) if "fexp" in d else None}')
    B2=pd.concat([X1,X2])
    for lo,hi in ((0,350),(350,550),(550,750),(750,1000)):
        d=B2[(B2.dist_pc>=lo)&(B2.dist_pc<hi)]; OD1.append(f'  {lo}-{hi} pc: n={len(d)} rho {spearmanr(d.MF,d.Pu)[0] if len(d)>4 else None} p {spearmanr(d.MF,d.Pu)[1] if len(d)>4 else None}')
    # complete sample: all WDs bright enough to be seen at the far edge
    for mx,dm in ((12.0,400),(11.5,500),(12.3,435)): d=X1[(X1.MF<mx)&(X1.dist_pc<dm)]; OD1.append(f'  volume-limited TESS M_FUV<{mx} d<{dm}: n={len(d)} rho {spearmanr(d.MF,d.Pu)[0]:.2f} p {spearmanr(d.MF,d.Pu)[1]:.3f}')
    # row 3 inside footprint
    FQ2=FEATS+['eccentricity']
    for nm,flt in (('footprint only',W.foot),('full',W.foot|~W.foot)):
        T,C,G,keep=choose(W[(W.grp=='B')&flt],W[(W.grp=='control')&flt],FQ2,ncs=(1,2,3)); okg=G[G.worst<.1]; g=okg.iloc[0] if len(okg) else G.sort_values('worst').iloc[0]; pr=keep[(g.cal,g.tight,int(g.nc))]; a=T.loc[pr.t.unique()].assign(target=True); a['set']=pr.t.unique(); b=C.loc[pr.c.values].assign(target=False); b['set']=pr.t.values; d=pd.concat([a,b],ignore_index=True); d['o']=d.dF.astype(float); r=compare(d,'o'); OD1.append(f'row 3 {nm}: {r["k"]}/{r["n"]} = {r["rate"]:.2%} vs {r["control"]:.2%} p={r["p"]:.4f}; raw controls {int(d[~d.target].o.sum())}/{int((~d.target).sum())}; worst {g.worst:.3f}; in coverage: targets {int(d[d.target].foot.sum())}, controls {int(d[~d.target].foot.sum())}; loose worst ok {len(okg)}')
    OD1.append(f'row 1 comparison all inside coverage: {bool(d2[~d2.target].foot.all())}; UV stars inside {int(d2[d2.target].foot.sum())}/{int(d2.target.sum())}')
except Exception: OD1.append(traceback.format_exc()[-900:])
print('\n'.join(map(str,OD1))+'\nENDDC1')