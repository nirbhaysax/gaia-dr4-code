
from scipy.stats import fisher_exact, mannwhitneyu
W=pd.concat([GA.assign(grp=np.where(GA.n_sigma_dark>2,'B','A')),cn[cn.m1.between(.6,.8)].assign(grp='control')]).copy()
inc=nsS['inc']; W['inc']=W.source_id.map(inc); W['vexp']=50.6*(.03+.97*W.m1)/W.prot; W['K1']=29.78*W.m2_dark/(W.m1+W.m2_dark)**(2/3)*(W.period/365.25)**(-1/3)/np.sqrt(1-W.eccentricity**2)*np.sin(np.radians(W.inc.astype(float)))
unit=U['unit']
def near2(cat,ep,rad=2.0):
    cat=cat[np.isfinite(cat.ra.astype(float))&np.isfinite(cat.dec.astype(float))].reset_index(drop=True); w=W.dropna(subset=['ra','dec','pmra','pmdec']); ra=w.ra+w.pmra*(ep-2017.5)/3.6e6/np.cos(np.radians(w.dec)); de=w.dec+w.pmdec*(ep-2017.5)/3.6e6
    ds,ii=cKDTree(unit(cat.ra,cat.dec)).query(unit(ra,de),distance_upper_bound=np.radians(rad/3600)); k=np.isfinite(ds); r=cat.iloc[ii[k]].reset_index(drop=True); r['source_id']=w.source_id.values[k]; return r
ap=spec['apogee'].sort_values('snr',ascending=False).drop_duplicates('apogee_id'); P=W.merge(near2(ap,2000.).drop(columns=['ra','dec']),on='source_id'); Q=W.merge(near2(spec['galah'],2016.).drop(columns=['ra','dec']),on='source_id')
LMN=pd.concat([x for x in lamN.values() if len(x)],ignore_index=True); LMN['vs']=pd.to_numeric(LMN.vsinilasp,errors='coerce'); LMN['te']=pd.to_numeric(LMN.Tefflasp,errors='coerce')
MR=LMN[LMN.te.notna()].groupby('source_id').agg(v=('vs','median'),nf=('vs',lambda x:x.notna().sum()),n=('snr','size'),snr=('snr','max')).reset_index(); MR=W.merge(MR,on='source_id')
T=lambda g:'A+B' if g!='control' else 'control'
se('coverage: APOGEE',P.groupby('grp').size().to_dict(),'vsini>0',P[P.vsini>0].groupby('grp').size().to_dict(),'GALAH',Q.groupby('grp').size().to_dict(),'LAMOST MRS with parameters',MR.groupby('grp').size().to_dict(),'bright<15.2 asked',len(N9b))
cov=set(P[P.vsini>0].source_id)|set(Q[Q.vsini>0].source_id); w=W[W.source_id.isin(cov)]; se('any AP/GA speed',w.groupby(['grp','spot']).size().to_dict(),'of which period .5-3:',w[w.spot&w.prot.between(.5,3)].groupby('grp').size().to_dict(),'| all group sizes',W.groupby('grp').size().to_dict(),'periods .5-3 in group',W[W.spot&W.prot.between(.5,3)].groupby('grp').size().to_dict())
V=pd.concat([P[P.vsini>0].assign(sv='AP'),Q[(Q.vsini>0)].assign(sv='GA')])
for sv_,v in V.groupby('sv'):
    for nm,k in (('A+B',v.grp!='control'),('B',v.grp=='B'),('control',v.grp=='control')):
        y=v[k]; s,u=y[y.spot],y[~y.spot]
        se(f'{sv_} {nm}: spotted n={len(s)} median {s.vsini.median():.1f}, >10: {int((s.vsini>10).sum())} | unspotted n={len(u)} median {u.vsini.median():.1f}, >10: {int((u.vsini>10).sum())} | p={mannwhitneyu(s.vsini,u.vsini).pvalue if len(s) and len(u) else 1:.2f}')
    t,c=v[v.grp!='control'],v[v.grp=='control']; a,b=(t.vsini>10).sum(),(c.vsini>10).sum(); se(f'   >10 km/s targets {a}/{len(t)} vs controls {b}/{len(c)} p={fisher_exact([[a,len(t)-a],[b,len(c)-b]])[1]:.3f}')
    tt=v[v.tess]; se('   TESS rotators:',tt[['grp','prot','tess_period','vsini','phot_g_mean_mag']].assign(vt=50.6*(.03+.97*tt.m1)/tt.tess_period).round(2).sort_values('tess_period').to_string())
for nm,k in (('A+B',MR.grp!='control'),('B',MR.grp=='B'),('control',MR.grp=='control')):
    for sp in (True,False):
        y=MR[k&(MR.spot==sp)]; se(f'MRS {nm} {"spotted" if sp else "unspotted"}: {int(y.v.notna().sum())} fast of {len(y)}')
se(MR[MR.v.notna()][['grp','spot','prot','tess_period','v','nf','n','snr','phot_g_mean_mag','m1','m2_dark']].round(2).to_string())
bit=lambda x,b:((x.astype(int)//2**b)%2==1)
se('APOGEE flags', {g:dict(n=len(y),ncomp2=int((y.ncomp>1).sum()),broad=int(bit(y.starflag,17).sum()),multiple=int(bit(y.starflag,21).sum()),rot=int(bit(y.starflag,23).sum())) for g,y in P.groupby('grp')})
se('GALAH flags', {g:dict(n=len(y),emission=int(bit(y.flag_sp,0).sum()),SB1=int(bit(y.flag_sp,2).sum()),SB2=int(bit(y.flag_sp,3).sum()),comp2=int(y.rv_comp_2.notna().sum()),sb2rv=int(y.sb2_rv_50.notna().sum())) for g,y in Q.groupby('grp')},{f'{g}{s}':(len(y),'SB2',int(bit(y.flag_sp,3).sum()),'em',int(bit(y.flag_sp,0).sum())) for (g,s),y in Q.groupby([Q.grp!='control','spot'])})
se(Q[bit(Q.flag_sp,3)|Q.rv_comp_2.notna()|bit(Q.flag_sp,0)][['source_id','grp','spot','prot','tess_period','vsini','rv_comp_1','rv_comp_2','sb2_rv_50','rv_gaia_dr3','flag_sp','ba_fe','res_h_alpha','K1']].round(2).to_string())
z=Q[(Q.flag_ba_fe==0)&(Q.ba_fe>.3)&(Q.grp!='control')]; tess0=W.set_index('source_id'); se('BARIUM'); se(z.sort_values('ba_fe')[['source_id','grp','spot','clean','prot','in_tess_test','tess','tess2','tess_period','xray','m1','m2_dark','eccentricity','period','fe_h','vsini','ba_fe','y_fe','snr_px_ccd3','flag_sp']].round(2).to_string())
y=Q[(Q.flag_ba_fe==0)&Q.ba_fe.notna()&(Q.grp!='control')]; se('all A with barium: spotted',int(y.spot.sum()),'of',len(y),'strict',int(y.clean.sum()),'tess',int(y.tess.sum()),'of',int(y.in_tess_test.sum())); se('median Ba spotted/unspotted',y[y.spot].ba_fe.median(),y[~y.spot].ba_fe.median())



P,Q,W,MR,LMN=[nsE[k] for k in ('P','Q','W','MR','LMN')]
R4=pd.read_csv(DATA_DIR+'nb6_rv_v1.csv',dtype={'source_id':'int64'}).drop_duplicates('source_id').set_index('source_id'); SD=pd.read_csv(DATA_DIR+'nb6_rvs_v1.csv',dtype={'source_id':'int64'}).drop_duplicates('source_id').set_index('source_id')
X=pd.concat([P.assign(sv='AP'),Q.assign(sv='GA')]); X=X[X.tess&(X.vsini>0)].copy(); X['vt']=50.6*(.03+.97*X.m1)/X.tess_period; X['r']=X.vsini/X.vt
X['g_sd']=X.source_id.map(SD.std_dev_rv); X['g_grvs']=X.source_id.map(R4.grvs_mag); X['vtan']=10**X.log_vtan; X['apRV']=X.hrv; 
k=X[X.vt>=6].sort_values('tess_period'); OF.append(k[['source_id','sv','grp','spot','prot','tess_period','tess2','vsini','vt','r','nvis','hrv_scatter','apRV','rv_comp_1','rv_gaia_dr3','K1','g_sd','period','eccentricity','m1','m2_dark','n_sigma_dark','kx','ms_offset','vtan','phot_g_mean_mag','xray','dist_pc','flag_sp','fe_h','logg','teff','starflag','snr']].round(2).T.to_string())
# all TESS rotators under 10 d with spectra: rank agreement
for g,y in (('A+B',X[X.grp!='control']),('control',X[X.grp=='control'])):
    y=y.sort_values('sv').drop_duplicates('source_id')
    for lo in (6,8,10): z=y[y.vt>=lo]; OF.append(f'{g} expected>={lo}: {len(z)} stars, ratio>0.5: {int((z.r>.5).sum())}, ratio<0.3 {int((z.r<.3).sum())}')
lr=pd.read_csv(DATA_DIR+'nb8_lamost_lrs_v1.csv',low_memory=False); lr=lr[lr.source_id.isin(k.source_id)]; OF.append(lr[['source_id','LMJD','RV','e_RV','snrg']].to_string())
lm=LMN[LMN.source_id.isin(k.source_id)]; OF.append(lm[['source_id','LMJD','RVlasp0','vsinilasp','snr']].to_string())
# MRS for TESS rotators under 2 d
mt=MR[MR.tess&(MR.tess_period<4)]; OF.append('MRS TESS<4d '+mt[['source_id','grp','tess_period','v','n','snr']].round(2).to_string())
ts=pd.read_csv(DATA_DIR+'tars_slim_v1.csv',nrows=2); OF.append(str(ts.columns.tolist()))
B_=W[(W.grp=='B')&W.tess&(W.tess_period<3)]; OF.append('B fast TESS: '+B_[['source_id','tess_period','prot','spot','phot_g_mean_mag','m1','m2_dark','kx','ms_offset','eccentricity','period','xray']].round(2).sort_values('tess_period').to_string())



from scipy.stats import fisher_exact, mannwhitneyu
W=nsE['W']; P,Q=nsE['P'],nsE['Q']; b=W[(W.grp=='B')&W.in_tess_test]; f=b[b.tess&(b.tess_period<3)]; o=b[~b.tess]
for th in (.1,.15,.25): OG.append(f'e<{th}: fast B {int((f.eccentricity<th).sum())}/{len(f)}; B without TESS spin {(o.eccentricity<th).mean():.1%} of {len(o)} ; p={fisher_exact([[int((f.eccentricity<th).sum()),int((f.eccentricity>=th).sum())],[int((o.eccentricity<th).sum()),int((o.eccentricity>=th).sum())]])[1]:.4f}')
OG.append(f'median e fast {f.eccentricity.median():.3f} others {o.eccentricity.median():.3f} p={mannwhitneyu(f.eccentricity,o.eccentricity).pvalue:.4f}'); cc=W[(W.grp=='control')&W.in_tess_test]; cf=cc[cc.tess&(cc.tess_period<3)]; OG.append(f'controls fast e median {cf.eccentricity.median():.2f} n {len(cf)}, others {cc[~cc.tess].eccentricity.median():.2f}')
for nm,x in (('B fast',f),('B none',o),('control fast',cf)): OG.append(f'{nm}: vtan median {(10**x.log_vtan).median():.0f}, <25 km/s {((10**x.log_vtan)<25).mean():.0%}; X-ray {x.xray.mean():.1%}; ms_offset {x.ms_offset.median():.2f}; Gaia spot {x.spot.mean():.0%}; same period {(abs(np.log(x.prot/x.tess_period))<.1).mean():.0%}')
e2=b.assign(lo=b.eccentricity<.25); t2=TA_; 
for lo,hi in ((0,.1),(.1,.25),(.25,1)):
    x=b[b.eccentricity.between(lo,hi)]; y=cc[cc.eccentricity.between(lo,hi)]; OG.append(f'B e {lo}-{hi}: TESS {x.tess.mean():.1%} of {len(x)}, fast {(x.tess&(x.tess_period<3)).mean():.1%}; controls (unmatched) {y.tess.mean():.1%} of {len(y)}')
# chance the visible stars spin fast by luck
V=pd.concat([P,Q]); nt=V[(V.grp!='control')&~V.tess&(V.vsini>0)].vsini.values; vt=[58.62,30.32,12.16,8.35,8.05]; pr=[(nt>.5*v).mean() for v in vt]; OG.append(f'luck: {np.round(pr,3)} product {np.prod(pr):.1e}; non-TESS targets n={len(nt)}')
y=Q[(Q.flag_ba_fe==0)&Q.ba_fe.notna()&(Q.grp!='control')&Q.in_tess_test]; a=y[y.ba_fe>.3]; c=y[y.ba_fe<=.3]; OG.append(f'Ba-rich TESS {int(a.tess.sum())}/{len(a)} vs rest {int(c.tess.sum())}/{len(c)} p={fisher_exact([[a.tess.sum(),(~a.tess).sum()],[c.tess.sum(),(~c.tess).sum()]])[1]:.2f}; spots {int(a.spot.sum())}/{len(a)} vs {int(c.spot.sum())}/{len(c)} p={fisher_exact([[a.spot.sum(),(~a.spot).sum()],[c.spot.sum(),(~c.spot).sum()]])[1]:.2f}')
f.sort_values('tess_period').to_csv(DATA_DIR.replace('data/','')+'nb9_groupB_fast_spinners_v1.csv',index=False)
z=W[(W.grp=='B')&(W.dec>-28)&(W.phot_g_mean_mag>13.5)]; OG.append(f'ZTF: B in footprint {len(z)}, not in TESS test {int((~z.in_tess_test).sum())}; controls {len(W[(W.grp=="control")&(W.dec>-28)&(W.phot_g_mean_mag>13.5)])}; B mags {z.phot_g_mean_mag.quantile([.05,.5,.95]).round(1).tolist()}; not in TESS mags {z[~z.in_tess_test].phot_g_mean_mag.quantile([.05,.5,.95]).round(1).tolist()}; control not TESS {int((~W[(W.grp=="control")&(W.dec>-28)].in_tess_test).sum())}')



from scipy.optimize import minimize
from scipy.stats import fisher_exact
FE8=FT+['eccentricity']
def run(nm,T0,C0,feats,cols,grid=((.5,1),(.6,.7),(.75,.5),(.75,.7),(.6,1),(.4,1)),ncs=(1,2,3),emax=.25):
    T=T0[T0.eccentricity<emax].dropna(subset=feats).reset_index(drop=True); C=C0[C0.eccentricity<emax].dropna(subset=feats).reset_index(drop=True); sc=T[feats].std().values; best=None
    for cal,ti in grid:
        w=np.array([cal*(ti if f in('colour','abs_g') else 1) for f in feats]); a=C[feats].values/(sc*w); b=T[feats].values/(sc*w); idx=cKDTree(a).query_ball_point(b,1,p=np.inf); order=[sorted(ix,key=lambda j:np.abs(a[j]-b[i]).max()) for i,ix in enumerate(idx)]; no=np.array([len(o) for o in order])
        for nc in ncs:
            rng=np.random.default_rng(42); used=np.zeros(len(C),bool); pr=[]
            for k in range(nc):
                for i in np.lexsort((rng.random(len(T)),no)):
                    fr=next((j for j in order[i] if not used[j]),None)
                    if fr is not None: used[fr]=True; pr.append((i,fr))
            if len(pr)<60: continue
            pr=pd.DataFrame(pr,columns=['t','c']); g=pr.groupby('t').c.apply(lambda j:C[feats].values[j.values].mean(0)); t=T[feats].values[g.index]; bl=np.abs((np.array(list(g))-t).mean(0)/t.std(0)); 
            if bl.max()<.1 and (best is None or (len(g),len(pr))>best[0]): best=((len(g),len(pr)),pr,bl.max(),cal,ti,nc)
    if best is None: OH.append(f'{nm}: no setup balanced (T {len(T)}, C {len(C)})')
    else:
        pr=best[1]; a=T.loc[pr.t.unique()].assign(target=True); a['set']=pr.t.unique(); b=C.loc[pr.c.values].assign(target=False); b['set']=pr.t.values; d=prep(pd.concat([a,b],ignore_index=True)); OH.append(f'{nm}: targets {len(T)}, controls {len(C)}; chosen by balance cal {best[3]} tight {best[4]} nc {best[5]}, worst {best[2]:.3f}')
        for c in cols:
            d[c]=d[c].astype(float); r=compare_(d,c); OH.append(f'   {c}: {r["k"]}/{r["n"]} = {r["rate"]:.2%} vs {r["control"]:.2%} ({100*r["lo"]:+.2f} to {100*r["hi"]:+.2f}) p={r["p"]:.4f}')
    return T,C
def eb(T,C,feats,cols,nm,B=60):
    def one(T,C):
        mu,sd=T[feats].mean(),T[feats].std(); f=lambda X:(lambda z:np.hstack([z,z**2]))(((X[feats]-mu)/sd).values); G=f(C)-f(T).mean(0)
        lo=lambda l:(lambda s:(np.logaddexp.reduce(s),(np.exp(s-np.logaddexp.reduce(s))[:,None]*G).sum(0)))(G@l); r=minimize(lo,np.zeros(G.shape[1]),jac=True,method='BFGS'); s=G@r.x; w=np.exp(s-np.logaddexp.reduce(s)); return w,abs((w[:,None]*G).sum(0)).max()
    w,e=one(T,C); rng=np.random.default_rng(0); bs={c:[] for c in cols}
    for _ in range(B):
        t=T.iloc[rng.integers(0,len(T),len(T))]; c_=C.iloc[rng.integers(0,len(C),len(C))]; wb,_e=one(t,c_)
        for c in cols: bs[c].append(t[c].astype(float).mean()-(wb*c_[c].astype(float).values).sum())
    for c in cols: d0=T[c].astype(float).mean()-(w*C[c].astype(float).values).sum(); OH.append(f'   {nm} reweighted {c}: {T[c].astype(float).mean():.2%} vs {(w*C[c].astype(float).values).sum():.2%} diff {100*d0:+.2f} z={d0/np.std(bs[c]):.1f} (worst {e:.3f}, effective controls {1/(w**2).sum():.0f})')
Btess=GA[(GA.n_sigma_dark>2)&GA.in_tess_test]; Atess=GA[GA.in_tess_test]; Ct=cn[cn.in_tess_test]
T,C=run('B TESS + round orbits',Btess,Ct,FE8,('tessf','tess2','tfast','tmid','tslow','agree','spotf','cleanf') if False else ('tessf','tess2','tfast','tmid','tslow','agree','spot','clean')); eb(T,C,FE8,('tess','tess2','spot','clean'),'B')
T,C=run('A TESS + round orbits',Atess,Ct,FE8,('tessf','tess2','tfast','tmid','tslow','agree','spot','clean')); eb(T,C,FE8,('tess','tess2','spot','clean'),'A')
FE7=ns7['FEATS']+['eccentricity']
T,C=run('B Gaia + round orbits',GA[GA.n_sigma_dark>2],cn,FE7,('spot','clean')); eb(T,C,FE7,('spot','clean'),'B Gaia')
