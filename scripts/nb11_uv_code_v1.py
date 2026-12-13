#zz5
from google.colab import drive
drive.mount('/content/drive')
print('MT1 ok')

# ---- next cell ----
#zz5
import subprocess,sys,json,traceback,io,contextlib,os,time,threading,requests,concurrent.futures as cf
subprocess.run([sys.executable,'-m','pip','install','-q','astroquery','pyvo'])
CN='/content/drive/MyDrive/Colab Notebooks/'; O1=['RB1']
try:
    n4=json.load(open(CN+'04_gaia_dr4_impostors.ipynb')); O1.append('NB4 '+str([[o.get('ename',o.get('output_type')) for o in c.get('outputs',[])] for c in n4['cells'] if c['cell_type']=='code']))
    with contextlib.redirect_stdout(io.StringIO()):
        for c in json.load(open(CN+'10_gaia_dr4_ztf.ipynb'))['cells']:
            s=''.join(c['source'])
            if c['cell_type']=='code' and "open(PROJECT_DIR + 'nb10_ztf_notebook" not in s: exec(s,globals())
    O1.append(log[-1]); PJ=PROJECT_DIR
    import pyvo
    r=requests.get('https://gaia.aip.de/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY="SELECT table_name,column_name,datatype,indexed FROM tap_schema.columns WHERE table_name IN ('gaiadr4.rvs_epoch_parameters_single','gaiadr4.rvs_epoch_parameters_double','rvs_epoch_parameters_double','rvs_epoch_parameters_single')"),timeout=60); O1.append(f'{r.status_code} '+r.text[:3500])
except Exception: O1.append(traceback.format_exc()[-900:])
print('\n'.join(O1)+'\nENDRB1')

# ---- next cell ----
#zz5
O2=['XC1']
def mw(a,b):
    from scipy.stats import mannwhitneyu
    return mannwhitneyu(a.dropna(),b.dropna()).pvalue
try:
    open(PJ+'nb11_uv_plan_v1.txt','w').write("""UV AND DOUBLE-LINE CHECK - written 8 Dec 2026 before looking
GALEX (GUVcat, 3 arcsec, star moved to 2007). These stars are too cool and far to be seen in far-UV on their own, so a FAR-UV detection points to a hot white dwarf (or strong activity). Near-UV can be either.
1. Group B vs matched controls (same matching as before incl. orbit shape, balance < 0.1): share with far-UV, near-UV. More far-UV in B with p < 0.05 supports white dwarfs. No difference = no information (most white dwarfs are too cool to see).
2. Inside B: spotted (TESS or ZTF) vs unspotted. Descriptive only: active stars glow in near-UV anyway.
Gaia DR4 double-lined epochs: count B spotted, B unspotted, controls.
""")
    Bq=GA[GA.n_sigma_dark>2].copy(); Z1=ZP.set_index('source_id'); Bq['zdet']=Bq.source_id.map(Z1.det).fillna(False).astype(bool); Bq['zP']=Bq.source_id.map(Z1.P).where(Bq.zdet); Bq['tessd']=Bq.in_tess_test&Bq.tess; Bq['spin']=Bq.zdet|Bq.tessd; Bq['vtan']=10**Bq.log_vtan; Bq['main13']=Bq.source_id.isin(dZ[dZ.target&(dZ.det>0)].source_id)
    sp,un=Bq[Bq.spin],Bq[~Bq.spin&(Bq.in_tess_test|Bq.source_id.isin(ZP[ZP.ok==True].source_id))]
    O2.append(f'B {len(Bq)}: TESS spinners {int(Bq.tessd.sum())}, ZTF {int(Bq.zdet.sum())}, either {len(sp)}, both {int((Bq.zdet&Bq.tessd).sum())}; tested & not {len(un)}; extra TESS hits outside the TESS test {int((Bq.tess&~Bq.in_tess_test).sum())}')
    for c in ('period','eccentricity','vtan','phot_g_mean_mag','m1','m2_dark','n_sigma_dark','dist_pc','colour','abs_g'):
        O2.append(f'{c}: 13 {Bq[Bq.main13][c].median():.3g} | 53 ZTF {Bq[Bq.zdet][c].median():.3g} | TESS {Bq[Bq.tessd][c].median():.3g} | any spinner {sp[c].median():.3g} ({sp[c].quantile(.16):.3g}-{sp[c].quantile(.84):.3g}) | unspotted {un[c].median():.3g} ({un[c].quantile(.16):.3g}-{un[c].quantile(.84):.3g}) p={mw(sp[c],un[c]):.3f}')
    z=Bq[Bq.zdet].copy(); z['t']=z.tess_period; z['rt']=z.zP/z.t; z['rg']=z.zP/z.prot
    for nm,k in (('<3',z.zP<3),('3-10',z.zP.between(3,10)),('>10',z.zP>10)):
        y=z[k]; O2.append(f'ZTF {nm} d: {len(y)}; with TESS period {int(y.t.notna().sum())}, same {int((abs(y.rt-1)<.05).sum())} (within 10% {int((abs(y.rt-1)<.1).sum())}, half/double {int(((abs(y.rt-2)<.1)|(abs(y.rt-.5)<.05)).sum())}); with Gaia period {int(y.prot.notna().sum())}, same 5% {int((abs(y.rg-1)<.05).sum())}; either agrees {int(((abs(y.rt-1)<.05)|(abs(y.rg-1)<.05)).sum())}')
    c=MZ[~MZ.source_id.isin(B_ids)].merge(ZQ[ZQ.det==True][['source_id','P']],on='source_id'); O2.append(f'controls: Gaia agrees {int((abs(c.P/c.prot-1)<.05).sum())} of {int(c.prot.notna().sum())}; TESS {int((abs(c.P/c.tess_period-1)<.05).sum())} of {int(c.tess_period.notna().sum())}')
    O2.append(z[z.main13][['source_id','zP','prot','tess_period','phot_g_mean_mag','period','eccentricity','vtan']].round(2).sort_values('zP').to_string())
    # GALEX through CDS XMatch
    W=pd.concat([GA.assign(grp=np.where(GA.n_sigma_dark>2,'B','A')),cn[cn.m1.between(.6,.8)].assign(grp='control')]); w=W.dropna(subset=['pmra','pmdec']).copy(); w['ra7']=w.ra+w.pmra*(2007-2017.5)/3.6e6/np.cos(np.radians(w.dec)); w['de7']=w.dec+w.pmdec*(2007-2017.5)/3.6e6
    r=requests.post('http://cdsxmatch.u-strasbg.fr/xmatch/api/v1/sync',data=dict(request='xmatch',distMaxArcsec=3,RESPONSEFORMAT='csv',cat2='vizier:II/335/galex_ais',colRA1='ra7',colDec1='de7'),files={'cat1':io.StringIO(w[['source_id','ra7','de7']].to_csv(index=False))},timeout=30); O2.append(f'CDS {r.status_code} {r.text[:200]}'); gx=pd.read_csv(io.StringIO(r.text)); O2.append(f'{len(gx)} {gx.columns.tolist()}')
except Exception: O2.append(traceback.format_exc()[-900:])
print('\n'.join(O2)+'\nENDXC1')

# ---- next cell ----
#zz5
O3=['GX1']
try:
    W=pd.concat([GA.assign(grp=np.where(GA.n_sigma_dark>2,'B','A')),cn[cn.m1.between(.6,.8)].assign(grp='control')]); w=W.dropna(subset=['pmra','pmdec']).copy(); w['ra7']=w.ra+w.pmra*(2007-2017.5)/3.6e6/np.cos(np.radians(w.dec)); w['de7']=w.dec+w.pmdec*(2007-2017.5)/3.6e6; w=w.sort_values('grp',key=lambda s:s.map({'B':0,'A':1,'control':2}),kind='stable').reset_index(drop=True)
    GXR={}; ge=[]
    def gx_(i,n=500):
        x=w.iloc[i:i+n]; q={'service':'Mast.Galex.Crossmatch','data':{'fields':[{'name':'ra','type':'float'},{'name':'dec','type':'float'},{'name':'sid','type':'string'}],'data':[{'ra':float(a),'dec':float(b),'sid':str(s)} for a,b,s in zip(x.ra7,x.de7,x.source_id)]},'params':{'raColumn':'ra','decColumn':'dec','radius':3/3600},'format':'json','pagesize':20000,'page':1}
        for k in range(3):
            try:
                r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=120); j=r.json(); 
                while j.get('status')=='EXECUTING': time.sleep(3); r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=120); j=r.json()
                GXR[i]=pd.DataFrame(j['data']); return
            except Exception as e: ge.append(f'{i} {type(e).__name__} {str(e)[:100]} {r.text[:150] if "r" in dir() else ""}'); time.sleep(2)
    t0=time.time(); gx_(0,100); O3.append(f'{time.time()-t0:.0f}s {ge[:2]}'); 
    if GXR: O3.append(f'{len(GXR[0])} {GXR[0].columns.tolist()}'); O3.append(GXR[0].head(3).T.to_string()[:1800])
except Exception: O3.append(traceback.format_exc()[-700:])
try:
    from astroquery.gaia import Gaia
    r=requests.get('https://gea.esac.esa.int/data-server/data',params=dict(RETRIEVAL_TYPE='EPOCH_PARAMETERS_RVS_DOUBLE',ID='3418638116139935360',RELEASE='Gaia DR4',DATA_STRUCTURE='RAW',FORMAT='csv',USE_ZIP_ALWAYS='true'),timeout=40); O3.append(f'ESA datalink {r.status_code} {r.headers.get("content-type")} {len(r.content)} {r.content[:300]}')
except Exception: O3.append(traceback.format_exc()[-400:])
print('\n'.join(O3)+'\nENDGX1')

# ---- next cell ----
#zz5
O4=['GX2']; GXR={}; ge=[]
def gxall():
    with cf.ThreadPoolExecutor(6) as ex: list(ex.map(lambda i:gx_(i,250),range(0,len(w),250)))
tg=threading.Thread(target=gxall); tg.start(); tg.join(35)
O4.append(f'{len(GXR)} of {int(np.ceil(len(w)/250))} {sum(len(x) for x in GXR.values())} {ge[-2:]}')
for u,p in (('https://gaia.aip.de/tap/sync',None),):
    try: r=requests.get(u,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY="SELECT TOP 3 * FROM gaiadr4.rvs_epoch_parameters_double"),timeout=8); O4.append(f'AIP {r.status_code} {r.text[:80]}')
    except Exception as e: O4.append('AIP '+str(e)[:100])
print('\n'.join(O4)+'\nENDGX2')

# ---- next cell ----
#zz5
O5=['GX3']
try:
    from scipy.stats import fisher_exact
    tg.join(20); G_=pd.concat(GXR.values(),ignore_index=True); G_['source_id']=G_.sid.astype('int64'); G_.drop(columns=['SSAPFitsFile'],errors='ignore').to_csv(DATA_DIR+'nb11_galex_v1.csv',index=False)
    for c in ('fuv_mag','fuv_magerr','nuv_mag','nuv_magerr','fuv_exptime'): G_[c]=pd.to_numeric(G_[c],errors='coerce')
    f=G_[(G_.fuv_mag>0)&(G_.fuv_magerr<.3)].sort_values('fuv_magerr').drop_duplicates('source_id').set_index('source_id'); n=G_[(G_.nuv_mag>0)&(G_.nuv_magerr<.3)].sort_values('nuv_magerr').drop_duplicates('source_id').set_index('source_id')
    W['fuv']=W.source_id.map(f.fuv_mag); W['nuv']=W.source_id.map(n.nuv_mag); W['dF']=W.fuv.notna(); W['dN']=W.nuv.notna()
    sid=set(Bq[Bq.spin].source_id); W['spin']=W.source_id.isin(sid)
    O5.append(f'batches {len(GXR)}; stars with any GALEX {G_.source_id.nunique()}; far-UV {W.dF.sum()}, near-UV {W.dN.sum()}')
    for g,x in W.groupby('grp'): O5.append(f'{g}: n={len(x)} far-UV {int(x.dF.sum())} = {x.dF.mean():.2%}; near-UV {x.dN.mean():.2%}')
    AX2=W.set_index('source_id'); FQ2=FEATS+['eccentricity']
    for nm,T0 in (('B',W[W.grp=='B']),('A+B',W[W.grp!='control'])):
        T,C,G,keep=choose(T0,W[W.grp=='control'],FQ2,ncs=(1,2,3)); ok_=G[G.worst<.1]
        if not len(ok_): O5.append(nm+' none balanced'); continue
        g=ok_.iloc[0]; pr=keep[(g.cal,g.tight,int(g.nc))]; a=T.loc[pr.t.unique()].assign(target=True); a['set']=pr.t.unique(); b=C.loc[pr.c.values].assign(target=False); b['set']=pr.t.values; d=pd.concat([a,b],ignore_index=True); 
        for c in ('dF','dN'): d[c]=d[c].astype(float); r=compare(d,c); O5.append(f'{nm} matched {c}: {r["k"]}/{r["n"]} = {r["rate"]:.2%} vs {r["control"]:.2%} ({100*r["lo"]:+.2f} to {100*r["hi"]:+.2f}) p={r["p"]:.4f} worst {g.worst:.2f}; raw controls {int(d[~d.target][c].sum())}/{int((~d.target).sum())}')
    # NUV excess against controls of same colour & brightness
    c=W[(W.grp=='control')&W.dN]; tr=cKDTree(np.c_[c.abs_g/.3,c.colour/.1]); x=W[W.dN]; dd,ii=tr.query(np.c_[x.abs_g/.3,x.colour/.1],k=31); absn=(c.nuv-5*c.log_dist+5 if c.log_dist.max()<4 else c.nuv).values; nuvabs=(x.nuv-5*np.log10(x.dist_pc)+5).values; cabs=(c.nuv-5*np.log10(c.dist_pc)+5).values; W.loc[x.index,'nx']=np.median(cabs[ii],axis=1)-nuvabs
    for nm,k in (('control',(W.grp=='control')),('B spinning',(W.grp=='B')&W.spin),('B other',(W.grp=='B')&~W.spin)): y=W[k&W.dN]; O5.append(f'near-UV brightness vs normal, {nm}: n={len(y)} median {y.nx.median():+.2f}, >1 mag {np.mean(y.nx>1):.1%}')
    y=W[W.grp=='B']; s,u=y[y.spin],y[~y.spin]; O5.append(f'B spinning far-UV {int(s.dF.sum())}/{len(s)}, others {int(u.dF.sum())}/{len(u)} p={fisher_exact([[s.dF.sum(),(~s.dF).sum()],[u.dF.sum(),(~u.dF).sum()]])[1]:.4f}; near-UV {s.dN.mean():.1%} vs {u.dN.mean():.1%}')
    O5.append(W[(W.grp=='B')&W.dF][['source_id','fuv','nuv','spin','tess_period','prot','phot_g_mean_mag','dist_pc','m1','m2_dark','eccentricity','period','xray']].round(2).sort_values('fuv').head(40).to_string())
except Exception: O5.append(traceback.format_exc()[-900:])
print('\n'.join(O5)+'\nENDGX3')

# ---- next cell ----
#zz5
O6=['GX4']
try:
    W['fuvc']=W.fuv-W.nuv; W['MF']=W.fuv-5*np.log10(W.dist_pc)+5; W['zdet']=W.source_id.map(ZP.set_index('source_id').det).fillna(False).astype(bool); W['tessd']=W.in_tess_test&W.tess; W['fastT']=W.tessd&(W.tess_period<3); W['spin']=W.tessd|W.zdet
    cs=W[(W.grp=='control')]; ag=lambda x:(x.spot&(abs(np.log(x.prot/x.tess_period))<.1))
    for nm,k in (('control, TESS spin <3 d',cs.fastT),('control, TESS & Gaia same period <3 d',cs.fastT&ag(cs)),('control, TESS & Gaia same, any',cs.tessd&ag(cs)),('control, X-ray',cs.xray),('control, fast and X-ray',cs.fastT&cs.xray),('control, other',~cs.spin)):
        y=cs[k]; O6.append(f'{nm}: far-UV {int(y.dF.sum())}/{len(y)} = {y.dF.mean():.1%}; near-UV {int(y.dN.sum())} = {y.dN.mean():.1%}')
    for g in ('B','A'):
        x=W[W.grp==g]
        for nm,k in (('TESS spin <3 d',x.fastT),('TESS & Gaia same <3 d',x.fastT&ag(x)),('TESS 3-10',x.tessd&x.tess_period.between(3,10)),('TESS >10',x.tessd&(x.tess_period>10)),('TESS tested, no spin',x.in_tess_test&~x.tess),('ZTF spin',x.zdet)):
            y=x[k]; O6.append(f'{g} {nm}: far-UV {int(y.dF.sum())}/{len(y)} = {y.dF.mean():.1%}')
        y=x[x.in_tess_test]; a,b=y[y.dF],y[~y.dF]; O6.append(f'{g} in TESS test: of far-UV stars {int(a.tess.sum())}/{len(a)} spin in TESS ({a.tess.mean():.0%}); of the rest {int(b.tess.sum())}/{len(b)} ({b.tess.mean():.1%}) p={fisher_exact([[a.tess.sum(),(~a.tess).sum()],[b.tess.sum(),(~b.tess).sum()]])[1]:.1e}; fast {int(a.fastT.sum())}/{len(a)} vs {int(b.fastT.sum())}/{len(b)}')
    for nm,k in (('B spinning',(W.grp=='B')&W.spin),('B not',(W.grp=='B')&~W.spin),('A spinning',(W.grp=='A')&W.spin),('A not',(W.grp=='A')&~W.spin),('control',W.grp=='control')):
        y=W[k&W.dF&W.dN]; O6.append(f'far minus near UV colour, {nm}: n={len(y)} median {y.fuvc.median():.2f} (16-84 {y.fuvc.quantile(.16):.2f} to {y.fuvc.quantile(.84):.2f}); below 0.7: {int((y.fuvc<.7).sum())}; M_FUV median {y.MF.median():.1f}')
    O6.append('control far-UV stars: '+W[(W.grp=='control')&W.dF][['source_id','fuv','nuv','fuvc','tess_period','prot','xray','amrf','m2_dark','eccentricity','dist_pc','phot_g_mean_mag']].round(2).to_string())
    # WD brightness vs spin for A+B with far-UV and a TESS period
    y=W[(W.grp!='control')&W.dF&(W.fuvc<.7)]; from scipy.stats import spearmanr
    z=y[y.tessd]; O6.append(f'hot-WD candidates (colour<0.7): {len(y)} (A {int((y.grp=="A").sum())}, B {int((y.grp=="B").sum())}), in TESS test {int(y.in_tess_test.sum())}, TESS spinners {len(z)}; M_FUV vs period rho={spearmanr(z.MF,z.tess_period)[0]:.2f} p={spearmanr(z.MF,z.tess_period)[1]:.2e}')
    t=y[y.in_tess_test]; 
    for lo,hi in ((0,10.5),(10.5,11.5),(11.5,12.5),(12.5,13.5),(13.5,17)):
        q=t[t.MF.between(lo,hi)]
        if len(q): O6.append(f'  M_FUV {lo}-{hi}: n={len(q)}, spin {q.tess.mean():.0%}, <3 d {q.fastT.mean():.0%}, median period {q[q.tess].tess_period.median():.2f}')
    # chance matches: shift 60 arcsec north
    xx=w.iloc[:2000]; q={'service':'Mast.Galex.Crossmatch','data':{'fields':[{'name':'ra','type':'float'},{'name':'dec','type':'float'},{'name':'sid','type':'string'}],'data':[{'ra':float(a),'dec':float(b)+1/60,'sid':str(s)} for a,b,s in zip(xx.ra7,xx.de7,xx.source_id)]},'params':{'raColumn':'ra','decColumn':'dec','radius':3/3600},'format':'json','pagesize':20000,'page':1}
    j=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=60).json(); sh=pd.DataFrame(j['data']); sh['fuv_magerr']=pd.to_numeric(sh.fuv_magerr); sh['fuv_mag']=pd.to_numeric(sh.fuv_mag); O6.append(f'chance matches 60" away: {sh.sid.nunique()} of 2000 any, {sh[(sh.fuv_mag>0)&(sh.fuv_magerr<.3)].sid.nunique()} far-UV')
except Exception: O6.append(traceback.format_exc()[-900:])
print('\n'.join(O6)+'\nENDGX4')

# ---- next cell ----
#zz5
O7=['TG1']
try:
    open(PJ+'nb11_uv_results_v1.txt','w').write('\n\n'.join('\n'.join(x) for x in (O2,O5,O6)))
    X=W[(W.grp!='control')&W.in_tess_test].copy(); X['tessf']=X.tess.astype(float); X['f3']=X.fastT.astype(float); X['f310']=(X.tess&X.tess_period.between(3,10)).astype(float); X['s10']=(X.tess&(X.tess_period>10)).astype(float); X['cleanf']=X.clean.astype(float)
    d=match(X[X.dF],X[~X.dF],FEATS+['abs_b'],.6); d=d[['set','source_id','target']].merge(X,on='source_id'); bl=balance(d,FEATS+['abs_b']).abs()
    for c in ('tessf','f3','f310','s10','cleanf'): r=compare(d,c); O7.append(f'UV vs not-UV (A+B, matched) {c}: {r["k"]}/{r["n"]} = {r["rate"]:.1%} vs {r["control"]:.1%} ({100*r["lo"]:+.1f} to {100*r["hi"]:+.1f}) p={r["p"]:.4f} worst {bl.max():.2f} {bl.idxmax()}')
    a=X[X.dF]; b=X[~X.dF]; O7.append(f'A+B TESS tested: UV {int(a.tess.sum())}/{len(a)}, no UV {int(b.tess.sum())}/{len(b)}; fast<3 {int(a.fastT.sum())}/{len(a)} vs {int(b.fastT.sum())}/{len(b)}; fisher {fisher_exact([[a.tess.sum(),(~a.tess).sum()],[b.tess.sum(),(~b.tess).sum()]])[1]:.1e}')
    ct=W[(W.grp=='control')&W.in_tess_test]; O7.append(f'controls TESS tested {len(ct)}: UV {int(ct.dF.sum())}, spin {int(ct.tess.sum())}, both {int((ct.dF&ct.tess).sum())}')
    O7.append(f'A+B excess outside UV stars: TESS spin no-UV B {W[(W.grp=="B")&W.in_tess_test&~W.dF].tess.mean():.2%}, A {W[(W.grp=="A")&W.in_tess_test&~W.dF].tess.mean():.2%}, controls {ct.tess.mean():.2%}')
    dm=dZ[['set','source_id','target','det','P']].copy(); dm['p10']=dm.det*(dm.P<10); O7.append(f'ZTF main, only <10 d: B {int(dm[dm.target].p10.sum())}/{int(dm.target.sum())} vs {int(dm[~dm.target].p10.sum())}/{int((~dm.target).sum())} fisher {fisher_exact([[int(dm[dm.target].p10.sum()),int(dm.target.sum()-dm[dm.target].p10.sum())],[0,int((~dm.target).sum())]])[1]:.1e}; all {fisher_exact([[13,298],[0,440]])[1]:.1e}')
    b=W[(W.grp=='B')&W.source_id.isin(ZP[ZP.ok==True].source_id)]; O7.append(f'ZTF B: UV stars spinning {int(b[b.dF].zdet.sum())}/{int(b.dF.sum())}, others {int(b[~b.dF].zdet.sum())}/{int((~b.dF).sum())}')
    # targets
    for c in ('nb8_apogee_v1.csv','nb8_galah_v1.csv','nb8_lamost_lrs_v1.csv','nb9_lamost_mrs_v1.csv'): pass
    pth=lambda f: DATA_DIR+f if os.path.exists(DATA_DIR+f) else PJ+f
    Tt=W[(W.grp!='control')&((W.spin&W.dF)|((W.grp=='B')&W.spin))].copy(); Tt['ZTF_period_d']=Tt.source_id.map(ZP.set_index('source_id').P).where(Tt.zdet); Tt['vtan']=10**Tt.log_vtan
    u=lambda ra,de:(lambda r,d:np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])(np.radians(np.asarray(ra,float)),np.radians(np.asarray(de,float)))
    def nr(f,ep,cols):
        c=pd.read_csv(pth(f),low_memory=False); c=c[c.ra.notna()&c.dec.notna()].reset_index(drop=True); ra=Tt.ra+Tt.pmra*(ep-2017.5)/3.6e6/np.cos(np.radians(Tt.dec)); de=Tt.dec+Tt.pmdec*(ep-2017.5)/3.6e6; ds,ii=cKDTree(u(c.ra,c.dec)).query(u(ra,de),distance_upper_bound=np.radians(2/3600)); return [c.iloc[j][cols].tolist() if np.isfinite(s) else None for s,j in zip(ds,ii)]
    Tt['ap']=nr('nb8_apogee_v1.csv',2000.,['nvis','vsini']); Tt['gal']=nr('nb8_galah_v1.csv',2016.,['vsini','rv_comp_1']); l1=pd.concat([pd.read_csv(pth(f),low_memory=False)[['source_id','LMJD']] for f in ('nb8_lamost_lrs_v1.csv','nb9_lamost_mrs_v1.csv')]).drop_duplicates().groupby('source_id').size(); Tt['lam']=Tt.source_id.map(l1)
    Tt['existing_spectra']=[';'.join(filter(None,[f'APOGEE {int(a[0])} visits vsini {a[1]:.1f}' if a else '',f'GALAH vsini {g[0]:.1f}' if g else '',f'LAMOST {int(l)} nights' if l==l and l else ''])) for a,g,l in zip(Tt.ap,Tt.gal,Tt.lam)]
    Tt['priority']=np.where(Tt.dF,1,2); Tt['hot_white_dwarf_seen']=np.where(Tt.dF,'yes','no'); Tt['P_orb_d']=Tt.period; Tt['ok_sel']=Tt.grp
    out=Tt.rename(columns={'grp':'group','ra':'ra_deg','dec':'dec_deg','phot_g_mean_mag':'G','eccentricity':'e','m1':'visible_star_mass','m2_dark':'companion_mass','vtan':'v_tan_kms','tess_period':'TESS_period_d','prot':'Gaia_period_d','fuv':'GALEX_FUV','nuv':'GALEX_NUV','xray':'X_ray'}); out['TESS_period_d']=out.TESS_period_d.where(out.tessd)
    cols=['priority','source_id','group','ra_deg','dec_deg','G','dist_pc','TESS_period_d','ZTF_period_d','Gaia_period_d','P_orb_d','e','visible_star_mass','companion_mass','n_sigma_dark','v_tan_kms','GALEX_FUV','GALEX_NUV','X_ray','existing_spectra']; out=out.sort_values(['priority','G'])[cols].copy(); 
    for c,k in dict(ra_deg=6,dec_deg=6,G=2,dist_pc=0,TESS_period_d=3,ZTF_period_d=3,Gaia_period_d=2,P_orb_d=1,e=3,visible_star_mass=2,companion_mass=2,n_sigma_dark=1,v_tan_kms=0,GALEX_FUV=2,GALEX_NUV=2).items(): out[c]=out[c].astype(float).round(k)
    out.to_csv(PJ+'targets_for_astronomer_v1.csv',index=False); TGT=out; O7.append(f'targets {len(out)}: priority1 {int((out.priority==1).sum())} (B {int(((out.priority==1)&(out.group=="B")).sum())}), G<14 {int((out.G<14).sum())}'); O7.append(out[out.G<14.75].head(40).drop(columns=['X_ray']).to_string(index=False))
except Exception: O7.append(traceback.format_exc()[-1200:])
print('\n'.join(O7)+'\nENDTG1')

# ---- next cell ----
#zz5
O8=['TG2']
try:
    from scipy.stats import spearmanr, rankdata
    W['hot']=W.dF&(W.fuvc<.7); X=W[(W.grp!='control')&W.in_tess_test]; ct=W[(W.grp=='control')&W.in_tess_test]
    O8.append(f'hot-WD colour: A {int(((W.grp=="A")&W.hot).sum())}, B {int(((W.grp=="B")&W.hot).sum())}, controls {int(((W.grp=="control")&W.hot).sum())} of {int((W.grp=="control").sum())}; TESS-tested hot {int(X.hot.sum())}: spin {int(X[X.hot].tess.sum())}, <3 d {int(X[X.hot].fastT.sum())}; not hot {int((~X.hot).sum())}: spin {int(X[~X.hot].tess.sum())}, <3 {int(X[~X.hot].fastT.sum())}; control hot {int(ct.hot.sum())}, spin {int(ct[ct.hot].tess.sum())}; share of all A+B <3d spinners that are hot {X[X.fastT].hot.mean():.0%} n={int(X.fastT.sum())}; with Gaia agreeing {int((X.fastT&ag(X)&X.hot).sum())}/{int((X.fastT&ag(X)).sum())}; control fast hot {int(ct[ct.fastT].hot.sum())}/{int(ct.fastT.sum())}')
    z=X[X.hot&X.tess]; R=lambda a:rankdata(a); 
    def part(a,b,cs):
        M_=np.c_[np.ones(len(a)),*[R(c) for c in cs]]; ra=R(a)-M_@np.linalg.lstsq(M_,R(a),rcond=None)[0]; rb=R(b)-M_@np.linalg.lstsq(M_,R(b),rcond=None)[0]; return np.corrcoef(ra,rb)[0,1]
    O8.append(f'spin-down: n={len(z)} rho {spearmanr(z.MF,z.tess_period)[0]:.2f} p {spearmanr(z.MF,z.tess_period)[1]:.4f}; allowing for distance, brightness, colour {part(z.MF,z.tess_period,[z.dist_pc,z.abs_g,z.colour]):.2f}; B only {spearmanr(z[z.grp=="B"].MF,z[z.grp=="B"].tess_period)}; A only {spearmanr(z[z.grp=="A"].MF,z[z.grp=="A"].tess_period)}')
    for lo,hi in ((0,11.5),(11.5,12),(12,12.5),(12.5,17)):
        q=z[z.MF.between(lo,hi)]; O8.append(f'  M_FUV {lo}-{hi}: {len(q)} spinners, median period {q.tess_period.median():.2f} d')
    T2=TGT.copy(); T2['Gaia_period_d']=T2.Gaia_period_d.where(T2.Gaia_period_d>.05); T2['priority']=T2.source_id.map(W.set_index('source_id').hot).map({True:1,False:2}); T2=T2.sort_values(['priority','G']); O8.append(f'priority 1: {int((T2.priority==1).sum())} (B {int(((T2.priority==1)&(T2.group=="B")).sum())}); priority 2 {int((T2.priority==2).sum())} (B {int(((T2.priority==2)&(T2.group=="B")).sum())}); G range p1 {T2[T2.priority==1].G.min()}-{T2[T2.priority==1].G.max()}; G<14 p1 {int(((T2.priority==1)&(T2.G<14)).sum())}; B spinners G<14 {int(((T2.group=="B")&(T2.G<14)).sum())}')
    T2.to_csv(PJ+'targets_for_astronomer_v1.csv',index=False); O8.append(T2[(T2.priority==1)&(T2.group=='B')].head(8)[['source_id','G','TESS_period_d','ZTF_period_d','GALEX_FUV','GALEX_NUV']].to_string(index=False)); O8.append(T2[(T2.priority==2)&(T2.G<14)][['source_id','group','G','TESS_period_d','ZTF_period_d','GALEX_FUV','GALEX_NUV']].to_string(index=False))
    open(PJ+'nb11_uv_code_v1.py','w').write('\n\n# ---- next cell ----\n'.join(In[-9:])); 
    ids=','.join("'Gaia DR3 %d'"%s for s in T2[(T2.priority==1)].source_id)
    try:
        r=requests.get('https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',params=dict(request='doQuery',lang='adql',format='csv',query=f"SELECT ident.id, main_id, otype_txt, sp_type, nbref FROM ident JOIN basic ON ident.oidref=basic.oid WHERE ident.id IN ({ids})"),timeout=25); O8.append(f'SIMBAD {r.status_code} {r.text[:2500]}')
    except Exception as e: O8.append('SIMBAD '+str(e)[:150])
    try: r=requests.get('https://gaia.aip.de/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY="SELECT TOP 1 * FROM gaiadr4.rvs_epoch_parameters_double"),timeout=8); O8.append(f'AIP {r.status_code} {r.text[:60]}')
    except Exception as e: O8.append('AIP '+str(e)[:100])
except Exception: O8.append(traceback.format_exc()[-1200:])
open(PJ+'nb11_uv_results_v1.txt','a').write('\n\n'+'\n'.join(O7)+'\n\n'+'\n'.join(O8))
print('\n'.join(O8)+'\nENDTG2')