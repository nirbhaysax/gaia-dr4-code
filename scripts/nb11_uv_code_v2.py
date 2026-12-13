#zz5
import os,sys
print('AA1',os.path.isdir('/content/drive/MyDrive'),'GA' in globals(),os.listdir('/content'),'ENDAA1')

# ---- next cell ----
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

# ---- next cell ----
#zz5
O9=['VF1']
t="""6600395342653460224 336.32188 -34.33314 12.07 4.87 1914 0.05 0.77 0.55 -2.8 85 17.98 17.43
4243990161665384064 302.90449 3.04345 12.74 4.16 818 0.25 0.78 0.54 -3.7 31 17.83 17.51
3418638116139935360 74.99035 23.54497 12.87 1.18 1314 0.04 0.69 0.59 2.1 18 16.61 16.83
3804825112784715520 163.55394 0.25543 13.10 8.33 1485 0.19 0.77 0.51 -5.3 51 18.54 18.22
6847619643103204480 304.08893 -25.48894 13.38 6.01 1959 0.28 0.80 0.50 -6.4 72 19.60 19.06
1163432771344834816 227.97413 7.31511 13.60 6.21 137 0.01 0.75 0.55 -2.2 80 19.62 19.15
721340105256087040 159.74220 22.07001 13.61 3.04 83 0.02 0.67 0.48 -0.4 44 18.28 18.19
989155574137539712 113.64523 56.75902 13.80 6.49 208 0.03 0.78 0.55 -2.8 32 19.59 19.40
5120661774970662912 31.30474 -26.37359 13.82 2.18 1923 0.09 0.74 0.56 -1.2 13 19.07 18.72
5116359111093274752 34.19156 -28.27873 13.92 0.40 833 0.04 0.66 0.52 2.0 31 17.26 17.43
1694057392147293952 229.72792 68.73698 13.95 2.15 167 0.09 0.80 0.49 -6.2 29 19.05 18.79
1372984431876717568 237.20343 36.35266 13.95 0.63 988 0.09 0.62 0.46 3.1 71 18.31 17.99
3800473112618500480 173.00740 3.47551 14.54 0.55 165 0.12 0.63 0.51 2.9 79 18.61 18.59"""
try:
    Q=T2.set_index('source_id'); bad=0
    for L in t.split('\n'):
        p=L.split(); r=Q.loc[int(p[0])]; pr=r.TESS_period_d if r.TESS_period_d==r.TESS_period_d else r.ZTF_period_d
        for nm,a,b,tol in zip(('ra','dec','G','P','Po','e','m1','m2','s','v','F','N'),map(float,p[1:]),(r.ra_deg,r.dec_deg,r.G,pr,r.P_orb_d,r.e,r.visible_star_mass,r.companion_mass,r.n_sigma_dark,r.v_tan_kms,r.GALEX_FUV,r.GALEX_NUV),(1e-5,1e-5,.006,.006,.6,.006,.006,.006,.06,.6,.006,.006)):
            if abs(a-b)>tol: bad+=1; O9.append(f'{p[0]} {nm} typed {a} file {b}')
    p1=T2[T2.priority==1]; O9.append(f'bad {bad}; first 12 p1 match {p1.head(12).source_id.astype(str).tolist()==[L.split()[0] for L in t.split(chr(10))[:12]]}; rows {len(pd.read_csv(PJ+"targets_for_astronomer_v1.csv"))}'); O9.append(str((GA[GA.n_sigma_dark>2].eccentricity<.25).mean())+f' {len(GA)} max dist {GA.dist_pc.max():.0f}')
    O9.append(f'A+B fast <3 UV {int((X.fastT&X.dF).sum())}/{int(X.fastT.sum())}; B no-UV {X[(X.grp=="B")&~X.dF].tess.mean():.3f}')
except Exception: O9.append(traceback.format_exc()[-600:])
print('\n'.join(O9)+'\nENDVF1')

# ---- next cell ----
#zz5
OA=['AP1']
for u in ('https://gaia.aip.de/','https://gaia.aip.de/query/','https://gaia.aip.de/tap/availability','https://gaia.aip.de/tap/capabilities','https://gaia.aip.de/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+TOP+1+source_id+FROM+gaiadr3.gaia_source','https://gaia.aip.de/uws/query/'):
    for ua in (None,'Mozilla/5.0 (Windows NT 10.0; Win64; x64) Chrome/140 Safari/537.36'):
        try: r=requests.get(u,headers={'User-Agent':ua} if ua else {},timeout=12); OA.append(f'{u[19:70]} ua={bool(ua)} {r.status_code} maint={"maintenance" in r.text} {r.text[:120]!r}')
        except Exception as e: OA.append(f'{u[19:60]} {type(e).__name__}')
print('\n'.join(OA)+'\nENDAP1')

# ---- next cell ----
#zz5
OB_=['AP2']
try:
    r=requests.get('https://gaia.aip.de/tap/availability',timeout=12); OB_.append(r.text[-500:])
    r=requests.post('https://gaia.aip.de/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',RESPONSEFORMAT='csv',QUERY='SELECT TOP 2 * FROM gaiadr4.rvs_epoch_parameters_double'),timeout=40); OB_.append(f'POST sync {r.status_code} {r.text[:150]!r}')
    r=requests.post('https://gaia.aip.de/tap/async',data=dict(REQUEST='doQuery',LANG='ADQL',PHASE='RUN',RESPONSEFORMAT='csv',QUERY='SELECT TOP 2 * FROM gaiadr4.rvs_epoch_parameters_double'),timeout=40); OB_.append(f'POST async {r.status_code} {r.url} {r.text[:1500]!r}')
    if '/async/' in r.url:
        for k in range(6):
            time.sleep(4); p=requests.get(r.url+'/phase',timeout=20).text; 
            if p.strip() in('COMPLETED','ERROR','ABORTED'): break
        OB_.append(p[:200]); q=requests.get(r.url+'/results/csv',timeout=30); OB_.append(f'{q.status_code} {q.text[:1500]}'); OB_.append(requests.get(r.url+'/error',timeout=20).text[:500] if p.strip()=='ERROR' else '')
except Exception: OB_.append(traceback.format_exc()[-600:])
print('\n'.join(OB_)+'\nENDAP2')

# ---- next cell ----
#zz5
OC_=['AP3']; aerr=[]
def aip(q,wait=150):
    for a in range(3):
        try:
            r=requests.post('https://gaia.aip.de/tap/async',data=dict(REQUEST='doQuery',LANG='ADQL',PHASE='RUN',QUERY=q),timeout=60); u=r.url; t0=time.time()
            while time.time()-t0<wait:
                p=requests.get(u+'/phase',timeout=30).text.strip()
                if p in('COMPLETED','ERROR','ABORTED'): break
                time.sleep(2)
            if p=='COMPLETED': return pd.read_csv(io.StringIO(requests.get(u+'/results/csv',timeout=120).text))
            aerr.append(p+' '+requests.get(u+'/error',timeout=30).text[:200])
        except Exception as e: aerr.append(f'{type(e).__name__} {str(e)[:120]}')
    return None
DB={}; SG={}
def run_ids(ids,store,q,n):
    ch=[ids[i:i+n] for i in range(0,len(ids),n)]
    def one(k): 
        d=aip(q.format(','.join(map(str,ch[k])))); 
        if d is not None: store[k]=d
    with cf.ThreadPoolExecutor(4) as ex: list(ex.map(one,range(len(ch))))
    return len(ch)
ctl=W[(W.grp=='control')&W.in_tess_test].sample(3000,random_state=1).source_id.tolist(); allT=W[W.grp!='control'].source_id.tolist()
QD="SELECT source_id,transit_id,radial_velocity_primary,radial_velocity_secondary,rv_validity_flag_primary,rv_validity_flag_secondary,obs_time_rv,expected_sig_to_noise FROM gaiadr4.rvs_epoch_parameters_double WHERE source_id IN ({})"
def bg():
    OC_.append(f'double chunks {run_ids(allT+ctl,DB,QD,700)}')
    OC_.append(f'single chunks {run_ids(T2.source_id.tolist(),SG,"SELECT * FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ({})",8)}')
tb_=threading.Thread(target=bg); tb_.start(); tb_.join(30)
print('\n'.join(OC_),len(DB),len(SG),sum(len(x) for x in DB.values()),aerr[-2:],'ENDAP3')

# ---- next cell ----
#zz5
print('AP4',OC_,len(DB),len(SG),{k:len(x) for k,x in DB.items()},{k:len(x) for k,x in SG.items()},aerr[-3:],len(aerr),'ENDAP4')

# ---- next cell ----
#zz5
print('AP4',OC_,len(DB),len(SG),{k:len(x) for k,x in DB.items()},{k:len(x) for k,x in SG.items()},aerr[-3:],len(aerr),'ENDAP4')

# ---- next cell ----
#zz5
san=aip('SELECT source_id,obs_time_rv FROM gaiadr4.rvs_epoch_parameters_double WHERE source_id IN (16733192740608,3418638116139935360)',20)
print('AP5',OC_,len(DB),len(SG),sum(len(x) for x in DB.values()),sorted(DB),{k:len(x) for k,x in SG.items()},len(aerr),'sanity',None if san is None else len(san),'ENDAP5')

# ---- next cell ----
#zz5
OD_=['EP1']
try:
    S=pd.concat(SG.values(),ignore_index=True); S.to_csv(DATA_DIR+'nb11_epoch_rv_v1.csv',index=False); OD_.append(str(S.columns.tolist()))
    S['ok']=S.rv_validity_flag.astype(str).str.lower().eq('true') if 'rv_validity_flag' in S else S.radial_velocity.notna(); v='radial_velocity'; e='radial_velocity_error'
    OD_.append(f'rows {len(S)} valid {int((S.ok&S[v].notna()).sum())} stars {S.source_id.nunique()}; error quantiles {S[S.ok][e].quantile([.1,.5,.9]).round(1).tolist()}; time {S.obs_time_rv.min()} {S.obs_time_rv.max()}')
    tt=T2.set_index('source_id'); out=[]
    for s,x in S[S.ok&S[v].notna()&(S[e]<25)].groupby('source_id'):
        if len(x)<8 or s not in tt.index: continue
        q=tt.loc[s]; t,y,er=x.obs_time_rv.values.astype(float),x[v].values.astype(float),np.sqrt(x[e].values.astype(float)**2+1)
        med=np.median(y); k=abs(y-med)<max(60,6*np.median(er)); t,y,er=t[k],y[k],er[k]; w_=1/er
        Pr=q.TESS_period_d if q.TESS_period_d==q.TESS_period_d else q.ZTF_period_d
        base=[np.ones_like(t)]
        def kcols(T0):
            M=2*np.pi*((t-T0)/q.P_orb_d%1); E=M.copy()
            for _ in range(30): E=E-(E-q.e*np.sin(E)-M)/(1-q.e*np.cos(E))
            f=2*np.arctan2(np.sqrt(1+q.e)*np.sin(E/2),np.sqrt(1-q.e)*np.cos(E/2)); return [np.cos(f),np.sin(f)]
        def chi(cols): A_=np.array(cols).T*w_[:,None]; c,_,_,_=np.linalg.lstsq(A_,y*w_,rcond=None); return float(((A_@c-y*w_)**2).sum()),c
        T0s=np.linspace(0,q.P_orb_d,40,endpoint=False); fits=[(chi(base+kcols(T))[0],T) for T in T0s]; c0,Tb=min(fits); Kb=np.hypot(*chi(base+kcols(Tb))[1][1:3]); cn0=chi(base)[0]
        ps=Pr*np.linspace(.97,1.03,400); best=(1e9,0,0)
        for p in ps:
            c,co=chi(base+kcols(Tb)+[np.cos(2*np.pi*t/p),np.sin(2*np.pi*t/p)]); 
            if c<best[0]: best=(c,p,np.hypot(*co[3:5]))
        m=1; dof=max(len(t)-5,1); red=c0/dof
        # detection limit: amplitude that would raise chi2 by 25 for a random phase
        Klim=np.sqrt(25*max(red,1)*2/np.sum(w_**2)); mlim=next((mm for mm in np.arange(.005,1,.005) if 212.9*mm*.8/(q.visible_star_mass+mm)**(2/3)*Pr**(-1/3)>Klim),np.nan)
        out.append(dict(source_id=s,prio=q.priority,group=q.group,G=q.G,Prot=Pr,n=len(t),err=np.median(er),sd=np.std(y),redchi_const=cn0/max(len(t)-1,1),redchi_orbit=red,K_orbit=Kb,dchi_spin=c0-best[0],K_spin=best[2],Klim=Klim,m_lim=mlim))
    EV=pd.DataFrame(out).sort_values('G'); EV.to_csv(PJ+'nb11_epoch_rv_test_v1.csv',index=False); OD_.append(f'tested {len(EV)}; could have seen 0.1 Sun: {int((EV.m_lim<=.1).sum())}, 0.2 Sun: {int((EV.m_lim<=.2).sum())}'); OD_.append(EV[EV.m_lim<.4].round(3).to_string())
except Exception: OD_.append(traceback.format_exc()[-900:])
print('\n'.join(OD_)+'\nENDEP1')

# ---- next cell ----
#zz5
OE_=['EP2']
try:
    from astropy.timeseries import LombScargle
    for s in (6011744274878969600,3418638116139935360,721340105256087040,4243990161665384064,6600395342653460224):
        x=S[(S.source_id==s)&S.ok&S.radial_velocity.notna()]; t,y,er=x.obs_time_rv.values.astype(float),x.radial_velocity.values.astype(float),np.sqrt(x.radial_velocity_error.values.astype(float)**2+1); q=tt.loc[s]
        f=np.arange(1/3000,4,1/20000); ls=LombScargle(t,y,er); P_=ls.power(f); tops=[]; pw=P_.copy()
        for _ in range(4): i=pw.argmax(); tops.append((round(1/f[i],4),round(float(pw[i]),3))); pw[abs(f-f[i])<.002]=0
        p=tops[0][0]; th=ls.model_parameters(1/p); rr=y-ls.model(t,1/p)
        OE_.append(f'{s} G {q.G} Porb {q.P_orb_d} Prot {q.TESS_period_d} n {len(t)} span {t.max()-t.min():.0f}: best RV periods {tops}; FAP {ls.false_alarm_probability(P_.max(),minimum_frequency=f[0],maximum_frequency=f[-1]):.1e}; amp {np.hypot(th[1],th[2]):.1f}; resid sd {rr.std():.1f} err {np.median(er):.1f}; range {y.min():.0f} to {y.max():.0f}; vbroad {x.vbroad.median()}')
    c=W[W.source_id==6011744274878969600].iloc[0]; OE_.append(f'6011: e {c.eccentricity:.2f} Porb {c.period:.0f} m1 {c.m1:.2f} m2 {c.m2_dark:.2f} nsig {c.n_sigma_dark:.1f} uv {c.dF}')
except Exception: OE_.append(traceback.format_exc()[-700:])
open(PJ+'nb11_uv_results_v1.txt','a').write('\n\n'+'\n'.join(OD_+OE_)+f'\nDR4 double-lined epochs: 0 of {len(allT)} A+B, 0 of {len(ctl)} controls')
print('\n'.join(OE_)+'\nENDEP2')

# ---- next cell ----
#zz5
OF_=['GQ1']
CEN=r'''
R4=pd.read_csv(DATA_DIR+'nb6_rv_v1.csv',dtype={'source_id':'int64'}).drop_duplicates('source_id').set_index('source_id')
for nm,ids in (('A (with B)',W[W.grp!='control'].source_id),('B',W[W.grp=='B'].source_id),('controls checked',pd.Series(ctl))):
    r=R4.reindex(ids.values); g=W.set_index('source_id').phot_g_mean_mag.reindex(ids.values); g_est=g-.75
    OF_.append(f'{nm}: {len(ids)}; in RVS table {int(r.rv_nb_transits.notna().sum())}; grvs measured {int(r.grvs_mag.notna().sum())}; grvs<=14 measured {int((r.grvs_mag<=14).sum())}; estimated grvs (G-0.75) <=14: {int((g_est<=14).sum())}, <=12: {int((g_est<=12).sum())}; G<12.5 {int((g<12.5).sum())}; with radial_velocity_error {int(r.radial_velocity_error.notna().sum())}; offset check {float((g-r.grvs_mag).median()):.2f}')
'''
try: exec(CEN,globals())
except Exception: OF_.append(traceback.format_exc()[-600:])
# background: valid epoch counts for a random sample, and how bright Gaia's double-lined stars are
SMP=W[W.grp!='control'].sample(1200,random_state=3).source_id.tolist()+W[W.grp=='B'].sample(400,random_state=3).source_id.tolist(); SMPC=pd.Series(ctl).sample(600,random_state=3).tolist(); CT={}; DBL=[]
def bg2():
    run_ids(SMP+SMPC,CT,"SELECT source_id, COUNT(*) AS n, SUM(CASE WHEN rv_validity_flag THEN 1 ELSE 0 END) AS nv FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ({}) GROUP BY source_id",50)
def bg3(): DBL.append(aip("SELECT TOP 20000 source_id, grvs_mag FROM gaiadr4.rvs_epoch_parameters_double"))
tb2=threading.Thread(target=bg2); tb2.start(); tb3=threading.Thread(target=bg3); tb3.start(); tb3.join(25)
OF_.append(f'{len(CT)} {aerr[-2:]} dbl {None if not DBL or DBL[0] is None else (len(DBL[0]),DBL[0].grvs_mag.quantile([.5,.9,.95,.99]).round(2).tolist())}')
if CT: OF_.append(str(next(iter(CT.values())).head(3)))
print('\n'.join(OF_)+'\nENDGQ1')

# ---- next cell ----
#zz5
OG_=['GQ2']
try:
    from astropy.timeseries import LombScargle
    CT={}; aerr.clear(); 
    def bg4(): run_ids(SMP+SMPC,CT,"SELECT source_id, rv_validity_flag, COUNT(*) AS n FROM gaiadr4.rvs_epoch_parameters_single WHERE source_id IN ({}) GROUP BY source_id, rv_validity_flag",25)
    tb4=threading.Thread(target=bg4); tb4.start()
    for nm,ids in (('A (with B)',W[W.grp!='control'].source_id),('B',W[W.grp=='B'].source_id),('controls checked',pd.Series(ctl))):
        r=R4.reindex(ids.values); g=W.set_index('source_id').phot_g_mean_mag.reindex(ids.values).values; gg=np.where(r.grvs_mag.notna(),r.grvs_mag,g-1.0); OG_.append(f'{nm}: grvs (measured, else G-1.0) <=14 {int((gg<=14).sum())}, <=11 {int((gg<=11).sum())}, <=10.5 {int((gg<=10.5).sum())}; brightest G {np.nanmin(g):.2f}')
    # refined inner-star test
    def kc(t,P,e,T0):
        M=2*np.pi*((t-T0)/P%1); E=M.copy()
        for _ in range(40): E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2)); return np.c_[np.ones_like(t),np.cos(f),np.sin(f)]
    inc=Table.read(DATA_DIR+'orbits_d1kpc_v1.fits')[['source_id','inclination']].to_pandas().drop_duplicates('source_id'); inc['source_id']=inc.source_id.astype('int64'); inc=inc.set_index('source_id').inclination
    ids=EV[EV.m_lim<=.1].source_id.tolist()+[3418638116139935360,3800473112618500480]; W1=W.drop_duplicates('source_id').set_index('source_id'); res=[]; rng=np.random.default_rng(0)
    for s in ids:
        x=S[(S.source_id==s)&S.ok&S.radial_velocity.notna()]; q=W1.loc[s]; Pr=q.tess_period if q.in_tess_test and q.tess else float(tt.loc[s].ZTF_period_d); ntot=int((S.source_id==s).sum())
        if len(x)<8: res.append(dict(source_id=s,G=q.phot_g_mean_mag,Prot=Pr,Porb=q.period,e=q.eccentricity,n=len(x),n_all=ntot)); continue
        t,y,er=x.obs_time_rv.values.astype(float),x.radial_velocity.values.astype(float),x.radial_velocity_error.values.astype(float)
        T0=np.linspace(0,q.period,60,endpoint=False); Bs=[kc(t,q.period,q.eccentricity,T)/er[:,None] for T in T0]; Qs=[np.linalg.qr(b)[0] for b in Bs]
        def wide(Y): yy=Y/er; c=[float(yy@yy-((Qm.T@yy)**2).sum()) for Qm in Qs]; i=int(np.argmin(c)); return c[i],i
        c0,i=wide(y); co=np.linalg.lstsq(Bs[i],y/er,rcond=None)[0]; mod=(Bs[i]@co)*er; K=np.hypot(co[1],co[2]); dof=len(t)-4; infl=np.sqrt(max(1,c0/dof)); K1=29.78*q.m2_dark/(q.m1+q.m2_dark)**(2/3)*(q.period/365.25)**(-1/3)/np.sqrt(1-q.eccentricity**2)*np.sin(np.radians(inc.get(s,90)))
        ps=Pr*np.linspace(.985,1.015,40)
        def dspin(Y,ii):
            b=0
            R_=Y/er-Qs[ii]@(Qs[ii].T@(Y/er)); s2=max(1,(R_@R_)/dof)
            for p in ps: X_=np.c_[np.cos(2*np.pi*t/p),np.sin(2*np.pi*t/p)]/er[:,None]; X_=X_-Qs[ii]@(Qs[ii].T@X_); c=np.linalg.lstsq(X_,R_,rcond=None)[0]; b=max(b,float(R_@R_-((R_-X_@c)**2).sum()))
            return b/s2
        ob=dspin(y,i); nul=[]
        for _ in range(200): Y=mod+rng.normal(0,er*infl); ch,ii=wide(Y); nul.append((dspin(Y,ii),ch))
        nul=np.array(nul); th=np.quantile(nul[:,0],.99); tc=max(np.quantile(nul[:,1],.99),c0)
        def rate(m,P,si,N=150):
            k=0
            for _ in range(N):
                p=P() ; a=212.9*m*si()/(q.m1+m)**(2/3)*p**(-1/3); Y=mod+rng.normal(0,er*infl)+a*np.sin(2*np.pi*t/p+rng.random()*6.283); ch,ii=wide(Y); k+=(ch>tc) or (dspin(Y,ii)>th)
            return k/N
        iso=lambda: np.sqrt(1-rng.random()**2)
        res.append(dict(source_id=s,G=q.phot_g_mean_mag,Prot=Pr,Porb=q.period,e=q.eccentricity,UV=bool(q.dF and q.fuvc<.7),n=len(t),n_all=ntot,err=np.median(er),sd=y.std(ddof=1),K1_pred=K1,K_fit=K,resid_rms=(y-mod).std(),redchi=c0/dof,spin_p=float((nul[:,0]>=ob).mean()),d01_locked=rate(.1,lambda:Pr,iso),d01_lock_sin5=rate(.1,lambda:Pr,lambda:rng.uniform(.5,1)),d02_locked=rate(.2,lambda:Pr,iso),d01_wide=rate(.1,lambda:np.exp(rng.uniform(np.log(.5),np.log(15))),iso)))
    RV=pd.DataFrame(res); RV.to_csv(PJ+'nb11_inner_star_test_v2.csv',index=False); OG_.append(RV.round(2).to_string())
except Exception: OG_.append(traceback.format_exc()[-900:])
print('\n'.join(OG_)+'\nENDGQ2')

# ---- next cell ----
#zz5
OH_=['GQ3']
try:
    c=pd.concat(CT.values()) if CT else pd.DataFrame({'source_id':[],'rv_validity_flag':[],'n':[]}); okc=c[c.rv_validity_flag.astype(str).str.lower().isin(['true','t','1'])]; n5=set(okc[okc.n>=8].source_id); n1=set(okc.source_id); done=len(CT)*25
    tested=set(sum([ (SMP+SMPC)[k*25:(k+1)*25] for k in CT],[])); 
    for nm,l in (('A sample',SMP[:1200]),('B sample',SMP[1200:]),('control sample',SMPC)): z=[s for s in l if s in tested]; OH_.append(f'{nm}: {len(z)} queried, any valid epoch RV {sum(s in n1 for s in z)}, 8+ valid {sum(s in n5 for s in z)}')
    OH_.append(f'chunks {len(CT)} alive {tb4.is_alive()} err {aerr[-1:]}')
except Exception: OH_.append(traceback.format_exc()[-400:])
try:
    X=W[(W.grp!='control')&W.in_tess_test]; ct=W[(W.grp=='control')&W.in_tess_test]
    for nm,lo,hi in (('<3',0,3),('3-10',3,10),('>10',10,99)):
        a=X[X.tess&X.tess_period.between(lo,hi)]; b=ct[ct.tess&ct.tess_period.between(lo,hi)]; bb=X[(X.grp=='B')&X.tess&X.tess_period.between(lo,hi)]; OH_.append(f'TESS {nm} d: far-UV A {int(a.dF.sum())}/{len(a)} (B {int(bb.dF.sum())}/{len(bb)}), hot colour {int(a.hot.sum())}; controls {int(b.dF.sum())}/{len(b)}; median distance {a.dist_pc.median():.0f} vs {b.dist_pc.median():.0f}; controls near enough to show M_FUV 12.3 at 20.5: {int((b.dist_pc<435).sum())}')
    zb=W[(W.grp=='B')&W.zdet]; zc=W[(W.grp=='control')&W.source_id.isin(ZP[(ZP.ok==True)&(ZP.det==True)].source_id)]; OH_.append(f'ZTF spinners far-UV: B {int(zb.dF.sum())}/{len(zb)}, controls {int(zc.dF.sum())}/{len(zc)}; B TESS spinners {int(W[(W.grp=="B")&W.tessd].dF.sum())}/{int(((W.grp=="B")&W.tessd).sum())}')
    h=W[(W.grp!='control')&W.hot]; OH_.append(f'M_FUV hot: {h.MF.quantile([.05,.5,.95]).round(1).tolist()}; active control M_FUV {W[(W.grp=="control")&W.dF&W.spin][["source_id","MF","fuvc","tess_period"]].round(2).values.tolist()}')
    q=W[W.source_id==6600395342653460224].iloc[0]; OH_.append(f'G12.1: FUV {q.fuv:.2f} NUV {q.nuv:.2f} d {q.dist_pc:.1f} M_FUV {q.MF:.2f} M_NUV {q.nuv-5*np.log10(q.dist_pc)+5:.2f} colour {q.colour:.2f} prot_gaia {q.prot} tess {q.tess_period}; nx {q.nx if "nx" in W else None}; GALEX rows '+G_[G_.source_id==6600395342653460224][['survey','dstArcSec','fuv_mag','fuv_magerr','nuv_mag','nuv_magerr','fuv_exptime','nuv_exptime']].round(2).to_string())
    # amplitudes
    ts=pd.read_csv(DATA_DIR+'tars_slim_v1.csv'); OH_.append('tars amp '+str(ts.median_amplitude.describe().round(4).to_dict()))
    u_=lambda ra,de:(lambda r,d:np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])(np.radians(np.asarray(ra,float)),np.radians(np.asarray(de,float)))
    sp=W[(W.grp!='control')&W.tessd].copy(); ra=sp.ra+sp.pmra*(2016-2017.5)/3.6e6/np.cos(np.radians(sp.dec)); de=sp.dec+sp.pmdec*(2016-2017.5)/3.6e6; ds,ii=cKDTree(u_(ts.ra,ts.dec)).query(u_(ra,de),distance_upper_bound=np.radians(1.5/3600)); g=np.isfinite(ds); sp['amp']=np.nan; sp.loc[sp.index[g],'amp']=ts.median_amplitude.values[ii[g]]; sp['ncon']=np.nan; sp.loc[sp.index[g],'ncon']=ts.final_n_contams.values[ii[g]]
    for nm,k in (('A hot UV <3',sp.hot&(sp.tess_period<3)),('A hot UV 3-10',sp.hot&sp.tess_period.between(3,10)),('B all <3',(sp.grp=='B')&(sp.tess_period<3)),('all',sp.amp.notna())): y=sp[k]; OH_.append(f'TESS amplitude {nm}: n={int(y.amp.notna().sum())} quantiles {y.amp.quantile([.1,.25,.5,.75]).round(4).tolist()}')
    OH_.append(sp[sp.source_id.isin([6600395342653460224,3418638116139935360,3800473112618500480,3804825112784715520])][['source_id','amp','tess_period','ncon']].to_string())
    LC=pickle.load(open(DATA_DIR+'nb10_ztf_lightcurves_v1.pkl','rb')); am=[]
    for s in zb.source_id:
        t,y,er,md=zclean(LC[int(s)]); P=float(ZP.set_index('source_id').P[s]); ls=LombScargle(t,y,er); p=ls.model_parameters(1/P); am.append((int(s),P,np.hypot(p[1],p[2])))
    am=pd.DataFrame(am,columns=['source_id','P','semi']); am.to_csv(PJ+'nb11_ztf_amplitudes_v1.csv',index=False); OH_.append(f'ZTF r semi-amplitude of 53: <3 d median {am[am.P<3].semi.median():.4f} min {am[am.P<3].semi.min():.4f}; 3-10 {am[am.P.between(3,10)].semi.median():.4f}; >10 {am[am.P>10].semi.median():.4f}; >1%: {int((am.semi>.01).sum())}/53; >2%: {int((am.semi>.02).sum())}; <3d >1% {int(((am.P<3)&(am.semi>.01)).sum())}/{int((am.P<3).sum())}')
    ap=pd.read_csv(DATA_DIR+'nb8_apogee_v1.csv',low_memory=False); r=W[W.source_id==3804825112784715520].iloc[0]; k=(abs(ap.ra-r.ra)<.002)&(abs(ap.dec-r.dec)<.002); OH_.append(ap[k][['apogee_id','nvis','hrv','hrv_scatter','hrv_err','vsini','snr']].to_string())
except Exception: OH_.append(traceback.format_exc()[-900:])
print('\n'.join(OH_)+'\nENDGQ3')

# ---- next cell ----
#zz5
OI_=['GQ4']
try:
    f=pd.read_csv(PJ+'targets_for_astronomer_v1.csv',dtype={'source_id':'int64'}); f['note']=np.where(f.source_id==3418638116139935360,'Gaia velocities scatter more than the orbit explains; inner companion possible',np.where(f.P_orb_d<30,'short orbit: spin may be tidal','')); f.to_csv(PJ+'targets_for_astronomer_v1.csv',index=False); OI_.append(str(f[f.note!=''][['source_id','P_orb_d','TESS_period_d','ZTF_period_d','note']].values.tolist()))
    tb4.join(30); c=pd.concat(CT.values()); okc=c[c.rv_validity_flag.astype(str).str.lower().isin(['true','t','1'])]; n5=set(okc[okc.n>=8].source_id); n1=set(okc.source_id); al=SMP+SMPC; tested=set(sum([al[k*25:(k+1)*25] for k in CT],[]))
    for nm,l in (('A sample',SMP[:1200]),('B sample',SMP[1200:]),('control sample',SMPC)): z=[s for s in l if s in tested]; OI_.append(f'{nm}: {len(z)} queried, any valid {sum(s in n1 for s in z)}, 8+ {sum(s in n5 for s in z)}')
    OI_.append(f'{len(CT)} alive {tb4.is_alive()}')
    open(PJ+'nb11_uv_results_v1.txt','a').write('\n\n'+'\n'.join(OF_+OG_+OH_+OI_)); open(PJ+'nb11_uv_code_v2.py','w').write('\n\n# ---- next cell ----\n'.join(In[1:]))
except Exception: OI_.append(traceback.format_exc()[-700:])
print('\n'.join(OI_)+'\nENDGQ4')