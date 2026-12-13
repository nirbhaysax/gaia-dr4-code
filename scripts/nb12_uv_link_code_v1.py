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

# ---- next cell ----
#zz5
OJ_=['UF1']
try:
    open(PJ+'nb12_uv_link_plan_v1.txt','w').write("""ZTF TEST OF THE UV-SPIN LINK - locked 8 Dec 2026, before any of these ZTF light curves were downloaded
CLAIM TO TEST (found by looking at TESS): stars with a hot-white-dwarf UV signature spin far more often than similar stars without one.
1. UV STARS: group A but NOT group B (B's ZTF data were already seen), never in the TESS test, GALEX far-UV detection (error < 0.3 mag, within 3 arcsec) and FUV - NUV < 0.7, dec > -28, G > 13.5.
2. COMPARISON STARS: same cuts, but NO far-UV detection AND inside a GALEX far-UV image (within 0.55 deg of the centre of a tile with FUV exposure).
3. ZTF: exactly the locked pipeline of nb10_ztf_plan_v2 (r band, catflags 0, 100+ points, r > 13.2, masked aliases, false-alarm < 0.001, both halves agree to 2 percent).
4. MATCHING, no spin results used: brightness, colour, distance, orbit period, sky speed, ecliptic latitude, eccentricity, log ZTF points. Comparison stars without reuse, up to 8. Setup with most UV stars and all differences < 0.1 (if none reaches 0.1, the best-balanced one, and say so).
5. VERDICT: more ZTF spinners among UV stars, two-sided shuffle p < 0.05 = CONFIRMED; otherwise NOT CONFIRMED. Fewer than 30 usable UV stars = TOO FEW.
6. EXTRA, no verdict: by period; UV stars of any colour; period vs UV brightness.
REFEREE CHECKS asked by the reviewer: footprint per bin, non-rotator baseline, ZTF by period, UV colours/artifacts/neighbours.
""")
    q={'service':'Mast.Caom.Filtered','format':'json','pagesize':60000,'page':1,'params':{'columns':'s_ra,s_dec,t_exptime,filters,obs_id,dataproduct_type','filters':[{'paramName':'obs_collection','values':['GALEX']},{'paramName':'filters','values':['FUV']}]}}
    t0=time.time(); j={}
    for k in range(6):
        r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=100); j=r.json()
        if j.get('status')!='EXECUTING': break
        time.sleep(3)
    TL=pd.DataFrame(j.get('data',[])); OJ_.append(f'{time.time()-t0:.0f}s {j.get("status")} {len(TL)} {TL.columns.tolist()} {j.get("paging")}')
    if len(TL): TL.to_csv(DATA_DIR+'nb12_galex_fuv_tiles_v1.csv',index=False); OJ_.append(TL.describe().round(1).to_string()); OJ_.append(str(TL.head(2).values.tolist()))
except Exception: OJ_.append(traceback.format_exc()[-800:])
print('\n'.join(OJ_)+'\nENDUF1')

# ---- next cell ----
#zz5
OK2=['UF2']; import pickle
TP={}
def tp_(p):
    qq=dict(q); qq['page']=p
    for k in range(10):
        try:
            jj=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(qq)},timeout=200).json()
            if jj.get('status')=='EXECUTING': time.sleep(3); continue
            TP[p]=pd.DataFrame(jj['data']); return
        except Exception as e: OK2.append(str(e)[:80])
tps=[threading.Thread(target=tp_,args=(p,)) for p in (2,3)]; [x.start() for x in tps]
LC2={}; zl=[]
def zget(r):
    ra=r.ra+r.pmra*3.0/3.6e6/np.cos(np.radians(r.dec)); de=r.dec+r.pmdec*3.0/3.6e6
    for a in range(4):
        try:
            h=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',params={'POS':f'CIRCLE {ra:.6f} {de:.6f} 0.000556','BANDNAME':'r','FORMAT':'csv','BAD_CATFLAGS_MASK':'32768'},timeout=60)
            if h.status_code!=200 or not h.text.startswith('oid'): zl.append(f'{h.status_code} {h.text[:60]}'); time.sleep(3); continue
            d=pd.read_csv(io.StringIO(h.text)); LC2[int(r.source_id)]=d[['oid','mjd','mag','magerr','catflags']].values.astype(np.float64) if len(d) else np.zeros((0,5)); return
        except Exception as e: zl.append(f'{type(e).__name__}'); time.sleep(3)
def zall(df,n=10):
    with cf.ThreadPoolExecutor(n) as ex: list(ex.map(zget,[r for r in df.itertuples() if int(r.source_id) not in LC2]))
W['hot']=W.dF&(W.fuvc<.7); base=(W.grp=='A')&~W.in_tess_test&(W.dec>-28)&(W.phot_g_mean_mag>13.5)&W.pmra.notna()
UVS=W[base&W.hot].copy(); UVA=W[base&W.dF&~W.hot].copy(); OK2.append(f'UV hot targets {len(UVS)}, UV other colour {len(UVA)}, pool without UV {int((base&~W.dF).sum())}; dist {UVS.dist_pc.quantile([.1,.5,.9]).round(0).tolist()} G {UVS.phot_g_mean_mag.quantile([.1,.5,.9]).round(1).tolist()}; e<.25 {int((UVS.eccentricity<.25).sum())}; Gaia-spot {UVS.spot.mean():.0%}')
tz1=threading.Thread(target=zall,args=(pd.concat([UVS,UVA]),)); tz1.start(); time.sleep(20)
print('\n'.join(OK2),len(LC2),zl[-2:],list(TP),'ENDUF2')

# ---- next cell ----
#zz5
OL2=['UF3']
try:
    [x.join(25) for x in tps]; OL2.append(f'pages {list(TP)} LC2 {len(LC2)} {zl[-1:]}')
    TA=pd.concat([TL]+list(TP.values()),ignore_index=True); TA=TA[(TA.t_exptime>50)&TA.s_ra.notna()]; OL2.append(f'tiles {len(TA)} types {TA.dataproduct_type.value_counts().to_dict()}'); TI=TA[TA.dataproduct_type=='image']; 
    uu=lambda ra,de:(lambda r,d:np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])(np.radians(np.asarray(ra,float)),np.radians(np.asarray(de,float)))
    kt=cKDTree(uu(TI.s_ra,TI.s_dec)); dd,ii=kt.query(uu(W.ra,W.dec)); W['tile_deg']=np.degrees(2*np.arcsin(dd/2)); W['foot']=W.tile_deg<.55
    # depth: best exposure within 0.55 deg
    bx=kt.query_ball_point(uu(W.ra,W.dec),2*np.sin(np.radians(.55)/2)); ex=TI.t_exptime.values; W['fexp']=[ex[b].max() if b else 0. for b in bx]
    OL2.append(f'check: far-UV detections inside footprint {W[W.dF].foot.mean():.1%} (max distance {W[W.dF].tile_deg.quantile(.99):.2f}); all stars inside {W.foot.mean():.1%}; pages complete {sorted(TP)}')
    P0=W[base&~W.dF&W.foot].copy(); FQ3=FEATS+['eccentricity']; T0_=UVS.dropna(subset=FQ3); C0_=P0.dropna(subset=FQ3); sc3=T0_[FQ3].std().values; _,jj=cKDTree(C0_[FQ3].values/sc3).query(T0_[FQ3].values/sc3,k=18,p=np.inf); POOL=C0_.iloc[np.unique(jj)].copy(); OL2.append(f'comparison pool in footprint {len(C0_)}, to download {len(POOL)}')
    tz2=threading.Thread(target=lambda:(tz1.join(),zall(POOL,10))); tz2.start()
except Exception: OL2.append(traceback.format_exc()[-900:])
print('\n'.join(OL2)+'\nENDUF3')

# ---- next cell ----
#zz5
OM2=['UF4']
try:
    zp=ZP.set_index('source_id'); W['zok']=W.source_id.map(zp.ok).fillna(False).astype(bool); W['zall']=W.source_id.map(zp.det).fillna(False).astype(bool)&W.zok; W['zP']=W.source_id.map(zp.P).where(W.zall)
    W['lfe']=np.log10(W.fexp.clip(lower=1))
    def base_rate(sp,pool):
        sp=sp[sp.foot]; pool=pool[pool.foot]
        if not len(sp) or not len(pool): return np.nan,0
        _,jj=cKDTree(np.c_[pool.log_dist/.1,pool.lfe/.4]).query(np.c_[sp.log_dist/.1,sp.lfe/.4],k=min(20,len(pool))); return pool.dF.values[jj].mean(),len(np.unique(jj))
    def row(nm,x,pool=None):
        f=x[x.foot]; s=f'{nm}: all {len(x)}, in far-UV image {len(f)} ({len(f)/max(len(x),1):.0%}); far-UV {int(f.dF.sum())}/{len(f)} = {f.dF.mean():.1%}; outside-footprint detections {int((x.dF&~x.foot).sum())}; median distance {f.dist_pc.median():.0f}, G {f.phot_g_mean_mag.median():.1f}, exposure {f.fexp.median():.0f}s'
        if pool is not None: b,n=base_rate(x,pool); s+=f'; non-rotators at same distance & exposure {b:.1%} (n={n})'
        OM2.append(s)
    Bx=W[W.grp=='B']; Ax=W[W.grp!='control']; Cx=W[W.grp=='control']; Bn=Bx[(Bx.in_tess_test|Bx.zok)&~Bx.tessd&~Bx.zall]; An=Ax[Ax.in_tess_test&~Ax.tess]; Cn=Cx[Cx.in_tess_test&~Cx.tess]
    for nm,lo,hi in (('<3',0,3),('3-10',3,10),('>10',10,99)):
        k=lambda x:x[x.tessd&x.tess_period.between(lo,hi)]
        row(f'TESS {nm} group A',k(Ax),An); row(f'TESS {nm} group B',k(Bx),Bn); row(f'TESS {nm} controls',k(Cx),Cn)
    for nm,lo,hi in (('<3',0,3),('3-10',3,10),('>10',10,99)): row(f'ZTF {nm} B',Bx[Bx.zall&Bx.zP.between(lo,hi)],Bn); row(f'ZTF {nm} controls',Cx[Cx.zall&Cx.zP.between(lo,hi)])
    row('B non-rotators',Bn); row('A non-rotators (TESS)',An); row('control non-rotators (TESS)',Cn)
    d=dZ.copy(); d['p10']=d.det*(d.P<10); r=compare(d,'p10'); OM2.append(f'ZTF B e-matched P<10 d: {r["k"]}/{r["n"]} = {r["rate"]:.2%} vs {r["control"]:.2%} ({100*r["lo"]:+.2f} to {100*r["hi"]:+.2f}) p={r["p"]:.4f}; controls {int(d[~d.target].p10.sum())}/{int((~d.target).sum())}'); z1=ZQ[ZQ.source_id.isin(B_ids)]; z2=ZQ[~ZQ.source_id.isin(B_ids)]; OM2.append(f'unmatched P<10: B {int((z1.det&(z1.P<10)).sum())}/{len(z1)}, controls {int((z2.det&(z2.P<10)).sum())}/{len(z2)}')
    # hidden-in-footprint headline
    X=Ax[Ax.in_tess_test&Ax.foot]; OM2.append(f'TESS-tested group A inside footprint: hot UV spin {int(X[X.hot].tess.sum())}/{int(X.hot.sum())}, no far-UV {int(X[~X.dF].tess.sum())}/{int((~X.dF).sum())}; controls in footprint {int(Cx[Cx.in_tess_test&Cx.foot].tess.sum())}/{int((Cx.in_tess_test&Cx.foot).sum())}')
except Exception: OM2.append(traceback.format_exc()[-900:])
OM2.append(f'ZTF {len(LC2)} {zl[-1:]}')
print('\n'.join(OM2)+'\nENDUF4')

# ---- next cell ----
#zz5
ON2=['UF5']
try:
    det=W[(W.grp!='control')&W.dF].copy(); gg=G_[(G_.fuv_mag>0)&(G_.fuv_magerr<.3)].sort_values('fuv_magerr').drop_duplicates('source_id').set_index('source_id')
    det['off']=det.source_id.map(pd.to_numeric(gg.dstArcSec)); det['fa']=det.source_id.map(pd.to_numeric(gg.fuv_artifact,errors='coerce')); det['na']=det.source_id.map(pd.to_numeric(gg.nuv_artifact,errors='coerce')); det['fov']=det.source_id.map(pd.to_numeric(gg.fov_radius))
    ON2.append(f'far-UV detections in A: {len(det)}; offset median {det.off.median():.2f}", <1.5" {np.mean(det.off<1.5):.0%}; fuv_artifact 0: {int((det.fa==0).sum())}, values {det.fa.value_counts().head(6).to_dict()}; nuv_artifact {det.na.value_counts().head(5).to_dict()}; near edge (>0.55 deg) {int((det.fov>.55).sum())}')
    # chance alignments: shift every A star by 45" in 4 directions
    SH={}
    def shf(a):
        i,k=a; dx,dy=((0,45),(0,-45),(45,0),(-45,0))[k]; x=w[w.grp!='control'].iloc[i:i+300]; qq={'service':'Mast.Galex.Crossmatch','data':{'fields':[{'name':'ra','type':'float'},{'name':'dec','type':'float'},{'name':'sid','type':'string'}],'data':[{'ra':float(p+dx/3600/np.cos(np.radians(q_))),'dec':float(q_+dy/3600),'sid':str(s)} for p,q_,s in zip(x.ra7,x.de7,x.source_id)]},'params':{'raColumn':'ra','decColumn':'dec','radius':3/3600},'format':'json','pagesize':20000,'page':1}
        for _ in range(3):
            try: SH[a]=pd.DataFrame(requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(qq)},timeout=90).json()['data']); return
            except Exception as e: time.sleep(2)
    nA=int((w.grp!='control').sum())
    def allsh():
        with cf.ThreadPoolExecutor(5) as ex: list(ex.map(shf,[(i,k) for k in range(4) for i in range(0,nA,300)]))
    tsh=threading.Thread(target=allsh); tsh.start()
    # Gaia neighbours within 5"
    from astroquery.vizier import Vizier; from astropy.coordinates import SkyCoord; import astropy.units as u_
    NB={}
    def nbr(a):
        key,x=a; V=Vizier(vizier_server='vizier.cfa.harvard.edu',columns=['Source','RA_ICRS','DE_ICRS','Gmag','Plx','_q','_r'],row_limit=-1,timeout=60)
        for _ in range(3):
            try:
                r=V.query_region(SkyCoord(x.ra15.values,x.dec15.values,unit='deg'),radius=5*u_.arcsec,catalog='I/355/gaiadr3'); dft=r[0].to_pandas(); dft['source_id']=x.source_id.values[dft['_q'].astype(int).values-1]; NB[key]=dft; return
            except Exception as e: NB.setdefault('err',[]).append(str(e)[:80]); time.sleep(3)
    dn=pd.concat([det.assign(kind='uv'),W[(W.grp!='control')&~W.dF&W.foot].sample(400,random_state=5).assign(kind='no')]); dn['ra15']=dn.ra+dn.pmra*(-1.5)/3.6e6/np.cos(np.radians(dn.dec)); dn['dec15']=dn.dec+dn.pmdec*(-1.5)/3.6e6
    dn=dn.dropna(subset=['ra15']).reset_index(drop=True)
    def alln():
        with cf.ThreadPoolExecutor(3) as ex: list(ex.map(nbr,[(i,dn.iloc[i:i+50]) for i in range(0,len(dn),50)]))
    tnb=threading.Thread(target=alln); tnb.start(); tnb.join(30)
    ON2.append(f'neighbour chunks {[k for k in NB]} shifts {len(SH)}')
except Exception: ON2.append(traceback.format_exc()[-900:])
ON2.append(f'ZTF {len(LC2)}')
print('\n'.join(ON2)+'\nENDUF5')

# ---- next cell ----
#zz5
OP2=['UF6']
try:
    tsh.join(5); tnb.join(10)
    sh=pd.concat([x for x in SH.values() if len(x)],ignore_index=True); sh['fm']=pd.to_numeric(sh.fuv_mag); sh['fe']=pd.to_numeric(sh.fuv_magerr); sh['nm']=pd.to_numeric(sh.nuv_mag); s2=sh[(sh.fm>0)&(sh.fe<.3)]; tot=nA*4*len(SH)/(4*int(np.ceil(nA/300))); hot2=s2[(s2.fm-s2.nm<.7)&(s2.nm>0)]; OP2.append(f'chance: {len(SH)} batches, {tot:.0f} empty positions, far-UV matches {len(s2.drop_duplicates(["ra","dec"]))} (hot colour {len(hot2.drop_duplicates(["ra","dec"]))}) -> expected by chance in 13,333: {len(s2.drop_duplicates(["ra","dec"]))/tot*13333:.1f} (hot {len(hot2.drop_duplicates(["ra","dec"]))/tot*13333:.1f}) vs 289 (193) seen')
    ch=[k for k in NB if k!='err']; nb=pd.concat([NB[k] for k in ch]) if ch else pd.DataFrame(); OP2.append(f'neighbour chunks {len(ch)} of {int(np.ceil(len(dn)/50))} err {NB.get("err",[])[-1:]}')
    if len(nb):
        nb['r']=pd.to_numeric(nb['_r']); far=nb[nb.r>1.0]; done=set(dn.iloc[np.concatenate([np.arange(k,min(k+50,len(dn))) for k in ch])].source_id); c=far.groupby('source_id').size()
        for kd in ('uv','no'): ids=[s for s in dn[dn.kind==kd].source_id if s in done]; OP2.append(f'Gaia neighbour 1-5": {kd} {sum(s in c.index for s in ids)}/{len(ids)}')
        OP2.append(far[far.source_id.isin(W[W.hot&W.spin].source_id)][['source_id','r','Gmag']].round(2).to_string()); OP2.append('6600: '+nb[nb.source_id==6600395342653460224][['r','Gmag','Plx']].round(2).to_string())
    # with clean flags only
    det2=det.set_index('source_id'); W['clF']=W.source_id.map((det2.fa==0)&(det2.off<2)&(det2.fov<=.55)).fillna(False).astype(bool); Ax=W[W.grp!='control']; Bx=W[W.grp=='B']
    for nm,x in (('TESS<3 A',Ax[Ax.tessd&(Ax.tess_period<3)&Ax.foot]),('TESS<3 B',Bx[Bx.tessd&(Bx.tess_period<3)&Bx.foot]),('TESS3-10 A',Ax[Ax.tessd&Ax.tess_period.between(3,10)&Ax.foot]),('ZTF<3 B',Bx[Bx.zall&(Bx.zP<3)&Bx.foot]),('A non-rot',Ax[Ax.in_tess_test&~Ax.tess&Ax.foot])): OP2.append(f'clean flags only {nm}: {int(x.clF.sum())}/{len(x)} (any {int(x.dF.sum())})')
    f3=Bx[Bx.tessd&(Bx.tess_period<3)&Bx.foot]; OP2.append(f3.assign(off=f3.source_id.map(det2.off),fa=f3.source_id.map(det2.fa))[['source_id','tess_period','prot','fuv','nuv','fuvc','MF','off','fa','dist_pc','eccentricity']].round(2).to_string())
    r=det2.loc[6600395342653460224]; OP2.append(f'6600: offset {r.off} artifact {r.fa} {r.na} fov {r.fov}')
except Exception: OP2.append(traceback.format_exc()[-900:])
OP2.append(f'ZTF {len(LC2)} of {len(POOL)+115} {tz2.is_alive()} {zl[-1:]}')
print('\n'.join(OP2)+'\nENDUF6')

# ---- next cell ----
#zz5
OQ2=['UF7']
try:
    NBG={}
    def nbg(i):
        x=dn.iloc[i:i+150]; qq={'service':'Mast.GaiaDR3.Crossmatch','data':{'fields':[{'name':'ra','type':'float'},{'name':'dec','type':'float'},{'name':'sid','type':'string'}],'data':[{'ra':float(a),'dec':float(b),'sid':str(s)} for a,b,s in zip(x.ra15,x.dec15,x.source_id)]},'params':{'raColumn':'ra','decColumn':'dec','radius':5/3600},'format':'json','pagesize':20000,'page':1}
        for _ in range(3):
            try: NBG[i]=pd.DataFrame(requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(qq)},timeout=60).json()['data']); return
            except Exception as e: OQ2.append(str(e)[:100]); time.sleep(2)
    with cf.ThreadPoolExecutor(5) as ex: list(ex.map(nbg,range(0,len(dn),150)))
    nb=pd.concat(NBG.values(),ignore_index=True); OQ2.append(str(nb.columns.tolist()[:60])); dc=[c for c in nb.columns if 'dst' in c.lower() or 'distance' in c.lower()][0]; nb['r']=pd.to_numeric(nb[dc]); nb['source_id']=nb.sid.astype('int64'); mg=[c for c in nb.columns if 'phot_g_mean_mag' in c][0]
    if nb.r.max()<.1: nb['r']*=3600
    far=nb[nb.r>1.0]; c=far.groupby('source_id').size(); have=set(nb.source_id)
    for kd in ('uv','no'): ids=dn[dn.kind==kd].source_id; OQ2.append(f'Gaia neighbour 1-5" {kd}: {sum(s in c.index for s in ids)}/{len(ids)} (found at all {sum(s in have for s in ids)})')
    k=far[far.source_id.isin(W[W.dF&W.spin&(W.grp!="control")].source_id)]; OQ2.append(f'UV+spinning stars with a neighbour: {k.source_id.nunique()} of {int((W.dF&W.spin&(W.grp!="control")).sum())}'); k=k.merge(W[['source_id','phot_g_mean_mag','grp','tess_period']],on='source_id',suffixes=('','_t')); OQ2.append(k[['source_id','r',mg,'grp','tess_period']].round(2).to_string()); OQ2.append('6600: '+nb[nb.source_id==6600395342653460224][['r',mg]].round(2).to_string())
    f3=W[(W.grp=='B')&W.tessd&(W.tess_period<3)&W.foot].source_id; OQ2.append(f'the 11 fast B: neighbours {[int(s) for s in f3 if s in c.index]}')
except Exception: OQ2.append(traceback.format_exc()[-900:])
OQ2.append(f'ZTF {len(LC2)} {tz2.is_alive()}')
print('\n'.join(OQ2)+'\nENDUF7')

# ---- next cell ----
#zz5
OR2=['UF8']
VL=r'''
tz2.join(25)
OR2.append(f'ZTF {len(LC2)} of {len(POOL)+115} alive {tz2.is_alive()}')
if not tz2.is_alive():
    pickle.dump(LC2,open(DATA_DIR+'nb12_ztf_lightcurves_v1.pkl','wb'))
    ids=[int(s) for s in pd.concat([UVS,UVA,POOL]).source_id if int(s) in LC2]; ZN=pd.DataFrame([dict(source_id=s,**zperiod(LC2[s])) for s in ids]); ZN.to_csv(DATA_DIR+'nb12_ztf_periods_v1.csv',index=False)
    zk=ZN[ZN.ok==True].copy(); zk['logn']=np.log10(zk.n); M=W.merge(zk[['source_id','n','logn','P','P1','P2','fap','det']],on='source_id'); hs=set(UVS.source_id); 
    T_=M[M.source_id.isin(hs)]; C_=M[M.source_id.isin(POOL.source_id)]; OR2.append(f'usable UV {len(T_)} of {len(UVS)}; comparison {len(C_)} of {len(POOL)}')
    T,C,G,keep=choose(T_,C_,FEATS+['eccentricity','logn'],emax=2,grid=((.5,1),(.75,.5),(.75,.7),(.75,1),(1,.35),(1,.5),(1,.7),(1,1),(1.25,.7),(1.25,1),(1.5,.7),(1.5,1),(2,1)),ncs=(1,2,3,5,8)); okg=G[G.worst<.1]; g=okg.iloc[0] if len(okg) else G.sort_values('worst').iloc[0]; OR2.append(f'balanced setups {len(okg)}; CHOSEN {g.to_dict()}')
    pr=keep[(g.cal,g.tight,int(g.nc))]; a=T.loc[pr.t.unique()].assign(target=True); a['set']=pr.t.unique(); b=C.loc[pr.c.values].assign(target=False); b['set']=pr.t.values; d2=pd.concat([a,b],ignore_index=True); d2['det']=d2.det.astype(float)
    for nm,f in (('any',d2.det),('<3 d',d2.det*(d2.P<3)),('3-10 d',d2.det*d2.P.between(3,10)),('>10 d',d2.det*(d2.P>10)),('<10 d',d2.det*(d2.P<10))):
        d2['o']=f; r=compare(d2,'o'); OR2.append(f'{nm}: {r["k"]}/{r["n"]} = {r["rate"]:.1%} vs {r["control"]:.1%} ({100*r["lo"]:+.1f} to {100*r["hi"]:+.1f}) p={r["p"]:.4f}; raw comparison {int(d2[~d2.target].o.sum())}/{int((~d2.target).sum())}')
    r=compare(d2,'det'); OR2.append('VERDICT: '+('TOO FEW' if r['n']<30 else 'CONFIRMED' if r['p']<.05 and r['rate']>r['control'] else 'NOT CONFIRMED'))
    from scipy.stats import fisher_exact, spearmanr
    OR2.append(f'all usable: UV hot {int(T_.det.sum())}/{len(T_)}; comparison {int(C_.det.sum())}/{len(C_)}; fisher {fisher_exact([[int(T_.det.sum()),len(T_)-int(T_.det.sum())],[int(C_.det.sum()),len(C_)-int(C_.det.sum())]])[1]:.1e}; UV other colour {int(M[M.source_id.isin(UVA.source_id)].det.sum())}/{int(M.source_id.isin(UVA.source_id).sum())}')
    z=T_[T_.det.astype(bool)]; OR2.append(z[['source_id','P','prot','fuv','nuv','MF','phot_g_mean_mag','period','eccentricity','dist_pc']].round(2).sort_values('MF').to_string()); OR2.append(f'Gaia period agrees {int((abs(z.P/z.prot-1)<.05).sum())} of {int(z.prot.notna().sum())}; spin vs UV brightness rho {spearmanr(z.MF,z.P)}; P<10 {spearmanr(z[z.P<10].MF,z[z.P<10].P)}')
nb['as']=pd.to_numeric(nb.distanceArcMin)*60; fr=nb[(nb['as']>1)]
for kd in ('uv','no'): ids_=dn[dn.kind==kd].source_id; OR2.append(f'neighbour 1-5": {kd} {int(ids_.isin(fr.source_id).sum())}/{len(ids_)}')
us=W[W.dF&W.spin&(W.grp!='control')].source_id; OR2.append(str(fr[fr.source_id.isin(us)][['source_id','as','phot_g_mean_mag']].round(2).values.tolist()))
'''
try: exec(VL,globals())
except Exception: OR2.append(traceback.format_exc()[-900:])
print('\n'.join(OR2)+'\nENDUF8')

# ---- next cell ----
#zz5
OR2=['UF9']
try: exec(VL,globals())
except Exception: OR2.append(traceback.format_exc()[-900:])
print('\n'.join(OR2)+'\nENDUF9')

# ---- next cell ----
#zz5
OS2=['UG1']
try:
    from astropy.timeseries import LombScargle
    z=T_[T_.det.astype(bool)].copy(); am=[]
    for s,P in zip(z.source_id,z.P): t,y,er,md=zclean(LC2[int(s)]); p=LombScargle(t,y,er).model_parameters(1/P); am.append(np.hypot(p[1],p[2]))
    z['semi']=am; OS2.append(f'fresh UV spinners semi-amplitude: <3 d median {z[z.P<3].semi.median():.4f} min {z[z.P<3].semi.min():.4f}; >1% {int((z.semi>.01).sum())}/{len(z)}; >2% {int((z.semi>.02).sum())}; near 0.30 edge {int((z.P<.31).sum())}')
    f=pd.read_csv(PJ+'targets_for_astronomer_v1.csv',dtype={'source_id':'int64'}); n=z.copy(); new=pd.DataFrame(dict(priority=1,source_id=n.source_id,group='A',ra_deg=n.ra.round(6),dec_deg=n.dec.round(6),G=n.phot_g_mean_mag.round(2),dist_pc=n.dist_pc.round(0),TESS_period_d=np.nan,ZTF_period_d=n.P.round(3),Gaia_period_d=n.prot.round(2),P_orb_d=n.period.round(1),e=n.eccentricity.round(3),visible_star_mass=n.m1.round(2),companion_mass=n.m2_dark.round(2),n_sigma_dark=n.n_sigma_dark.round(1),v_tan_kms=(10**n.log_vtan).round(0),GALEX_FUV=n.fuv.round(2),GALEX_NUV=n.nuv.round(2),X_ray=n.xray,existing_spectra='',note=np.where(n.P<.31,'period at edge of search range','')))
    f2=pd.concat([f[~f.source_id.isin(new.source_id)],new]).sort_values(['priority','G']); f2.to_csv(PJ+'targets_for_astronomer_v2.csv',index=False); OS2.append(f'targets v2 {len(f2)}; priority 1 {int((f2.priority==1).sum())}; G<14 p1 {int(((f2.priority==1)&(f2.G<14)).sum())}')
    # combined spin-down, TESS + fresh ZTF
    X=W[(W.grp!='control')&W.in_tess_test&W.hot&W.tess]; mf=np.r_[X.MF,z.MF]; pp=np.r_[X.tess_period,z.P]
    for lo,hi in ((0,10.5),(10.5,11.5),(11.5,12.0),(12,12.5),(12.5,17)): k=(mf>=lo)&(mf<hi); OS2.append(f'M_FUV {lo}-{hi}: {k.sum()} spinners, median period {np.median(pp[k]):.2f}')
    OS2.append(f'ZTF only: '+str([(lo,hi,int(((z.MF>=lo)&(z.MF<hi)).sum()),round(float(z[(z.MF>=lo)&(z.MF<hi)].P.median()),2)) for lo,hi in ((0,10.5),(10.5,11.5),(11.5,17))]))
    open(PJ+'nb12_uv_link_results_v1.txt','w').write('\n\n'.join('\n'.join(x) for x in (OL2,OM2,ON2,OP2,OQ2,OR2,OS2))); open(PJ+'nb12_uv_link_code_v1.py','w').write('\n\n# ---- next cell ----\n'.join(In[-12:])+'\n\n# VL\n'+VL); W[['source_id','grp','dF','dN','fuv','nuv','fuvc','MF','hot','foot','fexp']].to_csv(DATA_DIR+'nb12_uv_flags_v1.csv',index=False)
except Exception: OS2.append(traceback.format_exc()[-900:])
print('\n'.join(OS2)+'\nENDUG1')

# VL

tz2.join(25)
OR2.append(f'ZTF {len(LC2)} of {len(POOL)+115} alive {tz2.is_alive()}')
if not tz2.is_alive():
    pickle.dump(LC2,open(DATA_DIR+'nb12_ztf_lightcurves_v1.pkl','wb'))
    ids=[int(s) for s in pd.concat([UVS,UVA,POOL]).source_id if int(s) in LC2]; ZN=pd.DataFrame([dict(source_id=s,**zperiod(LC2[s])) for s in ids]); ZN.to_csv(DATA_DIR+'nb12_ztf_periods_v1.csv',index=False)
    zk=ZN[ZN.ok==True].copy(); zk['logn']=np.log10(zk.n); M=W.merge(zk[['source_id','n','logn','P','P1','P2','fap','det']],on='source_id'); hs=set(UVS.source_id); 
    T_=M[M.source_id.isin(hs)]; C_=M[M.source_id.isin(POOL.source_id)]; OR2.append(f'usable UV {len(T_)} of {len(UVS)}; comparison {len(C_)} of {len(POOL)}')
    T,C,G,keep=choose(T_,C_,FEATS+['eccentricity','logn'],emax=2,grid=((.5,1),(.75,.5),(.75,.7),(.75,1),(1,.35),(1,.5),(1,.7),(1,1),(1.25,.7),(1.25,1),(1.5,.7),(1.5,1),(2,1)),ncs=(1,2,3,5,8)); okg=G[G.worst<.1]; g=okg.iloc[0] if len(okg) else G.sort_values('worst').iloc[0]; OR2.append(f'balanced setups {len(okg)}; CHOSEN {g.to_dict()}')
    pr=keep[(g.cal,g.tight,int(g.nc))]; a=T.loc[pr.t.unique()].assign(target=True); a['set']=pr.t.unique(); b=C.loc[pr.c.values].assign(target=False); b['set']=pr.t.values; d2=pd.concat([a,b],ignore_index=True); d2['det']=d2.det.astype(float)
    for nm,f in (('any',d2.det),('<3 d',d2.det*(d2.P<3)),('3-10 d',d2.det*d2.P.between(3,10)),('>10 d',d2.det*(d2.P>10)),('<10 d',d2.det*(d2.P<10))):
        d2['o']=f; r=compare(d2,'o'); OR2.append(f'{nm}: {r["k"]}/{r["n"]} = {r["rate"]:.1%} vs {r["control"]:.1%} ({100*r["lo"]:+.1f} to {100*r["hi"]:+.1f}) p={r["p"]:.4f}; raw comparison {int(d2[~d2.target].o.sum())}/{int((~d2.target).sum())}')
    r=compare(d2,'det'); OR2.append('VERDICT: '+('TOO FEW' if r['n']<30 else 'CONFIRMED' if r['p']<.05 and r['rate']>r['control'] else 'NOT CONFIRMED'))
    from scipy.stats import fisher_exact, spearmanr
    OR2.append(f'all usable: UV hot {int(T_.det.sum())}/{len(T_)}; comparison {int(C_.det.sum())}/{len(C_)}; fisher {fisher_exact([[int(T_.det.sum()),len(T_)-int(T_.det.sum())],[int(C_.det.sum()),len(C_)-int(C_.det.sum())]])[1]:.1e}; UV other colour {int(M[M.source_id.isin(UVA.source_id)].det.sum())}/{int(M.source_id.isin(UVA.source_id).sum())}')
    z=T_[T_.det.astype(bool)]; OR2.append(z[['source_id','P','prot','fuv','nuv','MF','phot_g_mean_mag','period','eccentricity','dist_pc']].round(2).sort_values('MF').to_string()); OR2.append(f'Gaia period agrees {int((abs(z.P/z.prot-1)<.05).sum())} of {int(z.prot.notna().sum())}; spin vs UV brightness rho {spearmanr(z.MF,z.P)}; P<10 {spearmanr(z[z.P<10].MF,z[z.P<10].P)}')
nb['as']=pd.to_numeric(nb.distanceArcMin)*60; fr=nb[(nb['as']>1)]
for kd in ('uv','no'): ids_=dn[dn.kind==kd].source_id; OR2.append(f'neighbour 1-5": {kd} {int(ids_.isin(fr.source_id).sum())}/{len(ids_)}')
us=W[W.dF&W.spin&(W.grp!='control')].source_id; OR2.append(str(fr[fr.source_id.isin(us)][['source_id','as','phot_g_mean_mag']].round(2).values.tolist()))
