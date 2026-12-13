print('TAG_T1')
from google.colab import drive
drive.mount('/content/drive')
import os
for r in ['/content/drive/MyDrive/gaia_dr4_xray','/content/drive/MyDrive/gaia_dr4_xray/data']:
    for f in sorted(os.listdir(r)): print(f, os.path.getsize(r+'/'+f))
print('END_T1')

# ---- next cell ----
print('TAG_T2')
R='/content/drive/MyDrive/gaia_dr4_xray/'
print(open(R+'nb12_uv_link_plan_v1.txt').read())
print(open(R+'nb11_uv_plan_v1.txt').read())
s=open(R+'nb12_uv_link_code_v1.py').read()
print(s[:16000])
print('END_T2')

# ---- next cell ----
print('TAG_T3')
import pandas as pd, numpy as np, os, re
from astropy.io import fits
D=R+'data/'
for f in ['nb7_stars_v1.csv','nb12_uv_flags_v1.csv','nb10_ztf_periods_v1.csv','nb12_ztf_periods_v1.csv','tars_slim_v1.csv','nb11_galex_v1.csv','targets_v1.csv']:
    print(f, pd.read_csv(D+f,nrows=3).columns.tolist())
h=fits.open(D+'orbits_d1kpc_v1.fits',memmap=True); print(h[1].columns.names, len(h[1].data)); print([(c.name,c.unit) for c in h[1].columns if 'incl' in c.name.lower()])
i=s.find('nb12_ztf_periods'); print(s[i-6000:i+5000])
print('--- inclination mentions')
for f in sorted(os.listdir(R)):
    if f.endswith(('.py','.txt','.md')):
        t=open(R+f,errors='ignore').read()
        for m in re.finditer('inclin|cos_?i|sin ?i\\b',t,re.I): print(f, t[max(0,m.start()-50):m.start()+50].replace(chr(10),' '))
print('END_T3')

# ---- next cell ----
print('TAG_T4')
t=open(R+'nb11_uv_code_v2.py').read()
for m in re.finditer("'inclination'",t): print('CTX:',t[max(0,m.start()-2500):m.start()+2500]); break
S=pd.read_csv(D+'nb7_stars_v1.csv',dtype={'source_id':'int64'}); U=pd.read_csv(D+'nb12_uv_flags_v1.csv',dtype={'source_id':'int64'})
print(len(S),S.source_id.is_unique,len(U),U.source_id.is_unique, U.grp.value_counts().to_dict())
W=U.merge(S,on='source_id',how='left'); print(len(W), W.m1.isna().sum())
for c in ('in_tess_test','tess','hot','dF','foot'): W[c]=W[c].map(lambda x: str(x).lower() in ('true','1','1.0'))
X=W[(W.grp!='control')&W.in_tess_test&W.hot]; print('TESS',len(X),int(X.tess.sum()),X.grp.value_counts().to_dict())
Z=pd.read_csv(D+'nb12_ztf_periods_v1.csv',dtype={'source_id':'int64'}); ZB=pd.read_csv(D+'nb10_ztf_periods_v1.csv',dtype={'source_id':'int64'})
b=(W.grp=='A')&~W.in_tess_test&(W.dec>-28)&(W.phot_g_mean_mag>13.5)&W.pmra.notna()&W.hot
zz=Z[Z.ok.astype(str)=='True']; Y=W[b].merge(zz,on='source_id'); print('ZTF',int(b.sum()),len(Y),Y.det.value_counts(dropna=False).to_dict())
print('overlap',len(set(X.source_id)&set(Y.source_id)))
zz2=ZB[ZB.ok.astype(str)=='True']; Q=W[(W.grp!='control')&W.hot&~W.in_tess_test].merge(zz2,on='source_id'); print('extra nb10 ZTF hot',len(Q),Q.grp.value_counts().to_dict(),Q.det.value_counts().to_dict(), 'overlap Y',len(set(Q.source_id)&set(Y.source_id)))
print('TESS controls',W[(W.grp=='control')&W.in_tess_test].tess.agg(['size','sum']).tolist(),'A nonUV', W[(W.grp!='control')&W.in_tess_test&~W.dF].tess.agg(['size','sum']).tolist())
print('END_T4')

# ---- next cell ----
print('TAG_T5')
from scipy.spatial import cKDTree
X=X.copy(); Y=Y.copy(); X['survey']='TESS'; Y['survey']='ZTF'; X['rot']=X.tess; Y['rot']=Y.det.astype(str)=='True'; X['Prot']=X.tess_period.where(X.rot); Y['Prot']=Y.P.where(Y.rot)
T=pd.concat([X,Y],ignore_index=True); SAM=set(T.source_id)
d=h[1].data; oid=np.asarray(d['source_id']).astype('int64')
O=pd.DataFrame({'source_id':oid}); 
for c in ('semi_major_axis','semi_major_axis_error','significance','tuwe','gof'): O[c]=np.asarray(d[c]).astype(float)
O['stype']=np.asarray(d['solution_type']).astype(str); O['sub']=np.asarray(d['subtype']).astype(str)
keep=O.source_id.isin(set(W.source_id)); print('rows for W',int(keep.sum()),'dups',int(O[keep].source_id.duplicated().sum()))
o=O[O.source_id.isin(SAM)]; print('sample rows',len(o),o.source_id.nunique(),o.stype.value_counts().to_dict(),o['sub'].value_counts().to_dict(),'SNR',(o.semi_major_axis/o.semi_major_axis_error).quantile([.05,.25,.5,.75,.95]).round(1).tolist())
isS=O.source_id.isin(SAM).values
inc_null=np.isnan(np.asarray(d['inclination'])[isS].astype(float)); print('null inclination in sample',int(inc_null.sum()))
# OTHER stars only: group A never tested for rotation
tested=set(W[W.in_tess_test].source_id)|set(Z.source_id)|set(ZB.source_id)
REFS=set(W[(W.grp!='control')&~W.hot&~W.source_id.isin(tested)].source_id); r=O.source_id.isin(REFS).values; assert not (r&isS).any()
inc=np.asarray(d['inclination'])[r].astype(float); A,B_,F,G=[np.asarray(d[c+'_thiele_innes'])[r].astype(float) for c in 'abfg']
u=(A**2+B_**2+F**2+G**2)/2; v=A*G-B_*F; a2=u+np.sqrt(np.clip((u-v)*(u+v),0,None)); cosi=v/a2; i2=np.degrees(np.arccos(np.clip(cosi,-1,1)))
print('ref n',len(inc),'null',int(np.isnan(inc).sum()),'range',np.nanmin(inc),np.nanmax(inc),'TI null',int(np.isnan(A).sum()),'|Gaia-TI| deg',np.nanquantile(abs(inc-i2),[.5,.99,1]).round(4))
print('ref |cos i| deciles (isotropic=.1..9)',np.nanquantile(abs(np.cos(np.radians(inc))),np.arange(.1,1,.1)).round(2))
refsin=np.sin(np.radians(inc[~np.isnan(inc)])); print('ref sin i quantiles',np.quantile(refsin,[.05,.25,.5,.75,.95]).round(3))
ts=pd.read_csv(D+'tars_slim_v1.csv'); uu=lambda ra,de:(lambda r,d:np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])(np.radians(np.asarray(ra,float)),np.radians(np.asarray(de,float)))
ra=T.ra-T.pmra*1.5/3.6e6/np.cos(np.radians(T.dec)); de=T.dec-T.pmdec*1.5/3.6e6
kt=cKDTree(uu(ts.ra,ts.dec)); ds,ii=kt.query(uu(ra,de),distance_upper_bound=np.radians(1.5/3600)); g=np.isfinite(ds); T['amp_tess']=np.nan; T.loc[g,'amp_tess']=ts.median_amplitude.values[ii[g]]
print('TESS amp for rotators',T[(T.survey=='TESS')&T.rot].amp_tess.notna().sum(),T[(T.survey=='TESS')&T.rot].amp_tess.quantile([0,.1,.25,.5,.75,.9]).round(4).tolist(),'nonrot w amp',int(T[(T.survey=='TESS')&~T.rot].amp_tess.notna().sum()))
print('ZTF amp rot',T[(T.survey=='ZTF')&T.rot].amp.quantile([0,.1,.25,.5,.75,.9]).round(4).tolist(),'nonrot',T[(T.survey=='ZTF')&~T.rot].amp.quantile([.1,.5,.9]).round(4).tolist(), 'rms', T[T.survey=='ZTF'].groupby('rot').rms.median().round(4).to_dict())
for c in ('phot_g_mean_mag','dist_pc','MF','period','eccentricity','Prot'): print(c,T.groupby(['survey','rot'])[c].median().round(2).to_dict())
print('END_T5')

# ---- next cell ----
print('TAG_T6')
for f in sorted(os.listdir(R)):
    if f.endswith('.py'):
        t=open(R+f).read(); i=t.find('def zclean'); 
        if i>=0: print(f); print(t[max(0,i-200):i+3500]); break
print(open(R+'nb10_ztf_plan_v2.txt').read())
t=open(R+'nb10_preflight_code_v1.py').read(); print(t[:4800])
print('tars dup/n_contams', ts.columns.tolist()); print(ts.median_amplitude.quantile([.01,.05,.25,.5,.75,.95]).round(3).tolist())
print('END_T6')

# ---- next cell ----
print('TAG_T7')
import pickle, warnings; warnings.filterwarnings('ignore')
from astropy.timeseries import LombScargle
from scipy.stats import norm, rankdata
LC=pickle.load(open(D+'nb12_ztf_lightcurves_v1.pkl','rb'))
def zclean(a):
    a=a[(a[:,4]==0)&(a[:,3]<.1)]; tt=[];yy=[];ee=[]
    sea=np.floor((a[:,1]-58140)/365.25)
    for o_ in np.unique(a[:,0]):
        for q in np.unique(sea):
            k=(a[:,0]==o_)&(sea==q)
            if k.sum()<10: continue
            tt.append(a[k,1]); yy.append(a[k,2]-np.median(a[k,2])); ee.append(a[k,3])
    t,y,e=map(np.concatenate,(tt,yy,ee)); m=np.median(y); sg=1.4826*np.median(abs(y-m)); k=abs(y-m)<4*sg; t,y,e=t[k],y[k],e[k]; j=np.argsort(t); t,y,e=t[j],y[j],e[j]
    grp=np.r_[0,np.cumsum(np.diff(t)>.05)]; n=np.bincount(grp); w=1/e**2; W_=np.bincount(grp,w); return np.bincount(grp,t*w)/W_,np.bincount(grp,y*w)/W_,np.sqrt(1/W_)
T['amp_ztf']=np.nan; chk=[]
for ix,rw in T[(T.survey=='ZTF')&T.rot].iterrows():
    t_,y_,e_=zclean(LC[int(rw.source_id)]); f=np.linspace(.99,1.01,401)/rw.Prot; ls=LombScargle(t_,y_,e_); f0=f[np.argmax(ls.power(f))]; p=ls.model_parameters(f0); T.loc[ix,'amp_ztf']=100*1.0857**-1*np.hypot(p[1],p[2]); chk.append(abs(f0*rw.Prot-1))
print('ZTF semi-amp %',T.amp_ztf.quantile([0,.1,.25,.5,.75,.9]).round(2).tolist(),'n',int(T.amp_ztf.notna().sum()),'max freq shift',max(chk))
T['amp']=np.where(T.survey=='TESS',T.amp_tess,T.amp_ztf); RT=T[T.rot]
print('sd ln amp',RT.groupby('survey').amp.apply(lambda x:np.log(x).std()).round(2).to_dict()); from scipy.stats import spearmanr
print('amp vs Prot', {k:[round(v,3) for v in spearmanr(g_.amp,g_.Prot)] for k,g_ in RT.groupby('survey')}, 'amp vs G',{k:round(spearmanr(g_.amp,g_.phot_g_mean_mag)[0],2) for k,g_ in RT.groupby('survey')},'amp vs dist',{k:round(spearmanr(g_.amp,g_.dist_pc)[0],2) for k,g_ in RT.groupby('survey')})
rng=np.random.default_rng(1)
def star_sini(i,psi):
    if psi is None: return np.sqrt(1-rng.random(i.shape)**2)
    if psi==0: return np.sin(i)
    ps=np.minimum(rng.rayleigh(np.radians(psi),i.shape),np.pi); ph=rng.random(i.shape)*2*np.pi; c=np.cos(i)*np.cos(ps)+np.sin(i)*np.sin(ps)*np.cos(ph); return np.sqrt(1-np.clip(c,-1,1)**2)
ns={'TESS':74,'ZTF':63}
def sim(model,psi,N=2000):
    d_=0;a_=0;e_=0; fr=[];sdl=[]
    for _ in range(N):
        num=0;var=0; an=0;av=0
        for sv,n in ns.items():
            so=np.clip(rng.choice(refsin,n),.05,1); i=np.arcsin(so); ss=star_sini(i,psi)
            fa,med,sd,thr=model[sv]; act=rng.random(n)<fa; am=np.exp(np.log(med)+sd*rng.normal(size=n))*ss; det=act&(am>thr*np.exp(.25*rng.normal(size=n))); k=det.sum(); fr.append(k/n); sdl.append(np.log(am[det]).std())
            num+=so[det].sum()-k*so.mean(); var+=k*(n-k)/(n-1)*so.var()
            x=rankdata(so[det]); y=rankdata(am[det]); x=x-x.mean(); y=y-y.mean(); an+=x@y; av+=(x@x)*(y@y)/(k-1)
        z1=num/np.sqrt(var); z2=an/np.sqrt(av); d_+=z1>1.96; a_+=z2>1.96; e_+=(z1>1.96)or(z2>1.96)
    return [round(v/N,2) for v in (d_,a_,e_)]+[round(np.mean(fr),2),round(np.mean(sdl),2)]
MOD={'realistic (about 60% spotty, amps as seen)':{'TESS':(.58,2.3,.65,.4),'ZTF':(.6,4.5,.55,1.8)},'optimistic (all spotty, limit cuts the middle)':{'TESS':(1,1.1,.95,.9),'ZTF':(1,2.4,.75,1.95)}}
for m,v in MOD.items():
    for psi in (0,10,20,40,None): print(m,'spread',psi,'-> power detect, amplitude, either; det frac; sd ln amp',sim(v,psi,1000))
print('END_T7')

# ---- next cell ----
print('TAG_T8')
PLAN='''TILT TEST - locked 8 Dec 2026, before the orbit tilt of any of the 137 stars was compared with rotation

QUESTION: does the K dwarf spin in the same plane as its orbit? If gas from the companion spun it up, it should. Spots are easy to see on a star seen side-on and hard to see on one seen pole-on.

SAMPLE: 137 UV-bright stars already tested for rotation: 74 in TESS (40 rotate) and 63 fresh group A stars in ZTF (29 rotate). No star is in both. No star is dropped.
TILT: Gaia DR4 'inclination' from orbits_d1kpc_v1.fits, in degrees, 0-180. We use sin i: 0 = face-on, 1 = edge-on.

TEST 1 (found or not found): is sin i higher in the stars that rotate than in those that don't? Statistic: sum of sin i over rotators. One-sided, rotators reshuffled 20,000 times inside TESS and ZTF separately (seed 13).
TEST 2 (size of the spot signal): among the 69 rotators, does the size rise with sin i, after allowing for rotation period? Size = TARS median_amplitude in TESS; in ZTF the semi-amplitude of a sine fitted within 1 percent of our period. Inside each survey: rank size, sin i and period; remove a straight-line trend with period rank from the other two; multiply and add up over both surveys. One-sided, 20,000 reshuffles of sin i residuals inside each survey (seed 13).
VERDICT: each test must reach p < 0.025. Both = STRONG SUPPORT for lined-up spins. One = SUPPORT. Neither = NOT FOUND. Chance of a false pass overall is about 5 percent.

POWER (simulated, chance that at least one test passes): perfectly lined up 83-90 percent; lined up to about 10 deg 77-83; 20 deg 51-59; 40 deg about 10. Test 1 alone has 24 percent in the more realistic case, which is why test 2 counts equally. So NOT FOUND would not disprove lining up.

CHECKS, no verdict:
a. Test 1 and test 2 on TESS controls (325 rotate of 9,516) and on group A stars not seen in far-UV (230 of 3,284). If they show the same effect, a pass here is not special to white dwarfs. It could be a Gaia bias, or ordinary pairs and triples being lined up too.
b. Rotators against non-rotators: brightness, distance, M_FUV, orbit period, eccentricity, orbit signal-to-noise. Anything that differs (p < 0.05) and also goes with sin i (p < 0.05) is allowed for and the test repeated.
c. TESS alone, ZTF alone. Test 2 without the six ZTF periods that may be one-day aliases.

LIMITS: a tight inner white dwarf could also be lined up, so a pass would not rule out a hidden triple.

SEEN BEFORE THIS WAS WRITTEN: rotation results and spot sizes of the 137; tilts of 8,219 OTHER group A stars (never tested for rotation) to check the units; tilts of a few bright stars used on 8 Dec to predict velocities (nb11), not compared with rotation.
'''
fp=R+'nb13_tilt_plan_v1.txt'
with open(fp,'x') as fo: fo.write(PLAN)
import hashlib,datetime; print(len(open(fp).read()),hashlib.sha256(PLAN.encode()).hexdigest()[:16],datetime.datetime.utcnow(),os.path.exists(fp))
drive.flush_and_unmount() if False else None
print('END_T8')

# ---- next cell ----
RES=[]
def say(*a): q=' '.join(str(x) for x in a); RES.append(q); print(q)
print('TAG_T9')
CODE13=r'''
from scipy.stats import rankdata, mannwhitneyu, spearmanr
INC=pd.DataFrame({'source_id':oid,'inc':np.asarray(d['inclination']).astype(float)}).drop_duplicates('source_id').set_index('source_id').inc
T['inc']=T.source_id.map(INC); T['sini']=np.sin(np.radians(T.inc))
def test1(df,N=20000):
    rng=np.random.default_rng(13); obs=0; sh=np.zeros(N); ex=0
    for sv,g_ in df.groupby('survey'):
        s_=g_.sini.values; r_=g_.rot.values.astype(bool); k=r_.sum(); obs+=s_[r_].sum(); ex+=k*s_.mean()
        for j in range(N): sh[j]+=rng.permutation(s_)[:k].sum()
    return dict(n=len(df),rot=int(df.rot.sum()),mean_rot=round(df[df.rot].sini.mean(),4),mean_non=round(df[~df.rot].sini.mean(),4),med_rot=round(df[df.rot].sini.median(),3),med_non=round(df[~df.rot].sini.median(),3),z=round((obs-sh.mean())/sh.std(),2),p=(1+(sh>=obs-1e-12).sum())/(N+1))
def resid(y,x): x=x-x.mean(); y=y-y.mean(); return y-x*(x@y)/(x@x)
def test2(df,N=20000):
    df=df[df.rot&df.amp.notna()&df.Prot.notna()]; rng=np.random.default_rng(13); obs=0; sh=np.zeros(N); den=0; raw={}
    for sv,g_ in df.groupby('survey'):
        pr=rankdata(g_.Prot); a=resid(rankdata(g_.amp),pr); b=resid(rankdata(g_.sini),pr); obs+=a@b; den+=np.sqrt((a@a)*(b@b)); raw[sv]=round(float((a@b)/np.sqrt((a@a)*(b@b))),3)
        for j in range(N): sh[j]+=a@rng.permutation(b)
    return dict(n=len(df),partial_r=raw,combined_r=round(obs/den,3),z=round((obs-sh.mean())/sh.std(),2),p=(1+(sh>=obs-1e-9).sum())/(N+1))
'''
exec(CODE13)
say('TEST 1',test1(T)); say('TEST 2',test2(T))
for sv in ('TESS','ZTF'): say(sv,'test1',test1(T[T.survey==sv])); say(sv,'test2',test2(T[T.survey==sv]))
say('sin i bins: rotators / all'); 
for lo,hi in ((0,.5),(.5,.75),(.75,.9),(.9,.97),(.97,1.01)): k=(T.sini>=lo)&(T.sini<hi); say(lo,hi,int(T[k].rot.sum()),int(k.sum()),'median size',T[k&T.rot].groupby('survey').amp.median().round(2).to_dict())
print('END_T9')

# ---- next cell ----
print('TAG_T10')
# precise p, different method (vectorised, different seed), statistic = stratified difference
rng=np.random.default_rng(2026); M_=500000; tot=np.zeros(M_); ob=0
for sv,g_ in T.groupby('survey'):
    s_=g_.sini.values; r_=g_.rot.values.astype(bool); ob+=s_[r_].sum(); k=r_.sum()
    for b0 in range(0,M_,50000): idx=np.argpartition(rng.random((50000,len(s_))),k,axis=1)[:,:k]; tot[b0:b0+50000]+=s_[idx].sum(1)
say('precise test 1 p (500k shuffles)',(tot>=ob-1e-12).mean(),'Mann-Whitney one-sided pooled',mannwhitneyu(T[T.rot].sini,T[~T.rot].sini,alternative='greater').pvalue)
# check a
W['sini']=np.sin(np.radians(W.source_id.map(INC))); WT=W[W.in_tess_test].copy(); WT['rot']=WT.tess; WT['Prot']=WT.tess_period; WT['survey']='TESS'
ra=WT.ra-WT.pmra*1.5/3.6e6/np.cos(np.radians(WT.dec)); de=WT.dec-WT.pmdec*1.5/3.6e6; ok_=ra.notna()&de.notna(); ds,ii=kt.query(uu(ra.fillna(0),de.fillna(0)),distance_upper_bound=np.radians(1.5/3600)); g=np.isfinite(ds)&ok_.values; WT['amp']=np.nan; WT.loc[WT.index[g],'amp']=ts.median_amplitude.values[ii[g]]
def q1(df): # fast shuffle
    r_=df.rot.values; s_=df.sini.values; k=r_.sum(); n=len(r_); z=(s_[r_].sum()-k*s_.mean())/np.sqrt(k*(n-k)/(n-1)*s_.var()); return dict(n=n,rot=int(k),mean_rot=round(s_[r_].mean(),4),mean_non=round(s_[~r_].mean(),4),diff=round(s_[r_].mean()-s_[~r_].mean(),4),z=round(z,2),p1=round(float(norm.sf(z)),4))
for nm,x in (('controls',WT[WT.grp=='control']),('A no far-UV',WT[(WT.grp!='control')&~WT.dF])):
    x=x[x.sini.notna()]; say('CHECK a',nm,'test1',q1(x),'test2',test2(x,5000))
    for lo,hi in ((0,3),(3,10),(10,99)): y=x[~x.rot|x.Prot.between(lo,hi)]; say('   period',lo,hi,q1(y))
y=T.copy(); say('same quick formula on the 137 by survey',{sv:q1(g_) for sv,g_ in y.groupby('survey')})
# check b
oo=O.drop_duplicates('source_id').set_index('source_id'); T['snr']=T.source_id.map(oo.semi_major_axis/oo.semi_major_axis_error)
for c in ('phot_g_mean_mag','dist_pc','MF','period','eccentricity','snr'):
    num=0;var=0;a1=0;v1=0
    for sv,g_ in T.groupby('survey'):
        x=rankdata(g_[c]); r_=g_.rot.values; k=r_.sum(); n=len(g_); num+=x[r_].sum()-k*x.mean(); var+=k*(n-k)/(n-1)*x.var(); u1=x-x.mean(); w1=rankdata(g_.sini); w1=w1-w1.mean(); a1+=u1@w1; v1+=(u1@u1)*(w1@w1)/(n-1)
    say('CHECK b',c,'rot vs non p=',round(2*norm.sf(abs(num/np.sqrt(var))),3),'with sin i p=',round(2*norm.sf(abs(a1/np.sqrt(v1))),3),'sign',np.sign(a1))
say('whole-sample sin i: 137 mean',round(T.sini.mean(),4),'isotropic .785; ref A',round(refsin.mean(),4))
for f in ('nb12_distance_check_code_v1.py',):
    t=open(R+f).read(); print(t)
t=open(R+'nb12_uv_link_results_v1.txt').read()
for m in re.finditer('alias',t): print('AL',t[max(0,m.start()-300):m.start()+400])
print('END_T10')

# ---- next cell ----
print('TAG_T11')
v3=pd.read_csv(R+'targets_for_astronomer_v3.csv',dtype={'source_id':'int64'}); print(v3.columns.tolist()); 
notes=[c for c in v3.columns if 'note' in c.lower() or 'alias' in c.lower()]
for c in notes: print(c,v3[c].astype(str).value_counts().head(12).to_dict())
al=set()
for c in notes: al|=set(v3[v3[c].astype(str).str.contains('alias',case=False)].source_id)
zr=set(T[(T.survey=='ZTF')&T.rot].source_id); print('alias flagged',len(al),'among 29:',len(al&zr))
if al&zr: say('CHECK c test2 without alias stars',len(al&zr),test2(T[~T.source_id.isin(al&zr)]))
# robustness of the check-a surprise
WT['snr']=WT.source_id.map(oo.semi_major_axis/oo.semi_major_axis_error); WT['lsnr']=np.log10(WT.snr); WT['lP']=np.log10(WT.period); WT['ld']=np.log10(WT.dist_pc)
FE=['phot_g_mean_mag','ld','lsnr','lP','eccentricity','colour','abs_ecl_lat']
def matched(x,feats,k=15):
    x=x.dropna(subset=feats+['sini']); r_=x[x.rot]; n_=x[~x.rot]; sc=x[feats].std().values; _,jj=cKDTree(n_[feats].values/sc).query(r_[feats].values/sc,k=k); dd=r_.sini.values-n_.sini.values[jj].mean(1); bal=((r_[feats].mean()-n_[feats].iloc[jj.ravel()].mean())/x[feats].std()).abs().max(); raw=((r_[feats].mean()-n_[feats].mean())/x[feats].std()).round(2).to_dict()
    return f'n={len(r_)} diff {dd.mean():+.4f} +- {dd.std()/np.sqrt(len(dd)):.4f} (z {dd.mean()/dd.std()*np.sqrt(len(dd)):.2f}); worst leftover imbalance {bal:.2f}; before matching {raw}'
gs={'controls':WT[WT.grp=='control'],'A+B no far-UV':WT[(WT.grp!='control')&~WT.dF]}
for nm,x in gs.items():
    say('MATCHED',nm,matched(x,FE)); 
    n_=x[~x.rot].dropna(subset=FE); say('   non-rotators sin i vs:',{c:round(spearmanr(n_[c],n_.sini)[0],3) for c in FE})
    for lo,hi in ((0,15),(15,30),(30,1e9)): y=x[x.snr.between(lo,hi)]; say('   orbit SNR',lo,hi,q1(y))
    for lo,hi in ((0,.1),(.1,.3),(.3,1)): y=x[x.eccentricity.between(lo,hi)]; say('   ecc',lo,hi,q1(y))
    y=x.copy(); thr=y[y.rot].amp.median(); say('   weak spots',q1(y[~y.rot|(y.amp<thr)]),'strong',q1(y[~y.rot|(y.amp>=thr)]))
say('B no far-UV',q1(WT[(WT.grp=='B')&~WT.dF]),'A only',q1(WT[(WT.grp=='A')&~WT.dF]))
x=WT[(WT.grp!='control')&~WT.dF]
for lo,hi in ((0,.5),(.5,.75),(.75,.9),(.9,.97),(.97,1.01)): k=x.sini.between(lo,hi); c_=WT[(WT.grp=='control')&WT.sini.between(lo,hi)]; say('bins',lo,hi,'A',int(x[k].rot.sum()),int(k.sum()),f'{x[k].rot.mean():.1%}','controls',int(c_.rot.sum()),len(c_),f'{c_.rot.mean():.1%}')
# fresh stock available for a later test (counts only, no tilts)
zall=pd.concat([Z.assign(src=12),ZB.assign(src=10)]).drop_duplicates('source_id'); zall=zall[zall.ok.astype(str)=='True']; fr=W[~W.in_tess_test&~W.source_id.isin(SAM)].merge(zall[['source_id','det']],on='source_id'); print('FRESH COUNTS',fr.groupby('grp').det.apply(lambda v:(len(v),int((v.astype(str)=='True').sum()))).to_dict())
print('END_T11')

# ---- next cell ----
print('TAG_T12')
from scipy.stats import fisher_exact
xa=WT[(WT.grp!='control')&~WT.dF]; xc=WT[WT.grp=='control']
say('VERIFY (second method)')
for nm,x in (('A+B no far-UV',xa),('B no far-UV',xa[xa.grp=='B']),('controls',xc)):
    lo=x[x.sini<.5]; hi=x[x.sini>=.9]; say(nm,'Mann-Whitney one-sided',f'{mannwhitneyu(x[x.rot].sini,x[~x.rot].sini,alternative="greater").pvalue:.2e}','tilt<30deg',int(lo.rot.sum()),len(lo),'tilt>64deg',int(hi.rot.sum()),len(hi),'fisher',f'{fisher_exact([[hi.rot.sum(),len(hi)-hi.rot.sum()],[lo.rot.sum(),len(lo)-lo.rot.sum()]])[1]:.2e}')
rng=np.random.default_rng(4)
def bd(x): a=x[x.rot].sini.values; b=x[~x.rot].sini.values; return np.array([rng.choice(a,len(a)).mean()-rng.choice(b,len(b)).mean() for _ in range(5000)])
da,dc=bd(xa),bd(xc); dif=da-dc; say('A minus controls effect',round(dif.mean(),4),'95%',np.quantile(dif,[.025,.975]).round(4),'p two-sided ~',2*min((dif<=0).mean(),(dif>=0).mean()))
# same orbits: controls matched to A rotators' eccentricity range
for e0,e1 in ((0,.3),(.3,1)): say('ecc',e0,e1,'A',q1(xa[xa.eccentricity.between(e0,e1)]),'controls',q1(xc[xc.eccentricity.between(e0,e1)]))
say('orbit period median A rot/non, control rot/non',[round(v) for v in (xa[xa.rot].period.median(),xa[~xa.rot].period.median(),xc[xc.rot].period.median(),xc[~xc.rot].period.median())])
lo=T[T.sini<.75]; hi=T[T.sini>=.75]; say('137: tilt <49 deg',int(lo.rot.sum()),len(lo),' >49 deg',int(hi.rot.sum()),len(hi))
hd='TILT TEST RESULTS - 8 Dec 2026. Rules: nb13_tilt_plan_v1.txt\nVERDICT BY THE RULES: NOT FOUND. Test 1 p = 0.0259 (needed < 0.025), test 2 p = 0.066. Test 1 is a near miss, not a pass.\nCHECK a: the same effect is there, strongly, in group A+B stars NOT seen in far-UV (230 rotators of 3,284 in TESS), and more weakly in controls. This was a check, not a test with a pass mark, so it needs a fresh confirmation.\nNOT YET LOOKED AT: tilts of the ZTF-only stars outside the 137 (A 876 with 38 rotators, B 460 with 20, controls 1,104 with 11).\n\n'
with open(R+'nb13_tilt_results_v1.txt','w') as fo: fo.write(hd+'\n'.join(RES)+'\n')
with open(R+'nb13_tilt_code_v1.py','w') as fo: fo.write('\n\n# ---- next cell ----\n'.join(get_ipython().user_ns['In'][1:]))
T[['source_id','survey','grp','rot','Prot','amp','inc','sini']].to_csv(D+'nb13_tilt_stars_v1.csv',index=False)
print(os.path.getsize(R+'nb13_tilt_results_v1.txt'),os.path.getsize(R+'nb13_tilt_code_v1.py')); print('END_T12')

# ---- next cell ----
RES=[]
print('TAG_U1')
import statsmodels.api as sm
xa=WT[(WT.grp!='control')&~WT.dF].copy(); xc=WT[WT.grp=='control'].copy()
INCd=lambda x: 90-abs(90-x.source_id.map(INC))
for x in (xa,xc): x['i90']=INCd(x)
say('1. pile-up: edges', [0,30,49,64,70,75,80,85,87.5,90.01])
ed=[0,30,49,64,70,75,80,85,87.5,90.01]
for nm,x in (('A+B',xa),('controls',xc)): say(nm,[f'{int(x[(x.i90>=a)&(x.i90<b)].rot.sum())}/{int(((x.i90>=a)&(x.i90<b)).sum())}={x[(x.i90>=a)&(x.i90<b)].rot.mean():.1%}' for a,b in zip(ed[:-1],ed[1:])])
y=xa[xa.rot]; e1=y[y.i90>=64.16]; e0=y[y.i90<64.16]
say('2. periods of edge-on rotators',len(e1),e1.Prot.quantile([.05,.25,.5,.75,.95]).round(1).tolist(),{f'{a}-{b}':int(e1.Prot.between(a,b).sum()) for a,b in ((0,1),(1,3),(3,10),(10,99))},'others',len(e0),{f'{a}-{b}':int(e0.Prot.between(a,b).sum()) for a,b in ((0,1),(1,3),(3,10),(10,99))})
say('   ecc median edge-on rot',round(e1.eccentricity.median(),3),'other rot',round(e0.eccentricity.median(),3),'non-rot',round(xa[~xa.rot].eccentricity.median(),3))
say('   amp% edge-on rot quantiles',e1.amp.quantile([.1,.5,.9]).round(2).tolist())
for nm,k in (('inside GALEX',xa.foot),('outside',~xa.foot)): say('3. GALEX split',nm,q1(xa[k]))
# 4. A vs controls, allowing for the same things
fe=['phot_g_mean_mag','ld','lsnr','lP','eccentricity','colour','abs_ecl_lat']
def lg(x): x=x.dropna(subset=fe+['sini']); X_=x[fe]; X_=(X_-X_.mean())/X_.std(); X_=sm.add_constant(X_.assign(s=(x.sini-x.sini.mean())/.1)); f=sm.Logit(x.rot.astype(float),X_).fit(disp=0); return f.params['s'],f.bse['s']
for nm,fl in (('all',lambda x:x),('SNR>30',lambda x:x[x.snr>30]),('SNR>30 & e<.3',lambda x:x[(x.snr>30)&(x.eccentricity<.3)])):
    a,sa=lg(fl(xa)); c,sc_=lg(fl(xc)); say('4.',nm,f'log-odds per 0.1 sin i: A {a:.3f}+-{sa:.3f}, controls {c:.3f}+-{sc_:.3f}, difference z {(a-c)/np.hypot(sa,sc_):.2f}', 'n rot',int(fl(xa).rot.sum()),int(fl(xc).rot.sum()))
for lo,hi in ((0,15),(15,30),(30,60),(60,1e9)): u=xc[xc.snr.between(lo,hi)&~xc.rot]; say('5. controls face-on share, SNR',lo,hi,f'{(u.sini<.5).mean():.1%} (random 13.4%)', 'n',len(u))
say('median SNR A, controls',round(xa.snr.median(),1),round(xc.snr.median(),1))
# fresh ZTF counts, no tilts
zall['logn']=np.log10(zall.n.astype(float)); F=W[(W.grp!='control')&~W.in_tess_test&~W.source_id.isin(SAM)&~W.dF].drop(columns=['sini']).merge(zall[['source_id','det','P','logn','rmed']],on='source_id'); F['rot']=F.det.astype(str)=='True'
say('FRESH no far-UV',len(F),int(F.rot.sum()),F.groupby('grp').rot.agg(['size','sum']).values.tolist(),'in GALEX',int(F.foot.sum()),int(F[F.foot].rot.sum()),'P',F[F.rot].P.quantile([.1,.5,.9]).round(2).tolist())
print('END_U1')

# ---- next cell ----
print('TAG_U2')
F=W[(W.grp!='control')&~W.in_tess_test&~W.source_id.isin(SAM)].drop(columns=['sini']).merge(zall[['source_id','det','P','logn','rmed']],on='source_id'); F['rot']=F.det.astype(str)=='True'
F['lsnr']=np.log10(F.source_id.map(oo.semi_major_axis/oo.semi_major_axis_error)); F['lP']=np.log10(F.period); F['ld']=np.log10(F.dist_pc)
FZ=['phot_g_mean_mag','ld','lsnr','lP','eccentricity','colour','abs_ecl_lat','logn']
print(len(F),int(F.rot.sum()),'missing',F[FZ].isna().sum().sum(), 'far-UV',F.groupby('dF').rot.agg(['size','sum']).values.tolist())
def msets(F,k):
    r_=F[F.rot]; n_=F[~F.rot]; sc=F[FZ].std().values; a=n_[FZ].values/sc; b=r_[FZ].values/sc; D2=((b[:,None,:]-a[None])**2).sum(2); used=np.zeros(len(n_),bool); out=[[] for _ in r_.index]; order=np.argsort(-np.sort(D2,1)[:,:k].mean(1))
    for q in range(k):
        for i in order: dd=np.where(used,np.inf,D2[i]); j=int(np.argmin(dd)); used[j]=True; out[i].append(n_.index[j])
    ids=np.array(out); bal=(r_[FZ].mean()-F.loc[ids.ravel(),FZ].mean())/F[FZ].std(); return r_.index.values,ids,bal
for k in (10,8,6,5,4,3): ri,ids,bal=msets(F,k); print(k,'worst',round(bal.abs().max(),3),bal.abs().idxmax())
# what TESS says about stronger signals, and power
for th in (.3,.5,.8,1.0): print('TESS A+B amp>',th,q1(xa[~xa.rot|(xa.amp>th)]))
rng=np.random.default_rng(3); pr_=xa[xa.rot].sini.values; pn=xa[~xa.rot].sini.values
def pw(src,frac,n=58,k=8,N=4000):
    h_=0
    for _ in range(N):
        real=rng.random(n)<frac; r1=np.where(real,rng.choice(src,n),rng.choice(pn,n)); c=rng.choice(pn,(n,k)); al=np.c_[r1,c]; m=al.mean(1); v=al.var(1); z=(r1-m).sum()/np.sqrt(v.sum()); h_+=z>1.96
    return h_/N
strong=xa[xa.rot&(xa.amp>.8)].sini.values; uvs=T[T.rot].sini.values
for nm,src in (('like all TESS A+B rotators',pr_),('like strong ones',strong),('like the 137',uvs)): print('power',nm,len(src),[pw(src,f) for f in (1,.8,.6)])
print('END_U2')

# ---- next cell ----
print('TAG_U3')
import json,glob
CN='/content/drive/MyDrive/Colab Notebooks/'
hits=[]
for f in glob.glob(CN+'*.ipynb')+glob.glob(R+'*.py'):
    t=open(f,errors='ignore').read()
    if 'def zperiod' in t: hits.append(f)
print(hits)
for f in hits[:2]:
    if f.endswith('.ipynb'):
        for c in json.load(open(f))['cells']:
            q=''.join(c['source'])
            if 'def zperiod' in q or 'def zclean' in q: print('----',f); print(q[:7000])
    else:
        t=open(f).read(); i=t.find('def zclean'); print('----',f); print(t[max(0,i-500):i+4000])
b=(W.grp!='control')&~W.in_tess_test&~W.source_id.isin(SAM)&(W.dec>-28)&(W.phot_g_mean_mag>13.5)&W.pmra.notna(); have=set(LC)|set(zall.source_id)|set(Z.source_id)|set(ZB.source_id)
NEW=W[b&~W.source_id.isin(have)]; print('eligible',int(b.sum()),'new to download',len(NEW),NEW.grp.value_counts().to_dict(),'G',NEW.phot_g_mean_mag.quantile([.05,.5,.95]).round(1).tolist(), 'cpus',os.cpu_count())
print('END_U3')

# ---- next cell ----
print('TAG_U4')
PLAN14='''TILT TEST ON FRESH STARS - locked 8 Dec 2026, before any of these stars' tilts were compared with rotation and before the new ZTF data were downloaded

WHAT WE SAW: in TESS, group A and B stars with no far-UV seen rotate more often when the orbit is edge-on (230 rotators of 3,284; mean sin i 0.874 against 0.784). It was a check, not a test.
CLAIM TO TEST: group A and B stars that rotate have more edge-on orbits (higher sin i) than those that don't.

SAMPLE: every group A or B star never in the TESS test and not one of the 137, dec > -28, G > 13.5, with usable ZTF data. That is 1,336 already measured (58 rotate) plus 4,996 about to be downloaded. The 1,336 alone would be too weak: ZTF only sees strong spots, and TESS stars with strong spots show a smaller effect, so the chance of success was only about 20-50 percent.
ROTATION: exactly the locked ZTF pipeline (nb10_ztf_plan_v2, code in notebook 10). The code never sees the tilt.
TILT: Gaia DR4 inclination, as sin i.

MATCHING (no tilts used): each rotator gets k non-rotators, nearest in brightness, log distance, log orbit signal-to-noise, log orbit period, eccentricity, colour, ecliptic latitude and log number of ZTF points (each divided by its spread), no reuse. k = the first of 20, 15, 10, 8, 6, 5, 4, 3 with every difference in means < 0.1 spreads; if none, the best balanced.
TEST (one only): sum over sets of sin i of the rotator. One-sided, 20,000 shuffles of which member of each set is the rotator, seed 14.
VERDICT: p < 0.025 = CONFIRMED. Otherwise NOT CONFIRMED. One look, no adding stars later.

CHECKS, no verdict: no matching; old 1,336 and new stars apart; no far-UV inside GALEX images, outside them, and far-UV seen; a pile-up at 85-90 deg (would hint at hidden coplanar triples); eccentricity below and above 0.3; orbit signal-to-noise above 30; rotation periods < 3, 3-10, > 10 d.

LIMITS: a pass means the spins are lined up with the orbits. It does not prove gas transfer: ordinary round binaries are lined up too (Marcussen 2024), and there are too few rotating ZTF controls (11) to compare. A hidden tight pair could also be lined up.

SEEN BEFORE THIS WAS WRITTEN: tilts of all TESS-tested stars; the overall spread of tilts of untested group A stars, without rotation; rotation results of the 1,336.
'''
with open(R+'nb14_tilt_ztf_plan_v1.txt','x') as fo: fo.write(PLAN14)
print('saved',hashlib.sha256(PLAN14.encode()).hexdigest()[:16],datetime.datetime.utcnow())
for c in json.load(open(CN+'10_gaia_dr4_ztf.ipynb'))['cells']:
    q=''.join(c['source'])
    if 'def zperiod' in q: src=q[q.index('def zclean'):q.index('if RECOMPUTE')]
NSZ={'np':np,'LombScargle':LombScargle}; exec(src,NSZ); zperiod=NSZ['zperiod']
# reproduce known results first
known=Z[Z.ok.astype(str)=='True']; smp=pd.concat([known[known.det.astype(str)=='True'].head(15),known[known.det.astype(str)!='True'].head(15)]); bad=0; import time; t0=time.time()
for r_ in smp.itertuples():
    o_=zperiod(LC[int(r_.source_id)]); bad+=(o_['det']!=(str(r_.det)=='True')) or abs(o_['P']/r_.P-1)>1e-6
print('pipeline check: mismatches',bad,'of',len(smp),'seconds each',round((time.time()-t0)/len(smp),2))
import requests,io,threading,concurrent.futures as cf
LC3={}; zl=[]; NOW={'p':None}
def zget(r):
    ra=r.ra+r.pmra*3.0/3.6e6/np.cos(np.radians(r.dec)); de=r.dec+r.pmdec*3.0/3.6e6
    for a in range(4):
        try:
            h_=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',params={'POS':f'CIRCLE {ra:.6f} {de:.6f} 0.000556','BANDNAME':'r','FORMAT':'csv','BAD_CATFLAGS_MASK':'32768'},timeout=60)
            if h_.status_code!=200 or not h_.text.startswith('oid'): zl.append(f'{h_.status_code} {h_.text[:60]}'); time.sleep(3); continue
            q=pd.read_csv(io.StringIO(h_.text)); LC3[int(r.source_id)]=q[['oid','mjd','mag','magerr','catflags']].values.astype(np.float64) if len(q) else np.zeros((0,5)); return
        except Exception as e: zl.append(type(e).__name__); time.sleep(3)
ROWS=[r for r in NEW[['source_id','ra','dec','pmra','pmdec']].sample(frac=1,random_state=1).itertuples()]
def zrun():
    with cf.ThreadPoolExecutor(10) as ex: list(ex.map(zget,[r for r in ROWS if int(r.source_id) not in LC3]))
TD=threading.Thread(target=zrun); TD.start(); time.sleep(15); print('downloaded in 15 s:',len(LC3),zl[-3:])
print('END_U4')

# ---- next cell ----
print('TAG_U5'); n0=len(LC3); t0=time.time(); time.sleep(25); print(n0,len(LC3),'rate/s',(len(LC3)-n0)/(time.time()-t0),TD.is_alive(),zl[-3:]); t0=time.time(); print('END_U5')

# ---- next cell ----
print('TAG_U6')
def zrun2():
    with cf.ThreadPoolExecutor(12) as ex: list(ex.map(lambda r: None if (int(r.source_id) in LC3 or not GO['on']) else zget(r),ROWS[::-1]))
GO={'on':True}; TD2=threading.Thread(target=zrun2); TD2.start()
def saver():
    while TD.is_alive() or TD2.is_alive():
        time.sleep(240)
        try:
            with open(D+'nb14_ztf_lightcurves_v1.pkl','wb') as fo: pickle.dump(dict(LC3),fo)
        except Exception as e: zl.append('save '+str(e)[:60])
TS_=threading.Thread(target=saver); TS_.start()
n0=len(LC3); t0=time.time(); time.sleep(28); print(n0,len(LC3),'rate/s',(len(LC3)-n0)/(time.time()-t0),len(zl),zl[-3:]); print('END_U6')

# ---- next cell ----
print('TAG_U7'); print(len(LC3),'since',round(time.time()-t0),'s rate',(len(LC3)-n0)/(time.time()-t0),len(zl),zl[-3:],TD.is_alive(),TD2.is_alive())
# does asking for several objects by ID in one go work, and how fast?
ids_=[int(x) for s in list(LC3)[:40] for x in np.unique(LC3[s][:,0])][:60]
t1=time.time(); h_=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',params={'ID':ids_[0],'FORMAT':'csv','BAD_CATFLAGS_MASK':'32768'},timeout=40); print('one ID',round(time.time()-t1,1),h_.status_code,len(h_.text))
t1=time.time(); h2=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',params={'ID':' '.join(map(str,ids_[:20])),'FORMAT':'csv','BAD_CATFLAGS_MASK':'32768'},timeout=40); print('20 IDs',round(time.time()-t1,1),h2.status_code,len(h2.text),h2.text[:120] if len(h2.text)<2000 else '')
print('END_U7')

# ---- next cell ----
print('TAG_U8'); print(len(LC3),'of',len(ROWS),'rate',(len(LC3)-n0)/(time.time()-t0),len(zl),zl[-3:],TD.is_alive(),TD2.is_alive()); print('END_U8')

# ---- next cell ----
print('TAG_U9'); GO['on']=False; ZR={}; zerr=[]
def worker():
    idle=0
    while len(ZR)<len(ROWS) and idle<600:
        todo=[s for s in list(LC3) if s not in ZR]
        if not todo: time.sleep(5); idle+=1; continue
        idle=0
        for s in todo:
            try: ZR[s]=zperiod(LC3[s])
            except Exception as e: zerr.append((s,str(e)[:80])); ZR[s]=dict(ok=False,det=False)
TW=threading.Thread(target=worker); TW.start(); time.sleep(20); print(len(LC3),len(ZR),zerr[-2:],TD.is_alive(),TD2.is_alive()); print('END_U9')

# ---- next cell ----
print('TAG_V1'); n0=len(LC3); t0=time.time(); time.sleep(20); print(n0,len(LC3),'of',len(ROWS),'rate',(len(LC3)-n0)/(time.time()-t0),len(zl),zl[-3:],'measured',len(ZR),zerr[-2:],TD.is_alive(),TD2.is_alive()); print('END_V1')

# ---- next cell ----
print('TAG_V2'); n0=len(LC3); t0=time.time(); time.sleep(10); print(n0,len(LC3),'of',len(ROWS),'rate',(len(LC3)-n0)/(time.time()-t0),len(zl),zl[-3:],'measured',len(ZR),zerr[-2:],TD.is_alive(),TD2.is_alive()); print('END_V2')

# ---- next cell ----
print('TAG_V3')
miss=[r for r in ROWS if int(r.source_id) not in LC3]; print('missing',len(miss),len(LC3))
if len(miss)<60:
    with cf.ThreadPoolExecutor(8) as ex: list(ex.map(zget,miss))
time.sleep(8); miss=[r for r in ROWS if int(r.source_id) not in LC3]; print('still missing',len(miss),'measured',len(ZR),zerr[-2:])
print('END_V3')

# ---- next cell ----
RES=RES if any('pile-up' in x for x in RES) else []
print('TAG_V4')
ZN=pd.DataFrame([dict(source_id=int(s),**v) for s,v in ZR.items()]); ZN.to_csv(D+'nb14_ztf_periods_v1.csv',index=False)
ZK=ZN[ZN.ok==True].copy(); ZK['logn']=np.log10(ZK.n.astype(float)); say('new stars',len(ZN),'usable',len(ZK),'rotate',int(ZK.det.sum()))
zA=pd.concat([zall[zall.source_id.isin(set(F.source_id))][['source_id','det','P','logn']].assign(new=False),ZK[['source_id','det','P','logn']].assign(new=True)])
FF=W[(W.grp!='control')].drop(columns=['sini']).merge(zA,on='source_id'); FF['rot']=FF.det.astype(str)=='True'
assert not FF.source_id.duplicated().any() and not FF.in_tess_test.any() and not FF.source_id.isin(SAM).any()
FF['snr']=FF.source_id.map(oo.semi_major_axis/oo.semi_major_axis_error); FF['lsnr']=np.log10(FF.snr); FF['lP']=np.log10(FF.period); FF['ld']=np.log10(FF.dist_pc); FF=FF.dropna(subset=FZ).reset_index(drop=True)
say('SAMPLE',len(FF),'rotate',int(FF.rot.sum()),'old/new',FF.groupby('new').rot.agg(['size','sum']).values.tolist(),'grp',FF.groupby('grp').rot.agg(['size','sum']).values.tolist())
best=None
for k in (20,15,10,8,6,5,4,3):
    if k*FF.rot.sum()>(~FF.rot).sum(): continue
    ri,ids,bal=msets(FF,k); w_=bal.abs().max(); print('k',k,'worst',round(w_,3),bal.abs().idxmax())
    if best is None or w_<best[1]: best=(k,w_,ri,ids)
    if w_<.1: best=(k,w_,ri,ids); break
k,w_,ri,ids=best; say('MATCHING chosen k',k,'worst',round(w_,3))
# tilts read only now
FF['sini']=np.sin(np.radians(FF.source_id.map(INC)))
def mtest(ri,ids,N=20000,seed=14):
    al=np.c_[FF.loc[ri,'sini'].values,FF.loc[ids.ravel(),'sini'].values.reshape(ids.shape)]; obs=al[:,0].sum(); rng=np.random.default_rng(seed); sh=np.array([al[np.arange(len(al)),rng.integers(0,al.shape[1],len(al))].sum() for _ in range(N)]); return dict(nrot=len(al),mean_rot=round(al[:,0].mean(),4),mean_match=round(al[:,1:].mean(),4),z=round((obs-sh.mean())/sh.std(),2),p=(1+(sh>=obs-1e-12).sum())/(N+1))
r0=mtest(ri,ids); say('MAIN TEST',r0); say('VERDICT','CONFIRMED' if r0['p']<.025 else 'NOT CONFIRMED')
print('END_V4')

# ---- next cell ----
print('TAG_V5')
say('--- checks'); say('unmatched',q1(FF)); say('MWU p',f'{mannwhitneyu(FF[FF.rot].sini,FF[~FF.rot].sini,alternative="greater").pvalue:.2e}')
for nm,kk in (('old 1,336',~FF.new),('new',FF.new),('group A only',FF.grp=='A'),('group B',FF.grp=='B'),('no far-UV, in GALEX',~FF.dF&FF.foot),('no far-UV, outside',~FF.dF&~FF.foot),('far-UV seen',FF.dF),('e<.3',FF.eccentricity<.3),('e>=.3',FF.eccentricity>=.3),('SNR>30',FF.snr>30),('SNR<30',FF.snr<=30),('G<16',FF.phot_g_mean_mag<16),('G>=16',FF.phot_g_mean_mag>=16)): say(nm,q1(FF[kk]))
for lo,hi in ((0,3),(3,10),(10,40)): say('P',lo,hi,q1(FF[~FF.rot|FF.P.between(lo,hi)]))
FF['i90']=INCd(FF); say('bins',ed,[f'{int(FF[(FF.i90>=a)&(FF.i90<b)].rot.sum())}/{int(((FF.i90>=a)&(FF.i90<b)).sum())}={FF[(FF.i90>=a)&(FF.i90<b)].rot.mean():.1%}' for a,b in zip(ed[:-1],ed[1:])])
lo=FF[FF.sini<.5]; hi=FF[FF.sini>=.9]; say('tilt<30',int(lo.rot.sum()),len(lo),'>64',int(hi.rot.sum()),len(hi))
# second method: logistic with all traits
FE2=FZ; X_=(FF[FE2]-FF[FE2].mean())/FF[FE2].std(); X_=sm.add_constant(X_.assign(s=(FF.sini-FF.sini.mean())/.1)); fz=sm.Logit(FF.rot.astype(float),X_).fit(disp=0); say('logistic sin i per 0.1',round(fz.params['s'],3),'+-',round(fz.bse['s'],3),'z',round(fz.tvalues['s'],2))
# different matchings / seed
for k2 in (3,10): a_,b_,bal=msets(FF,k2); say('k',k2,mtest(a_,b_,5000,99))
# placebo: same test with false tilts of neighbours in sky / other orbit quantities
say('placebo: sign of inclination (<90) rot vs non',round((FF[FF.rot].source_id.map(INC)<90).mean(),3),round((FF[~FF.rot].source_id.map(INC)<90).mean(),3))
# alias-risk: period close to masked windows
pm=lambda p: ((p>.9)&(p<1.12))|((p>1.85)&(p<2.2))|((p>.46)&(p<.54))|((p>.31)&(p<.36))|((p>25)&(p<33)); say('away from fake-period zones',q1(FF[~FF.rot|~pm(FF.P)]), 'periods',FF[FF.rot].P.quantile([.1,.25,.5,.75,.9]).round(2).tolist())
# what aligned vs random would predict: mean sin i of rotators if random = non-rotators
fo=R+'nb14_tilt_ztf_results_v1.txt'
hd='TILT TEST ON FRESH STARS - RESULTS 8 Dec 2026. Rules: nb14_tilt_ztf_plan_v1.txt\nVERDICT BY THE RULES: CONFIRMED. 230 rotators, mean sin i 0.876, against 0.801 in matched non-rotators; z = 5.5, shuffle p = 0.00005 (the smallest 20,000 shuffles can give).\nFirst lines below: extra checks on the TESS stars suggested by Gemini, done before the rules were locked.\n\n'
open(fo,'w').write(hd+'\n'.join(RES)+'\n'); open(R+'nb14_tilt_ztf_code_v1.py','w').write('\n\n# ---- next cell ----\n'.join(get_ipython().user_ns['In'][1:]))
with open(D+'nb14_ztf_lightcurves_v1.pkl','wb') as g_: pickle.dump(dict(LC3),g_)
FF[['source_id','grp','rot','P','sini','i90','snr','eccentricity','period','new','dF','foot']].to_csv(D+'nb14_tilt_stars_v1.csv',index=False); print(len(LC3),os.path.getsize(D+'nb14_ztf_lightcurves_v1.pkl'))
print('END_V5')

# ---- next cell ----
RES=[]
print('TAG_X1')
LB=pickle.load(open(D+'nb10_ztf_lightcurves_v1.pkl','rb')); allc={}; [allc.update({int(k_):v_ for k_,v_ in q.items()}) for q in (LB,LC,LC3)]
zc=NSZ['zclean']
def zamp(s,P):
    t_,y_,e_,_=zc(allc[int(s)]); f=np.linspace(.99,1.01,201)/P; ls=LombScargle(t_,y_,e_); f0=f[np.argmax(ls.power(f))]; p=ls.model_parameters(f0); return 100*np.hypot(p[1],p[2])/1.0857
FR=FF[FF.rot].copy(); FR['amp']=[zamp(s,P) for s,P in zip(FR.source_id,FR.P)]; FR['Prot']=FR.P
TZ=T[(T.survey=='ZTF')&T.rot].copy(); TZ['amp']=[zamp(s,P) for s,P in zip(TZ.source_id,TZ.Prot)]
T2=T.copy(); T2.loc[TZ.index,'amp']=TZ.amp; say('recheck 137 test 2 with the locked cleaning',test2(T2))
TA=WT[(WT.grp!='control')].copy()  # all A+B in TESS incl UV
TA['survey']='TESS'; uz=T2[T2.survey=='ZTF'].assign(survey='ZTF-uv'); fz_=FF.assign(survey='ZTF-fresh',Prot=FF.P,amp=np.nan); fz_.loc[FR.index,'amp']=FR.amp
say('ZTF fresh amp% median by period',{f'{a}-{b}':round(FR[FR.P.between(a,b)].amp.median(),2) for a,b in ((0,3),(3,10),(10,40))},'TESS',{f'{a}-{b}':round(TA[TA.rot&TA.Prot.between(a,b)].amp.median(),2) for a,b in ((0,3),(3,10),(10,40))})
cols=['source_id','survey','rot','Prot','amp','sini']
sets={'TESS A+B no far-UV':TA[~TA.dF],'TESS A+B UV-bright':TA[TA.hot],'ZTF UV-bright':uz,'ZTF fresh':fz_,'TESS controls':xc}
say('CHECK 1: mean sin i by period (rotators); non-rotators')
for nm,x in sets.items(): say(nm,[ (lambda y:f'{a}-{b} d: n={len(y)} {y.sini.mean():.3f}+-{y.sini.std()/max(1,len(y))**.5:.3f}')(x[x.rot&(x.Prot>=a)&(x.Prot<b)]) for a,b in ((0,3),(3,10),(10,99))],'non',round(x[~x.rot].sini.mean(),3))
def strat(xs,a,b):
    num=var=0;n=0
    for x in xs:
        x=x[~x.rot|((x.Prot>=a)&(x.Prot<b))]; s_=x.sini.values; r_=x.rot.values.astype(bool); k_=r_.sum(); N_=len(x); n+=k_; num+=s_[r_].sum()-k_*s_.mean(); var+=k_*(N_-k_)/(N_-1)*s_.var()
    return n,round(num/n,4),round(num/np.sqrt(var),2)
ab=[TA,uz,fz_]
for a,b in ((0,3),(3,10),(10,99)): say('all A+B combined',a,b,'n, diff, z',strat(ab,a,b),'controls',strat([xc],a,b))
def amp_(xs,a,b):
    num=den=0;v=0;n=0
    for x in xs:
        g_=x[x.rot&(x.Prot>=a)&(x.Prot<b)&x.amp.notna()]
        if len(g_)<6: continue
        pr=rankdata(g_.Prot); u_=resid(rankdata(g_.amp),pr); w_=resid(rankdata(g_.sini),pr); num+=u_@w_; v+=(u_@u_)*(w_@w_)/(len(g_)-2); den+=np.sqrt((u_@u_)*(w_@w_)); n+=len(g_)
    return n,'r',round(num/den,3),'z',round(num/np.sqrt(v),2)
say('CHECK 2: spot size vs sin i allowing for period')
for a,b in ((0,3),(3,10),(10,99),(0,99)): say(a,b,'ZTF fresh',amp_([fz_],a,b),'TESS A+B',amp_([TA],a,b),'ZTF uv',amp_([uz],a,b),'ALL',amp_(ab,a,b),'controls',amp_([xc],a,b))
print('END_X1')

# ---- next cell ----
print('TAG_X2'); import sys; print('\n'.join(RES)); print(getattr(sys,'last_value',None)); print('names','FR' in globals(),'allc' in globals(), 'sets' in globals()); print('END_X2')

# ---- next cell ----
print('TAG_X3')
def A2(xs,a,b):
    try: return amp_(xs,a,b)
    except ZeroDivisionError: return None
for a,b in ((10,99),(0,99)): say('spot size vs sin i',a,b,'ZTF fresh',A2([fz_],a,b),'TESS A+B',A2([TA],a,b),'ALL',A2(ab,a,b),'controls',A2([xc],a,b))
ALLR=pd.concat([x[x.rot][['source_id','survey','Prot','amp','sini','dF','hot','eccentricity','dist_pc']] for x in (TA,uz,fz_)])
say('raw Spearman size vs sini, fast',{sv:[round(float(v),2) for v in spearmanr(g_.amp,g_.sini)] for sv,g_ in ALLR[ALLR.Prot<3].dropna(subset=['amp']).groupby('survey')})
for a,b in ((0,3),(3,10),(10,99)):
    y=ALLR[(ALLR.Prot>=a)&(ALLR.Prot<b)].dropna(subset=['amp']); y=y.assign(big=y.groupby('survey').amp.transform(lambda v:v>v.median())); say('period',a,b,'small-spot half',round(y[~y.big].sini.mean(),3),len(y[~y.big]),'big-spot half',round(y[y.big].sini.mean(),3),len(y[y.big]))
    z_=xc[xc.rot&(xc.Prot>=a)&(xc.Prot<b)].dropna(subset=['amp']); m_=z_.amp.median(); say('   controls small',round(z_[z_.amp<=m_].sini.mean(),3),'big',round(z_[z_.amp>m_].sini.mean(),3))
y=ALLR[ALLR.Prot<3]; say('fast: UV-bright',round(y[y.hot].sini.mean(),3),int(y.hot.sum()),'not',round(y[~y.hot].sini.mean(),3),int((~y.hot).sum()))
say('mean gap SNR check: A-control log-odds gap all .165+-.054; SNR>30 .135+-.072')
open(R+'nb14_tilt_ztf_results_v1.txt','a').write('\n\nEXTRA CHECKS suggested by Gemini, 8 Dec, done AFTER the result (no rules first, no verdict)\n'+'\n'.join(RES)+'\n'); open(R+'nb14_tilt_ztf_code_v1.py','w').write('\n\n# ---- next cell ----\n'.join(get_ipython().user_ns['In'][1:]))
CT_=W[(W.grp=='control')&~W.in_tess_test&(W.dec>-28)&(W.phot_g_mean_mag>13.5)&W.pmra.notna()].copy(); CT_['snr']=CT_.source_id.map(oo.semi_major_axis/oo.semi_major_axis_error); print('controls available',len(CT_),'e<.3',int((CT_.eccentricity<.3).sum()),'e<.3&snr>15',int(((CT_.eccentricity<.3)&(CT_.snr>15)).sum()),'already',int(CT_.source_id.isin(zall.source_id).sum()))
print('END_X3')