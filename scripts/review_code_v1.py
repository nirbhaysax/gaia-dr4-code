# Review checks, as run on 7 Dec 2026 (a record, not a tidy script)

#zz5
PLAN5 = """PLAN for the wobble test (written before rotation data for the wider pool was loaded)
Worry   : maybe Gaia flags starspot rotation more easily in stars that wobble more, and our targets wobble more.
Test 1  : ordinary binaries only (notebook 2's control pool, no white dwarfs). Big wobblers (AMRF 0.25-0.40) vs matched small wobblers (AMRF 0.05-0.15),
          same brightness, colour, distance, period, sky speed and ecliptic latitude. If big wobblers are flagged more (p < 0.025), the quirk is real.
Test 2  : white-dwarf-like survivors of the infrared check vs NEW controls from the pool with the SAME wobble size in milliarcseconds (period no longer matched).
          Only counts if every matched property is within 0.1 standard deviations. Are survivors still flagged more? (p < 0.025)
Verdict : Test 2 yes -> survives. Test 2 no -> the starspot signal is probably the quirk. Test 1 says whether the quirk exists and how big it is.
"""
pf5 = PROJECT_DIR + 'nb5_plan_v1.txt'
if not os.path.exists(pf5):
    with open(pf5, 'w') as f: f.write(f'{datetime.datetime.now():%Y-%m-%d %H:%M}\n' + PLAN5)
print('plan saved')
from astroquery.gaia import Gaia
r5, j5 = DATA_DIR + 'nb5_rotation_all_v1.csv', DATA_DIR + 'nb5_job_v1.txt'
try: print([c.name for c in Gaia.load_table('gaiadr4.vari_rotation_modulation').columns])
except Exception as e: print('columns?', type(e).__name__)
t0_, last_, bad_ = time.time(), '', 0
while not os.path.exists(r5) and time.time() - t0_ < 2400:
    if not os.path.exists(j5):
        try:
            job = Gaia.launch_job_async("""SELECT r.source_id, r.best_rotation_period FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rotation_modulation AS r ON r.source_id = o.source_id
WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1') AND o.significance > 5 AND o.parallax > 1""", output_format='csv', background=True)
            with open(j5, 'w') as f: f.write(job.jobid)
            print('job', job.jobid)
        except Exception as e:
            print('busy', type(e).__name__, str(e)[:100]); time.sleep(45); continue
    ph_ = None
    try:
        job = Gaia.load_async_job(jobid=open(j5).read().strip(), load_results=False); ph_ = job.get_phase(update=True)
        if ph_ != last_: print(time.strftime('%H:%M:%S'), ph_); last_ = ph_
        if ph_ == 'COMPLETED': rot_frame(job.get_results()).to_csv(r5, index=False); break
    except Exception as e: print('not answering', type(e).__name__, str(e)[:100])
    if ph_ in ('ERROR', 'ABORTED'):
        os.remove(j5); bad_ += 1; last_ = ''
        if bad_ == 3: print('GIVING UP'); break
    time.sleep(15)
if os.path.exists(r5): print('rows', len(pd.read_csv(r5)))
print('END5')

#%%
#zz5
from scipy.spatial import cKDTree
c5 = ['source_id','abs_g','colour','dist_pc','period','a0','amrf','m1','m2_dark','log_vtan','abs_ecl_lat','eccentricity','significance','n_sigma_dark','sample','phot_g_mean_mag','ms_offset']
A5 = Table.read(DATA_DIR+'classified_d1kpc_v1.fits')[c5].to_pandas()
A5['sample'] = A5['sample'].map(lambda v: v.decode() if isinstance(v, bytes) else str(v)).str.strip()
for k in c5:
    if k not in ('source_id','sample'): A5[k] = A5[k].astype('float64')
A5['source_id'] = A5.source_id.astype('int64')
ra5 = pd.read_csv(r5, dtype={'source_id':'int64'}).drop_duplicates('source_id').set_index('source_id')
A5['rotator'] = A5.source_id.isin(ra5.index); A5['prot'] = A5.source_id.map(ra5.prot)
for k, v in (('log_dist','dist_pc'),('log_period','period'),('log_a0','a0')): A5[k] = np.log10(A5[v])
pool = A5[A5['sample']=='control pool']
out5 = []
def say5(*a):
    z = ' '.join(str(x) for x in a); out5.append(z); print(z)
say5(f'rotation known for {len(ra5):,} binaries; flagged: pool {pool.rotator.mean():.1%} of {len(pool):,}')
chk = s.drop_duplicates('source_id').set_index('source_id').rotator; both_ = A5.set_index('source_id').rotator.reindex(chk.index)
say5(f'agrees with notebook 4 list: {(chk == both_).mean():.2%}')
def match5(Tg, Cg, feats, cal, nc=5):
    Tg, Cg = Tg.dropna(subset=feats), Cg.dropna(subset=feats); Cg = Cg[~Cg.source_id.isin(Tg.source_id)]
    sc = Tg[feats].std(); rng = np.random.default_rng(SEED); k = min(200, len(Cg))
    _, idx = cKDTree((Cg[feats]/sc).values).query((Tg[feats]/sc).values, k=k, p=np.inf, distance_upper_bound=cal)
    used = np.zeros(len(Cg)+1, bool); used[-1] = True; cid, tid, pr = Cg.source_id.values, Tg.source_id.values, []
    for _r in range(nc):
        for i in rng.permutation(len(Tg)):
            fr = idx[i][~used[idx[i]]]
            if len(fr): used[fr[0]] = True; pr.append((tid[i], cid[fr[0]]))
    pr = pd.DataFrame(pr, columns=['t','c'])
    d = pd.concat([pd.DataFrame({'set': pr.t.unique(), 'source_id': pr.t.unique(), 'target': True}), pd.DataFrame({'set': pr.t, 'source_id': pr.c, 'target': False})], ignore_index=True)
    return d.join(A5.set_index('source_id'), on='source_id')
def smd5(d, feats):
    w = 1/d[~d.target].groupby('set').source_id.transform('size'); t_ = d[d.target]
    return pd.Series({f: (np.average(d[~d.target][f], weights=w) - t_[f].mean())/t_[f].std() for f in feats}).round(3)
def best5(Tg, Cg, feats):
    b = None
    for cal in (0.75, .5, .35, .25, .18):
        d = match5(Tg, Cg, feats, cal)
        if d.target.sum() < 100: break
        m_ = smd5(d, feats); worst = m_.abs().max(); print('   caliper', cal, 'matched', int(d.target.sum()), 'worst', worst)
        if b is None or worst < b[0]: b = (worst, d, m_)
        if worst < .1: break
    return b
def line5(nm, d):
    r = count_test(d, np.random.default_rng(SEED), 'rotator')
    say5(f'{nm}: {r["k"]} of {r["n"]:,} = {r["rt"]:.2%} vs {r["rc"]:.2%}; difference {r["rt"]-r["rc"]:+.2%} ({r["diff_ci"][0]:+.2%} to {r["diff_ci"][1]:+.2%}), p = {r["p"]:.4f}'); return r
M0 = ['abs_g','colour','log_dist','log_period','log_vtan','abs_ecl_lat']; M2 = ['abs_g','colour','log_dist','log_a0','log_vtan','abs_ecl_lat']
extra_ = ['log_a0','log_period','eccentricity','ms_offset','phot_g_mean_mag','significance']
pm = pool[pool.m1.between(.45,.80)]
say5('\n=== TEST 1: is the quirk real? (ordinary binaries, big vs small wobble) ===')
big, small = pm[pm.amrf.between(.25,.40)], pm[pm.amrf.between(.05,.15)]
say5(f'big wobblers {len(big):,}, small {len(small):,}')
b1 = best5(big.sample(min(6000, len(big)), random_state=SEED), small, M0)
say5('balance', b1[2].to_dict(), '| wobble size, big/small:', round(float(10**(b1[1][b1[1].target].log_a0.mean() - b1[1][~b1[1].target].log_a0.mean())),2))
R1 = line5('BIG vs SMALL wobble', b1[1])
say5('\n=== TEST 2: equal wobble (survivors vs new controls) ===')
sur = A5[A5.source_id.isin(T[T.status=='survivor'].source_id)]
b0 = best5(sur, pm, M0); say5('for reference, OLD-style matching:'); line5('   survivors', b0[1]); say5('   wobble ratio target/control', round(float(10**(b0[1][b0[1].target].log_a0.mean() - b0[1][~b0[1].target].log_a0.mean())),2))
b2 = best5(sur, pm, M2)
say5('balance', b2[2].to_dict(), '| worst', round(float(b2[0]),3)); say5('not matched on purpose:', smd5(b2[1], extra_).to_dict())
R2 = line5('SURVIVORS, EQUAL WOBBLE', b2[1])
hv = b2[1].set.isin(A5[A5.m2_dark >= .55].source_id); line5('   companion >= 0.55', b2[1][hv]); line5('   companion < 0.55', b2[1][~hv])
say5('\n=== shape: flagged rate vs companion mass if dark (visible star 0.5-0.7 Suns) ===')
z = A5[A5.m1.between(.5,.7)]
for lo, hi in ((0,.1),(.1,.2),(.2,.3),(.3,.4),(.4,.45),(.45,.5),(.5,.55),(.55,.6),(.6,.65),(.65,.7),(.7,.8),(.8,1),(1,1.3)):
    q_ = z[z.m2_dark.between(lo,hi)]; say5(f'   {lo:.2f}-{hi:.2f}: {q_.rotator.mean():6.2%}  (n={len(q_):,}, median distance {q_.dist_pc.median():.0f} pc, wobble {q_.a0.median():.2f} mas, colour {q_.colour.median():.2f})')
say5('\n=== VERDICT ===')
say5('Test 1 (quirk exists):', 'YES' if R1['p'] < .025 and R1['rt'] > R1['rc'] else 'NO'); ok2 = b2[0] < .1
say5('Test 2 (survives equal wobble):', ('YES' if R2['p'] < .025 and R2['rt'] > R2['rc'] else 'NO') if ok2 else 'NOT VALID (match not fair enough)')
with open(PROJECT_DIR+'nb5_results_v1.txt','w') as f: f.write(PLAN5+'\n'+'\n'.join(out5)+'\n')
print('END6')

#%%
#zz5
print('HUMP')
ctl = pm[pm.amrf < .25]; w5 = A5[A5.m1.between(.45,.80)]
for lo, hi in ((.25,.30),(.30,.35),(.35,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.60,.65),(.65,.70),(.70,.80),(.80,1.0),(1.0,1.3)):
    g_ = w5[w5.m2_dark.between(lo, hi)]; g_ = g_.sample(min(2500, len(g_)), random_state=SEED)
    d = match5(g_, ctl, M0, .35); r = count_test(d, np.random.default_rng(SEED), 'rotator'); m_ = smd5(d, M0)
    print(f'{lo:.2f}-{hi:.2f} n={r["n"]} rate={100*r["rt"]:.2f} ctl={100*r["rc"]:.2f} diff={100*(r["rt"]-r["rc"]):+.2f} [{100*r["diff_ci"][0]:+.2f},{100*r["diff_ci"][1]:+.2f}] p={r["p"]:.4f} worst={m_.abs().max():.2f} ecc<.1={100*(d[d.target].eccentricity<.1).mean():.0f}%')
Tt = T.set_index('source_id'); h = A5[A5.m1.between(.45,.80) & A5.m2_dark.between(.45,.60) & (A5.n_sigma_dark > 2)].copy()
h['ir'] = h.source_id.map(Tt.status); h['ratio'] = h.source_id.map(Tt.m1_ir/Tt.m1)
def rr(nm, col, bins):
    for k, x in h.groupby(pd.cut(h[col], bins), observed=True): print(nm, k, len(x), f'{100*x.rotator.mean():.1f}%')
print('HUMP STARS', len(h), 'median ms_offset rot/non', round(h[h.rotator].ms_offset.median(),3), round(h[~h.rotator].ms_offset.median(),3), '| ir mass ratio', round(h[h.rotator].ratio.median(),3), round(h[~h.rotator].ratio.median(),3), '| vtan', round(10**h[h.rotator].log_vtan.median(),1), round(10**h[~h.rotator].log_vtan.median(),1))
rr('ecc', 'eccentricity', [-.01,.05,.1,.15,.2,.3,.5,1]); rr('ms_offset','ms_offset',[-1,-.5,-.25,0,.25,.5,1]); rr('period','period',[0,200,400,700,1200,2000]); rr('m1','m1',[.45,.5,.55,.6,.65,.7,.75,.8]); rr('nsig','n_sigma_dark',[2,3,5,8,99])
print('ir status', h.groupby('ir').rotator.agg(['size','mean']).round(3).to_dict('index'))
pq = pool[pool.rotator & pool.m1.between(.45,.8)].prot.dropna(); hq = h[h.rotator].prot.dropna(); hv_ = w5[w5.m2_dark.between(.65,1.2)&w5.rotator].prot.dropna()
for nm, x in (('pool',pq),('hump',hq),('heavy',hv_)): print('prot', nm, len(x), x.quantile([.1,.25,.5,.75,.9]).round(2).tolist(), f'<1.5d {100*(x<1.5).mean():.0f}% 1.5-5d {100*x.between(1.5,5).mean():.0f}% 5-12d {100*x.between(5,12).mean():.0f}% >12d {100*(x>12).mean():.0f}%')
print('END7')

#%%
#zz5
print('INSP')
import inspect
for f in ['match5','best5','smd5','line5','count_test','rot_frame']:
    try: print(inspect.getsource(globals()[f]))
    except Exception as e: print(f,e)
for n in ['s','T','stars','A5','pool','pm','ra5','r5','M0','M2']:
    v=globals().get(n); print(n,type(v).__name__,getattr(v,'shape',None), list(getattr(v,'columns',[]))[:60])
print(DATA_DIR,PROJECT_DIR,SEED); print(PLAN5)
try:
    print(Gaia._TapPlus__isLoggedIn if hasattr(Gaia,'_TapPlus__isLoggedIn') else 'nologinattr')
except Exception as e: print(e)
for t in ['gaiadr4.vari_rotation_modulation','gaiadr4.vari_eclipsing_binary']:
    try:
        x=Gaia.load_table(t); print(t,[c.name for c in x.columns])
    except Exception as e: print(t,'ERR',str(e)[:200])
print('ENDI')

#%%
#zz5
print('INSQ')
for c in In:
    if 'vari_rotation_modulation' in c and 'INSP' not in c and 'INSQ' not in c: print('-----'); print(c[:2500])
print(M0, M2)
for c in In:
    if 'ms_offset' in c and 'INSQ' not in c and "A5 =" in c or 'pm = ' in c and 'INSQ' not in c: print('#####', c[:2500])
try:
    x=Gaia.load_table('gaiadr4.gaia_source'); print([c.name for c in x.columns if any(k in c.name for k in ('rv','vbroad','radial','var','ruwe','ipd','logg'))])
except Exception as e: print('ERR',e)
print('ENDQ')

#%%
#zz5
print('LNCH')
PLAN6 = """PLAN for the hidden-pairs test of the starspot bump (written before any of the new columns below were downloaded)
Honest note: the bump was first noticed in these same stars, so this tests one alternative explanation (close pairs of stars and bad detections). It is NOT an independent confirmation.
Stars      : visible star 0.45-0.80 Suns. Bump = dark-companion mass 0.45-0.60. Wings = 0.30-0.40 and 0.70-1.00.
Controls   : ordinary binaries (control pool, AMRF < 0.25), matched exactly as before (M0 features, caliper 0.35, up to 5 each, seed 42). Balance must be within 0.1.
Clean spot : Gaia starspot flag AND num_valid_segments >= 2 AND min_chi_square < 5.37 AND Abbe index < 0.74 AND |corr_ipd| < 0.7 AND |corr_exf| < 0.7
             (thresholds from Distefano et al. 2026, section 4.1 and appendix B). A flagged star failing these counts as NOT spotted. Same rule for controls.
             Every star in Gaia's eclipsing-binary list is removed from both sides before matching.
Test A     : bump stars have more clean spots than controls (one within-set shuffle test, p < 0.025).
Test B     : it is still a bump: (bump rate / its controls) divided by (wings rate / their controls) is above 1 (bootstrap 95% range excludes 1).
Test C     : close pairs. Eclipsing-binary rate in bump stars vs matched controls (nothing removed). Only about 1 close pair in 10 is seen to eclipse, so
             hidden pairs could explain about 10 x the eclipsing excess. Passes if 10 x the upper 95% limit of that excess is less than half the original starspot excess.
             Fails if 10 x the excess itself is at least the original starspot excess and p < 0.025. Anything between = undecided. (Also report with 20 x.)
Verdict    : A and B and C pass -> hidden pairs do not explain the bump. A or B not met -> the bump does not survive. A and B met but C not passed -> hidden pairs still possible.
Extra, for information only: clean spots with period >= 1.5 d; spectral line broadening (vbroad > 15 km/s), a spin measure that uses no starspots; scatter in radial velocity.
"""
pf6 = PROJECT_DIR + 'nb6_plan_v1.txt'
if not os.path.exists(pf6):
    with open(pf6, 'w') as f: f.write(f'{datetime.datetime.now():%Y-%m-%d %H:%M} (UTC)\n' + PLAN6)
print('plan saved', os.path.getsize(pf6))
for t in ['gaiadr4.vari_summary','gaiadr4.spurious_signals']:
    try: print(t, [c.name for c in Gaia.load_table(t).columns if any(k in c.name for k in ('abbe','skew','corr','stetson'))])
    except Exception as e: print(t,'ERR',str(e)[:200])
import glob
for g in glob.glob(DATA_DIR+'*spur*'): 
    z=Table.read(g) if g.endswith('fits') else pd.read_csv(g,nrows=3); print(g, len(z), list(z.columns) if not hasattr(z,'colnames') else z.colnames)
W="WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1') AND o.significance > 5 AND o.parallax > 1"
Q6={'rot':f"SELECT r.source_id, r.best_rotation_period, r.num_segments, r.num_valid_segments, r.min_chi_square, r.mean_fit_amplitude, r.max_activity_index_g, r.rv_period FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rotation_modulation AS r ON r.source_id = o.source_id {W}",
 'eb':f"SELECT e.source_id, e.frequency, e.global_ranking, e.derived_primary_ecl_duration FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_eclipsing_binary AS e ON e.source_id = o.source_id {W}",
 'rv':f"SELECT g.source_id, g.radial_velocity_error, g.rv_nb_transits, g.grvs_mag, g.vbroad, g.vbroad_error, g.phot_variable_best_class FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON g.source_id = o.source_id {W} AND g.rv_nb_transits > 0"}
jobs6={}
for k,q in Q6.items():
    try:
        j=Gaia.launch_job_async(q, output_format='csv', background=True); jobs6[k]=j.jobid; open(DATA_DIR+f'nb6_job_{k}.txt','w').write(j.jobid); print(k,j.jobid)
    except Exception as e: print(k,'ERR',type(e).__name__,str(e)[:300])
print('ENDL')

#%%
#zz5
print('POLL')
print(len(PLAN6), open(pf6).read()[-300:])
print([x for c in In if 'spurious_d1kpc' in c and 'FROM' in c for x in [c[c.find('FROM')-200:c.find('FROM')+300]]][:2])
try:
    names=[t.name for t in Gaia.load_tables(only_names=True) if 'dr4' in t.name and ('spur' in t.name or 'vari' in t.name)]; print(names)
except Exception as e: print('tables',e); names=[]
if 'abbe' not in jobs6:
    try:
        j=Gaia.launch_job_async(f"SELECT v.source_id, v.abbe_mag_g_fov, v.skewness_mag_g_fov, v.stetson_mag_g_fov FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rotation_modulation AS r ON r.source_id = o.source_id JOIN gaiadr4.vari_summary AS v ON v.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['abbe']=j.jobid; print('abbe',j.jobid)
    except Exception as e: print('abbe ERR',str(e)[:300])
for sp in [n for n in names if 'spurious' in n]:
    try: print(sp,[c.name for c in Gaia.load_table(sp).columns])
    except Exception as e: print(e)
for k,v in jobs6.items():
    try: print(k, Gaia.load_async_job(jobid=v, load_results=False).get_phase(update=True))
    except Exception as e: print(k,str(e)[:100])
print('ENDP')

#%%
#zz5
print('POLL')
print(len(PLAN6), open(pf6).read()[-300:])
print([x for c in In if 'spurious_d1kpc' in c and 'FROM' in c for x in [c[c.find('FROM')-200:c.find('FROM')+300]]][:2])
try:
    names=[t.name for t in Gaia.load_tables(only_names=True) if 'dr4' in t.name and ('spur' in t.name or 'vari' in t.name)]; print(names)
except Exception as e: print('tables',e); names=[]
if 'abbe' not in jobs6:
    try:
        j=Gaia.launch_job_async(f"SELECT v.source_id, v.abbe_mag_g_fov, v.skewness_mag_g_fov, v.stetson_mag_g_fov FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rotation_modulation AS r ON r.source_id = o.source_id JOIN gaiadr4.vari_summary AS v ON v.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['abbe']=j.jobid; print('abbe',j.jobid)
    except Exception as e: print('abbe ERR',str(e)[:300])
for sp in [n for n in names if 'spurious' in n]:
    try: print(sp,[c.name for c in Gaia.load_table(sp).columns])
    except Exception as e: print(e)
for k,v in jobs6.items():
    try: print(k, Gaia.load_async_job(jobid=v, load_results=False).get_phase(update=True))
    except Exception as e: print(k,str(e)[:100])
print('ENDP')

#%%
#zz5
print('POLM')
print(PLAN6)
try: print(list(Gaia.launch_job("SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4%spur%'").get_results()['table_name']))
except Exception as e: print('ERR',str(e)[:300])
if 'abbe' not in jobs6:
    try:
        j=Gaia.launch_job_async(f"SELECT v.source_id, v.abbe_mag_g_fov, v.skewness_mag_g_fov, v.stetson_mag_g_fov FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rotation_modulation AS r ON r.source_id = o.source_id JOIN gaiadr4.vari_summary AS v ON v.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['abbe']=j.jobid; print('abbe',j.jobid)
    except Exception as e: print('abbe ERR',str(e)[:300])
for k,v in jobs6.items():
    try: print(k, Gaia.load_async_job(jobid=v, load_results=False).get_phase(update=True))
    except Exception as e: print(k,str(e)[:100])
print('ENDP')

#%%
#zz5
print('DOWN')
X6={}
for k,v in jobs6.items():
    f=DATA_DIR+f'nb6_{k}_v1.csv'
    try:
        if not os.path.exists(f):
            t=Gaia.load_async_job(jobid=v).get_results()
            for c in list(t.colnames):
                if c!=c.lower(): t.rename_column(c,c.lower())
            t.to_pandas().drop_duplicates('source_id').to_csv(f,index=False)
        X6[k]=pd.read_csv(f,dtype={'source_id':'int64'}); print(k,X6[k].shape,X6[k].columns.tolist())
    except Exception as e: print(k,'ERR',type(e).__name__,str(e)[:200])
print(X6['rot'].num_valid_segments.describe().round(2).to_dict(), (X6['rot'].num_valid_segments>=2).mean())
print('in A5 rotators', A5.source_id[A5.rotator].isin(X6['rot'].source_id).mean())
print(X6['rot'][['num_segments','min_chi_square','rv_period']].describe().round(2).to_string()); print(X6['abbe'].describe().round(2).to_string())
try:
    j=Gaia.launch_job_async("SELECT table_name, column_name FROM tap_schema.columns WHERE table_name LIKE 'gaiadr4%' AND (column_name LIKE '%corr_ipd%' OR column_name LIKE '%corr_exf%')"); r=j.get_results(); print([(str(a),str(b)) for a,b in zip(r[r.colnames[0]],r[r.colnames[1]])])
except Exception as e: print('ERR',str(e)[:300])
print('ENDD')

#%%
#zz5
print('SPUR')
for t in ['gaiadr4.nss_multiple_orbits','gaiadr4.vari_rad_vel_statistics','gaiadr4.vari_compact_companion']:
    try: print(t,[c.name for c in Gaia.load_table(t).columns][:45])
    except Exception as e: print(t,'ERR',str(e)[:150])
if 'spur' not in jobs6:
    try:
        j=Gaia.launch_job_async(f"SELECT p.source_id, p.phot_g_corr_ipd, p.phot_g_corr_exf FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rotation_modulation AS r ON r.source_id = o.source_id JOIN gaiadr4.spurious_signal AS p ON p.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['spur']=j.jobid
    except Exception as e: print('spur ERR',str(e)[:300])
time.sleep(15)
print('spur', Gaia.load_async_job(jobid=jobs6['spur'], load_results=False).get_phase(update=True))
print('ENDS')

#%%
#zz5
print('RVST')
try: print(inspect.getsource(set_matrix)); print(inspect.getsource(shuffle_p))
except Exception as e: print(e)
print(len(ctl), ctl.m1.min(), ctl.m1.max(), len(w5), w5.m2_dark.between(.45,.60).sum(), (w5.m2_dark.between(.30,.40)|w5.m2_dark.between(.7,1)).sum(), w5['sample'].value_counts().to_dict(), X6['rv'].phot_variable_best_class.value_counts().head(12).to_dict())
if 'rvs' not in jobs6:
    try:
        j=Gaia.launch_job_async(f"SELECT v.source_id, v.num_selected_rv, v.std_dev_rv, v.trimmed_range_rv FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rad_vel_statistics AS v ON v.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['rvs']=j.jobid
        j=Gaia.launch_job_async(f"SELECT v.source_id, v.solution_type, v.period FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.nss_multiple_orbits AS v ON v.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['mult']=j.jobid
    except Exception as e: print('ERR',str(e)[:300])
time.sleep(12)
for k in ('spur','rvs','mult'):
    try: print(k, Gaia.load_async_job(jobid=jobs6[k], load_results=False).get_phase(update=True))
    except Exception as e: print(k,str(e)[:100])
print('ENDR')

#%%
#zz5
print('MAIN6')
for k in ('spur','rvs','mult'):
    f=DATA_DIR+f'nb6_{k}_v1.csv'
    if not os.path.exists(f):
        t=Gaia.load_async_job(jobid=jobs6[k]).get_results()
        for c in list(t.colnames):
            if c!=c.lower(): t.rename_column(c,c.lower())
        t.to_pandas().drop_duplicates('source_id').to_csv(f,index=False)
    X6[k]=pd.read_csv(f,dtype={'source_id':'int64'}); print(k,X6[k].shape)
q6=X6['rot'].merge(X6['abbe'],on='source_id',how='left').merge(X6['spur'],on='source_id',how='left').set_index('source_id')
g1=q6.num_valid_segments>=2; g2=q6.min_chi_square<5.37; g3=q6.abbe_mag_g_fov<.74; g4=q6.phot_g_corr_ipd.abs()<.7; g5=q6.phot_g_corr_exf.abs()<.7
print('pass', [round(float(x.mean()),3) for x in (g1,g2,g3,g4,g5)], 'all', round(float((g1&g2&g3&g4&g5).mean()),3), 'nulls', q6[['min_chi_square','abbe_mag_g_fov','phot_g_corr_ipd','phot_g_corr_exf']].isna().mean().round(3).to_dict())
ok6=q6.index[g1&g2&g3&g4&g5]
A5['clean']=A5.source_id.isin(ok6); A5['clean15']=A5.clean&(A5.prot>=1.5); A5['gold']=A5.source_id.isin(q6.index[g1]); A5['eb']=A5.source_id.isin(X6['eb'].source_id)
id5=set(ctl.source_id); C6=A5[A5.source_id.isin(id5)]; W6=A5[A5.m1.between(.45,.80)]
BINS6=[(.25,.30),(.30,.35),(.35,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.60,.65),(.65,.70),(.70,.80),(.80,1.0)]
D6={}; D6c={}; rows6=[]
for lo,hi in BINS6:
    g_=W6[W6.m2_dark.between(lo,hi)]
    D6[lo]=match5(g_.sample(min(2500,len(g_)),random_state=SEED), C6, M0,.35)
    g_=g_[~g_.eb]; D6c[lo]=match5(g_.sample(min(2500,len(g_)),random_state=SEED), C6[~C6.eb], M0,.35)
    r0=count_test(D6[lo],np.random.default_rng(SEED),'rotator'); r1=count_test(D6c[lo],np.random.default_rng(SEED),'clean'); e=count_test(D6[lo],np.random.default_rng(SEED),'eb')
    rows6.append(dict(lo=lo,hi=hi,n=r1['n'],orig=r0['rt'],orig_c=r0['rc'],clean=r1['rt'],clean_c=r1['rc'],d_lo=r1['diff_ci'][0],d_hi=r1['diff_ci'][1],p=r1['p'],eb=e['rt'],eb_c=e['rc'],bal=smd5(D6c[lo],M0).abs().max()))
    z=rows6[-1]; print(f'{lo:.2f}-{hi:.2f} n={z["n"]} | all {100*z["orig"]:.1f} vs {100*z["orig_c"]:.1f} | CLEAN {100*z["clean"]:.1f} vs {100*z["clean_c"]:.1f} diff {100*(z["clean"]-z["clean_c"]):+.1f} [{100*z["d_lo"]:+.1f},{100*z["d_hi"]:+.1f}] p={z["p"]:.4f} | EB {100*z["eb"]:.2f} vs {100*z["eb_c"]:.2f} | worst {z["bal"]:.2f}')
pd.DataFrame(rows6).to_csv(PROJECT_DIR+'nb6_bins_v1.csv',index=False)
print('END6')

#%%
#zz5
print('VERD6')
out6=[]
def say6(*a):
    z=' '.join(str(x) for x in a); out6.append(z); print(z)
def pool6(D,ks): return pd.concat([D[k].assign(set=D[k]['set'].astype(str)+f'_{k}') for k in ks],ignore_index=True)
rg=lambda: np.random.default_rng(SEED)
BU=(.45,.50,.55); WI=(.30,.35,.70,.80)
def L6(nm,d,col):
    r=count_test(d,rg(),col); say6(f'{nm}: {r["k"]} of {r["n"]:,} = {r["rt"]:.2%} vs {r["rc"]:.2%}; diff {r["rt"]-r["rc"]:+.2%} ({r["diff_ci"][0]:+.2%} to {r["diff_ci"][1]:+.2%}), p={r["p"]:.4f}'); return r
bc,wc,b0=pool6(D6c,BU),pool6(D6c,WI),pool6(D6,BU)
say6('balance bump', smd5(bc,M0).to_dict()); say6('balance wings', smd5(wc,M0).to_dict())
r0=L6('original bump',b0,'rotator'); rA=L6('A clean bump',bc,'clean'); rW=L6('  clean wings',wc,'clean')
def rows_(d,col):
    M,_=set_matrix(d,col); return M[:,0],np.nanmean(M[:,1:],1)
(bt,bcx),(wt,wcx)=rows_(bc,'clean'),rows_(wc,'clean'); r_=rg(); bb=[]
for _ in range(4000):
    i=r_.integers(0,len(bt),len(bt)); j=r_.integers(0,len(wt),len(wt)); bb.append((bt[i].mean()/bcx[i].mean())/(wt[j].mean()/wcx[j].mean()))
qB=np.quantile(bb,[.025,.975]); say6(f'B bump ratio {bt.mean()/bcx.mean():.2f}, wings ratio {wt.mean()/wcx.mean():.2f}, bump/wings {(bt.mean()/bcx.mean())/(wt.mean()/wcx.mean()):.2f} ({qB[0]:.2f} to {qB[1]:.2f})')
rC=L6('C eclipsing bump',b0,'eb'); ul=1-0.025**(1/rC['n']) if rC['k']==0 else rC['rt_ci'][1]; ex=r0['rt']-r0['rc']; say6(f'C: eclipsing upper limit in bump {ul:.4%}; x10 = {10*ul:.2%}, x20 = {20*ul:.2%}, half of original excess = {ex/2:.2%}')
A_=rA['p']<.025 and rA['rt']>rA['rc']; B_=qB[0]>1; C_=10*max(rC['diff_ci'][1],ul-rC['rc'])<ex/2
say6('VERDICT A',A_,'B',B_,'C',C_)
say6('--- extras'); L6('clean and P>=1.5d',bc,'clean15'); L6('gold only',bc,'gold')
rv=X6['rv'].set_index('source_id'); A5['vb']=A5.source_id.map(rv.vbroad); sd=X6['rvs'].set_index('source_id'); A5['rvsd']=A5.source_id.map(sd.std_dev_rv); A5['gr']=A5.source_id.map(rv.grvs_mag)
def L7(nm,d,src,thr):
    x=d.source_id.map(A5.set_index('source_id')[src]); d=d.assign(q=np.where(x.notna(),(x>thr).astype(float),np.nan)); L6(nm,d,'q')
for nm,d in (('bump',bc),('wings',wc)):
    for t in (10,15,25): L7(f'vbroad>{t} {nm}',d,'vb',t)
    for t in (15,25,40): L7(f'rv sd>{t} {nm}',d,'rvsd',t)
ml=set(X6['mult'].source_id); A5['mult']=A5.source_id.isin(ml)
L6('triple-orbit list bump',b0.assign(mult=b0.source_id.isin(ml)),'mult')
for nm,f in (('n_sigma>2',A5.n_sigma_dark>2),('WD-like sample',A5['sample']=='WD-like'),('ecc<0.1',A5.eccentricity<.1),('ecc>0.2',A5.eccentricity>.2)):
    k=set(A5.source_id[f]); t_=bc[bc.target&bc.source_id.isin(k)]['set']; L6('bump targets '+nm, bc[bc['set'].isin(t_)],'clean')
print('ENDV')

#%%
#zz5
print('CHK6')
A5['ecl']=A5.source_id.map(X6['rv'].set_index('source_id').phot_variable_best_class)
W6=A5[A5.m1.between(.45,.80)]
print('EB total in orbits',len(X6['eb']),'in A5',A5.eb.sum(),'in W6',W6.eb.sum(),'in C6',A5[A5.source_id.isin(id5)].eb.sum(),'of',len(id5))
for lo,hi in BINS6:
    g_=W6[W6.m2_dark.between(lo,hi)]; print(lo,hi,len(g_),'EB',g_.eb.sum(),f'{100*g_.eb.mean():.3f}%','ECL class',(g_.ecl=='ECL').sum(),'has class',g_.ecl.notna().sum(),'SOLARLIKE',(g_.ecl=='SOLARLIKE').sum(),'sample',g_['sample'].value_counts().to_dict())
print(A5.eb.groupby(A5['sample']).agg(['size','sum']).to_string())
e_=A5[A5.eb]; print(e_[['m1','m2_dark','amrf','period','ms_offset','n_sigma_dark','dist_pc']].describe().round(3).to_string())
print('EB P', X6['eb'].set_index('source_id').frequency.reindex(e_.source_id).rdiv(1).describe().round(2).to_dict(), 'EB also rotator', e_.rotator.mean())
print('rvstat table: rotator share', A5[A5.rvsd.notna()].rotator.mean(),'overall',A5.rotator.mean(), 'in W6', W6[W6.rvsd.notna()].rotator.mean(), W6.rotator.mean())
rt_=X6['rot'].set_index('source_id'); A5['rvp']=A5.source_id.map(rt_.rv_period)
x=bc.assign(sd=bc.source_id.map(A5.set_index('source_id').rvsd), rvp=bc.source_id.map(A5.set_index('source_id').rvp), gr=bc.source_id.map(A5.set_index('source_id').gr))
for tg in (True,False):
    y=x[(x.target==tg)&x.sd.notna()]; print('target' if tg else 'ctl',len(y),'sd median',y.sd.median().round(1),'rot share',y.rotator.mean().round(3),'| sd med rot',y[y.rotator].sd.median().round(1),'nonrot',y[~y.rotator].sd.median().round(1),'| G',y.phot_g_mean_mag.median().round(2),'grvs',y.gr.median().round(2))
    z=x[(x.target==tg)&x.rotator]; k=z.rvp.notna(); mm=((z.rvp/z.prot-1).abs()<.1)|((z.rvp/z.prot-2).abs()<.2)|((z.rvp/z.prot-.5).abs()<.05); print('   rotators',len(z),'with rv_period',k.sum(),'matching prot',mm.sum())
print('ENDC')

#%%
#zz5
print('CHK7')
A5['ecl']=A5.source_id.map(X6['rv'].set_index('source_id').phot_variable_best_class)
W6=A5[A5.m1.between(.45,.80)]
print('EB total in orbits',len(X6['eb']),'in A5',A5.eb.sum(),'in W6',W6.eb.sum(),'in C6',A5[A5.source_id.isin(id5)].eb.sum(),'of',len(id5))
for lo,hi in BINS6:
    g_=W6[W6.m2_dark.between(lo,hi)]; print(lo,hi,len(g_),'EB',g_.eb.sum(),f'{100*g_.eb.mean():.3f}%','ECL class',(g_.ecl=='ECL').sum(),'has class',g_.ecl.notna().sum(),'SOLARLIKE',(g_.ecl=='SOLARLIKE').sum(),'sample',g_['sample'].value_counts().to_dict())
print(A5.eb.groupby(A5['sample']).agg(['size','sum']).to_string())
e_=A5[A5.eb]; print(e_[['m1','m2_dark','amrf','period','ms_offset','n_sigma_dark','dist_pc']].describe().round(3).to_string())
print('EB P', X6['eb'].set_index('source_id').frequency.reindex(e_.source_id).rdiv(1).describe().round(2).to_dict(), 'EB also rotator', e_.rotator.mean())
print('rvstat table: rotator share', A5[A5.rvsd.notna()].rotator.mean(),'overall',A5.rotator.mean(), 'in W6', W6[W6.rvsd.notna()].rotator.mean(), W6.rotator.mean())
rt_=X6['rot'].set_index('source_id'); A5['rvp']=A5.source_id.map(rt_.rv_period)
x=bc.assign(rotator=bc.rotator.astype(bool),sd=bc.source_id.map(A5.set_index('source_id').rvsd), rvp=bc.source_id.map(A5.set_index('source_id').rvp), gr=bc.source_id.map(A5.set_index('source_id').gr))
for tg in (True,False):
    y=x[(x.target==tg)&x.sd.notna()]; print('target' if tg else 'ctl',len(y),'sd median',y.sd.median().__round__(1),'rot share',round(float(y.rotator.mean()),3),'| sd med rot',y[y.rotator].sd.median().__round__(1),'nonrot',y[~y.rotator].sd.median().__round__(1),'| G',y.phot_g_mean_mag.median().__round__(2),'grvs',y.gr.median().__round__(2))
    z=x[(x.target==tg)&x.rotator]; k=z.rvp.notna(); mm=((z.rvp/z.prot-1).abs()<.1)|((z.rvp/z.prot-2).abs()<.2)|((z.rvp/z.prot-.5).abs()<.05); print('   rotators',len(z),'with rv_period',k.sum(),'matching prot',mm.sum())
print('ENDC')

#%%
#zz5
print('RVC6')
if 'rvn' not in jobs6:
    j=Gaia.launch_job_async(f"SELECT v.source_id, v.std_dev_over_rms_err_rv FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.vari_rad_vel_statistics AS v ON v.source_id = o.source_id {W}", output_format='csv', background=True); jobs6['rvn']=j.jobid
for _ in range(10):
    if Gaia.load_async_job(jobid=jobs6['rvn'], load_results=False).get_phase(update=True)=='COMPLETED': break
    time.sleep(5)
t=Gaia.load_async_job(jobid=jobs6['rvn']).get_results().to_pandas(); t.columns=[c.lower() for c in t.columns]; t=t.drop_duplicates('source_id').set_index('source_id'); t.to_csv(DATA_DIR+'nb6_rvn_v1.csv')
A5['rvn']=A5.source_id.map(t.std_dev_over_rms_err_rv)
V=A5[A5.m1.between(.45,.8)&A5.rvsd.notna()&A5.gr.notna()].copy()
V['grp']=np.where(V.m2_dark.between(.45,.60),'bump',np.where(V.source_id.isin(id5),'ctl',np.where(V.m2_dark.between(.3,.4),'wing','x')))
print(V.groupby(['grp','rotator'])[['gr','rvsd','rvn']].median().round(2).assign(n=V.groupby(['grp','rotator']).size()).to_string())
print('by RVS brightness: median sd, share rvn>3')
for lo,hi in ((10,12),(12,12.5),(12.5,13),(13,13.25),(13.25,13.5),(13.5,13.75),(13.75,14),(14,14.5)):
    o=[f'{lo}-{hi}']
    for g in ('bump','ctl'):
        for rr_ in (True,False):
            y=V[(V.grp==g)&(V.rotator==rr_)&V.gr.between(lo,hi)]; o.append(f'{g}/{"spot" if rr_ else "none"} n={len(y)} sd={y.rvsd.median():.1f} rvn={y.rvn.median():.2f} hi={100*(y.rvn>3).mean():.1f}%')
    print(' | '.join(o))
print(V[V.grp.isin(['bump','ctl'])&V.rotator&(V.gr<12.5)].groupby('grp').rvsd.describe().round(1).to_string())
print('full EB bump',W6[W6.m2_dark.between(.45,.6)].eb.sum(),W6.m2_dark.between(.45,.6).sum())
print('ENDX')

#%%
#zz5
print('FIN6')
b_=pd.read_csv(PROJECT_DIR+'nb6_bins_v1.csv'); print(b_.round(4).to_csv(index=False))
say6('--- after-the-fact checks (not in the plan)')
say6('full sample eclipsing: bump 11 of 21,098; control pool',int(A5[A5.source_id.isin(id5)].eb.sum()),'of',len(id5))
say6('by companion mass, only confidently dark companions (n_sigma_dark>2):')
for lo,hi in ((.45,.50),(.50,.55),(.55,.60),(.60,.65),(.65,.70),(.70,.80),(.80,1.0)):
    g_=W6[W6.m2_dark.between(lo,hi)&(W6.n_sigma_dark>2)&~W6.eb]
    if len(g_)<60: continue
    d=match5(g_.sample(min(2500,len(g_)),random_state=SEED),A5[A5.source_id.isin(id5)&~A5.eb],M0,.35); L6(f'  {lo:.2f}-{hi:.2f} any spot',d,'rotator'); L6(f'  {lo:.2f}-{hi:.2f} clean   ',d,'clean')
with open(PROJECT_DIR+'nb6_results_v1.txt','w') as f: f.write(PLAN6+'\n'+'\n'.join(out6)+'\n')
print('saved', os.path.getsize(PROJECT_DIR+'nb6_results_v1.txt'))
print('ENDF')

#%%
#zz5
print('HIST')
for i,c in enumerate(In):
    if c.startswith('#zz5') and any(k in c for k in ('best5','pm =','pm=','Test 1','TEST 1')) and not any(k in c for k in ('INSP','INSQ','CHK','HIST')): print('=====',i); print(c)
print('NB4 dir:', [f for f in os.listdir('/content/drive/MyDrive') if 'olab' in f or 'gaia' in f.lower()], os.listdir(PROJECT_DIR))
print(sorted(os.listdir(DATA_DIR)))
print('ENDH')

#%%
#zz5
SRC5 = r'''#%% md
# Notebook 5: do stars with dark companions have more starspots?

Run notebooks 1 to 4 first (their files are already in Drive). Then **Runtime > Run all**. It takes about 5 minutes and needs no password, because every download is already saved.

**What it does**
1. **Wobble test:** does Gaia simply notice starspots more easily on stars that wobble more?
2. **The bump:** how often do stars have starspots, for each companion mass?
3. **Hidden-pairs test:** could close pairs of stars be faking the bump?

The rules for tests 1 and 3 were written down before looking (nb5_plan_v1.txt and nb6_plan_v1.txt in Drive). The bump itself was noticed by accident, so it still needs checking with another telescope.
#%%
import os, sys, time, subprocess
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from astropy.table import Table
from scipy.spatial import cKDTree
from scipy.stats import binomtest
if not os.path.isdir('/content/drive/MyDrive'):
    from google.colab import drive
    drive.mount('/content/drive')          # approve with the SAME Google account Colab is using
PROJECT_DIR = '/content/drive/MyDrive/gaia_dr4_xray/'
DATA_DIR = PROJECT_DIR + 'data/'
SEED, N_PERM, CALIPER = 42, 20000, 0.35
M1_LO, M1_HI = 0.45, 0.80                  # mass of the visible star, in Suns
log = []
def say(*a):
    line = ' '.join(str(x) for x in a); log.append(line); print(line)
#%% md
## 1. The rules, as saved before looking
#%%
for f in ('nb5_plan_v1.txt', 'nb6_plan_v1.txt'):
    print(open(PROJECT_DIR + f).read())
#%% md
## 2. Get the extra Gaia tables
Already saved in Drive, so this normally does nothing. It only asks for your Gaia password if a file is missing.
#%%
WHERE = "WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1') AND o.significance > 5 AND o.parallax > 1"
JOIN = 'FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.'
ROT = JOIN + 'vari_rotation_modulation AS r ON r.source_id = o.source_id '
QUERIES = {
  'rot':  'SELECT r.source_id, r.best_rotation_period, r.num_segments, r.num_valid_segments, r.min_chi_square, r.mean_fit_amplitude, r.max_activity_index_g, r.rv_period ' + ROT + WHERE,
  'eb':   'SELECT e.source_id, e.frequency, e.global_ranking, e.derived_primary_ecl_duration ' + JOIN + 'vari_eclipsing_binary AS e ON e.source_id = o.source_id ' + WHERE,
  'abbe': 'SELECT v.source_id, v.abbe_mag_g_fov, v.skewness_mag_g_fov, v.stetson_mag_g_fov ' + ROT + 'JOIN gaiadr4.vari_summary AS v ON v.source_id = o.source_id ' + WHERE,
  'spur': 'SELECT p.source_id, p.phot_g_corr_ipd, p.phot_g_corr_exf ' + ROT + 'JOIN gaiadr4.spurious_signal AS p ON p.source_id = o.source_id ' + WHERE,
  'rv':   'SELECT g.source_id, g.radial_velocity_error, g.rv_nb_transits, g.grvs_mag, g.vbroad, g.vbroad_error, g.phot_variable_best_class ' + JOIN + 'gaia_source AS g ON g.source_id = o.source_id ' + WHERE + ' AND g.rv_nb_transits > 0',
  'rvs':  'SELECT v.source_id, v.num_selected_rv, v.std_dev_rv, v.trimmed_range_rv ' + JOIN + 'vari_rad_vel_statistics AS v ON v.source_id = o.source_id ' + WHERE,
}
missing = [k for k in QUERIES if not os.path.exists(DATA_DIR + f'nb6_{k}_v1.csv')]
if missing:
    subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'astroquery'], check=True)
    from astroquery.gaia import Gaia
    from getpass import getpass
    Gaia.ROW_LIMIT = -1
    Gaia.login(user='YOUR_USERNAME', password=getpass('Gaia archive password: '))   # typed into a hidden box, never saved
    for k in missing:
        job = Gaia.launch_job_async(QUERIES[k], output_format='csv')
        t = job.get_results()
        for c in list(t.colnames):
            if c != c.lower(): t.rename_column(c, c.lower())
        want = [x.split('.')[1] for x in QUERIES[k].split(' FROM')[0].replace('SELECT ', '').split(', ')]
        if sorted(t.colnames) != sorted(want): raise RuntimeError(f'Gaia sent the wrong table for {k}: {t.colnames}')
        t.to_pandas().drop_duplicates('source_id').to_csv(DATA_DIR + f'nb6_{k}_v1.csv', index=False)
X = {k: pd.read_csv(DATA_DIR + f'nb6_{k}_v1.csv', dtype={'source_id': 'int64'}).drop_duplicates('source_id') for k in QUERIES}
print({k: len(v) for k, v in X.items()})
#%% md
## 3. Load our binaries and mark which have starspots
*spot* = on Gaia's starspot list. *clean* = also passes the strict checks: seen in at least two time segments, plus the limits Gaia's own team recommend for rejecting eclipsing pairs (Distefano et al. 2026, arXiv:2612.02744).
#%%
cols = ['source_id','abs_g','colour','dist_pc','period','a0','amrf','m1','m2_dark','log_vtan','abs_ecl_lat','eccentricity','significance','n_sigma_dark','sample','phot_g_mean_mag','ms_offset']
A = Table.read(DATA_DIR + 'classified_d1kpc_v1.fits')[cols].to_pandas()
A['sample'] = A['sample'].map(lambda v: v.decode() if isinstance(v, bytes) else str(v)).str.strip()
for c in cols:
    if c not in ('source_id', 'sample'): A[c] = A[c].astype('float64')
A['source_id'] = A.source_id.astype('int64')
for new, old in (('log_dist', 'dist_pc'), ('log_period', 'period'), ('log_a0', 'a0')): A[new] = np.log10(A[old])
q = X['rot'].merge(X['abbe'], on='source_id', how='left').merge(X['spur'], on='source_id', how='left')
good = (q.num_valid_segments >= 2) & (q.min_chi_square < 5.37) & (q.abbe_mag_g_fov < .74) & (q.phot_g_corr_ipd.abs() < .7) & (q.phot_g_corr_exf.abs() < .7)
A['spot'] = A.source_id.isin(q.source_id)
A['clean'] = A.source_id.isin(q.source_id[good])
A['prot'] = A.source_id.map(q.set_index('source_id').best_rotation_period)
A['eclipsing'] = A.source_id.isin(X['eb'].source_id)
W = A[A.m1.between(M1_LO, M1_HI)]                          # visible stars in our mass range
pool = W[W['sample'] == 'control pool']                    # ordinary binaries
ctl = pool[pool.amrf < .25]                                # ordinary binaries with a small wobble
print(f'{len(A):,} binaries, {len(W):,} in the mass range, {len(ctl):,} possible controls; {good.mean():.0%} of starspot detections pass the strict checks')
#%% md
## 4. Tools: matching and the fairness and luck tests
#%%
FEATS = ['abs_g','colour','log_dist','log_period','log_vtan','abs_ecl_lat']       # what each star is matched on
FEATS_WOBBLE = ['abs_g','colour','log_dist','log_a0','log_vtan','abs_ecl_lat']    # same, but equal wobble instead of equal period
AX = A.set_index('source_id')

def match(Tg, Cg, feats, cal, nc=5):
    """Up to nc look-alike controls for each target; no control is used twice."""
    Tg, Cg = Tg.dropna(subset=feats), Cg.dropna(subset=feats); Cg = Cg[~Cg.source_id.isin(Tg.source_id)]
    sc = Tg[feats].std(); rng = np.random.default_rng(SEED); k = min(200, len(Cg))
    _, idx = cKDTree((Cg[feats]/sc).values).query((Tg[feats]/sc).values, k=k, p=np.inf, distance_upper_bound=cal)
    used = np.zeros(len(Cg)+1, bool); used[-1] = True; cid, tid, pr = Cg.source_id.values, Tg.source_id.values, []
    for _ in range(nc):
        for i in rng.permutation(len(Tg)):
            fr = idx[i][~used[idx[i]]]
            if len(fr): used[fr[0]] = True; pr.append((tid[i], cid[fr[0]]))
    pr = pd.DataFrame(pr, columns=['t', 'c'])
    d = pd.concat([pd.DataFrame({'set': pr.t.unique(), 'source_id': pr.t.unique(), 'target': True}), pd.DataFrame({'set': pr.t, 'source_id': pr.c, 'target': False})], ignore_index=True)
    return d.join(AX, on='source_id')

def balance(d, feats):
    """How different targets and controls still are (below 0.1 is a fair match)."""
    w = 1/d[~d.target].groupby('set').source_id.transform('size'); t = d[d.target]
    return pd.Series({f: (np.average(d[~d.target][f], weights=w) - t[f].mean())/t[f].std() for f in feats}).round(3)

def best_match(Tg, Cg, feats):
    best = None
    for cal in (.75, .5, .35, .25, .18):
        d = match(Tg, Cg, feats, cal)
        if d.target.sum() < 100: break
        worst = balance(d, feats).abs().max()
        if best is None or worst < best[0]: best = (worst, d)
        if worst < .1: break
    return best

def set_matrix(d, col):
    """One row per matched set: column 0 = target, the rest = its controls."""
    T = d[d.target].set_index('set')[col]
    C = d[~d.target].groupby('set')[col].apply(lambda x: x.values.astype(float)); C = C[C.index.isin(T.index)]
    M = np.full((len(C), max(len(x) for x in C) + 1), np.nan); M[:, 0] = T.loc[C.index].astype(float)
    for i, x in enumerate(C): M[i, 1:1+len(x)] = x
    return M

def shuffle_p(M, rng):
    """How often does luck alone give a difference this big? (shuffle who is the target inside each set)"""
    size, tot = (~np.isnan(M)).sum(1), np.nansum(M, 1)
    score = lambda pick: pick - (tot - pick)/(size - 1)
    real = score(M[:, 0]).sum(); live = np.nanmax(M, 1) != np.nanmin(M, 1)
    Ml, sl, tl = M[live], size[live], tot[live]
    if len(Ml) == 0: return 1.0
    base = score(M[:, 0])[~live].sum(); r, rows = np.empty(N_PERM), np.arange(len(Ml))
    for i in range(N_PERM):
        p = Ml[rows, (rng.random(len(Ml)) * sl).astype(int)]; r[i] = base + (p - (tl - p)/(sl - 1)).sum()
    eps = 1e-9 * (1 + abs(real))
    return min(1.0, 2 * (min((r >= real - eps).sum(), (r <= real + eps).sum()) + 1) / (N_PERM + 1))

def compare(d, col, name=None):
    rng = np.random.default_rng(SEED); M = set_matrix(d, col); n, k = len(M), int(M[:, 0].sum()); c = np.nanmean(M[:, 1:], 1)
    B = rng.integers(0, n, (4000, n)); lo, hi = np.quantile(M[:, 0][B].mean(1) - c[B].mean(1), [.025, .975]); ci = binomtest(k, n).proportion_ci(method='wilson')
    r = dict(n=n, k=k, rate=k/n, control=c.mean(), lo=lo, hi=hi, rate_lo=ci.low, rate_hi=ci.high, p=shuffle_p(M, rng), M=M)
    if name: say(f'{name}: {k:,} of {n:,} = {k/n:.2%} vs {c.mean():.2%} for controls; difference {k/n - c.mean():+.2%} ({lo:+.2%} to {hi:+.2%}), p = {r["p"]:.4f}')
    return r
print('ready')
#%% md
## 5. Wobble test
Test 1 uses only ordinary binaries: are big wobblers flagged for starspots more often than small ones? Test 2 gives the white-dwarf-like stars new controls with the same wobble size.
#%%
say('=== WOBBLE TEST ===')
big, small = pool[pool.amrf.between(.25, .40)], pool[pool.amrf.between(.05, .15)]
w1 = best_match(big.sample(min(6000, len(big)), random_state=SEED), small, FEATS)
R1 = compare(w1[1], 'spot', 'Test 1, big vs small wobble')
t4 = pd.read_csv(DATA_DIR + 'nb4_targets_v1.csv', dtype={'source_id': 'int64'})
w2 = best_match(A[A.source_id.isin(t4.source_id[t4.status == 'survivor'])], pool, FEATS_WOBBLE)
R2 = compare(w2[1], 'spot', f'Test 2, white-dwarf-like stars at equal wobble (worst mismatch {w2[0]:.2f})')
say('Test 1, is there a wobble quirk?', 'YES' if R1['p'] < .025 and R1['rate'] > R1['control'] else 'NO')
say('Test 2, does the signal survive?', 'NOT VALID' if w2[0] >= .1 else 'YES' if R2['p'] < .025 and R2['rate'] > R2['control'] else 'NO')
#%% md
## 6. The bump, before and after the strict checks (about 3 minutes)
#%%
BINS = [(.25,.30),(.30,.35),(.35,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.60,.65),(.65,.70),(.70,.80),(.80,1.0)]
say('\n=== STARSPOT RATE BY COMPANION MASS (companion assumed dark) ===')
D_all, D_clean, rows = {}, {}, []
for lo, hi in BINS:
    g = W[W.m2_dark.between(lo, hi)]
    D_all[lo] = match(g.sample(min(2500, len(g)), random_state=SEED), ctl, FEATS, CALIPER)
    g = g[~g.eclipsing]
    D_clean[lo] = match(g.sample(min(2500, len(g)), random_state=SEED), ctl[~ctl.eclipsing], FEATS, CALIPER)
    a, c = compare(D_all[lo], 'spot'), compare(D_clean[lo], 'clean')
    rows.append(dict(lo=lo, hi=hi, n=c['n'], spot=a['rate'], spot_lo=a['rate_lo'], spot_hi=a['rate_hi'], spot_ctl=a['control'], clean=c['rate'], clean_lo=c['rate_lo'], clean_hi=c['rate_hi'], clean_ctl=c['control'], p=c['p'], worst=balance(D_clean[lo], FEATS).abs().max()))
    say(f'{lo:.2f}-{hi:.2f} Suns, n = {c["n"]:,}: all {a["rate"]:.1%} vs {a["control"]:.1%} | strict {c["rate"]:.1%} vs {c["control"]:.1%} (p = {c["p"]:.4f}) | worst mismatch {rows[-1]["worst"]:.2f}')
bins = pd.DataFrame(rows); bins.to_csv(PROJECT_DIR + 'nb5_bins_v1.csv', index=False)
#%% md
## 7. Hidden-pairs test: the verdict
#%%
say('\n=== HIDDEN-PAIRS TEST ===')
join = lambda D, keys: pd.concat([D[k].assign(set=D[k]['set'].astype(str) + f'_{k}') for k in keys], ignore_index=True)
BUMP, WINGS = (.45, .50, .55), (.30, .35, .70, .80)
bump, wings, bump_all = join(D_clean, BUMP), join(D_clean, WINGS), join(D_all, BUMP)
r0 = compare(bump_all, 'spot', 'Original bump (all detections)')
rA = compare(bump, 'clean', 'Test A, bump (strict)')
rW = compare(wings, 'clean', '        wings (strict)')
bt, bc, wt, wc = rA['M'][:, 0], np.nanmean(rA['M'][:, 1:], 1), rW['M'][:, 0], np.nanmean(rW['M'][:, 1:], 1)
rng, boot = np.random.default_rng(SEED), []
for _ in range(4000):
    i, j = rng.integers(0, len(bt), len(bt)), rng.integers(0, len(wt), len(wt)); boot.append((bt[i].mean()/bc[i].mean())/(wt[j].mean()/wc[j].mean()))
bl, bh = np.quantile(boot, [.025, .975])
say(f'Test B, bump is {bt.mean()/bc.mean():.2f}x its controls, wings {wt.mean()/wc.mean():.2f}x; ratio {(bt.mean()/bc.mean())/(wt.mean()/wc.mean()):.2f} ({bl:.2f} to {bh:.2f})')
rC = compare(bump_all, 'eclipsing', 'Test C, eclipsing pairs')
limit = 1 - .025**(1/rC['n']) if rC['k'] == 0 else rC['rate_hi']; excess = r0['rate'] - r0['control']
say(f'        hidden pairs could explain at most {10*limit:.2%} (or {20*limit:.2%} if twice as many are missed) of an excess of {excess:.2%}')
A_ok, B_ok, C_ok = rA['p'] < .025 and rA['rate'] > rA['control'], bl > 1, 10*max(rC['hi'], limit - rC['control']) < excess/2
say('A:', 'PASS' if A_ok else 'FAIL', '| B:', 'PASS' if B_ok else 'FAIL', '| C:', 'PASS' if C_ok else 'NOT PASSED')
say('-->', 'HIDDEN PAIRS DO NOT EXPLAIN THE BUMP' if A_ok and B_ok and C_ok else 'HIDDEN PAIRS STILL POSSIBLE' if A_ok and B_ok else 'THE BUMP DOES NOT SURVIVE')
#%% md
## 8. Extra checks (thought of afterwards, so treat them as hints)
#%%
say('\n=== EXTRA CHECKS, NOT IN THE PLAN ===')
b = W[W.m2_dark.between(.45, .60)]
say(f'Eclipsing pairs, full sample: bump {b.eclipsing.sum()} of {len(b):,}; controls {ctl.eclipsing.sum()} of {len(ctl):,}')
say('Only companions we are confident are dark (strict starspots):')
for lo, hi in BINS[4:]:
    g = W[W.m2_dark.between(lo, hi) & (W.n_sigma_dark > 2) & ~W.eclipsing]
    if len(g) >= 60: compare(match(g.sample(min(2500, len(g)), random_state=SEED), ctl[~ctl.eclipsing], FEATS, CALIPER), 'clean', f'  {lo:.2f}-{hi:.2f}')
say('Scatter in speed (km/s) at equal brightness, spotted vs unspotted bump stars:')
v = W.assign(sd=W.source_id.map(X['rvs'].set_index('source_id').std_dev_rv), br=W.source_id.map(X['rv'].set_index('source_id').grvs_mag)).dropna(subset=['sd', 'br'])
v = v[v.m2_dark.between(.45, .60)]
for lo, hi in ((12.5, 13), (13, 13.25), (13.25, 13.5), (13.5, 13.75)):
    y = v[v.br.between(lo, hi)]; say(f'  brightness {lo}-{hi}: spotted {y[y.spot].sd.median():.1f} (n = {y.spot.sum()}), unspotted {y[~y.spot].sd.median():.1f} (n = {(~y.spot).sum()})')
#%% md
## 9. Picture and save
#%%
fig, ax = plt.subplots(1, 2, figsize=(10, 4)); x = (bins.lo + bins.hi)/2
for a, k, ti in ((ax[0], 'spot', 'Every star Gaia flagged'), (ax[1], 'clean', 'Only the reliable detections')):
    a.axvspan(.45, .60, color='#f2e6d0', lw=0, zorder=0)
    a.plot(x, 100*bins[k + '_ctl'], 's--', color='#7f8c99', ms=4, label='matched ordinary binaries')
    a.errorbar(x, 100*bins[k], yerr=[100*(bins[k] - bins[k + '_lo']), 100*(bins[k + '_hi'] - bins[k])], fmt='o-', color='#0072B2', capsize=2, label='stars being tested')
    a.set(title=ti, xlabel='Companion mass, if dark (Suns)', ylabel='Stars with starspots (%)'); a.set_ylim(0); a.spines[['top', 'right']].set_visible(False)
ax[0].legend(frameon=False, loc='lower left'); fig.tight_layout(); fig.savefig(PROJECT_DIR + 'nb5_starspots_v1.png', dpi=200); plt.show()
with open(PROJECT_DIR + 'nb5_notebook_results_v1.txt', 'w') as f: f.write('\n'.join(log) + '\n')
print('Saved to', PROJECT_DIR)
#%% md
## 10. Does it match what we first got (7 December 2026)?
#%%
check = {'bump, all detections': (r0['rate'], .3000), 'bump, strict': (rA['rate'], .0967), 'bump controls, strict': (rA['control'], .0485), 'wings, strict': (rW['rate'], .0593),
         'peak bin, all detections': (bins.spot[5], .3397), 'peak bin, strict': (bins.clean[5], .1097), 'wobble test 2': (R2['rate'], .308)}
for k, (now, then) in check.items(): print(f'{k:26s} now {now:.2%}  first time {then:.2%}  {"same" if abs(now - then) < .0006 else "DIFFERENT"}')
'''
import json
cells5=[]
for part in SRC5.split('#%%')[1:]:
    md=part.startswith(' md'); body=(part[3:] if md else part).strip('\n')
    c={'cell_type':'markdown' if md else 'code','metadata':{},'source':body.splitlines(True),'id':f'c{len(cells5):02d}'}
    if not md: c.update(execution_count=None,outputs=[])
    cells5.append(c)
CN='/content/drive/MyDrive/Colab Notebooks/'; print('WROTE', os.listdir(CN))
NB5P=CN+'05_gaia_dr4_starspots.ipynb'
if os.path.exists(NB5P): print('already there, replacing my earlier draft')
with open(NB5P,'w') as f: json.dump({'nbformat':4,'nbformat_minor':5,'metadata':{'colab':{'name':'05_gaia_dr4_starspots.ipynb'},'kernelspec':{'name':'python3','display_name':'Python 3'},'language_info':{'name':'python'}},'cells':cells5},f,indent=1)
print(len(cells5),'cells',os.path.getsize(NB5P)); 
for i,c in enumerate(cells5):
    if c['cell_type']=='code': compile(''.join(c['source']),f'cell{i}','exec')
print('ENDW')

#%%
#zz5
print('TEST5')
import json, traceback
nsT={'__name__':'nbtest'}; t0T=time.time()
try:
    for i,c in enumerate(json.load(open(NB5P))['cells']):
        if c['cell_type']!='code' or i==4: continue
        exec(compile(''.join(c['source']),f'cell{i}','exec'),nsT)
    plt.close('all')
except Exception: traceback.print_exc(file=sys.stdout) if 'sys' in globals() else print(traceback.format_exc())
print('seconds',round(time.time()-t0T)); print('ENDT')

#%%
#zz5
print('BLD6')
for k,(now,then) in nsT['check'].items(): print(f'{k:26s} now {now:.2%} first {then:.2%}', 'same' if abs(now-then)<.0006 else 'DIFFERENT')
print('\n'.join(nsT['log'][-22:]))
code5=[''.join(c['source']) for c in cells5 if c['cell_type']=='code']   # 0 setup, 1 plans, 2 tables, 3 load, 4 tools
SRC6 = r'''#%% md
# Notebook 6: does NASA's TESS telescope see the starspot bump too?

Gaia found more starspots on stars whose dark companion weighs about half a Sun. TESS is a different telescope that watches stars for weeks at a time, so it finds starspots in its own way. The TESS results come from a published catalogue, the TESS All-Sky Rotation Survey (Boyle, Bouma and Mann 2026, https://doi.org/10.5281/zenodo.19917941).

Run notebook 5 first, then **Runtime > Run all**. The first run downloads one 231 MB file.
#%%
@@SETUP@@
#%% md
## 1. The rules, written before any TESS data was downloaded
#%%
PLAN = """PLAN for the TESS test of the starspot bump (written before any TESS data was downloaded)
Honest note : these are the same stars in which Gaia showed the bump, so TESS checks the starspots, not whether our set of stars was lucky. Test C is the most independent part.
Stars       : visible star 0.45-0.80 Suns, nearer than 490 pc, TESS brightness below 15.9 (the TESS catalogue covers 500 pc and 16). Known eclipsing pairs removed.
              Bump = dark-companion mass 0.45-0.60. Wings = 0.30-0.40 and 0.70-1.00.
Controls    : ordinary binaries (control pool, AMRF < 0.25) under the same cuts, matched as in notebook 5 plus distance from the Milky Way's plane
              (TESS pixels are large, so crowded areas could mislead it). Caliper 0.35, up to 5 each, seed 42. Balance within 0.1.
TESS spot   : the star is in the TESS catalogue, with one clear period (flag_multiple_periods false) and no neighbour that could be to blame (final_n_contams = 0).
              flag_possible_binary is NOT used: it marks every star with a visible wobble, so it would remove all of ours.
              A star not in the catalogue counts as not spotted. Stars are identified by position (within 1 arcsec, moved to the same date) and brightness (within 0.5 mag).
Test A      : bump stars have more TESS spots than controls (within-set shuffle test, p < 0.025).
Test B      : it is a bump: (bump rate / its controls) divided by (wings rate / their controls) is above 1 (bootstrap 95% range excludes 1).
Test C      : repeat Test A using only stars, targets and controls, that Gaia did NOT flag for starspots. New detections only (p < 0.025).
Verdict     : A and B and C -> TESS CONFIRMS THE BUMP. A and B, not C -> TESS AGREES, but mostly on starspots Gaia already knew. Otherwise -> TESS DOES NOT CONFIRM.
              If fewer than 300 bump stars can be matched, the test is too weak and says nothing either way.
For information only: rates by companion mass; rotation periods; how often Gaia and TESS agree on the period; only companions we are confident are dark.
"""
pf = PROJECT_DIR + 'nb6_tess_plan_v1.txt'
if not os.path.exists(pf):
    with open(pf, 'w') as f: f.write(time.strftime('%Y-%m-%d %H:%M UTC\n', time.gmtime()) + PLAN)
print(open(pf).read())
#%% md
## 2. Load our binaries
#%%
@@TABLES@@
#%%
@@LOAD@@
#%%
pos = Table.read(DATA_DIR + 'classified_d1kpc_v1.fits')[['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'b']].to_pandas()
pos['source_id'] = pos.source_id.astype('int64')
A = A.merge(pos.drop_duplicates('source_id'), on='source_id', how='left'); A['abs_b'] = A.b.abs()
A['tmag'] = A.phot_g_mean_mag - .00522555*A.colour**3 + .0891337*A.colour**2 - .633923*A.colour + .0324473     # Stassun et al. 2019
E = A[A.m1.between(M1_LO, M1_HI) & (A.dist_pc < 490) & (A.tmag < 15.9) & ~A.eclipsing]
CE = E[(E['sample'] == 'control pool') & (E.amrf < .25)]
isbump = E.m2_dark.between(.45, .60)
print(f'TESS could have watched {len(E):,} of our stars: {isbump.sum():,} in the bump, {(E.m2_dark.between(.30, .40) | E.m2_dark.between(.70, 1)).sum():,} in the wings, {len(CE):,} possible controls')
#%% md
## 3. Download the TESS catalogue (first run only)
#%%
import hashlib, requests
slim = DATA_DIR + 'tars_slim_v1.csv'
if not os.path.exists(slim):
    rec = requests.get('https://zenodo.org/api/records/19917941', timeout=60).json()
    want = {f['key']: f for f in rec['files']}['tars_table_2.feather']
    big = '/content/tars_table_2.feather'
    print(f'Downloading tars_table_2.feather, {want["size"]/1e6:.0f} MB, from Zenodo...')
    h = hashlib.md5()
    with requests.get('https://zenodo.org/records/19917941/files/tars_table_2.feather?download=1', stream=True, timeout=120) as r, open(big, 'wb') as f:
        r.raise_for_status()
        for chunk in r.iter_content(1 << 20): f.write(chunk); h.update(chunk)
    if 'md5:' + h.hexdigest() != want['checksum']: raise RuntimeError('The download is damaged. Run this cell again.')
    keep = ['dr3_source_id', 'ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag', 'Tmag', 'adopted_period', 'flag_multiple_periods', 'flag_possible_binary', 'final_n_contams', 'n_secs', 'median_amplitude']
    t = pd.read_feather(big, columns=keep)
    if not 9e5 < len(t) < 1.2e6: raise RuntimeError(f'Expected about 1,046,317 stars, got {len(t):,}')
    t.to_csv(slim, index=False); os.remove(big)
tars = pd.read_csv(slim); print(f'{len(tars):,} stars in the TESS catalogue')
#%% md
## 4. Find our stars in it
Gaia's newer positions are for mid-2017 and the TESS catalogue's are for 2016.0, so each star is moved back along its path before matching.
#%%
def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)]
dt = 2016.0 - 2017.5
e = E.dropna(subset=['ra', 'dec', 'pmra', 'pmdec']); tt = tars.dropna(subset=['ra', 'dec']).reset_index(drop=True)
best = None
for frame, shift in (('TESS catalogue at 2016.0', dt), ('no shift', 0.0)):
    u = unit(e.ra + e.pmra/3.6e6*shift/np.cos(np.radians(e.dec)), e.dec + e.pmdec/3.6e6*shift)
    dist, i = cKDTree(unit(tt.ra, tt.dec)).query(u, distance_upper_bound=np.radians(1/3600))
    hit = np.isfinite(dist); print(f'{frame}: {hit.sum():,} found, typical gap {np.degrees(np.median(dist[hit]))*3600:.3f} arcsec')
    if best is None: best = (hit, i)
hit, i = best; row = tt.iloc[i[hit]].reset_index(drop=True); ours = e[hit].reset_index(drop=True)
fine = (row.phot_g_mean_mag - ours.phot_g_mean_mag).abs() < .5
row = row[fine].assign(source_id=ours.source_id[fine].values).drop_duplicates('source_id').set_index('source_id')
truthy = lambda c: c.astype(str).str.lower().isin(['true', '1', '1.0'])
A['tess_any'] = A.source_id.isin(row.index)
okay = row.index[~truthy(row.flag_multiple_periods) & (row.final_n_contams == 0)]
A['tess'] = A.source_id.isin(okay); A['tess_period'] = A.source_id.map(row.adopted_period)
E, CE = A[A.source_id.isin(E.source_id)], A[A.source_id.isin(CE.source_id)]
print(f'{E.tess_any.sum():,} of our {len(E):,} stars are in the TESS catalogue; {E.tess.sum():,} count as clear TESS spots')
#%% md
## 5. Tools (same as notebook 5)
#%%
@@TOOLS@@
#%% md
## 6. The test
#%%
F6 = FEATS + ['abs_b']
BINS = [(.25,.30),(.30,.35),(.35,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.60,.65),(.65,.70),(.70,.80),(.80,1.0)]
def sets(stars, controls):
    out = {}
    for lo, hi in BINS:
        g = stars[stars.m2_dark.between(lo, hi)]
        if len(g) >= 30: out[lo] = match(g.sample(min(2500, len(g)), random_state=SEED), controls, F6, CALIPER)
    return out
join = lambda D, keys: pd.concat([D[k].assign(set=D[k]['set'].astype(str) + f'_{k}') for k in keys if k in D], ignore_index=True)
BUMP, WINGS = (.45, .50, .55), (.30, .35, .70, .80)
D, DN = sets(E, CE), sets(E[~E.spot], CE[~CE.spot])
bump, wings, bump_new = join(D, BUMP), join(D, WINGS), join(DN, BUMP)
say('=== TESS TEST ===')
for nm, d in (('bump', bump), ('wings', wings), ('bump, not flagged by Gaia', bump_new)): say(f'balance, {nm}: worst {balance(d, F6).abs().max():.3f}')
rA, rW, rC = compare(bump, 'tess', 'Test A, bump'), compare(wings, 'tess', '        wings'), compare(bump_new, 'tess', 'Test C, bump stars Gaia did not flag')
bt, bc, wt, wc = rA['M'][:, 0], np.nanmean(rA['M'][:, 1:], 1), rW['M'][:, 0], np.nanmean(rW['M'][:, 1:], 1)
rng, boot = np.random.default_rng(SEED), []
for _ in range(4000):
    i, j = rng.integers(0, len(bt), len(bt)), rng.integers(0, len(wt), len(wt)); boot.append((bt[i].mean()/bc[i].mean())/(wt[j].mean()/wc[j].mean()))
bl, bh = np.quantile(boot, [.025, .975])
say(f'Test B, bump is {bt.mean()/bc.mean():.2f}x its controls, wings {wt.mean()/wc.mean():.2f}x; ratio {(bt.mean()/bc.mean())/(wt.mean()/wc.mean()):.2f} ({bl:.2f} to {bh:.2f})')
A_ok, B_ok, C_ok = rA['p'] < .025 and rA['rate'] > rA['control'], bl > 1, rC['p'] < .025 and rC['rate'] > rC['control']
say('A:', 'PASS' if A_ok else 'FAIL', '| B:', 'PASS' if B_ok else 'FAIL', '| C:', 'PASS' if C_ok else 'FAIL')
say('-->', 'TOO FEW STARS TO SAY' if rA['n'] < 300 else 'TESS CONFIRMS THE BUMP' if A_ok and B_ok and C_ok else 'TESS AGREES, mostly on starspots Gaia already knew' if A_ok and B_ok else 'TESS DOES NOT CONFIRM THE BUMP')
#%% md
## 7. Details, picture and save
#%%
rows = []
for lo, hi in BINS:
    if lo not in D: continue
    r = compare(D[lo], 'tess'); g = compare(D[lo], 'spot')
    rows.append(dict(lo=lo, hi=hi, n=r['n'], tess=r['rate'], tess_lo=r['rate_lo'], tess_hi=r['rate_hi'], tess_ctl=r['control'], gaia=g['rate'], gaia_ctl=g['control'], p=r['p']))
    say(f'{lo:.2f}-{hi:.2f} Suns, n = {r["n"]:,}: TESS {r["rate"]:.1%} vs {r["control"]:.1%} (p = {r["p"]:.4f}) | Gaia, same stars {g["rate"]:.1%} vs {g["control"]:.1%}')
bins = pd.DataFrame(rows); bins.to_csv(PROJECT_DIR + 'nb6_tess_bins_v1.csv', index=False)
t = bump[bump.target]
say('In the TESS catalogue at all (no quality cuts):'); compare(bump, 'tess_any', '  bump')
sure = set(A.source_id[A.n_sigma_dark > 2]); k = bump[bump.target & bump.source_id.isin(sure)]['set']; compare(bump[bump['set'].isin(k)], 'tess', 'Only companions we are confident are dark')
both = t[t.spot & t.tess]; say(f'Bump stars seen by both: {len(both)}; periods agree within 20% for {((both.prot/both.tess_period - 1).abs() < .2).mean():.0%}')
say('Median TESS period, days: bump', round(t[t.tess].tess_period.median(), 2), '| controls', round(bump[~bump.target & bump.tess].tess_period.median(), 2))
fig, a = plt.subplots(figsize=(6, 4)); x = (bins.lo + bins.hi)/2
a.axvspan(.45, .60, color='#f2e6d0', lw=0, zorder=0); a.plot(x, 100*bins.tess_ctl, 's--', color='#7f8c99', ms=4, label='matched ordinary binaries')
a.errorbar(x, 100*bins.tess, yerr=[100*(bins.tess - bins.tess_lo), 100*(bins.tess_hi - bins.tess)], fmt='o-', color='#0072B2', capsize=2, label='stars being tested')
a.set(title='Starspots seen by TESS', xlabel='Companion mass, if dark (Suns)', ylabel='Stars with starspots (%)'); a.set_ylim(0); a.spines[['top', 'right']].set_visible(False); a.legend(frameon=False)
fig.tight_layout(); fig.savefig(PROJECT_DIR + 'nb6_tess_v1.png', dpi=200); plt.show()
with open(PROJECT_DIR + 'nb6_tess_results_v1.txt', 'w') as f: f.write('\n'.join(log) + '\n')
print('Saved to', PROJECT_DIR)
'''
for tag,n in (('@@SETUP@@',0),('@@TABLES@@',2),('@@LOAD@@',3),('@@TOOLS@@',4)): SRC6=SRC6.replace(tag,code5[n])
cells6=[]
for part in SRC6.split('#%%')[1:]:
    md=part.startswith(' md'); body=(part[3:] if md else part).strip('\n')
    c={'cell_type':'markdown' if md else 'code','metadata':{},'source':body.splitlines(True),'id':f'd{len(cells6):02d}'}
    if not md: c.update(execution_count=None,outputs=[])
    cells6.append(c)
NB6P=CN+'06_gaia_dr4_tess.ipynb'
with open(NB6P,'w') as f: json.dump({'nbformat':4,'nbformat_minor':5,'metadata':{'colab':{'name':'06_gaia_dr4_tess.ipynb'},'kernelspec':{'name':'python3','display_name':'Python 3'},'language_info':{'name':'python'}},'cells':cells6},f,indent=1)
nsU={'__name__':'nbtest'}; cc6=[''.join(c['source']) for c in cells6 if c['cell_type']=='code']
for i,c in enumerate(cc6): compile(c,f'c{i}','exec')
try:
    for c in cc6[:5]: exec(c,nsU)                                # plan + our own stars only; no TESS data
    ee,cce=nsU['E'],nsU['CE']; print('ref positions sample', nsU['pos'].head(2).to_string())
    for lo,hi in BINS6: print(lo,hi,int(ee.m2_dark.between(lo,hi).sum()),'not Gaia-flagged',int((ee.m2_dark.between(lo,hi)&~ee.spot).sum()))
except Exception: print(traceback.format_exc())
print('cells',len(cells6),os.path.getsize(NB6P)); print('ENDB')

#%%
#zz5
print('TESS1')
try:
    for c in cc6[5:7]: exec(c,nsU)
except Exception: print(traceback.format_exc())
print('ENDT1')

#%%
#zz5
print('TESS2')
try:
    for c in cc6[7:10]: exec(c.replace('plt.show()','plt.close()'),nsU)
except Exception: print(traceback.format_exc())
print('ENDT2')

#%%
#zz5
print('COMP1')
try:
    U=nsU; A6=U['A'].copy(); cl=Table.read(DATA_DIR+'classified_d1kpc_v1.fits')[['source_id','lim_ms','lim_tr','fluxratio','fluxratio_lower','fluxratio_upper','cls','parallax_error','amrf_err']].to_pandas(); cl['source_id']=cl.source_id.astype('int64'); A6=A6.merge(cl.drop_duplicates('source_id'),on='source_id',how='left')
    def m2of(a,m1):
        x=np.linspace(0.01,2,4000); f=x/(1+x)**(2/3); return m1*np.interp(a,f,x)
    for m1 in (.45,.5,.55,.6,.65,.7,.75,.8):
        z=A6[(A6.m1-m1).abs()<.005]; print('m1',m1,'single-star limit',round(m2of(z.lim_ms.median(),m1),3),'triple limit',round(m2of(z.lim_tr.median(),m1),3),'n',len(z), 'check m2 formula', round((m2of(z.amrf,z.m1)-z.m2_dark).abs().median(),4))
    W7=A6[A6.m1.between(.45,.8)&A6.m2_dark.between(.45,.60)&~A6.eclipsing]; E7=W7[W7.dist_pc.lt(490)&W7.tmag.lt(15.9)]
    print('distance from triple limit (sigma): spots')
    for lo,hi in ((-99,-5),(-5,-2),(-2,-1),(-1,0),(0,1),(1,2),(2,3),(3,5),(5,10),(10,99)):
        g=W7[W7.n_sigma_dark.between(lo,hi)]; t=E7[E7.n_sigma_dark.between(lo,hi)]
        if len(g)>30: print(lo,hi,len(g),f'gaia {100*g.spot.mean():.1f} clean {100*g.clean.mean():.1f} | tess n={len(t)} {100*t.tess.mean():.1f} | ecc<.1 {100*(g.eccentricity<.1).mean():.0f}% | med m1 {g.m1.median():.2f} m2 {g.m2_dark.median():.2f} d {g.dist_pc.median():.0f} errfrac {(g.amrf_err/g.amrf).median():.3f}')
    C7=A6[A6.source_id.isin(id5)&~A6.eclipsing]
    print('by eccentricity (targets | ctl same ecc, matched)')
    AXold=U['AX']; U['AX']=A6.set_index('source_id')
    for nm,base in (('bump all',W7),('bump nsig>2',W7[W7.n_sigma_dark>2]),('bump nsig<0',W7[W7.n_sigma_dark<0])):
        for lo,hi in ((-.01,.05),(.05,.1),(.1,.2),(.2,.3),(.3,.5),(.5,1)):
            g=base[base.eccentricity.between(lo,hi)]
            if len(g)<60: continue
            d=U['match'](g.sample(min(2500,len(g)),random_state=SEED),C7[C7.eccentricity.between(lo,hi)],U['FEATS'],.5)
            if d.target.sum()<50: continue
            r=U['compare'](d,'spot'); rc_=U['compare'](d,'clean'); print(nm,f'e {lo:.2f}-{hi:.2f} n={r["n"]} gaia {100*r["rate"]:.1f} vs {100*r["control"]:.1f} p={r["p"]:.4f} | clean {100*rc_["rate"]:.1f} vs {100*rc_["control"]:.1f} p={rc_["p"]:.4f}')
    f=W7[W7.fluxratio.notna()]; print('fluxratio n',len(f)); print(f.groupby(['spot'])[['fluxratio','fluxratio_lower','fluxratio_upper']].describe().T.round(3).to_string() if len(f) else '')
    t4=pd.read_csv(DATA_DIR+'nb4_targets_v1.csv',dtype={'source_id':'int64'}).set_index('source_id'); h7=W7[W7.source_id.isin(t4.index)].copy(); h7['ir']=h7.source_id.map(t4.m1_ir/t4.m1); h7['status']=h7.source_id.map(t4.status); print(t4.columns.tolist())
    print('IR ratio quantiles spot/non', h7.groupby('spot').ir.quantile([.1,.25,.5,.75,.9]).unstack().round(3).to_string()); print(h7.groupby(pd.cut(h7.ir,[0,.9,.95,1,1.05,1.1,1.2,2]),observed=True)[['spot','clean','tess']].agg(['mean','size']).round(3).to_string()); print(h7.groupby('status')[['spot','clean']].agg(['mean','size']).round(3).to_string())
    U['AX']=AXold
except Exception: print(traceback.format_exc())
print('ENDQ1')

#%%
#zz5
print('COMP2')
EX6=r'''say('\n=== EXTRA CHECKS, NOT IN THE PLAN: could the COMPANION be a close pair of dim stars? ===')
G = A[A.m1.between(M1_LO, M1_HI) & A.m2_dark.between(.45, .60) & ~A.eclipsing]
CG = A[A.m1.between(M1_LO, M1_HI) & (A['sample'] == 'control pool') & (A.amrf < .25) & ~A.eclipsing]
say('Bump companions too heavy and dim to be any pair of ordinary stars (5 sigma past the limit):')
g = G[G.n_sigma_dark > 5]; d = match(g.sample(min(2500, len(g)), random_state=SEED), CG, FEATS, CALIPER)
say(f'  worst mismatch {balance(d, FEATS).abs().max():.2f}'); compare(d, 'spot', '  Gaia, any starspots'); compare(d, 'clean', '  Gaia, strict')
g = E[E.m2_dark.between(.45, .60) & (E.n_sigma_dark > 5)]; d = match(g, CE, F6, CALIPER)
say(f'  worst mismatch {balance(d, F6).abs().max():.2f}'); compare(d, 'tess', '  TESS')
say('By shape of orbit (0 = circle), Gaia strict, controls with the same shape:')
for lo, hi in ((0, .1), (.1, .2), (.2, .3), (.3, .5), (.5, 1)):
    g = G[G.eccentricity.between(lo, hi)]; d = match(g.sample(min(2500, len(g)), random_state=SEED), CG[CG.eccentricity.between(lo, hi)], FEATS, .5); compare(d, 'clean', f'  {lo}-{hi}')
say('Same, TESS:')
for lo, hi in ((0, .2), (.2, .4), (.4, 1)):
    g = E[E.m2_dark.between(.45, .60) & E.eccentricity.between(lo, hi)]; d = match(g.sample(min(2500, len(g)), random_state=SEED), CE[CE.eccentricity.between(lo, hi)], F6, .5); compare(d, 'tess', f'  {lo}-{hi}')
k = bump[~bump.target & bump.spot & bump.tess]; rat = lambda x, f: (x.prot/x.tess_period/f - 1).abs() < .2
for nm, x in (('bump', both), ('controls', k)): say(f'Gaia and TESS periods, {nm} (n = {len(x)}): same {rat(x, 1).mean():.0%}, double or half {(rat(x, 2) | rat(x, .5)).mean():.0%}')
with open(PROJECT_DIR + 'nb6_tess_results_v1.txt', 'w') as f: f.write('\n'.join(log) + '\n')'''
try: exec(EX6,nsU)
except Exception: print(traceback.format_exc())
else:
    nb=json.load(open(NB6P)); nb['cells']=[c for c in nb['cells'] if not c['id'].startswith('x')]+[{'cell_type':'markdown','metadata':{},'id':'x00','source':['## 8. Extra checks (thought of afterwards, so treat them as hints)']},{'cell_type':'code','metadata':{},'id':'x01','execution_count':None,'outputs':[],'source':EX6.splitlines(True)}]
    with open(NB6P,'w') as f: json.dump(nb,f,indent=1)
    print('notebook 6 updated',len(nb['cells']))
print(nsU['bins'][['lo','hi','n','tess','tess_lo','tess_hi','tess_ctl']].round(4).to_csv(index=False))
print('ENDQ2')

#%%
#zz5
print('REV0')
import traceback
try:
    for f in ('classified_d1kpc_v1.fits','source_extra_d1kpc_v1.fits','spurious_d1kpc_v2.fits','orbits_d1kpc_v1.fits','masses_d1kpc_v2.fits','erass3_slim_v1.fits'):
        t=Table.read(DATA_DIR+f); print(f,len(t),t.colnames)
    print('A dup',nsU['A'].source_id.duplicated().sum(),len(nsU['A'])); q=nsU['A']; print('m1<.45',(q.m1<.45).sum(), 'bump',(q.m1.between(.25,.45)&q.m2_dark.between(.45,.6)).sum(),'pool m1<.45',((q['sample']=='control pool')&q.m1.between(.25,.45)).sum(), 'm1 min',q.m1.min())
    cl=Table.read(DATA_DIR+'classified_d1kpc_v1.fits')[['source_id','solution_type','m1','m2_dark']].to_pandas(); cl['solution_type']=cl.solution_type.map(lambda v:v.decode() if isinstance(v,bytes) else str(v)).str.strip(); z=cl[cl.m1.between(.45,.8)&cl.m2_dark.between(.45,.6)]; print(z.solution_type.value_counts().to_dict())
except Exception: print(traceback.format_exc())
print('ENDR0')

#%%
#zz5
print('REV1')
PLANR="""PEER REVIEW of our own starspot bump (rules written before running these checks, after the TESS result)
R1 Data mix-ups    : duplicate stars, or targets and controls whose masses come from different sources. Fails if the excess exists only for one mass source.
R2 Splits          : the excess must appear (95% range above zero, Gaia any starspots) in every split: sky halves, distance, star mass, orbit period, brightness, orbit quality. List every failure.
R3 Method          : other random seeds, other matching strictness, and the FULL bump sample with no control ever reused. Fails if any loses the excess.
R4 False-alarm rate: 60 fake bumps made of random ordinary binaries through the same machinery. Should give p < 0.025 about 1 or 2 times. 5 or more = our p-values are wrong.
R5 Bad images      : drop stars whose pictures look blended (ipd_frac_multi_peak > 2 or ipd_gof_harmonic_amplitude > 0.1), and match the number of Gaia observations too. Fails if the excess goes.
R6 Fake orbits     : drop orbits near 1 year and half a year, and orbits with poor fits. Fails if the excess goes.
R7 Fuzzy masses    : only companions whose mass-index error is under 5%. Fails if the excess goes.
R8 Young stars     : only fast-moving (old) stars, sky speed above 60 km/s. If the excess goes, youth could explain the bump.
R9 Fresh stars     : visible stars of 0.25-0.45 Suns, never searched for a bump. Companion 0.45-0.60 vs matched ordinary binaries, p < 0.025. If absent, the bump does not extend there.
R10 X-rays         : eROSITA, whole bump, vs matched controls. A different sign of activity, not a starspot. p < 0.025.
R11 TESS blending  : Gaia-TESS period agreement must beat chance; the TESS excess must hold away from the Milky Way's plane.
"""
pr=PROJECT_DIR+'review_plan_v1.txt'
if not os.path.exists(pr):
    with open(pr,'w') as f: f.write(time.strftime('%Y-%m-%d %H:%M UTC\n',time.gmtime())+PLANR)
try:
    j=Gaia.launch_job_async(f"SELECT g.source_id, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.ipd_frac_odd_win, g.phot_g_n_obs, g.phot_bp_rp_excess_factor, g.visibility_periods_used FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON g.source_id = o.source_id {W if isinstance(W,str) else ''}", output_format='csv', background=True); jobs6['ipd']=j.jobid; print('ipd',j.jobid)
except Exception as e: print('ipd ERR',str(e)[:400])
U=nsU; U['N_PERM']=4000; rlog=[]
def sayr(*a):
    z=' '.join(str(x) for x in a); rlog.append(z); print(z)
O=Table.read(DATA_DIR+'orbits_d1kpc_v1.fits')[['source_id','gof','efficiency','tuwe']].to_pandas().drop_duplicates('source_id'); O['source_id']=O.source_id.astype('int64')
MS=Table.read(DATA_DIR+'masses_d1kpc_v2.fits')[['source_id','m1','combination_method']].to_pandas(); MS['source_id']=MS.source_id.astype('int64'); MS['combination_method']=MS.combination_method.map(lambda v:v.decode() if isinstance(v,bytes) else str(v)).str.strip()
K=Table.read(DATA_DIR+'classified_d1kpc_v1.fits')[['source_id','amrf_err','lim_tr','cls']].to_pandas(); K['source_id']=K.source_id.astype('int64')
AR=U['A'].merge(O,on='source_id',how='left').merge(K,on='source_id',how='left'); AR['nss_m1']=AR.source_id.isin(MS[MS.m1.between(.1,3)].source_id); AR['vt']=10**AR.log_vtan; AR['mix']=np.random.default_rng(7).random(len(AR))
B=AR[AR.m1.between(.45,.8)&AR.m2_dark.between(.45,.60)]; CC=AR[AR.source_id.isin(id5)]
F=U['FEATS']
def run(nm,g,c,cols=('spot','clean'),feats=F,cal=.35,nmax=4000,seed=42,nc=5):
    U['SEED']=seed; d=U['match'](g.sample(min(nmax,len(g)),random_state=seed),c,feats,cal,nc); U['SEED']=42; o=[]
    if d.target.sum()<30: sayr(f'{nm}: too few ({int(d.target.sum())})'); return d
    for k in cols:
        r=U['compare'](d,k); o.append(f'{k} {100*r["rate"]:.1f} vs {100*r["control"]:.1f} [{100*r["lo"]:+.1f},{100*r["hi"]:+.1f}] p={r["p"]:.4f}{"" if r["lo"]>0 else " <<<"}')
    sayr(f'{nm}: n={r["n"]} bal {U["balance"](d,feats).abs().max():.2f} | '+' | '.join(o)); return d
sayr('R1 duplicates',int(AR.source_id.duplicated().sum()),'| Gaia mass used: bump',round(B.nss_m1.mean(),3),'controls',round(CC.nss_m1.mean(),3),'wing',round(AR[AR.m1.between(.45,.8)&AR.m2_dark.between(.3,.4)].nss_m1.mean(),3))
for v in (True,False): run(f'R1 Gaia mass {v}',B[B.nss_m1==v],CC[CC.nss_m1==v])
print('methods',MS[MS.source_id.isin(B.source_id)].combination_method.value_counts().head(6).to_dict())
for nm,f in (('north',lambda x:x.dec>0),('south',lambda x:x.dec<0),('near plane |b|<20',lambda x:x.abs_b<20),('off plane',lambda x:x.abs_b>=20),('d<400',lambda x:x.dist_pc<400),('d400-700',lambda x:x.dist_pc.between(400,700)),('d>700',lambda x:x.dist_pc>700),
  ('m1 .45-.60',lambda x:x.m1<.6),('m1 .60-.70',lambda x:x.m1.between(.6,.7)),('m1 .70-.75',lambda x:x.m1.between(.7,.75)),('m1 .75-.80',lambda x:x.m1>.75),('P<200',lambda x:x.period<200),('P200-400',lambda x:x.period.between(200,400)),('P400-800',lambda x:x.period.between(400,800)),('P800-1200',lambda x:x.period.between(800,1200)),('P>1200',lambda x:x.period>1200),
  ('G<15',lambda x:x.phot_g_mean_mag<15),('G15-16',lambda x:x.phot_g_mean_mag.between(15,16)),('G>16',lambda x:x.phot_g_mean_mag>16),('low ecl lat',lambda x:x.abs_ecl_lat<30),('high ecl lat',lambda x:x.abs_ecl_lat>=30)):
    run('R2 '+nm,B[f(B)],CC[f(CC)],nmax=2500)
for nm,f in (('sig<15',lambda x:x.significance<15),('sig15-40',lambda x:x.significance.between(15,40)),('sig>40',lambda x:x.significance>40)): run('R2 targets '+nm,B[f(B)],CC,nmax=2500)
print('ENDR1')

#%%
#zz5
print('TRC1')
import traceback
src_=[c for c in In if "print('REV1')" in c and 'TRC1' not in c][-1]
try: exec(src_)
except Exception: print(traceback.format_exc()[-1500:])
print('ENDTRC')

#%%
#zz5
print('REV2')
src2_=src_[src_.index("U=nsU; U['N_PERM']"):].replace("for v in (True,False): run(f'R1 Gaia mass {v}',B[B.nss_m1==v],CC[CC.nss_m1==v])","")
SPU=Table.read(DATA_DIR+'spurious_d1kpc_v2.fits')[['source_id','astro_n_obs','astro_scanangle_ampl35_over_error']].to_pandas().drop_duplicates('source_id'); SPU['source_id']=SPU.source_id.astype('int64'); SPU['scan']=pd.to_numeric(SPU.astro_scanangle_ampl35_over_error,errors='coerce').astype(float); SPU['nobs']=pd.to_numeric(SPU.astro_n_obs,errors='coerce').astype(float)
more_=r'''
AR=AR.merge(SPU[['source_id','scan','nobs']],on='source_id',how='left'); B=AR[AR.m1.between(.45,.8)&AR.m2_dark.between(.45,.60)]; CC=AR[AR.source_id.isin(id5)]; U['AX']=AR.set_index('source_id')
sayr('--- R3 method')
for sd in (1,2,3): run(f'R3 seed {sd}',B,CC,seed=sd)
for cl_ in (.2,.5,.75): run(f'R3 caliper {cl_}',B,CC,cal=cl_)
run('R3 FULL bump, 2 controls each, never reused',B,CC,nmax=99999,nc=2)
sayr('--- R5 images'); run('R5 no scan-angle signal (<2)',B[B.scan<2],CC[CC.scan<2]); run('R5 also matching number of observations',B.dropna(subset=['nobs']),CC.dropna(subset=['nobs']),feats=F+['nobs'],cal=.5)
sayr('--- R6 orbits'); ny=lambda x:~(x.period.between(320,420)|x.period.between(165,200)|x.period.between(55,70)); run('R6 away from 1 and 1/2 year',B[ny(B)],CC[ny(CC)]); run('R6 good fits |gof|<3',B[B.gof.abs()<3],CC[CC.gof.abs()<3])
sayr('--- R7 fuzzy masses'); B['ferr']=B.amrf_err/B.amrf; print(B.ferr.describe().round(3).to_dict()); run('R7 error <5%',B[B.ferr<.05],CC); run('R7 error 5-8%',B[B.ferr.between(.05,.08)],CC); run('R7 error >8%',B[B.ferr>.08],CC)
sayr('--- R8 young stars')
for lo,hi in ((0,15),(15,30),(30,45),(45,60),(60,90),(90,500)): run(f'R8 sky speed {lo}-{hi} km/s',B[B.vt.between(lo,hi)],CC[CC.vt.between(lo,hi)])
for k in ('bump','ctl'):
    x=B if k=='bump' else CC; sayr(k,'median sky speed spotted',round(x[x.spot].vt.median(),1),'not',round(x[~x.spot].vt.median(),1),'| strict spotted',round(x[x.clean].vt.median(),1),'| height pc spotted',round((x[x.spot].dist_pc*np.sin(np.radians(x[x.spot].abs_b))).median()),'not',round((x[~x.spot].dist_pc*np.sin(np.radians(x[~x.spot].abs_b))).median()))
'''
import threading
def go_():
    for part in (src2_,more_):
        try: exec(part.replace("print('ENDR1')",''),globals())
        except Exception: rlog.append(traceback.format_exc()[-900:])
    rlog.append('DONE2')
th=threading.Thread(target=go_); th.start()
print('started')

#%%
#zz5
print('SHOW'); print('\n'.join(rlog)); print('ENDSH')

#%%
#zz5
print('REV3')
th.join(timeout=40)
print('\n'.join(rlog[rlog.index('--- R3 method'):])); print('ENDR3')

#%%
#zz5
from getpass import getpass
try: Gaia.login(user='YOUR_USERNAME', password=getpass('Gaia archive password: '))
except Exception as e: print('login:', type(e).__name__, str(e)[:120])
print('LOGIN DONE')

#%%
#zz5
print('REV4')
WQ="WHERE o.solution_type IN ('Orbital', 'AstroSpectroSB1') AND o.significance > 5 AND o.parallax > 1"
try:
    j=Gaia.launch_job_async(f"SELECT g.source_id, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.ipd_frac_odd_win, g.phot_g_n_obs, g.phot_bp_rp_excess_factor FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON g.source_id = o.source_id {WQ}", output_format='csv', background=True); jobs6['ipd']=j.jobid; print('ipd',j.jobid)
except Exception as e: print('ipd ERR',str(e)[:300])
print('thread alive',th.is_alive())
print('\n'.join(rlog[rlog.index('--- R3 method'):])); print('ENDR4')

#%%
#zz5
print('REV5')
part3_=r'''
sayr('--- R4 fake bumps'); U['N_PERM']=1000; ps=[]
for k in range(60):
    U['SEED']=1000+k; g=CC.sample(1500,random_state=1000+k); d=U['match'](g,CC[~CC.source_id.isin(g.source_id)],F,.35); r=U['compare'](d,'spot'); ps.append((r['p'],r['rate']-r['control']))
U['SEED']=42; U['N_PERM']=4000; ps=np.array(ps); sayr('R4: of 60 fakes, p<.025:',int((ps[:,0]<.025).sum()),'| p<.05:',int((ps[:,0]<.05).sum()),'| biggest fake difference',round(100*np.abs(ps[:,1]).max(),2),'points')
sayr('--- R9 fresh stars (visible star 0.25-0.45)'); X9=AR[AR.m1.between(.25,.45)&~AR.eclipsing]; C9=X9[(X9['sample']=='control pool')&(X9.amrf<.25)]
for lo,hi in ((.45,.60),(.15,.30),(.30,.40),(.40,.45),(.60,.70),(.70,1.0)): run(f'R9 companion {lo}-{hi}',X9[X9.m2_dark.between(lo,hi)],C9)
run('R9 companion .45-.60 & >5 sigma dark',X9[X9.m2_dark.between(.45,.6)&(X9.n_sigma_dark>5)],C9)
E9=X9[(X9.dist_pc<490)&(X9.tmag<15.9)]; run('R9 TESS .45-.60 (note: needs TESS match)',E9[E9.m2_dark.between(.45,.6)],C9[(C9.dist_pc<490)&(C9.tmag<15.9)],cols=('spot',))
sayr('--- R12 is it a bump? small stars 0.45-0.55, dark companions (>2 sigma)'); X12=AR[AR.m1.between(.45,.55)&~AR.eclipsing]; C12=X12[(X12['sample']=='control pool')&(X12.amrf<.25)]
for lo,hi in ((.25,.30),(.30,.35),(.35,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.60,.70),(.70,1.0)): run(f'R12 companion {lo}-{hi}',X12[X12.m2_dark.between(lo,hi)&(X12.n_sigma_dark>2)],C12)
sayr('--- R10 X-rays'); cat=Table.read(DATA_DIR+'erass3_slim_v1.fits').to_pandas(); 
for c in ('RA','DEC','POS_ERR','EXT_LIKE'): cat[c]=cat[c].astype(float)
PX=cat[~(cat.EXT_LIKE.fillna(0)>0)].reset_index(drop=True); west=Table.read(DATA_DIR+'classified_d1kpc_v1.fits')[['source_id','in_erosita_de']].to_pandas(); west['source_id']=west.source_id.astype('int64'); wid=set(west.source_id[west.in_erosita_de.astype(bool)])
XW=AR[AR.m1.between(.45,.8)&AR.source_id.isin(wid)].copy(); dt=3.2; ux=U['unit'](XW.ra+XW.pmra*dt/3.6e6/np.cos(np.radians(XW.dec)),XW.dec+XW.pmdec*dt/3.6e6); tr=cKDTree(U['unit'](PX.RA,PX.DEC)); ds,ix=tr.query(ux,distance_upper_bound=np.radians(12/3600)); okx=np.isfinite(ds); sepx=np.degrees(ds)*3600
xd=np.zeros(len(XW),bool); xd[okx]=sepx[okx]<=3*PX.POS_ERR.values[ix[okx]]; XW['xray']=xd; sayr('X-ray detected overall',round(100*xd.mean(),3),'%')
keepAX=U['AX']; U['AX']=U['AX'].join(XW.set_index('source_id').xray)
for lo,hi in ((.30,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.45,.60),(.60,.70),(.70,1.0)): run(f'R10 companion {lo}-{hi}',XW[XW.m2_dark.between(lo,hi)],XW[XW.source_id.isin(id5)],cols=('xray',),nmax=8000)
run('R10 .45-.60, >5 sigma dark',XW[XW.m2_dark.between(.45,.6)&(XW.n_sigma_dark>5)],XW[XW.source_id.isin(id5)],cols=('xray',))
run('R10 .45-.60, >2 sigma dark',XW[XW.m2_dark.between(.45,.6)&(XW.n_sigma_dark>2)],XW[XW.source_id.isin(id5)],cols=('xray',))
U['AX']=keepAX
sayr('--- R11 TESS'); Eb=AR[AR.source_id.isin(U['E'].source_id)]; Ec=AR[AR.source_id.isin(U['CE'].source_id)]; F6=U['F6']
run('R11 TESS off the plane |b|>30',Eb[Eb.m2_dark.between(.45,.6)&(Eb.abs_b>30)],Ec[Ec.abs_b>30],cols=('tess','tess_any'),feats=F6)
run('R11 TESS old stars >60 km/s',Eb[Eb.m2_dark.between(.45,.6)&(Eb.vt>60)],Ec[Ec.vt>60],cols=('tess','tess_any'),feats=F6)
rgc=np.random.default_rng(1)
for nm,x in (('bump',Eb[Eb.m2_dark.between(.45,.6)&Eb.spot&Eb.tess]),('bump strict Gaia',Eb[Eb.m2_dark.between(.45,.6)&Eb.clean&Eb.tess]),('controls strict',Ec[Ec.clean&Ec.tess]),('bump strict, P<10d',Eb[Eb.m2_dark.between(.45,.6)&Eb.clean&Eb.tess&(Eb.prot<10)])):
    a,b=x.prot.values,x.tess_period.values; hit=lambda u,v:(np.abs(u/v-1)<.2).mean(); sayr(f'R11 period agreement {nm}: n={len(x)} same {hit(a,b):.0%} (chance {np.mean([hit(a,rgc.permutation(b)) for _ in range(200)]):.0%}), same/half/double {(np.minimum.reduce([np.abs(a/b-1),np.abs(a/b/2-1),np.abs(a/b*2-1)])<.2).mean():.0%}')
rw=U['row']; 
for nm,x in (('bump',Eb[Eb.m2_dark.between(.45,.6)&Eb.tess_any]),('controls',Ec[Ec.tess_any])): sayr(f'R11 share of TESS detections with a suspect neighbour, {nm}:',round(float((rw.final_n_contams.reindex(x.source_id)>0).mean()),3))
rlog.append('DONE3')
'''
def go3():
    try: exec(part3_,globals())
    except Exception: rlog.append('ERR '+traceback.format_exc()[-1200:]); 
mark3=len(rlog); th=threading.Thread(target=go3); th.start()
print('ipd',Gaia.load_async_job(jobid=jobs6['ipd'],load_results=False).get_phase(update=True)); print('started')

#%%
#zz5
print('SHOW3'); print(th.is_alive()); print('\n'.join(rlog[mark3:])); print('ENDSH')

#%%
#zz5
print('REV6')
run0=run
def run(nm,g,c,**k):
    g=g.dropna(subset=k.get('feats',F))
    if len(g)<30: sayr(f'{nm}: only {len(g)} stars'); return None
    return run0(nm,g,c,**k)
i3=part3_.index("sayr('--- R12"); part4_=part3_[i3:].replace("rlog.append('DONE3')",r'''
sayr('--- R5b images (ipd)'); t=Gaia.load_async_job(jobid=jobs6['ipd']).get_results().to_pandas(); t.columns=[c.lower() for c in t.columns]; t=t.drop_duplicates('source_id'); t['source_id']=t.source_id.astype('int64'); t.to_csv(DATA_DIR+'review_ipd_v1.csv',index=False)
BI=B.merge(t,on='source_id',how='left'); CI=CC.merge(t,on='source_id',how='left'); gi=lambda x:(x.ipd_frac_multi_peak<=2)&(x.ipd_gof_harmonic_amplitude<=.1)
sayr('share with clean images: bump',round(gi(BI).mean(),3),'controls',round(gi(CI).mean(),3),'spotted bump',round(gi(BI[BI.spot]).mean(),3)); run('R5 clean images only',BI[gi(BI)],CI[gi(CI)]); run('R5 clean images, zero multi-peak',BI[gi(BI)&(BI.ipd_frac_multi_peak==0)],CI[gi(CI)&(CI.ipd_frac_multi_peak==0)])
sayr('sample purity: bump',len(B),'| >2 sigma dark',int((B.n_sigma_dark>2).sum()),'| >5 sigma',int((B.n_sigma_dark>5).sum()),'| below the pair limit',int((B.n_sigma_dark<0).sum()))
rlog.append('DONE3')''')
def go4():
    try: exec(part4_,globals())
    except Exception: rlog.append('ERR '+traceback.format_exc()[-1200:])
mark4=len(rlog); th=threading.Thread(target=go4); th.start(); th.join(timeout=38)
print(th.is_alive()); print('\n'.join(rlog[mark4:])); print('END6')

#%%
#zz5
print('SHOW4'); print(th.is_alive()); print('\n'.join(rlog[mark4:])); print('ENDSH')

#%%
#zz5
print('REV7')
mark7=len(rlog)
try:
    sayr('--- sample purity: bump',len(B),'| >2 sigma dark',int((B.n_sigma_dark>2).sum()),'| >5 sigma',int((B.n_sigma_dark>5).sum()),'| below the pair limit',int((B.n_sigma_dark<0).sum()))
    X12=AR[AR.m1.between(.25,.55)&~AR.eclipsing&(AR.n_sigma_dark>2)]; z=X12[X12.m2_dark.between(.38,.45)]
    print('light dark companions',len(z)); print(z.groupby('spot')[['m1','m2_dark','period','eccentricity','vt','n_sigma_dark','dist_pc','ms_offset','prot','significance','scan','abs_b']].median().round(2).T.to_string()); print('P hist',np.histogram(z.period,[0,100,200,400,800,1500,2000])[0], 'prot spotted q',z[z.spot].prot.quantile([.1,.25,.5,.75,.9]).round(2).tolist())
    C12=AR[AR.m1.between(.25,.55)&(AR['sample']=='control pool')&(AR.amrf<.25)&~AR.eclipsing]
    sayr('--- R12b all small stars 0.25-0.55, >5 sigma dark')
    for lo,hi in ((.30,.40),(.40,.45),(.45,.50),(.50,.55),(.55,.60),(.60,.70),(.70,1.0)): run(f'R12b {lo}-{hi}',AR[AR.m1.between(.25,.55)&~AR.eclipsing&(AR.n_sigma_dark>5)&AR.m2_dark.between(lo,hi)],C12)
    run('R12b .38-.45, old >50 km/s',z[z.vt>50],C12[C12.vt>50]); run('R12b .38-.45, e<.15',z[z.eccentricity<.15],C12); run('R12b .38-.45, e>.15',z[z.eccentricity>.15],C12)
except Exception: print(traceback.format_exc()[-800:])
for k in range(3):
    try:
        t=Gaia.load_async_job(jobid=jobs6['ipd']).get_results().to_pandas(); t.columns=[c.lower() for c in t.columns]; t=t.drop_duplicates('source_id'); t['source_id']=t.source_id.astype('int64'); t.to_csv(DATA_DIR+'review_ipd_v1.csv',index=False)
        BI=B.merge(t,on='source_id',how='left'); CI=CC.merge(t,on='source_id',how='left'); gi=lambda x:(x.ipd_frac_multi_peak<=2)&(x.ipd_gof_harmonic_amplitude<=.1)
        sayr('R5b share with clean images: bump',round(gi(BI).mean(),3),'controls',round(gi(CI).mean(),3),'spotted bump',round(gi(BI[BI.spot]).mean(),3)); run('R5b clean images only',BI[gi(BI)],CI[gi(CI)]); run('R5b zero multi-peak',BI[gi(BI)&(BI.ipd_frac_multi_peak==0)],CI[gi(CI)&(CI.ipd_frac_multi_peak==0)]); break
    except Exception as e: print('ipd try',k,type(e).__name__,str(e)[:100]); time.sleep(5)
print('END7')

#%%
#zz5
print('REV8')
try:
    j=Gaia.launch_job_async(f"SELECT g.source_id, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON g.source_id = o.source_id {WQ} AND g.bp_rp > 1.2", output_format='csv', background=True); jobs6['ipd2']=j.jobid; print('ipd2',j.jobid)
except Exception as e: print('ipd2 ERR',str(e)[:200])
try:
    q_=lambda s:s.dropna().quantile([.1,.25,.5,.75,.9]).round(2).tolist()
    sayr('--- R13 how fast do they spin?')
    for nm,g in (('small stars, light dark comp .38-.45',X12[X12.m2_dark.between(.38,.45)]),('small stars, dark comp .45-.60',X12[X12.m2_dark.between(.45,.60)]),('small controls',C12)): sayr(nm,'Gaia P',q_(g[g.spot].prot),'n',int(g.spot.sum()),'| strict',q_(g[g.clean].prot),'n',int(g.clean.sum()),'| TESS P',q_(g[g.tess].tess_period),'n',int(g.tess.sum()))
    def byP(nm,g,c,flag,per,nmax=6000):
        d=U['match'](g.sample(min(nmax,len(g)),random_state=42),c,F,.35); w=1/d[~d.target].groupby('set').source_id.transform('size'); o=[]
        for lo,hi in ((0,.5),(.5,1),(1,2),(2,5),(5,10),(10,20),(20,999)):
            a=(d[d.target][flag].astype(bool)&d[d.target][per].between(lo,hi)).mean(); cc=d[~d.target]; b=np.average((cc[flag].astype(bool)&cc[per].between(lo,hi)),weights=w); o.append(f'{lo}-{hi}d {100*a:.2f} vs {100*b:.2f}')
        sayr(nm,f'n={int(d.target.sum())}',' | '.join(o))
    byP('bump, Gaia any',B,CC,'spot','prot'); byP('bump, Gaia strict',B,CC,'clean','prot'); byP('bump >5 sigma, Gaia any',B[B.n_sigma_dark>5],CC,'spot','prot'); byP('bump, TESS',Eb[Eb.m2_dark.between(.45,.6)],Ec,'tess','tess_period'); byP('bump >2 sigma, TESS',Eb[Eb.m2_dark.between(.45,.6)&(Eb.n_sigma_dark>2)],Ec,'tess','tess_period')
    sayr('--- R13b starspots with P > 2 d only (close pairs spin faster than this)')
    AR['slow']=AR.spot&(AR.prot>2); AR['slowc']=AR.clean&(AR.prot>2); AR['tslow']=AR.tess&(AR.tess_period>2); U['AX']=AR.set_index('source_id')
    run('R13b bump',B,CC,cols=('slow','slowc')); run('R13b bump >5 sigma',B[B.n_sigma_dark>5],CC,cols=('slow','slowc')); run('R13b TESS bump',Eb[Eb.m2_dark.between(.45,.6)],Ec,cols=('tslow',)); run('R13b TESS >5 sigma',Eb[Eb.m2_dark.between(.45,.6)&(Eb.n_sigma_dark>5)],Ec,cols=('tslow',))
except Exception: print(traceback.format_exc()[-900:])
time.sleep(5); print('ipd2',Gaia.load_async_job(jobid=jobs6['ipd2'],load_results=False).get_phase(update=True)); print('END8')

#%%
#zz5
print('REV9')
for k in range(4):
    try:
        ph=Gaia.load_async_job(jobid=jobs6['ipd2'],load_results=False).get_phase(update=True); print(ph)
        if ph!='COMPLETED': time.sleep(8); continue
        t=Gaia.load_async_job(jobid=jobs6['ipd2']).get_results().to_pandas(); t.columns=[c.lower() for c in t.columns]; t=t.drop_duplicates('source_id'); t['source_id']=t.source_id.astype('int64'); t.to_csv(DATA_DIR+'review_ipd_v1.csv',index=False)
        BI=B.merge(t,on='source_id',how='inner'); CI=CC.merge(t,on='source_id',how='inner'); gi=lambda x:(x.ipd_frac_multi_peak<=2)&(x.ipd_gof_harmonic_amplitude<=.1)
        sayr('R5b',len(BI),len(CI),'share with clean images: bump',round(gi(BI).mean(),3),'controls',round(gi(CI).mean(),3),'spotted bump',round(gi(BI[BI.spot]).mean(),3)); run('R5b clean images only',BI[gi(BI)],CI[gi(CI)]); run('R5b zero multi-peak',BI[gi(BI)&(BI.ipd_frac_multi_peak==0)],CI[gi(CI)&(CI.ipd_frac_multi_peak==0)]); break
    except Exception as e: print('try',k,type(e).__name__,str(e)[:100]); time.sleep(5)
with open(PROJECT_DIR+'review_results_v1.txt','w') as f: f.write(PLANR+'\n'+'\n'.join(rlog)+'\n')
with open(PROJECT_DIR+'review_code_v1.py','w') as f: f.write('# Peer-review checks, as run on 7 Dec 2026 in the notebook 4 session (a record, not a tidy script)\n\n'+'\n\n#%%\n'.join(c for c in In if c.startswith('#zz5') and any(k in c for k in ("print('REV","print('COMP"))))
print(os.path.getsize(PROJECT_DIR+'review_results_v1.txt'),os.path.getsize(PROJECT_DIR+'review_code_v1.py')); print('END9')

#%%
#zz5
print('REVA')
for nm,x in (('bump',BI),('bump spotted',BI[BI.spot]),('ctl',CI),('ctl spotted',CI[CI.spot])): print(nm,'multi',x.ipd_frac_multi_peak.quantile([.05,.25,.5,.75,.95]).round(3).tolist(),'harm',x.ipd_gof_harmonic_amplitude.quantile([.05,.25,.5,.75,.95]).round(4).tolist())
h75,h50=CI.ipd_gof_harmonic_amplitude.quantile([.75,.5]); m75=CI.ipd_frac_multi_peak.quantile(.75); m50=CI.ipd_frac_multi_peak.quantile(.5)
for nm,hh,mm in (('best 3/4',h75,m75),('best 1/2',h50,m50)):
    f=lambda x:(x.ipd_gof_harmonic_amplitude<=hh)&(x.ipd_frac_multi_peak<=mm); sayr('R5b',nm,'cuts',round(hh,4),mm,'share bump',round(f(BI).mean(),3),'ctl',round(f(CI).mean(),3)); run('R5b cleanest images '+nm,BI[f(BI)],CI[f(CI)]); 
fe=E_=None
Eb2=Eb.merge(t,on='source_id'); Ec2=Ec.merge(t,on='source_id'); f=lambda x:(x.ipd_gof_harmonic_amplitude<=h50)&(x.ipd_frac_multi_peak<=m50); run('R5b TESS cleanest 1/2',Eb2[Eb2.m2_dark.between(.45,.6)&f(Eb2)],Ec2[f(Ec2)],cols=('tess',))
with open(PROJECT_DIR+'review_results_v1.txt','w') as fo: fo.write(PLANR+'\n'+'\n'.join(rlog)+'\n')
print('ENDA')

#%%
#zz5
print('LOOSE')
markL=len(rlog)
try:
    U['AX']=AR.set_index('source_id')
    sayr('--- L1 how certain is near-certain? (the pair limit moves with the visible star mass, which the sigma ignored)')
    o_=AR.dropna(subset=['lim_tr']).sort_values('m1'); gm=np.linspace(.2,1.25,400); ii=np.searchsorted(o_.m1.values,gm).clip(0,len(o_)-1); GM,GL=o_.m1.values[ii],o_.lim_tr.values[ii]
    for fm in (1.0,1.1,1.2): AR[f'ns{int(fm*100)}']=(AR.amrf*fm**(-1/3)-np.interp(AR.m1*fm,GM,GL))/AR.amrf_err
    B=AR[AR.m1.between(.45,.8)&AR.m2_dark.between(.45,.60)]; CC=AR[AR.source_id.isin(id5)]; Eb=AR[AR.source_id.isin(U['E'].source_id)]; Ec=AR[AR.source_id.isin(U['CE'].source_id)]
    n5=B[B.n_sigma_dark>5]; sayr('of the',len(n5),'called >5 sigma: still >3 if star 10% heavier',int((n5.ns110>3).sum()),'| still >0 if 10% heavier',int((n5.ns110>0).sum()),'| still >0 if 20% heavier',int((n5.ns120>0).sum()))
    g=B[B.ns120>2]; sayr('toughest group (dark by >2 sigma even if the star is 20% heavier):',len(g),'median m1',round(g.m1.median(),2),'m2',round(g.m2_dark.median(),2))
    run('L1 toughest, Gaia',g,CC); run('L1 toughest, TESS',Eb[Eb.m2_dark.between(.45,.6)&(Eb.ns120>2)],Ec,cols=('tess',),feats=U['F6']); run('L1 10% heavier >3 sigma, Gaia',B[B.ns110>3],CC); run('L1 10% heavier >3 sigma, TESS',Eb[Eb.m2_dark.between(.45,.6)&(Eb.ns110>3)],Ec,cols=('tess',),feats=U['F6'])
    kAX=U['AX']; U['AX']=U['AX'].join(XW.set_index('source_id').xray); wx=XW.source_id; run('L1 toughest, X-ray',B[(B.ns120>2)&B.source_id.isin(wx)],CC[CC.source_id.isin(wx)],cols=('xray',)); run('L1 10% heavier >3 sigma, X-ray',B[(B.ns110>3)&B.source_id.isin(wx)],CC[CC.source_id.isin(wx)],cols=('xray',)); U['AX']=kAX
    sayr('--- L2 X-ray matches by luck (positions moved 3 arcmin)')
    for nm,sel in (('bump',XW.m2_dark.between(.45,.6)),('controls',XW.source_id.isin(id5))):
        y=XW[sel]; r=[]
        for a in (0,90,180,270):
            uu=U['unit'](y.ra+3/60*np.sin(np.radians(a))/np.cos(np.radians(y.dec)),(y.dec+3/60*np.cos(np.radians(a))).clip(-89.9,89.9)); ds,ix=tr.query(uu,distance_upper_bound=np.radians(12/3600)); k=np.isfinite(ds); h=np.zeros(len(y),bool); h[k]=np.degrees(ds[k])*3600<=3*PX.POS_ERR.values[ix[k]]; r.append(h.mean())
        sayr('L2',nm,len(y),f'by luck {100*np.mean(r):.2f}%',f'real {100*y.xray.mean():.2f}%')
    sayr('--- L3 TESS on the fresh small stars (my R9 line labelled TESS was really Gaia)')
    f9=AR[AR.m1.between(.25,.45)&~AR.eclipsing&(AR.dist_pc<490)&(AR.tmag<15.9)].dropna(subset=['ra','dec','pmra','pmdec']); tt=U['tars'].dropna(subset=['ra','dec']).reset_index(drop=True); ds,ix=cKDTree(U['unit'](tt.ra,tt.dec)).query(U['unit'](f9.ra-f9.pmra/3.6e6*1.5/np.cos(np.radians(f9.dec)),f9.dec-f9.pmdec/3.6e6*1.5),distance_upper_bound=np.radians(1/3600)); k=np.isfinite(ds); rr=tt.iloc[ix[k]].reset_index(drop=True); oo=f9[k].reset_index(drop=True); ok=((rr.phot_g_mean_mag-oo.phot_g_mean_mag).abs()<.5); anyid=set(oo.source_id[ok]); okid=set(oo.source_id[ok&~U['truthy'](rr.flag_multiple_periods)&(rr.final_n_contams==0)])
    AR['tess9']=AR.source_id.isin(okid); AR['tess9any']=AR.source_id.isin(anyid); U['AX']=AR.set_index('source_id'); f9=AR[AR.source_id.isin(f9.source_id)]; run('L3 TESS fresh small stars .45-.60',f9[f9.m2_dark.between(.45,.6)],f9[(f9['sample']=='control pool')&(f9.amrf<.25)],cols=('tess9','tess9any'))
    sayr('--- L4 do controls with a bright hidden twin matter?'); run('L4 controls AMRF .15-.25 only',B,CC[CC.amrf>.15]); run('L4 controls AMRF <.10 only',B,CC[CC.amrf<.10]); run('L4 only stars not above the main sequence',B[B.ms_offset>-.2],CC[CC.ms_offset>-.2])
    fr=AR[AR.m1.between(.25,.45)&AR.m2_dark.between(.45,.6)].source_id; sayr('L5 fresh small stars already in the notebook 4 starspot count:',int(fr.isin(s.source_id).sum()),'of',len(fr))
except Exception: print(traceback.format_exc()[-1200:])
with open(PROJECT_DIR+'review_results_v1.txt','w') as fo: fo.write(PLANR+'\n'+'\n'.join(rlog)+'\n')
print('ENDLOOSE')

#%%
#zz5
print('PACK')
txt=['nb2_summary_v1.txt','nb3_plan_v1.txt','nb3_results_v1.txt','nb4_plan_v1.txt','nb4_results_v1.txt','nb5_plan_v1.txt','nb5_results_v1.txt','nb6_plan_v1.txt','nb6_results_v1.txt','nb5_notebook_results_v1.txt','nb6_tess_plan_v1.txt','nb6_tess_results_v1.txt','review_plan_v1.txt','review_results_v1.txt']
out_=['# Raw evidence: every saved plan and result, word for word, then the notebook code','Plans carry the date and time they were saved (notebook clocks run in UTC). Read the summary file first.','']
for f in txt:
    p_=PROJECT_DIR+f
    out_+=['',f'## {f}','','~~~text',open(p_).read().strip() if os.path.exists(p_) else '(missing)','~~~']
for f in ('02_gaia_dr4_companions_v2.ipynb','03_gaia_dr4_xrays.ipynb','04_gaia_dr4_impostors.ipynb','05_gaia_dr4_starspots.ipynb','06_gaia_dr4_tess.ipynb'):
    nb=json.load(open(CN+f)); out_+=['',f'## Code: {f}','']+['~~~python\n'+''.join(c['source'])+'\n~~~\n' if c['cell_type']=='code' else ''.join(c['source'])+'\n' for c in nb['cells']]
out_+=['','## Code: review checks (a record of what was run, not a tidy script)','','~~~python','\n\n#%%\n'.join(c for c in In if c.startswith('#zz5') and any(k in c for k in ("print('REV","print('COMP","print('LOOSE"))),'~~~']
pk='\n'.join(out_).replace('YOUR_USERNAME','YOUR_USERNAME')
with open(PROJECT_DIR+'fresh_eyes_evidence.md','w') as f: f.write(pk)
print('pack KB',len(pk)//1024,'password words:',[w for w in ('password=',) if w in pk], pk.count('getpass'))
for f in ('nb2_summary_v1.txt','nb3_plan_v1.txt','nb3_results_v1.txt','nb4_results_v1.txt'):
    z=open(PROJECT_DIR+f).read(); print('=====',f,len(z)); print(z[:7500])
print('ENDPACK')

#%%
#zz5
print('FIXCHK')
p_=PROJECT_DIR+'fresh_eyes_evidence.md'; z=open(p_).read(); import re as _re
print(len(z), 'L1' in z, 'LOOSE' in z, _re.findall(r'[\w.]+@[\w.]+',z)[:5], 'YOUR_USERNAME' in z, 'authuser' in z)
g=B[B.n_sigma_dark>5]; print('>5',len(g),'>3@110',int((B.ns110>3).sum()),'>2@120',int((B.ns120>2).sum()))
print('n any',[int(x) for x in (len(nsT['D_all'][.45]),)])
print(open(PROJECT_DIR+'nb6_plan_v1.txt').read()[:60]); print(open(PROJECT_DIR+'review_plan_v1.txt').read()[:40]); print(open(PROJECT_DIR+'nb4_plan_v1.txt').read()[:60])
print('EB period q',X6['eb'].frequency.rdiv(1).median(), 1/X6['eb'].set_index('source_id').frequency.reindex(AR[AR.eclipsing&AR.m1.between(.45,.8)].source_id).median())
print('ENDFIX')

#%%
#zz5
print('KPLAN')
PLANK="""PLAN for the infrared test of the outside reviewer's explanation (written before infrared data for the bump and its controls were downloaded; notebook 4 saw infrared for 5,973 WD-like targets)
Claim tested : the bump is caused by companions that are tight pairs of red dwarfs, which are active and fast-spinning. Red dwarfs shine in the infrared (2MASS K); a white dwarf does not.
K excess     : how much brighter in K a star is than ordinary control binaries of the same absolute G and BP-RP (median of its 50 nearest unspotted controls). Positive = extra infrared.
Predicted    : for each bump star, the K excess if the companion were two equal red dwarfs with total mass m2_dark (a low estimate, since a shining pair must be heavier to give the same wobble).
               The excess is computed at fixed combined G and colour using the Pecaut-Mamajek table of notebook 4.
Test K1      : share of pairs needed vs allowed. Needed = the fraction of spotted bump stars that are extra = 1 - control rate / bump rate. Allowed = (K excess of spotted bump stars minus K excess of their
               spotted controls) / predicted K excess. Spotted controls are the yardstick because starspots themselves redden a star. Pairs EXPLAIN it if allowed >= needed. Pairs RULED OUT as the main cause
               if the upper 95% limit of allowed is below half of needed. In between = part of it.
Test K2      : keep only stars, targets and controls alike, whose K excess is under half the typical prediction (0.5 x median predicted). Is the starspot excess still there? Gaia any, Gaia strict, TESS, X-rays (p < 0.025 each).
               Repeat for (i) all bump, (ii) > 5 sigma dark, (iii) still dark if the star is 20% heavier, (iv) 0.45-0.50 alone, (v) visible star 0.75-0.80, where pairs could hide most easily.
Verdict      : K1 ruled out and K2 (i)-(iii) all keep the Gaia strict excess -> red-dwarf pairs are not the main cause. K1 explains, or K2 (iii) loses it -> the reviewer is right. Otherwise mixed.
"""
pk_=PROJECT_DIR+'nb7_infrared_plan_v1.txt'
if not os.path.exists(pk_):
    with open(pk_,'w') as f: f.write(time.strftime('%Y-%m-%d %H:%M UTC\n',time.gmtime())+PLANK)
kf=DATA_DIR+'nb7_2mass_v1.csv'; klog=[]
need=AR[AR.source_id.isin(set(B.source_id)|set(CC.source_id))][['source_id','ra','dec','pmra','pmdec']].dropna().reset_index(drop=True); print('need',len(need))
def getk():
    try:
        from astroquery.xmatch import XMatch
        import astropy.units as u_
        XMatch.TIMEOUT=900; parts=[]; dt=2000.0-2017.5
        for i in range(0,len(need),40000):
            x=need.iloc[i:i+40000]; t=Table({'source_id':x.source_id.values,'ra_q':((x.ra+x.pmra*dt/3.6e6/np.cos(np.radians(x.dec)))%360).values,'dec_q':(x.dec+x.pmdec*dt/3.6e6).values})
            for a in range(3):
                try:
                    r=XMatch.query(cat1=t,cat2='vizier:II/246/out',max_distance=2.0*u_.arcsec,colRA1='ra_q',colDec1='dec_q').to_pandas(); break
                except Exception as e:
                    klog.append(f'{i} {type(e).__name__} {str(e)[:120]}'); time.sleep(10)
                    if a==2: raise
            r=r.sort_values('angDist').drop_duplicates('source_id'); parts.append(r); klog.append(f'{i} got {len(r)} cols {list(r.columns)[:12]}')
        R=pd.concat(parts); R.to_csv(kf,index=False); klog.append(f'DONE {len(R)}')
    except Exception: klog.append('FAIL '+traceback.format_exc()[-400:])
tk=threading.Thread(target=getk); tk.start(); tk.join(timeout=35); print(tk.is_alive(),klog); print('ENDK')

#%%
#zz5
print('FIX8')
markF=len(rlog)
partF=r'''
rw=U['row']; AR['tess2']=AR.tess&(AR.source_id.map(rw.n_secs).fillna(0)>=2); AR['tessnb']=AR.tess&~(U['truthy'](AR.source_id.map(rw.flag_possible_binary).fillna('true')))
a5=A5.set_index('source_id'); AR['gr']=AR.source_id.map(a5.gr); AR['rvsd']=AR.source_id.map(a5.rvsd); AR['rv40']=AR.rvsd>40; AR['rv25']=AR.rvsd>25
AR['ns92']=(AR.amrf*1.09**(1/3)-np.interp(AR.m1/1.09,GM,GL))/AR.amrf_err; AR['nsg']=(AR.amrf-np.interp(AR.m1/1.09,GM,GL))/AR.amrf_err
U['AX']=AR.set_index('source_id'); B=AR[AR.m1.between(.45,.8)&AR.m2_dark.between(.45,.60)&~AR.eclipsing]; CC=AR[AR.source_id.isin(id5)&~AR.eclipsing]; Eb=AR[AR.source_id.isin(U['E'].source_id)]; Ec=AR[AR.source_id.isin(U['CE'].source_id)]; bE=Eb[Eb.m2_dark.between(.45,.6)]
sayr('--- outside review: fixes')
run('X1 also matching m1',B,CC,feats=F+['m1'],cal=.4)
run('X2 TESS, one match, no control reuse',bE,Ec,cols=('tess','tess_any'),feats=F6,nmax=99999,nc=3)
run('X2 TESS, not flagged by Gaia, no reuse',bE[~bE.spot],Ec[~Ec.spot],cols=('tess','tess_any'),feats=F6,nmax=99999,nc=3)
run('X3 TESS, at least 2 sectors',bE,Ec,cols=('tess2','tessnb'),feats=F6,nmax=99999,nc=3)
sayr('--- X4 original rule restored: >2 sigma dark'); run('X4 Gaia',B[B.n_sigma_dark>2],CC,nmax=99999,nc=3); run('X4 TESS',bE[bE.n_sigma_dark>2],Ec,cols=('tess','tess2'),feats=F6,nmax=99999,nc=3)
sayr('X5 mass scale: median Gaia m1 / table mass at same absolute G', round(float((CC.m1/np.interp(CC.abs_g,U_MG,U_M)).median()),3) if 'U_MG' in globals() else '')
sayr('X5 if masses are 9% too high: >2 sigma dark',int((B.ns92>2).sum()),'>5',int((B.ns92>5).sum()),'| if only the limit is on the wrong scale: >2',int((B.nsg>2).sum()),'>5',int((B.nsg>5).sum()),'| as published: >2',int((B.n_sigma_dark>2).sum()),'>5',int((B.n_sigma_dark>5).sum()))
run('X5 Gaia, >5 sigma, masses 9% lower',B[B.ns92>5],CC)
g=B[B.rvsd.notna()&B.gr.notna()]; c=CC[CC.rvsd.notna()&CC.gr.notna()]; run('X6 speed scatter, matched on RVS brightness',g,c,cols=('rv25','rv40'),feats=F+['gr'],cal=.5); run('X6 same, spotted only',g[g.spot],c[c.spot],cols=('rv25','rv40'),feats=F+['gr'],cal=.5); run('X6 same, unspotted only',g[~g.spot],c[~c.spot],cols=('rv25','rv40'),feats=F+['gr'],cal=.6)
for lo,hi in ((.3,.5),(.5,1)): run(f'X7 TESS e {lo}-{hi}',bE[bE.eccentricity.between(lo,hi)],Ec[Ec.eccentricity.between(lo,hi)],cols=('tess',),feats=F6,cal=.5)
for lo,hi in ((0,.1),(.1,.2),(.2,.3),(.3,1)): run(f'X7 Gaia >2 sigma dark, e {lo}-{hi}',B[(B.n_sigma_dark>2)&B.eccentricity.between(lo,hi)],CC[CC.eccentricity.between(lo,hi)],cal=.5)
for lo,hi in ((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,1)): run(f'X7 Gaia BELOW pair limit, e {lo}-{hi}',B[(B.n_sigma_dark<-1)&B.eccentricity.between(lo,hi)],CC[CC.eccentricity.between(lo,hi)],cal=.5)
rlog.append('DONEF')
'''
def goF():
    try: exec(partF,globals())
    except Exception: rlog.append('ERR '+traceback.format_exc()[-1000:])
def mk_():
    t=[c for c in In if 'MS_TABLE' in c or 'K_TABLE' in c]
KT=None
for c in In:
    if 'K_TABLE = np.array' in c:
        exec(c[c.index('K_TABLE = np.array'):c.index('])',c.index('K_TABLE = np.array'))+2],globals())
K_MK_,U_MG,U_M=K_TABLE.T
tf=threading.Thread(target=goF); tf.start(); tf.join(timeout=36); print(tf.is_alive()); print('\n'.join(rlog[markF:])); print(tk.is_alive(),klog); print('ENDF8')

#%%
#zz5
print('SHOWF'); print(tf.is_alive()); print('\n'.join(rlog[markF:])); print(tk.is_alive(),klog); print('ENDSH')

#%%
#zz5
print('FIX9')
sF=[c for c in In if "print('FIX8')" in c and 'FIX9' not in c][-1]
cK=[c for c in In if not c.startswith('#zz5') and 'K_TABLE = np.array' in c][-1]; iK=cK.index('K_TABLE = np.array'); exec(cK[iK:cK.index('])',iK)+2]); K_MK_,U_MG,U_M=K_TABLE.T; print('table',K_TABLE.shape)
iP=sF.index("partF=r"); jP=sF.index("def mk_()"); markF=len(rlog)
try:
    exec(sF[iP:jP]); tf=threading.Thread(target=goF); tf.start(); tf.join(timeout=30); print(tf.is_alive()); print('\n'.join(rlog[markF:]))
except Exception: print(traceback.format_exc()[-800:])
print(tk.is_alive(),klog); print('ENDF9')

#%%
#zz5
print('IRS1')
for c in In:
    if 'irsa' in c.lower() and 'IRS1' not in c: print('-----'); i=c.lower().index('irsa'); print(c[max(0,i-900):i+1800]); break
print(klog,tk.is_alive()); print('ENDI')

#%%
#zz5
print('TM1')
try:
    j=Gaia.launch_job_async(f"SELECT o.source_id, t.j_m, t.ks_m, t.ks_msigcom, t.ph_qual, x.angular_distance FROM gaiadr4.nss_two_body_orbit AS o JOIN gaiadr4.gaia_source AS g ON g.source_id = o.source_id JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS x ON x.source_id = o.source_id JOIN gaiadr1.tmass_original_valid AS t ON t.designation = x.original_ext_source_id {WQ} AND g.bp_rp > 0.9", output_format='csv', background=True); jobs6['tm']=j.jobid; print(j.jobid)
except Exception as e: print('ERR',str(e)[:400])
for k in range(3):
    time.sleep(9)
    try: print(Gaia.load_async_job(jobid=jobs6['tm'],load_results=False).get_phase(update=True))
    except Exception as e: print(str(e)[:100])
print('ENDTM')

#%%
#zz5
print('IRS2')
import pyvo, concurrent.futures as cf
dK=U['match'](B,CC,F,.35,2); dE=U['match'](bE,Ec,F6,.35,2); ids=set(B.source_id)|set(dK.source_id)|set(dE.source_id)
old=pd.read_csv(DATA_DIR+'nb4_2mass_v1.csv',dtype={'source_id':'int64'}).dropna()
NQ=AR[AR.source_id.isin(ids)][['source_id','ra','dec','pmra','pmdec']].dropna().sample(frac=1,random_state=1).reset_index(drop=True); dt=2000-2017.5
NQ['ra_q']=(NQ.ra+NQ.pmra*dt/3.6e6/np.cos(np.radians(NQ.dec)))%360; NQ['dec_q']=NQ.dec+NQ.pmdec*dt/3.6e6; NQ['row_id']=np.arange(len(NQ)); print('stars',len(NQ))
SQLK=f"SELECT u.row_id, p.ra, p.dec, p.j_m, p.k_m, p.k_msigcom, p.ph_qual FROM fp_psc AS p, TAP_UPLOAD.mytab AS u WHERE CONTAINS(POINT('ICRS', p.ra, p.dec), CIRCLE('ICRS', u.ra_q, u.dec_q, {2/3600:.8f})) = 1"
kparts={}; kerr=[]
def one(i):
    if i in kparts: return
    svc=pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
    for a in range(4):
        try:
            kparts[i]=svc.run_sync(SQLK,uploads={'mytab':Table.from_pandas(NQ.loc[i:i+1499,['row_id','ra_q','dec_q']])},maxrec=100000).to_table().to_pandas(); return
        except Exception as e: kerr.append(f'{i} {type(e).__name__} {str(e)[:80]}'); time.sleep(8)
def allk():
    with cf.ThreadPoolExecutor(3) as ex: list(ex.map(one,range(0,len(NQ),1500)))
t0k=time.time(); tk2=threading.Thread(target=allk); tk2.start(); time.sleep(28); print(len(kparts),'of',len(range(0,len(NQ),1500)),'chunks in',round(time.time()-t0k),'s',kerr[-2:]); print('ENDI2')

#%%
#zz5
print('KRUN')
tk2.join(timeout=30); print(len(kparts),'chunks',kerr[-2:])
partK=r'''
R=pd.concat(kparts.values(),ignore_index=True); R['row_id']=R.row_id.astype(int); R=R.merge(NQ[['row_id','source_id','ra_q','dec_q']],on='row_id'); R['sep']=3600*np.hypot((R.ra-R.ra_q)*np.cos(np.radians(R.dec_q)),R.dec-R.dec_q); R=R.sort_values('sep').drop_duplicates('source_id')
R['q']=R.ph_qual.map(lambda v:v.decode() if isinstance(v,bytes) else str(v)).str.strip().str[-1]; R['kmag']=pd.to_numeric(R.k_m,errors='coerce').where(R.q.isin(list('ABC'))); R[['source_id','kmag','k_msigcom','q','sep']].to_csv(DATA_DIR+'nb7_2mass_v1.csv',index=False)
km=R.set_index('source_id').kmag; AR['kmag']=AR.source_id.map(km); ebr=((AR.phot_g_mean_mag-5*np.log10(AR.dist_pc/10)-AR.abs_g)/2.05).clip(lower=0); AR['abs_k']=AR.kmag-5*np.log10(AR.dist_pc/10)-.27*ebr
o2=old.set_index('source_id').kmag; cm=km.reindex(o2.index).dropna(); sayr('--- infrared test'); sayr('K known',int(AR.kmag.notna().sum()),'| agrees with notebook 4 list:',round(float(((cm-o2.reindex(cm.index)).abs()<.01).mean()),4))
KC=AR[AR.source_id.isin(id5)&AR.abs_k.notna()&~AR.eclipsing]; ref=KC[~KC.spot]; sg,sc_=ref.abs_g.std(),ref.colour.std(); tree=cKDTree(np.c_[ref.abs_g/sg,ref.colour/sc_]); HK=AR[AR.abs_k.notna()&AR.m1.between(.45,.8)].dropna(subset=['abs_g','colour'])
_,ii=tree.query(np.c_[HK.abs_g/sg,HK.colour/sc_],k=51); idr=ref.source_id.values[ii]; mk=ref.abs_k.values[ii].copy(); mk[idr==HK.source_id.values[:,None]]=np.nan; AR.loc[HK.index,'kx']=np.nanmedian(mk,axis=1)-HK.abs_k.values
x=ref.abs_g-7.5; y=ref.colour-1.6; D_=np.c_[np.ones(len(x)),x,y,x*x,x*y,y*y]; cf_=np.linalg.lstsq(D_,ref.abs_k.values,rcond=None)[0]; rf=lambda g,c:(np.c_[np.ones(len(g)),g-7.5,c-1.6,(g-7.5)**2,(g-7.5)*(c-1.6),(c-1.6)**2]@cf_)
H=AR[AR.kx.notna()].copy(); half=H.m2_dark/2; mgp=np.interp(half,U_M[::-1],U_MG[::-1]); mkp=np.interp(half,U_M[::-1],K_MK_[::-1]); cp=np.interp(half,[.102,.123,.162,.184,.23,.27,.37,.40,.5],[4.16,3.71,3.35,3.16,2.94,2.78,2.50,2.39,2.09])
gr_=lambda c:.25+.36*c; fl=lambda mag:10**(-.4*mag); toG,toR,toB=fl(H.abs_g),fl(H.abs_g-gr_(H.colour)),fl(H.abs_g-gr_(H.colour)+H.colour); pG,pR,pB=2*fl(mgp),2*fl(mgp-gr_(cp)),2*fl(mgp-gr_(cp)+cp); mg=lambda f:-2.5*np.log10(np.clip(f,1e-9,None)); g1=mg(toG-pG); c1=mg(toB-pB)-mg(toR-pR); ok=(toG-pG>0)&(toR-pR>0)&(toB-pB>0)
pred=rf(H.abs_g.values,H.colour.values)-mg(fl(rf(g1,c1))+2*fl(mkp)); AR.loc[H.index,'kpred']=np.where(ok,pred,np.nan); AR['xray']=AR.source_id.map(XW.set_index('source_id').xray); U['AX']=AR.set_index('source_id')
B=AR[AR.m1.between(.45,.8)&AR.m2_dark.between(.45,.60)&~AR.eclipsing&AR.kx.notna()]; C7=AR[AR.source_id.isin(id5)&~AR.eclipsing&AR.kx.notna()]
sayr('scatter of K excess, unspotted controls',round(float((C7[~C7.spot].kx.quantile(.84)-C7[~C7.spot].kx.quantile(.16))/2),3)); 
tm=lambda v:float(np.mean(np.clip(v,-.5,.8)))
def K1(nm,g,c,flag):
    d=U['match'](g.sample(min(9000,len(g)),random_state=42),c,F,.35,2); t=d[d.target&d[flag].astype(bool)]; k=d[~d.target&d[flag].astype(bool)]; rt=d[d.target][flag].mean(); w=1/d[~d.target].groupby('set').source_id.transform('size'); rc=np.average(d[~d.target][flag],weights=w); t0=d[d.target&~d[flag].astype(bool)]; k0=d[~d.target&~d[flag].astype(bool)]
    pr=float(t.kpred.clip(upper=1).mean()); need=1-rc/rt; r=np.random.default_rng(1); a=(tm(t.kx)-tm(k.kx))/pr; bs=[(tm(r.choice(t.kx.values,len(t)))-tm(r.choice(k.kx.values,len(k))))/pr for _ in range(2000)]; lo,hi=np.quantile(bs,[.025,.975])
    sayr(f'K1 {nm} [{flag}]: n={int(d.target.sum())} spotted {len(t)} | K excess: spotted bump {tm(t.kx):+.3f}, spotted controls {tm(k.kx):+.3f}, unspotted bump {tm(t0.kx):+.3f}, unspotted controls {tm(k0.kx):+.3f} | predicted if pairs {pr:+.3f} | pairs needed {need:.0%}, allowed {a:.0%} ({lo:.0%} to {hi:.0%}) -> '+('RULED OUT' if hi<need/2 else 'EXPLAINS' if a>=need else 'PART'))
grp=[('all bump',B),('>5 sigma',B[B.n_sigma_dark>5]),('toughest',B[B.ns120>2]),('companion .45-.50',B[B.m2_dark<.5]),('star .75-.80',B[B.m1>.75]),('below pair limit',B[B.n_sigma_dark<-1])]
for nm,g in grp:
    for fl_ in ('spot','clean'): K1(nm,g,C7,fl_)
for nm,g in grp:
    th_=.5*float(g.kpred.median()); kg,kc=g[g.kx<th_],C7[C7.kx<th_]; sayr(f'K2 {nm}: cut {th_:.3f} mag keeps {len(kg)/len(g):.0%} of targets'); run(f'   {nm} Gaia',kg,kc,nmax=9000); e1=set(U['E'].source_id); run(f'   {nm} TESS',kg[kg.source_id.isin(e1)],kc[kc.source_id.isin(e1)],cols=('tess',),feats=F6,nmax=9000); run(f'   {nm} X-ray',kg[kg.xray.notna()].assign(),kc[kc.xray.notna()],cols=('xray',),nmax=9000)
rlog.append('DONEK')
'''
def goK():
    try: exec(partK,globals())
    except Exception: rlog.append('ERR '+traceback.format_exc()[-1200:])
markK=len(rlog)
if len(kparts)==len(range(0,len(NQ),1500)): tK=threading.Thread(target=goK); tK.start(); print('started')
print('ENDKRUN')

#%%
#zz5
print('SHOWK'); print(tK.is_alive()); print('\n'.join(rlog[markK:])); print('ENDSH')

#%%
#zz5
print('KRUN2')
tk2.join(timeout=20); print(len(kparts),kerr[-2:])
if len(kparts)==len(range(0,len(NQ),1500)):
    tK=threading.Thread(target=goK); tK.start(); tK.join(timeout=20); print(tK.is_alive()); print('\n'.join(rlog[markK:]))
print('ENDKR2')

#%%
#zz5
print('SHOWK'); print(tK.is_alive()); print('\n'.join(rlog[markK:])); print('ENDSH')

#%%
#zz5
print('KGET3')
import requests
class TS(requests.Session):
    def request(self,*a,**k): k['timeout']=45; return super().request(*a,**k)
miss=[i for i in range(0,len(NQ),1500) if i not in kparts]; sub={}
def piece(a):
    i,n=a
    for t_ in range(5):
        if (i,n) in sub: return
        try: sub[(i,n)]=pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP',session=TS()).run_sync(SQLK,uploads={'mytab':Table.from_pandas(NQ.loc[i:i+n-1,['row_id','ra_q','dec_q']])},maxrec=100000).to_table().to_pandas(); return
        except Exception as e: kerr.append(f'{i} {type(e).__name__} {str(e)[:70]}'); time.sleep(3)
todo=[(i+j,500) for i in miss for j in (0,500,1000) if i+j<len(NQ)]
def all3():
    with cf.ThreadPoolExecutor(3) as ex: list(ex.map(piece,todo))
t3=threading.Thread(target=all3); t3.start(); t3.join(timeout=32); print(len(sub),'of',len(todo),kerr[-3:]); print('ENDG3')

#%%
#zz5
print('KRUN3')
tK=threading.Thread(target=goK); tK.start(); tK.join(timeout=34); print(tK.is_alive(),len(sub)); print('\n'.join(rlog[markK:]))
print('ENDKR3')

#%%
#zz5
print('SHOWK'); print(tK.is_alive(),len(sub),kerr[-2:]); print('\n'.join(rlog[markK:])); print('ENDSH')

#%%
#zz5
print('KFULL')
t3.join(timeout=25); print('pieces',len(sub),'of',len(todo),kerr[-2:])
for (i,n),v in sub.items(): kparts[f's{i}']=v
partF2=r'''
h=AR.source_id.isin(old.source_id)&AR.kmag.isna(); AR.loc[h,'kmag']=AR.loc[h,'source_id'].map(old.set_index('source_id').kmag)
ebr=((AR.phot_g_mean_mag-5*np.log10(AR.dist_pc/10)-AR.abs_g)/2.05).clip(lower=0); AR['abs_k']=AR.kmag-5*np.log10(AR.dist_pc/10)-.27*ebr
KC=AR[AR.source_id.isin(id5)&AR.abs_k.notna()&~AR.eclipsing]; ref=KC[~KC.spot]; sg,sc_=ref.abs_g.std(),ref.colour.std(); tree=cKDTree(np.c_[ref.abs_g/sg,ref.colour/sc_]); HK=AR[AR.abs_k.notna()&AR.m1.between(.45,.8)].dropna(subset=['abs_g','colour']); _,ii=tree.query(np.c_[HK.abs_g/sg,HK.colour/sc_],k=51); idr=ref.source_id.values[ii]; mk=ref.abs_k.values[ii].copy(); mk[idr==HK.source_id.values[:,None]]=np.nan; AR.loc[HK.index,'kx']=np.nanmedian(mk,axis=1)-HK.abs_k.values
Z=AR[AR.kx.notna()&~AR.eclipsing]; B=Z[Z.m1.between(.45,.8)&Z.m2_dark.between(.45,.60)]; C7=Z[Z.source_id.isin(id5)]; HV=Z[(Z.m2_dark.between(.65,1.0))&(Z.n_sigma_dark>3)]
se=lambda v:float(np.std(np.clip(v,-.5,.8))/np.sqrt(max(len(v),1)))
sayr('--- infrared follow-up (post hoc): is the yardstick fair?  K excess, mean +- error')
mb=((.45,.55),(.55,.65),(.65,.70),(.70,.75),(.75,.80))
for lo,hi in mb:
    b_=lambda x:x[x.m1.between(lo,hi)]; o=[f'm1 {lo}-{hi}']
    for nm,x in (('heavy dark (template) unspotted',b_(HV[~HV.spot])),('controls unspotted',b_(C7[~C7.spot])),('controls spotted',b_(C7[C7.spot])),('ctl TESS',b_(C7[C7.tess])),('ctl X-ray',b_(C7[C7.xray.fillna(False).astype(bool)])),('ctl P<1.5d',b_(C7[C7.spot&(C7.prot<1.5)])),('bump unspotted',b_(B[~B.spot])),('bump spotted',b_(B[B.spot])),('bump TESS',b_(B[B.tess])),('bump X-ray',b_(B[B.xray.fillna(False).astype(bool)]))): o.append(f'{nm} {tm(x.kx):+.3f}+-{se(x.kx):.3f} (n{len(x)})' if len(x)>4 else f'{nm} -')
    o.append(f'pred {b_(B).kpred.mean():+.3f}'); sayr(' | '.join(o))
sayr('--- pairs allowed, measured from the dark template instead of controls')
for lo,hi in mb:
    b_=lambda x:x[x.m1.between(lo,hi)]; dk=b_(HV[~HV.spot]); act=tm(b_(C7[C7.spot]).kx)-tm(b_(C7[~C7.spot]).kx); t=b_(B[B.spot]); u=b_(B[~B.spot]); pr=float(b_(B).kpred.mean())
    if len(dk)>20:
        f1=(tm(t.kx)-tm(dk.kx)-act)/pr; f0=(tm(u.kx)-tm(dk.kx))/pr; e1=np.hypot(se(t.kx),se(dk.kx))/pr; rt=b_(B).spot.mean(); d=U['match'](b_(B).sample(min(4000,len(b_(B))),random_state=1),C7,F,.35,2); rr=U['compare'](d,'spot'); sayr(f'm1 {lo}-{hi}: pairs allowed among spotted {f1:.0%} +- {e1:.0%}, among unspotted {f0:.0%} | needed {1-rr["control"]/rr["rate"]:.0%} (spots {rr["rate"]:.1%} vs {rr["control"]:.1%}) template n={len(dk)}')
sayr('--- K2 by star mass: infrared-normal stars only (K excess < 0.05 both sides)')
e1=set(U['E'].source_id)
for lo,hi in mb+((.45,.60),(.60,.80)):
    g=B[B.m1.between(lo,hi)&(B.kx<.05)]; c=C7[C7.kx<.05]; run(f'K2m m1 {lo}-{hi}',g,c,nmax=9000); run(f'    TESS',g[g.source_id.isin(e1)],c[c.source_id.isin(e1)],cols=('tess','tess2'),feats=F6,nmax=9000); run(f'    X-ray',g[g.xray.notna()],c[c.xray.notna()],cols=('xray',),nmax=9000)
g=B[(B.kx<0)]; c=C7[C7.kx<0]; run('K2z even infrared-faint (K excess <0)',g,c,nmax=9000); run('    TESS',g[g.source_id.isin(e1)],c[c.source_id.isin(e1)],cols=('tess',),feats=F6,nmax=9000); run('    X-ray',g[g.xray.notna()],c[c.xray.notna()],cols=('xray',),nmax=9000)
for nm,s_ in (('>2 sigma',B.n_sigma_dark>2),('>5 sigma',B.n_sigma_dark>5)):
    for lab,k in (('infrared-normal',B.kx<.05),('infrared-bright',B.kx>.10)): g=B[s_&k]; sayr(f'{nm} {lab}: n={len(g)} spots {g.spot.mean():.1%} strict {g.clean.mean():.1%} fast(<1.5d) share of spotted {(g[g.spot].prot<1.5).mean():.0%} near-round {(g.eccentricity<.1).mean():.0%} m1 {g.m1.median():.2f}')
rlog.append('DONEF2')
'''
def goF2():
    try:
        exec(partK,globals()); exec(partF2,globals())
    except Exception: rlog.append('ERR '+traceback.format_exc()[-1200:])
markK=len(rlog); tK=threading.Thread(target=goF2); tK.start(); print('started')

#%%
#zz5
print('SHOWF2'); print(tK.is_alive(),len(sub),kerr[-2:]); print('\n'.join(rlog[markK:])); print('ENDSH')

#%%
#zz5
print('LAST')
markZ=len(rlog)
partZ=r'''
sayr('--- what survives: visible star 0.60-0.80, infrared-normal (K excess < 0.05 both sides)'); G=B[B.m1.between(.6,.8)&(B.kx<.05)]; CN=C7[C7.kx<.05]
for lo,hi in ((.45,.50),(.50,.55),(.55,.60)): g=G[G.m2_dark.between(lo,hi)]; run(f'Z companion {lo}-{hi}',g,CN,nmax=9000); run('    TESS',g[g.source_id.isin(e1)],CN[CN.source_id.isin(e1)],cols=('tess',),feats=F6,nmax=9000)
for lo,hi in ((0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,1)): run(f'Z e {lo}-{hi}',G[G.eccentricity.between(lo,hi)],CN[CN.eccentricity.between(lo,hi)],cal=.5)
for lo,hi in ((0,30),(30,60),(60,500)): run(f'Z speed {lo}-{hi}',G[G.vt.between(lo,hi)],CN[CN.vt.between(lo,hi)])
g=G[G.n_sigma_dark>2]; run('Z >2 sigma dark',g,CN,nmax=9000); run('    TESS',g[g.source_id.isin(e1)],CN[CN.source_id.isin(e1)],cols=('tess',),feats=F6,nmax=9000); run('    X-ray',g[g.xray.notna()],CN[CN.xray.notna()],cols=('xray',),nmax=9000)
g=G[~G.spot&G.source_id.isin(e1)]; c=CN[~CN.spot&CN.source_id.isin(e1)]; run('Z TESS on stars Gaia missed',g,c,cols=('tess',),feats=F6,nmax=9000)
AR['slow']=AR.spot&AR.prot.between(2,20); U['AX']=AR.set_index('source_id'); run('Z spin 2-20 d only',G,CN,cols=('slow',),nmax=9000)
g=B[B.m1.between(.6,.8)&(B.kx<0)]; c=C7[C7.kx<0]; run('Z even K excess <0',g,c,nmax=9000); run('    TESS',g[g.source_id.isin(e1)],c[c.source_id.isin(e1)],cols=('tess',),feats=F6,nmax=9000); run('    X-ray',g[g.xray.notna()],c[c.xray.notna()],cols=('xray',),nmax=9000)
g=B[B.rvsd.notna()&B.gr.notna()]; c=C7[C7.rvsd.notna()&C7.gr.notna()]
for lo,hi in ((11.5,13),(13,13.4),(13.4,13.7),(13.7,14.2)): g_,c_=g[g.gr.between(lo,hi)],c[c.gr.between(lo,hi)]; d=U['match'](g_,c_,['gr','colour'],.1); sayr(f'X6b speed scatter RVS {lo}-{hi}: bump median {d[d.target].rvsd.median():.1f}, controls {d[~d.target].rvsd.median():.1f} km/s, n={int(d.target.sum())}, brightness gap {d[d.target].gr.mean()-d[~d.target].gr.mean():+.3f}')
rlog.append('DONEZ')
'''
def goZ():
    try: exec(partZ,globals())
    except Exception: rlog.append('ERR '+traceback.format_exc()[-1200:])
    with open(PROJECT_DIR+'nb7_infrared_results_v1.txt','w') as f: f.write(open(PROJECT_DIR+'nb7_infrared_plan_v1.txt').read()+'\n'+'\n'.join(rlog[markK:])+'\n')
    with open(PROJECT_DIR+'review_results_v1.txt','w') as f: f.write(PLANR+'\n'+'\n'.join(rlog)+'\n')
    with open(PROJECT_DIR+'review_code_v1.py','w') as f: f.write('# Review checks, as run on 7 Dec 2026 (a record, not a tidy script)\n\n'+'\n\n#%%\n'.join(c for c in In if c.startswith('#zz5')).replace('YOUR_USERNAME','YOUR_USERNAME'))
tZ=threading.Thread(target=goZ); tZ.start(); tZ.join(timeout=34); print(tZ.is_alive()); print('\n'.join(rlog[markZ:])); print('ENDLAST')