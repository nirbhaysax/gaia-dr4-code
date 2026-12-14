# %% [markdown]
# # Rebuild the inputs of notebooks 07, 08 and 10
#
# The code that made these nine input files was run in Colab sessions and not saved. This notebook makes each file again
# from the code that survives and from the public archives, then **checks the result against the saved file** in
# `MyDrive/gaia_dr4_xray/data/`. Nothing is overwritten: rebuilt files go to `data/rebuilt/`.
#
# Run one section at a time. Each section ends with a check that prints `IDENTICAL` or says what differs.
# At the end, the last cell prints everything; paste that into the chat.
#
# | Section | Rebuilds | Needs | Time |
# |---|---|---|---|
# | 1 | `nb7_stars_v1.csv` | Drive files only | 1-2 min |
# | 2 | `nb8_matched_v1.csv` | Drive files only | under 1 min |
# | 3 | `nb8_galah_v1.csv` | GALAH DR4 download (723 MB) | 5-10 min |
# | 4 | `nb8_apogee_v1.csv` | VizieR (APOGEE DR17, III/286) | 2-3 min |
# | 5 | `nb8_lamost_lrs_v1.csv`, `nb8_lamost_mrs_v1.csv`, `nb9_lamost_mrs_v1.csv` | VizieR (LAMOST DR11, V/162) | 30-50 min |
# | 6 | `nb10_ztf_lightcurves_v1.pkl` (and so `nb10_ztf_periods_v1.csv`) | IRSA ZTF DR24 | 2-3 hours |
#
# **Section 6 must run before 20 January 2027**, when ZTF DR25 replaces DR24 as the default (the code also asks for
# DR24 by name, but older releases are only kept online for a while).
#
# Put `nb10_ztf_trial_ids.csv` (sent with this notebook) in `data/` before section 6.

# %%
# 0. Setup (run first, every session)
import os, sys, io, time, json, hashlib, threading, subprocess, pickle
import concurrent.futures as cf
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'astroquery', 'pyvo'], check=True)
import numpy as np, pandas as pd, requests
from astropy.table import Table
from scipy.spatial import cKDTree
if not os.path.isdir('/content/drive/MyDrive'):
    from google.colab import drive
    drive.mount('/content/drive')          # approve with the SAME Google account Colab is using
PROJECT_DIR = '/content/drive/MyDrive/gaia_dr4_xray/'
DATA_DIR = PROJECT_DIR + 'data/'
OUT = DATA_DIR + 'rebuilt/'
os.makedirs(OUT, exist_ok=True)
REPORT_FILE = OUT + 'rebuild_report.txt'

def report(*a):
    line = ' '.join(str(x) for x in a)
    print(line)
    with open(REPORT_FILE, 'a') as f:
        f.write(line + '\n')

md5 = lambda p: hashlib.md5(open(p, 'rb').read()).hexdigest()

def compare(name, saved, new, key, ignore=(), rtol=0.0, show=5):
    """Compare a rebuilt table with the saved one, row by row and value by value.
    key: column(s) that identify a row. rtol=0 means values must be exactly equal."""
    key = [key] if isinstance(key, str) else list(key)
    s, n = saved.copy(), new.copy()
    ks = s[key].astype(str).agg('|'.join, axis=1).values
    kn = n[key].astype(str).agg('|'.join, axis=1).values
    same_order = len(ks) == len(kn) and bool((ks == kn).all())
    s.index, n.index = ks, kn
    dup = (int(s.index.duplicated().sum()), int(n.index.duplicated().sum()))
    s, n = s[~s.index.duplicated()], n[~n.index.duplicated()]
    common = s.index.intersection(n.index)
    only_s, only_n = s.index.difference(n.index), n.index.difference(s.index)
    cols_s = [c for c in s.columns if c not in ignore]
    cols_n = [c for c in n.columns if c not in ignore]
    miss_cols, extra_cols = [c for c in cols_s if c not in cols_n], [c for c in cols_n if c not in cols_s]
    diffs = {}
    for c in [c for c in cols_s if c in cols_n and c not in key]:
        a, b = s.loc[common, c], n.loc[common, c]
        an, bn = pd.to_numeric(a, errors='coerce'), pd.to_numeric(b, errors='coerce')
        numeric = an.notna().sum() == a.notna().sum() and bn.notna().sum() == b.notna().sum()
        if numeric:
            eq = np.isclose(an.values.astype(float), bn.values.astype(float), rtol=rtol, atol=0, equal_nan=True)
        else:
            norm = lambda x: x.astype(str).str.strip().replace({'nan': '', 'None': '', '<NA>': ''}).values
            eq = norm(a) == norm(b)
        if (~eq).sum():
            bad = common[~eq][:show]
            diffs[c] = (int((~eq).sum()), [(k, s.loc[k, c], n.loc[k, c]) for k in bad])
    identical = (not miss_cols and not extra_cols and not diffs and len(only_s) == 0 and len(only_n) == 0 and dup == (0, 0))
    report(f'== {name}: saved {len(saved):,} rows, rebuilt {len(new):,}; in both {len(common):,}, only in saved {len(only_s):,}, only in rebuilt {len(only_n):,}'
           + (f'; duplicate keys {dup}' if dup != (0, 0) else ''))
    if miss_cols or extra_cols: report(f'   columns missing from rebuilt: {miss_cols} | extra in rebuilt: {extra_cols}')
    for c, (k, ex) in diffs.items(): report(f'   {c}: {k:,} values differ, e.g. {ex[:3]}')
    if len(only_s): report(f'   e.g. only in saved: {list(only_s[:show])}')
    if len(only_n): report(f'   e.g. only in rebuilt: {list(only_n[:show])}')
    report(f'   {"IDENTICAL" if identical else "DIFFERENT"}' + ('' if not identical else (' (same row order)' if same_order else ' (row order differs)'))
           + ('' if rtol == 0 else f' [numbers compared to {rtol:g} relative]'))
    return identical

report(f'\n######## run started {time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())}')
print('ready')

# %% [markdown]
# ## 1. `nb7_stars_v1.csv`
# Not a download: a table put together on 7 Dec in the review session (`review_code_v1.py`) from files that notebooks
# 02-06 and the review saved. This section repeats those steps: starspot flags and TESS matches as in notebooks 05-06,
# the X-ray flag as in review check R10, `ns120` as in check L1, 2MASS K and the Gaia RV columns as in the review's
# infrared and fix steps. Rows kept: visible star 0.45-0.80 Suns, a 2MASS K magnitude, not an eclipsing binary.
# Result on 14 Dec 2026: every saved row comes back with the same values (to 1e-12), plus 1,550 unused extra rows (see the K step).

# %%
CL = DATA_DIR + 'classified_d1kpc_v1.fits'
cols = ['source_id','abs_g','colour','dist_pc','period','a0','amrf','m1','m2_dark','log_vtan','abs_ecl_lat','eccentricity','significance','n_sigma_dark','sample','phot_g_mean_mag','ms_offset']
A = Table.read(CL)[cols].to_pandas()
A['sample'] = A['sample'].map(lambda v: v.decode() if isinstance(v, bytes) else str(v)).str.strip()
for c in cols:
    if c not in ('source_id', 'sample'): A[c] = A[c].astype('float64')
A['source_id'] = A.source_id.astype('int64')
for new, old in (('log_dist', 'dist_pc'), ('log_period', 'period'), ('log_a0', 'a0')): A[new] = np.log10(A[old])

# notebooks 05-06: Gaia starspot flags and eclipsing binaries
X = {k: pd.read_csv(DATA_DIR + f'nb6_{k}_v1.csv', dtype={'source_id': 'int64'}).drop_duplicates('source_id') for k in ('rot', 'eb', 'abbe', 'spur', 'rv', 'rvs')}
q = X['rot'].merge(X['abbe'], on='source_id', how='left').merge(X['spur'], on='source_id', how='left')
good = (q.num_valid_segments >= 2) & (q.min_chi_square < 5.37) & (q.abbe_mag_g_fov < .74) & (q.phot_g_corr_ipd.abs() < .7) & (q.phot_g_corr_exf.abs() < .7)
A['spot'] = A.source_id.isin(q.source_id)
A['clean'] = A.source_id.isin(q.source_id[good])
A['prot'] = A.source_id.map(q.set_index('source_id').best_rotation_period)
A['eclipsing'] = A.source_id.isin(X['eb'].source_id)
W_ = A[A.m1.between(.45, .80)]
ctl = W_[(W_['sample'] == 'control pool') & (W_.amrf < .25)]

# notebook 06: positions, TESS catalogue match
pos = Table.read(CL)[['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'b']].to_pandas()
pos['source_id'] = pos.source_id.astype('int64')
A = A.merge(pos.drop_duplicates('source_id'), on='source_id', how='left'); A['abs_b'] = A.b.abs()
A['tmag'] = A.phot_g_mean_mag - .00522555*A.colour**3 + .0891337*A.colour**2 - .633923*A.colour + .0324473
E = A[A.m1.between(.45, .80) & (A.dist_pc < 490) & (A.tmag < 15.9) & ~A.eclipsing]
tars = pd.read_csv(DATA_DIR + 'tars_slim_v1.csv')
def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec); return np.c_[np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)]
dt = 2016.0 - 2017.5
e = E.dropna(subset=['ra', 'dec', 'pmra', 'pmdec']); tt = tars.dropna(subset=['ra', 'dec']).reset_index(drop=True)
u = unit(e.ra + e.pmra/3.6e6*dt/np.cos(np.radians(e.dec)), e.dec + e.pmdec/3.6e6*dt)
dist, i = cKDTree(unit(tt.ra, tt.dec)).query(u, distance_upper_bound=np.radians(1/3600))
hit = np.isfinite(dist); row = tt.iloc[i[hit]].reset_index(drop=True); ours = e[hit].reset_index(drop=True)
fine = (row.phot_g_mean_mag - ours.phot_g_mean_mag).abs() < .5
row = row[fine].assign(source_id=ours.source_id[fine].values).drop_duplicates('source_id').set_index('source_id')
truthy = lambda c: c.astype(str).str.lower().isin(['true', '1', '1.0'])
A['tess_any'] = A.source_id.isin(row.index)
okay = row.index[~truthy(row.flag_multiple_periods) & (row.final_n_contams == 0)]
A['tess'] = A.source_id.isin(okay); A['tess_period'] = A.source_id.map(row.adopted_period)
A['tess2'] = A.tess & (A.source_id.map(row.n_secs).fillna(0) >= 2)

# review: error and pair limit, ns120 (check L1)
K = Table.read(CL)[['source_id', 'amrf_err', 'lim_tr', 'in_erosita_de']].to_pandas(); K['source_id'] = K.source_id.astype('int64')
A = A.merge(K[['source_id', 'amrf_err', 'lim_tr']].drop_duplicates('source_id'), on='source_id', how='left')
o_ = A.dropna(subset=['lim_tr']).sort_values('m1'); gm = np.linspace(.2, 1.25, 400)
ii = np.searchsorted(o_.m1.values, gm).clip(0, len(o_) - 1); GM, GL = o_.m1.values[ii], o_.lim_tr.values[ii]
A['ns120'] = (A.amrf*1.2**(-1/3) - np.interp(A.m1*1.2, GM, GL))/A.amrf_err

# review: eROSITA X-ray flag (check R10), western sky only
cat = Table.read(DATA_DIR + 'erass3_slim_v1.fits').to_pandas()
for c in ('RA', 'DEC', 'POS_ERR', 'EXT_LIKE'): cat[c] = cat[c].astype(float)
PX = cat[~(cat.EXT_LIKE.fillna(0) > 0)].reset_index(drop=True)
wid = set(K.source_id[K.in_erosita_de.astype(bool)])
XW = A[A.m1.between(.45, .8) & A.source_id.isin(wid)].copy(); dtx = 3.2
ux = unit(XW.ra + XW.pmra*dtx/3.6e6/np.cos(np.radians(XW.dec)), XW.dec + XW.pmdec*dtx/3.6e6)
ds, ix = cKDTree(unit(PX.RA, PX.DEC)).query(ux, distance_upper_bound=np.radians(12/3600)); okx = np.isfinite(ds); sepx = np.degrees(ds)*3600
xd = np.zeros(len(XW), bool); xd[okx] = sepx[okx] <= 3*PX.POS_ERR.values[ix[okx]]; XW['xray'] = xd
A['xray'] = A.source_id.map(XW.set_index('source_id').xray)

# review: 2MASS K (saved by the review's own download code) and the Gaia RV columns
# K from the review's IRSA 2MASS download (held as float32 in that session, hence the cast), gaps filled from notebook 4's 2MASS file.
# Found by testing against the saved file. The saved table keeps only 748 of the 2,298 gap-filled stars; which ones was not
# recorded, so this rebuild keeps all of them. All are WD-like targets with companions above 0.6 Suns: outside the bump and
# the controls, so they enter none of the groups notebooks 07, 08 and 10 use.
km7 = pd.read_csv(DATA_DIR + 'nb7_2mass_v1.csv', dtype={'source_id': 'int64'}).drop_duplicates('source_id').set_index('source_id').kmag.astype('float32').astype('float64')
km4 = pd.read_csv(DATA_DIR + 'nb4_2mass_v1.csv', dtype={'source_id': 'int64'}).drop_duplicates('source_id').set_index('source_id').kmag
A['kmag'] = A.source_id.map(km7).fillna(A.source_id.map(km4))
ebr = ((A.phot_g_mean_mag - 5*np.log10(A.dist_pc/10) - A.abs_g)/2.05).clip(lower=0)
A['abs_k'] = A.kmag - 5*np.log10(A.dist_pc/10) - .27*ebr
A['gr'] = A.source_id.map(X['rv'].set_index('source_id').grvs_mag)
A['rvsd'] = A.source_id.map(X['rvs'].set_index('source_id').std_dev_rv)
A['control'] = A.source_id.isin(set(ctl.source_id))
A['in_tess_test'] = A.source_id.isin(set(E.source_id))

saved7 = pd.read_csv(DATA_DIR + 'nb7_stars_v1.csv', dtype={'source_id': 'int64'})
keep = A.m1.between(.45, .8) & A.abs_k.notna() & ~A.eclipsing
N7 = A.loc[keep, list(saved7.columns)].reset_index(drop=True)
N7.to_csv(OUT + 'nb7_stars_rebuilt.csv', index=False)
report(f'nb7 rows kept: {len(N7):,} (saved {len(saved7):,}); file MD5 same as saved: {md5(OUT + "nb7_stars_rebuilt.csv") == md5(DATA_DIR + "nb7_stars_v1.csv")}')
# values agree to 1e-15 mag rather than bit for bit (float32 round-off in the original session), so compare to 1e-12
N7r = pd.read_csv(OUT + 'nb7_stars_rebuilt.csv', dtype={'source_id': 'int64'})
compare('nb7_stars_v1.csv', saved7, N7r, 'source_id', rtol=1e-12)
compare('nb7_stars_v1.csv, saved rows only', saved7, N7r[N7r.source_id.isin(saved7.source_id)].reset_index(drop=True), 'source_id', rtol=1e-12)

# %% [markdown]
# ## Shared: the groups notebooks 08 and 10 used
# Made from the **saved** `nb7_stars_v1.csv`, exactly as at the top of notebooks 08 and 10 (K excess, group A and B,
# controls with a normal K). Sections 2, 5 and 6 use these.

# %%
def groups():
    A = pd.read_csv(DATA_DIR + 'nb7_stars_v1.csv', dtype={'source_id': 'int64'})
    for c in ('control', 'eclipsing', 'spot', 'clean', 'in_tess_test', 'tess', 'tess2', 'tess_any'): A[c] = A[c].astype(bool)
    full = A.copy()
    ref = A[A.control & ~A.eclipsing & ~A.spot]; sg, sc = ref.abs_g.std(), ref.colour.std()
    _, ii = cKDTree(np.c_[ref.abs_g/sg, ref.colour/sc]).query(np.c_[A.abs_g/sg, A.colour/sc], k=51)
    mk = ref.abs_k.values[ii].copy(); mk[ref.source_id.values[ii] == A.source_id.values[:, None]] = np.nan
    A['kx'] = np.nanmedian(mk, axis=1) - A.abs_k
    A = A[~A.eclipsing].reset_index(drop=True)
    bump, con = A[A.m2_dark.between(.45, .60) & ~A.control], A[A.control]
    cn = con[con.kx < .05]; GA = bump[(bump.kx < .05) & bump.m1.between(.6, .8)]
    return full, A, cn, GA
S7, A8, cn, GA = groups()
FEATS = ['abs_g','colour','log_dist','log_period','log_vtan','abs_ecl_lat']; FZ = FEATS + ['eccentricity']
print(f'group A {len(GA):,} (B {int((GA.n_sigma_dark > 2).sum()):,}), controls with normal K {len(cn):,}')

# %% [markdown]
# ## 2. `nb8_matched_v1.csv`
# "A and its look-alikes" in notebook 08: group A matched to the controls with notebook 08's own `match()`,
# caliper 0.35, up to 3 controls each, seed 42. (Found by testing; it reproduced the saved file byte for byte.)

# %%
SEED = 42
def match(Tg, Cg, feats, cal, nc=5):
    Tg, Cg = Tg.dropna(subset=feats), Cg.dropna(subset=feats); Cg = Cg[~Cg.source_id.isin(Tg.source_id)]
    sc = Tg[feats].std(); rng = np.random.default_rng(SEED); k = min(200, len(Cg))
    _, idx = cKDTree((Cg[feats]/sc).values).query((Tg[feats]/sc).values, k=k, p=np.inf, distance_upper_bound=cal)
    used = np.zeros(len(Cg)+1, bool); used[-1] = True; cid, tid, pr = Cg.source_id.values, Tg.source_id.values, []
    for _ in range(nc):
        for i in rng.permutation(len(Tg)):
            fr = idx[i][~used[idx[i]]]
            if len(fr): used[fr[0]] = True; pr.append((tid[i], cid[fr[0]]))
    pr = pd.DataFrame(pr, columns=['t', 'c'])
    return pd.concat([pd.DataFrame({'set': pr.t.unique(), 'source_id': pr.t.unique(), 'target': True}),
                      pd.DataFrame({'set': pr.t, 'source_id': pr.c, 'target': False})], ignore_index=True)
M8 = match(GA, cn, FEATS, .35, 3)
M8.to_csv(OUT + 'nb8_matched_rebuilt.csv', index=False)
report(f'nb8_matched file MD5 same as saved: {md5(OUT + "nb8_matched_rebuilt.csv") == md5(DATA_DIR + "nb8_matched_v1.csv")}')
compare('nb8_matched_v1.csv', pd.read_csv(DATA_DIR + 'nb8_matched_v1.csv'), pd.read_csv(OUT + 'nb8_matched_rebuilt.csv'), ['set', 'source_id', 'target'])

# %% [markdown]
# ## 3. `nb8_galah_v1.csv`: GALAH DR4
# The main DR4 catalogue (`galah_dr4_allstar_240705.fits`, one row per star), the saved columns, and the cut the saved
# rows show: cool dwarfs, Teff 3500-5700 K and log g at least 4.0.
# Result on 14 Dec 2026: IDENTICAL, 165,902 rows.

# %%
saved_ga = pd.read_csv(DATA_DIR + 'nb8_galah_v1.csv', low_memory=False)
gfile = '/content/galah_dr4_allstar_240705.fits'
if not os.path.exists(gfile):
    subprocess.run(['wget', '-q', '-O', gfile, 'https://cloud.datacentral.org.au/teamdata/GALAH/public/GALAH_DR4/catalogs/galah_dr4_allstar_240705.fits'], check=True)
from astropy.io import fits
with fits.open(gfile, memmap=True) as h:
    names = {c.lower(): c for c in h[1].columns.names}
    miss = [c for c in saved_ga.columns if c not in names]
    report('GALAH: saved columns not in the DR4 file:', miss)
    G = pd.DataFrame({c: np.asarray(h[1].data[names[c]]) for c in saved_ga.columns if c in names})
for c in G.columns:
    if G[c].dtype.kind == 'S': G[c] = G[c].str.decode('utf-8').str.strip()
    elif G[c].dtype.byteorder == '>': G[c] = G[c].astype(G[c].dtype.newbyteorder('='))
report(f'GALAH DR4 rows {len(G):,}; Teff range of saved {saved_ga.teff.min():.1f}-{saved_ga.teff.max():.1f}, log g {saved_ga.logg.min():.3f}-{saved_ga.logg.max():.3f}')
for nm, cut in (('teff 3500-5700, logg >= 4', G.teff.between(3500, 5700) & (G.logg >= 4)),
                ('teff <= 5700, logg >= 4', (G.teff <= 5700) & (G.logg >= 4))):
    report(f'  cut "{nm}": {int(cut.sum()):,} rows (saved {len(saved_ga):,})')
NG = G[G.teff.between(3500, 5700) & (G.logg >= 4)].reset_index(drop=True)
NG.to_csv(OUT + 'nb8_galah_rebuilt.csv', index=False)
compare('nb8_galah_v1.csv', saved_ga, pd.read_csv(OUT + 'nb8_galah_rebuilt.csv', low_memory=False), 'sobject_id', rtol=1e-6)

# %% [markdown]
# ## 4. `nb8_apogee_v1.csv`: APOGEE DR17, from VizieR (III/286/catalog)
# The saved column names (`hrv`, `hrv_scatter`, `hrv_err` = VizieR's HRV, s_HRV, e_HRV) and its rounding show it came
# from VizieR's copy of the DR17 allStar table, not the SDSS file. Cut found by testing: Doppler-fit Teff (TeffRV) from
# 3500 up to but not including 6000 K, and loggRV at least 3.8; rows without a Gaia ID are kept (written as the
# int64 placeholder -9223372036854775808, as in the saved file).
# Result on 14 Dec 2026, via the Harvard mirror (the main VizieR server was not answering): same 229,158 rows and
# identical values in every column except RA/Dec (the mirror rounds them; at most 0.0004 arcsec apart) and rv_logg
# (float noise, 2e-15).

# %%
from astroquery.vizier import Vizier
saved_ap = pd.read_csv(DATA_DIR + 'nb8_apogee_v1.csv', low_memory=False)
COLS = {'apogee_id': 'APOGEE', 'ra': 'RAJ2000', 'dec': 'DEJ2000', 'gaiaedr3_source_id': 'GaiaEDR3', 'snr': 'SNR', 'teff': 'Teff',
        'logg': 'logg', 'm_h': '[M/H]', 'fe_h': '[Fe/H]', 'ce_fe': '[Ce/Fe]', 'ce_fe_flag': 'f_[Ce/Fe]', 'c_fe': '[C/Fe]', 'vsini': 'Vsini',
        'hrv': 'HRV', 'hrv_scatter': 's_HRV', 'hrv_err': 'e_HRV', 'nvis': 'Nvis', 'ncomp': 'Ncomp', 'starflag': 'SFlag',
        'aspcap_flag': 'AFlag', 'rv_ccfwhm': 'FWHMCC', 'rv_teff': 'TeffRV', 'rv_logg': 'loggRV', 'rv_feh': '[Fe/H]RV'}
VX, srv = None, None
for srv in ('vizier.cds.unistra.fr', 'vizier.cfa.harvard.edu'):
    try:
        VX = Vizier(columns=list(COLS.values()), row_limit=-1, timeout=1800, vizier_server=srv).query_constraints(
            catalog='III/286/catalog', TeffRV='3500..6000', loggRV='>=3.8')[0].to_pandas()
        break
    except Exception as e:
        report(f'APOGEE: {srv} failed ({type(e).__name__}: {str(e)[:100]})')
NP = VX.rename(columns={v: k for k, v in COLS.items()})[list(saved_ap.columns)]
NP = NP[NP.rv_teff < 6000].reset_index(drop=True)
NP['gaiaedr3_source_id'] = NP.gaiaedr3_source_id.fillna(-9223372036854775808).astype('int64')
NP.to_csv(OUT + 'nb8_apogee_rebuilt.csv', index=False)
report(f'APOGEE from {srv}: {len(NP):,} rows (saved {len(saved_ap):,})')
# the same star can appear more than once (different fields or telescopes), so rows are compared after sorting
srt = lambda t: t.sort_values(['apogee_id', 'snr', 'nvis']).reset_index(drop=True).assign(row=lambda x: x.apogee_id + '#' + x.groupby('apogee_id').cumcount().astype(str))
a_, b_ = srt(saved_ap), srt(pd.read_csv(OUT + 'nb8_apogee_rebuilt.csv', low_memory=False))
compare('nb8_apogee_v1.csv', a_, b_, 'row')
if a_.row.equals(b_.row):
    report(f'   largest RA/Dec difference: {float(max(((a_.ra - b_.ra)*np.cos(np.radians(a_.dec))).abs().max(), (a_.dec - b_.dec).abs().max())*3600):.4f} arcsec')
    compare('nb8_apogee_v1.csv, without RA, Dec and rv_logg', a_.drop(columns=['ra', 'dec', 'rv_logg']), b_.drop(columns=['ra', 'dec', 'rv_logg']), 'row')

# %% [markdown]
# ## 5. LAMOST, from VizieR (catalogue V/162 = LAMOST DR11)
# What the saved files show: VizieR cone searches in batches of 50 positions (`_q` runs 1-50) that asked only for the
# columns now in the files, and star lists from notebook 08. Low resolution: the stars in `nb8_matched_v1.csv`,
# positions moved to epoch 2015.0. Medium resolution: notebook 08's working set (group A plus controls of 0.6-0.8
# Suns), positions moved to epoch 2016.0. The epochs were found from the saved `_r` values: with them every saved
# separation is reproduced to 0.03 arcsec, which is VizieR's rounding; a 2016.0 search pushes one fast-moving star's
# row just past 3 arcsec. Searched here at 3 arcsec. `_q` and `_r` depend on the batch order, which was not saved, so
# they are left out of the value check.
#
# Result on 14 Dec 2026: low resolution IDENTICAL (3,264 rows); nb9 medium resolution has all 846 saved rows plus 2
# rows the saved file lacks (matches at 0.13" and 0.62"); nb8 medium resolution has all 111 saved rows.
#
# `nb8_lamost_mrs_v1.csv` holds 58 of the working set's stars and its star list is not known. Notebook 08 reads it
# but uses none of it, so the check only asks whether every saved row is found.
#
# Asking for every column (`**`) breaks one batch: a row's `ObsIDlist` holds "840016021;950205134", which astropy
# cannot read as a number. A VizieR answer that is cut off is retried and never recorded as "nothing found".

# %%
import astroquery.vizier as av               # every Vizier() below goes to the Harvard mirror: the main server
_VZ = av.VizierClass                          # answered 404 from Colab on 14 Dec 2026 (setting conf.server is ignored)
av.Vizier = lambda *a, **k: _VZ(*a, **{**k, 'vizier_server': 'vizier.cfa.harvard.edu'})
from astroquery.vizier import Vizier
import astropy.units as u
from astropy.coordinates import SkyCoord
saved_l = {f: pd.read_csv(DATA_DIR + f, low_memory=False) for f in ('nb8_lamost_lrs_v1.csv', 'nb8_lamost_mrs_v1.csv', 'nb9_lamost_mrs_v1.csv')}
first = Vizier(row_limit=1, columns=['**']).get_catalogs('V/162')     # (a warning about ObsIDlist here is harmless)
cols_of = lambda f: [c for c in saved_l[f].columns if c not in ('source_id', '_q', '_r')]
def table_for(f):
    return [k for k, t in zip(first.keys(), first) if set(cols_of(f)) <= set(t.colnames)]
TAB = {f: table_for(f) for f in saved_l}
report('LAMOST tables whose columns match:', TAB)
lrs_tab, mrs_tab = TAB['nb8_lamost_lrs_v1.csv'][0], TAB['nb9_lamost_mrs_v1.csv'][0]

W9 = pd.concat([GA, cn[cn.m1.between(.6, .8)]])
M8ids = pd.read_csv(DATA_DIR + 'nb8_matched_v1.csv').source_id.drop_duplicates()
QIDS = pd.Index(M8ids).union(pd.Index(W9.source_id))
p7 = S7.set_index('source_id').loc[QIDS]
def positions(epoch):
    dt = epoch - 2017.5
    return ((p7.ra + p7.pmra*dt/3.6e6/np.cos(np.radians(p7.dec))) % 360).values, (p7.dec + p7.pmdec*dt/3.6e6).values

def vizier_search(table, tag, epoch, cols, radius=3.0, nthreads=4):
    """Cone searches in batches of 50; saves progress, so the cell can be re-run after a disconnect."""
    prog = OUT + f'lamost_{tag}_parts/'; os.makedirs(prog, exist_ok=True)
    QRA, QDE = positions(epoch)
    V = Vizier(columns=cols + ['_q', '_r'], row_limit=-1, timeout=180)
    def one(i):
        f = prog + f'{i:06d}.csv'
        if os.path.exists(f): return
        c = SkyCoord(QRA[i:i+50]*u.deg, QDE[i:i+50]*u.deg)
        for a in range(5):
            try:
                h = V.query_region_async(c, radius=radius*u.arcsec, catalog=table)
                if not h.content.rstrip().endswith(b'</VOTABLE>'):
                    raise IOError('VizieR answer was cut off')       # never record that as "nothing found"
                r = V._parse_result(h); break
            except Exception as e:
                time.sleep(15*(a+1))
        else:
            return
        if len(r) == 0:
            open(f, 'w').close(); return          # empty file = searched, nothing found
        t = r[0].to_pandas()
        t['source_id'] = QIDS.values[i:i+50][t._q.values.astype(int) - 1]
        t['sep'] = 3600*np.hypot((t.RAJ2000 - QRA[i:i+50][t._q.values.astype(int) - 1])*np.cos(np.radians(t.DEJ2000)),
                                 t.DEJ2000 - QDE[i:i+50][t._q.values.astype(int) - 1])
        t.to_csv(f, index=False)
    with cf.ThreadPoolExecutor(nthreads) as ex: list(ex.map(one, range(0, len(QIDS), 50)))
    parts = sorted(os.listdir(prog)); done = len(parts); need = len(range(0, len(QIDS), 50))
    report(f'LAMOST {tag}: {done} of {need} batches done' + ('' if done == need else ' - RUN THIS CELL AGAIN to finish'))
    frames = [pd.read_csv(prog + p, low_memory=False) for p in parts if os.path.getsize(prog + p) > 0]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

t0 = time.time()
LR = vizier_search(lrs_tab, 'lrs', 2015.0, cols_of('nb8_lamost_lrs_v1.csv'))
MR = vizier_search(mrs_tab, 'mrs', 2016.0, cols_of('nb9_lamost_mrs_v1.csv'))
report(f'LAMOST searches took {(time.time() - t0)/60:.0f} min')

# %%
keyc = ['source_id', 'recno']
for name, R_, ids_ in (('nb8_lamost_lrs_v1.csv', LR, set(M8ids)), ('nb9_lamost_mrs_v1.csv', MR, set(W9.source_id)),
                       ('nb8_lamost_mrs_v1.csv', MR, set(saved_l['nb8_lamost_mrs_v1.csv'].source_id))):
    sv = saved_l[name]; R2 = R_[R_.source_id.isin(ids_)]
    NL = R2[R2.sep <= 3.0].reindex(columns=sv.columns)
    NL.to_csv(OUT + name.replace('_v1.csv', '_rebuilt.csv'), index=False)
    J = sv.merge(R2[keyc + ['sep']], on=keyc)
    report(f'{name}: {len(NL):,} rows within 3" (saved {len(sv):,}); largest gap between saved _r and rebuilt separation {(J._r - J.sep).abs().max():.3f}"'
           + ('  [star list unknown: only the saved stars are searched]' if name == 'nb8_lamost_mrs_v1.csv' else ''))
    compare(name, sv, NL, keyc, ignore=('_q', '_r'))

# %% [markdown]
# ## 6. ZTF light curves, DR24
# Star list (found by testing; it reproduces the 3,300 stars in `nb10_ztf_periods_v1.csv` exactly): group B inside the
# ZTF sky and brightness limits (dec > -28, G > 13.5) with orbital eccentricity below 0.25, plus every control with a
# normal K and eccentricity below 0.25 that falls inside any of the nine caliper settings of the notebook 10 preflight
# script. The file also held 80 trial stars that were downloaded first and never used; they are in
# `nb10_ztf_trial_ids.csv`.
#
# Result on 14 Dec 2026: IDENTICAL, all 3,380 stars (about 2.5 hours; 48 requests failed and came back on a second run).
#
# Download exactly as in the surviving ZTF code (nb12, nb14, notebook 16): position moved 3 years from Gaia's epoch,
# 2" circle, r band, `BAD_CATFLAGS_MASK=32768`, and `COLLECTION=ztf_dr24`.

# %%
lim = lambda d: d[(d.dec > -28) & (d.phot_g_mean_mag > 13.5)]
B = GA[GA.n_sigma_dark > 2]
T = lim(B); T = T[T.eccentricity < .25].dropna(subset=FZ).reset_index(drop=True)
C = lim(cn); C = C[C.eccentricity < .25].dropna(subset=FZ).reset_index(drop=True)
s_ = T[FZ].std().values; pool = set()
for cal, ti in ((.5,1),(.6,.7),(.6,1),(.75,.5),(.75,.7),(.75,1),(1,.5),(1,.35),(1,.7)):
    w = np.array([cal*(ti if f in ('colour','abs_g','eccentricity') else 1) for f in FZ])
    idx = cKDTree(C[FZ].values/(s_*w)).query_ball_point(T[FZ].values/(s_*w), 1, p=np.inf)
    pool |= set(C.source_id.values[sorted({j for ix in idx for j in ix})])
ZLIST = set(T.source_id) | pool
ZP = pd.read_csv(DATA_DIR + 'nb10_ztf_periods_v1.csv', dtype={'source_id': 'int64'})
report(f'ZTF list: {len(T):,} B stars + {len(pool):,} controls = {len(ZLIST):,}; same as the 3,300 stars in nb10_ztf_periods_v1.csv: {ZLIST == set(ZP.source_id)}')
TRIAL = pd.read_csv(DATA_DIR + 'nb10_ztf_trial_ids.csv', dtype={'source_id': 'int64'}).source_id.tolist()
ALLZ = TRIAL + sorted(ZLIST)
P7 = S7.set_index('source_id')
URL = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
def zget(sid, collection='ztf_dr24'):
    r = P7.loc[sid]
    ra = r.ra + r.pmra*3.0/3.6e6/np.cos(np.radians(r.dec)); de = r.dec + r.pmdec*3.0/3.6e6
    prm = {'POS': f'CIRCLE {ra:.6f} {de:.6f} 0.000556', 'BANDNAME': 'r', 'FORMAT': 'csv', 'BAD_CATFLAGS_MASK': '32768'}
    if collection: prm['COLLECTION'] = collection
    for a in range(5):
        try:
            h = requests.get(URL, params=prm, timeout=90)
            if h.status_code == 200 and h.text.startswith('oid'):
                d = pd.read_csv(io.StringIO(h.text))
                return d[['oid', 'mjd', 'mag', 'magerr', 'catflags']].values.astype(np.float64) if len(d) else np.zeros((0, 5))
            time.sleep(3)
        except Exception:
            time.sleep(5)
    return None

# the saved light curves: your own file, so opening the pickle is safe here
SAVED_LC = pickle.load(open(DATA_DIR + 'nb10_ztf_lightcurves_v1.pkl', 'rb'))
for sid in ALLZ[80:85]:
    a, b = zget(sid), zget(sid, collection=None)
    report(f'  test star {sid}: DR24 same as saved {a is not None and np.array_equal(a, SAVED_LC[sid])}; default release same as DR24 {b is not None and np.array_equal(a, b)}')

# %%
# full download, about 2-3 hours (IRSA answers slowly); saves progress every few hundred stars, so it can be re-run after a disconnect
PROG = OUT + 'ztf_progress.npz'
LC = {}
if os.path.exists(PROG):
    z = np.load(PROG); cut_ = np.cumsum(z['n'])[:-1]
    LC = {int(s): a for s, a in zip(z['ids'], np.split(z['data'], cut_))}
def save_prog():
    keys = list(LC); np.savez(PROG, ids=np.array(keys, dtype='int64'), n=np.array([len(LC[k]) for k in keys]),
                              data=np.concatenate([LC[k] for k in keys]) if keys else np.zeros((0, 5)))
todo = [s for s in ALLZ if s not in LC]; failed = []
def fetch(s):
    a = zget(s)
    if a is None: failed.append(s)
    else: LC[s] = a
t0 = time.time()
with cf.ThreadPoolExecutor(8) as ex:
    for k, _ in enumerate(ex.map(fetch, todo)):
        if k % 300 == 299: save_prog(); print(f'{len(LC):,} of {len(ALLZ):,} in {(time.time()-t0)/60:.0f} min', end='\r')
save_prog()
report(f'ZTF: {len(LC):,} of {len(ALLZ):,} stars downloaded, {len(failed)} failed' + (' - RUN THIS CELL AGAIN to retry' if failed else ''))

# %%
same = [s for s in ALLZ if s in LC and s in SAVED_LC and LC[s].shape == SAVED_LC[s].shape and np.array_equal(LC[s], SAVED_LC[s])]
diff = [s for s in ALLZ if s in LC and s not in same]
report(f'== ZTF light curves: {len(same):,} of {len(ALLZ):,} stars IDENTICAL to the saved ones; {len(diff)} differ; {len(ALLZ) - len(LC)} not downloaded')
for s in diff[:10]:
    a, b = SAVED_LC.get(s, np.zeros((0, 5))), LC[s]
    report(f'   {s}: saved {len(a)} points, rebuilt {len(b)}; latest MJD saved {a[:,1].max() if len(a) else None}, rebuilt {b[:,1].max() if len(b) else None}')
if len(LC) == len(ALLZ):
    rows = [pd.DataFrame(LC[s], columns=['oid', 'mjd', 'mag', 'magerr', 'catflags']).assign(source_id=s) for s in ALLZ]
    long = pd.concat(rows, ignore_index=True)[['source_id', 'oid', 'mjd', 'mag', 'magerr', 'catflags']]
    for c in ('oid', 'catflags'): long[c] = long[c].astype('int64')
    long.to_csv(OUT + 'nb10_ztf_lightcurves_rebuilt.csv.gz', index=False, compression={'method': 'gzip', 'mtime': 0})
    report('saved data/rebuilt/nb10_ztf_lightcurves_rebuilt.csv.gz')
report(f'ZTF verdict: {"IDENTICAL" if len(same) == len(ALLZ) else "DIFFERENT (see above)"}')

# %% [markdown]
# ## Finish: paste this into the chat

# %%
print(open(REPORT_FILE).read())
