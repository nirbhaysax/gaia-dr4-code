# nb15_kinematics_rebuilt.py
# Kinematic age check (nb15), REBUILT on 13 Dec 2026 from nb15_kinematics_plan_v1.txt.
# The original nb15 code (9 Dec 2026) was not saved. This script was written afterwards
# from the locked plan and checked against the original outputs (nb15_kinematics_results_v1.txt
# and nb15_vtan_v1.csv): same samples, same matched stars, same velocities and p-values.
# See README_v2 for the one detail inferred from the outputs (which random generator the
# bootstrap uses).
#
# Inputs (all made by earlier notebooks; folder layout as on Drive):
#   PROJECT_DIR/targets_for_astronomer_v3.csv
#   DATA_DIR/nb7_stars_v1.csv, nb12_uv_flags_v1.csv,
#   DATA_DIR/nb10_ztf_periods_v1.csv, nb12_ztf_periods_v1.csv, nb14_ztf_periods_v1.csv
# Outputs: nb15_vtan_rebuilt.csv and nb15_results_rebuilt.txt in OUT_DIR.
# Needs: numpy, pandas, scipy, astropy.
import os, sys
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, LSR
from scipy.stats import mannwhitneyu

PROJECT_DIR = os.environ.get('PROJECT_DIR', '/content/drive/MyDrive/gaia_dr4_xray/')
DATA_DIR = os.environ.get('DATA_DIR', PROJECT_DIR + 'data/')
OUT_DIR = os.environ.get('OUT_DIR', '.')
SEED, K, NBOOT = 15, 5, 10000
log = []
def say(*a):
    line = ' '.join(str(x) for x in a); log.append(line); print(line)

# 2. Samples
T = pd.read_csv(PROJECT_DIR + 'targets_for_astronomer_v3.csv')
cand_ids = set(T.loc[T.priority == 1, 'source_id'])
S7 = pd.read_csv(DATA_DIR + 'nb7_stars_v1.csv',
                 usecols=['source_id', 'ra', 'dec', 'pmra', 'pmdec', 'dist_pc', 'phot_g_mean_mag', 'tess', 'tess_period'])
UV = pd.read_csv(DATA_DIR + 'nb12_uv_flags_v1.csv', usecols=['source_id', 'grp', 'foot', 'dF', 'MF'])
M = UV.merge(S7, on='source_id', how='inner')   # row order of nb12_uv_flags_v1.csv; grp 'A' means A but not B
Z = pd.concat([pd.read_csv(DATA_DIR + f) for f in
               ('nb10_ztf_periods_v1.csv', 'nb12_ztf_periods_v1.csv', 'nb14_ztf_periods_v1.csv')])
need = ['dist_pc', 'pmra', 'pmdec', 'phot_g_mean_mag']
cand = M[M.source_id.isin(cand_ids)]
no_uv = M[M.foot & ~M.dF & ~M.source_id.isin(cand_ids)]               # inside GALEX imaging, no far-UV
tess_fast = set(no_uv.loc[no_uv.tess & (no_uv.tess_period < 3), 'source_id'])
ztf_fast = set(Z.loc[(Z.det == True) & (Z.P < 3), 'source_id']) & set(no_uv.source_id)
young_ids = tess_fast | ztf_fast
young = no_uv[no_uv.source_id.isin(young_ids)]
pool = no_uv[no_uv.grp.isin(['A', 'B']) & ~no_uv.source_id.isin(young_ids)]
for nm, d in (('candidates', cand), ('young reference', young), ('comparison pool', pool)):
    say(f'{nm}: {len(d)}; dropped for missing values: {int(d[need].isna().any(axis=1).sum())}')
say(f'young reference from TESS {len(tess_fast)}, ZTF only {len(ztf_fast - tess_fast)}')
# row order matters for the seeded shuffle: nb15 used the order of nb12_uv_flags_v1.csv
cand = cand.reset_index(drop=True); young = young.reset_index(drop=True); pool = pool.reset_index(drop=True)

# 3. Tangential velocity relative to the LSR (astropy default solar motion), RV set to 0
ALL = pd.concat([cand, young, pool]).drop_duplicates('source_id').set_index('source_id')
c = SkyCoord(ra=ALL.ra.values * u.deg, dec=ALL.dec.values * u.deg, distance=ALL.dist_pc.values * u.pc,
             pm_ra_cosdec=ALL.pmra.values * u.mas / u.yr, pm_dec=ALL.pmdec.values * u.mas / u.yr,
             radial_velocity=np.zeros(len(ALL)) * u.km / u.s, frame='icrs')
L = c.transform_to(LSR())
pm = np.hypot(L.pm_ra_cosdec.to_value(u.mas / u.yr), L.pm_dec.to_value(u.mas / u.yr))
ALL['vtan'] = 4.74 * pm * ALL.dist_pc.values / 1000.0
g = c.galactic; ALL['l'] = g.l.deg; ALL['b'] = g.b.deg

# 4. Matching: greedy nearest neighbour, 5 per target, no reuse within a group, random order (seed 15)
def dist_matrix(t_ids, p_ids):
    t, p = ALL.loc[t_ids], ALL.loc[p_ids]
    dl = (t.l.values[:, None] - p.l.values[None, :] + 180) % 360 - 180
    cosb = np.cos(np.radians(t.b.values))[:, None]
    return np.sqrt(((np.log10(t.dist_pc.values)[:, None] - np.log10(p.dist_pc.values)[None, :]) / 0.05) ** 2
                   + ((t.b.values[:, None] - p.b.values[None, :]) / 5.0) ** 2
                   + (dl * cosb / 30.0) ** 2
                   + ((t.phot_g_mean_mag.values[:, None] - p.phot_g_mean_mag.values[None, :]) / 0.5) ** 2)
def match(t_ids, p_ids, rng):
    D = dist_matrix(t_ids, p_ids); used = np.zeros(len(p_ids), bool); out = {}
    for i in rng.permutation(len(t_ids)):
        sel = np.argsort(np.where(used, np.inf, D[i]), kind='stable')[:K]
        used[sel] = True; out[t_ids[i]] = [p_ids[s] for s in sel]
    return out
def smd(a, b): return (a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
def balance(t_ids, c_ids):
    T_, C_ = ALL.loc[t_ids], ALL.loc[c_ids]
    fs = {'log dist': lambda d: np.log10(d.dist_pc), 'b': lambda d: d.b, '|b|': lambda d: d.b.abs(),
          'G': lambda d: d.phot_g_mean_mag, 'sin l': lambda d: np.sin(np.radians(d.l)),
          'cos l': lambda d: np.cos(np.radians(d.l))}
    return ', '.join(f'{k} {smd(f(T_).values, f(C_).values):+.3f}' for k, f in fs.items())
pool_ids = list(pool.source_id); C_ids = list(cand.source_id); Y_ids = list(young.source_id)
v = ALL.vtan

# 5. Power check first
mY = match(Y_ids, pool_ids, np.random.default_rng(SEED)); mY_flat = sum(mY.values(), [])
p0 = mannwhitneyu(v.loc[Y_ids], v.loc[mY_flat], alternative='less').pvalue
say(f'POWER CHECK: young reference median {v.loc[Y_ids].median():.1f} km/s (n={len(Y_ids)}) vs matched '
    f'{v.loc[mY_flat].median():.1f} (n={len(mY_flat)}); one-sided p = {p0:.2g}; {"PASS" if p0 < 0.01 else "FAIL -> UNINFORMATIVE"}')
say('Balance:', balance(Y_ids, mY_flat))

# 6. Tests on the candidates
rngC = np.random.default_rng(SEED)
mC = match(C_ids, pool_ids, rngC); mC_flat = sum(mC.values(), [])
vC = v.loc[C_ids].values; vMC = v.loc[mC_flat].values
p1 = mannwhitneyu(vC, vMC, alternative='less').pvalue
mv = np.array([v.loc[mC[cid]].values for cid in C_ids])
# bootstrap continues the generator used to order the candidates (this reproduces the
# original 0.65-1.09; a fresh seed-15 generator gives 0.64-1.09)
r = np.empty(NBOOT)
for i in range(NBOOT):
    s = rngC.integers(0, len(C_ids), len(C_ids)); r[i] = np.median(vC[s]) / np.median(mv[s].ravel())
lo, hi = np.percentile(r, [2.5, 97.5])
say(f'TEST 1: candidates median {np.median(vC):.1f} (n={len(vC)}) vs matched {np.median(vMC):.1f} (n={len(vMC)}); '
    f'one-sided p = {p1:.4f}; ratio of medians {np.median(vC)/np.median(vMC):.2f}, 95% range {lo:.2f}-{hi:.2f}')
say('Balance:', balance(C_ids, mC_flat))
vY = v.loc[Y_ids].values
p2 = mannwhitneyu(vC, vY, alternative='greater').pvalue
say(f'TEST 2: candidates {np.median(vC):.1f} vs young reference {np.median(vY):.1f}; one-sided p = {p2:.4f}')
for nm, ids in (('candidates', C_ids), ('young reference', Y_ids)):
    d = ALL.loc[ids]
    say(f'  {nm}: median {d.dist_pc.median():.0f} pc, G {d.phot_g_mean_mag.median():.2f}, |b| {d.b.abs().median():.1f}')

# 7. Verdict
if p0 >= 0.01: verdict = 'UNINFORMATIVE'
elif p1 > 0.05 and p2 < 0.01: verdict = 'FIELD-LIKE'
elif p1 <= 0.05 and p2 < 0.01: verdict = 'INTERMEDIATE'
elif p1 < 0.01 and p2 > 0.05: verdict = 'YOUNG-LIKE'
else: verdict = 'UNCLEAR'
say('VERDICT:', verdict)

# 8. Reported only
A_ids = [cid for cid in C_ids if ALL.loc[cid, 'grp'] == 'A']
vA = v.loc[A_ids].values; vMA = v.loc[sum([mC[cid] for cid in A_ids], [])].values
say(f'Group A candidates only: median {np.median(vA):.1f} (n={len(vA)}) vs matched {np.median(vMA):.1f}; '
    f'Test 1 p = {mannwhitneyu(vA, vMA, alternative="less").pvalue:.3f}, '
    f'Test 2 p = {mannwhitneyu(vA, vY, alternative="greater").pvalue:.3f}')
say(f'Fraction with v_tan > 50 km/s: candidates {(vC > 50).mean():.2f}, matched {(vMC > 50).mean():.2f}, '
    f'young reference {(vY > 50).mean():.2f}')
mf = ALL.loc[C_ids, 'MF']; med = mf.median()
say(f'Split at median M_FUV {med:.2f}: brighter far-UV {v.loc[mf[mf <= med].index].median():.1f} (n={int((mf <= med).sum())}), '
    f'fainter {v.loc[mf[mf > med].index].median():.1f} (n={int((mf > med).sum())})')
say(f'Star 3418638116139935360: v_tan {v.loc[3418638116139935360]:.1f} km/s')

# per-star output, same layout as nb15_vtan_v1.csv
rows = [(cid, 'candidate', None) for cid in C_ids] + [(cid, 'young_ref', None) for cid in Y_ids]
rows += [(m, 'matched_to_candidate', t) for t, ms in mC.items() for m in ms]
rows += [(m, 'matched_to_young_ref', t) for t, ms in mY.items() for m in ms]
out = pd.DataFrame(rows, columns=['source_id', 'role', 'matched_to'])
out = out.join(ALL[['grp', 'dist_pc', 'phot_g_mean_mag', 'l', 'b', 'vtan']], on='source_id')
out['matched_to'] = out['matched_to'].astype('Int64'); out['vtan'] = out['vtan'].round(2)
out[['source_id', 'grp', 'dist_pc', 'phot_g_mean_mag', 'l', 'b', 'vtan', 'role', 'matched_to']].to_csv(
    os.path.join(OUT_DIR, 'nb15_vtan_rebuilt.csv'), index=False)
open(os.path.join(OUT_DIR, 'nb15_results_rebuilt.txt'), 'w').write('\n'.join(log) + '\n')
