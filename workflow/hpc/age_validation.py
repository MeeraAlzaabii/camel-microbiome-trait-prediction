#!/usr/bin/env python
"""FCMP age-model validation on reprocessed XTree tables.
Reuses the project notebook's feature construction, models and herd-held-out CV (camel_microbiome_prediction.ipynb).
modes: published = reproduce the notebook's age scores from the authors' published tables (code check)
       full      = published + every reprocessed table found in fcmp_run/out (A = reads as deposited, B = fastp + host removal)"""
import re, json, glob, argparse, warnings, traceback
from pathlib import Path
import numpy as np, pandas as pd, sklearn
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import r2_score, mean_absolute_error, roc_auc_score
warnings.filterwarnings('ignore')
ap = argparse.ArgumentParser(); ap.add_argument('--mode', default='published'); ap.add_argument('--out', default=None)
args = ap.parse_args()
REF = Path('/home/meera.alzaabi/claude-science-jobs/fcmp_ref'); RUN = Path('/home/meera.alzaabi/claude-science-jobs/fcmp_run')
OUT = Path(args.out or RUN / 'analysis' / args.mode); OUT.mkdir(parents=True, exist_ok=True)
SEED, N_SPLITS, N_TREES = 20260926, 5, 200
print('scikit-learn', sklearn.__version__, '| mode', args.mode, flush=True)
assert tuple(int(v) for v in re.findall(r'\d+', sklearn.__version__)[:2]) >= (1, 6), 'need scikit-learn >= 1.6 for shuffled GroupKFold'

rt = lambda p, **kw: pd.read_csv(p, sep='\t', **kw)
meta = rt(REF / 'Metadata_V2_GAA_FM.tsv').set_index('Camel_ID')
xp = rt(REF / 'CamCovs.tsv', index_col=0); bp = rt(REF / 'CamBCovs.tsv', index_col=0)
q = rt(REF / 'prokaryote_summary.csv', index_col=0); q.index = q.index.str.replace(r'\.fa$', '', regex=True)
genmap = {}
for line in (REF / 'genera_maybe_K2837.reps').read_text().splitlines():
    mem = [re.sub(r'\.fa(\.gz)?$', '', m.strip()) for m in line.strip().split('\t') if m.strip()]
    for m in mem: genmap[m] = mem[0]
assert set(q.index) == set(xp.index) == set(bp.index) == set(genmap), 'MAG names differ between tables'
assert set(meta.index) == set(xp.columns), 'camel IDs differ'
xp = xp.loc[q.index, meta.index].astype(float); bp = bp.loc[q.index, meta.index].astype(float)
labels = []
for gid, ls in q.classification.fillna('Unclassified').str.split(';').items():
    z = next((v[3:] for v in ls if v.startswith('g__')), '')
    labels.append(z if z else 'FCMP_cluster:' + genmap[gid])
q['genus'] = labels
age = meta['Age_y'].astype(float); herd = meta['Herd_ID']
calf = age.idxmin(); print('camels', len(meta), 'herds', herd.nunique(), '| youngest', calf, age[calf], flush=True)

def genus_profile(x, b, thr):
    f = x if not thr else x.where(b >= thr, 0)
    if (f.sum() <= 0).any(): return None
    return f.groupby(q.genus).sum().div(f.sum(), axis=1).T

def features(train, test):                      # identical to the notebook
    keep = (train > 0).mean(axis=0) >= .1
    tr = train.loc[:, keep].to_numpy(); te = test.loc[:, keep].to_numpy()
    pseudo = tr[tr > 0].min() / 2
    tr = np.log(tr + pseudo); te = np.log(te + pseudo)
    tr -= tr.mean(axis=1, keepdims=True); te -= te.mean(axis=1, keepdims=True)
    sc = StandardScaler(); return sc.fit_transform(tr), sc.transform(te), int(keep.sum())

def estimator(kind, seed):
    return Ridge(alpha=10) if kind == 'linear' else RandomForestRegressor(n_estimators=N_TREES, min_samples_leaf=3, max_features='sqrt', random_state=seed, n_jobs=1)

def cv_age(g, ids, n_rep):
    y = age[ids].to_numpy(); gr = herd[ids].to_numpy(); rows = []
    for rep in range(n_rep):
        for tr, te in GroupKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED + rep).split(ids, y, gr):
            A, B, nf = features(g.loc[ids[tr]], g.loc[ids[te]])
            for kind in ('linear', 'random_forest'):
                p = estimator(kind, SEED + rep).fit(A, y[tr]).predict(B)
                rows += [(kind, rep, ids[j], v) for j, v in zip(te, p)]
            rows += [('baseline', rep, ids[j], y[tr].mean()) for j in te]
    d = pd.DataFrame(rows, columns=['model', 'repeat', 'Camel_ID', 'predicted'])
    return d.groupby(['model', 'Camel_ID'], as_index=False).predicted.mean()

def metrics(avg, ids, source, thr, n_rep, g):
    out, y_all = [], age[ids]
    rng = np.random.default_rng(SEED)
    for kind, z in avg.groupby('model'):
        z = z.set_index('Camel_ID').loc[ids]; y = y_all.to_numpy(); p = z.predicted.to_numpy(); gr = herd[ids].to_numpy()
        hs = np.unique(gr); idx = {h: np.flatnonzero(gr == h) for h in hs}; boot = []
        for _ in range(1000):
            ix = np.concatenate([idx[h] for h in rng.choice(hs, len(hs), replace=True)])
            if np.unique(y[ix]).size > 1: boot.append(r2_score(y[ix], p[ix]))
        ad = y >= 3; rho = spearmanr(y[ad], p[ad]) if kind != 'baseline' else (np.nan, np.nan)
        ids_nc = ids[ids != calf]; r2nc = np.nan
        if kind != 'baseline':
            a2 = cv_age(g, ids_nc, n_rep); z2 = a2[a2.model == kind].set_index('Camel_ID').loc[ids_nc]
            r2nc = r2_score(age[ids_nc], z2.predicted)
        out.append(dict(source=source, threshold=thr or 'none', n_repeats=n_rep, model=kind, n=len(y), R2=r2_score(y, p),
                        R2_ci_low=np.quantile(boot, .025), R2_ci_high=np.quantile(boot, .975), MAE=mean_absolute_error(y, p),
                        MAE_adults=mean_absolute_error(y[ad], p[ad]), MAE_juveniles=mean_absolute_error(y[~ad], p[~ad]),
                        AUC_juvenile_vs_adult=(roc_auc_score(~ad, -p) if kind != 'baseline' else np.nan),
                        adult_only_spearman=rho[0], adult_only_p=rho[1], R2_without_calf=r2nc))
    return out

sources = {'published': (xp, bp)}
def load_cov(cond, db):
    xm = pd.DataFrame(0.0, index=q.index, columns=meta.index); bm = xm.copy(); have = []
    for s in meta.index:
        f = RUN / 'out' / s / f'{cond}.{db}.cov'
        if not f.exists() or not (RUN / 'out' / s / 'DONE').exists(): continue
        t = rt(f, index_col=0); assert {'XCov_adamantium', 'Adamantium_prop'} <= set(t.columns), list(t.columns)
        ok = t.index.intersection(xm.index)
        xm.loc[ok, s] = t.loc[ok, 'XCov_adamantium'].astype(float); bm.loc[ok, s] = t.loc[ok, 'Adamantium_prop'].astype(float); have.append(s)
    return xm, bm, have
completed = {}
if args.mode == 'full':
    for cond in ('A', 'B'):
        for db in ('k29c2', 'k29c0'):
            xm, bm, have = load_cov(cond, db); print(cond, db, 'samples available:', len(have), flush=True)
            if have:
                sources[f'{cond}_{db}'] = (xm, bm); completed[f'{cond}_{db}'] = have

# ---- 1. age prediction ---------------------------------------------------------------
res = []
for src_name, (x, b) in sources.items():
    ids_ok = pd.Index(completed.get(src_name, list(meta.index)))
    if len(ids_ok) < len(meta): print('skip CV for', src_name, '- only', len(ids_ok), 'samples'); continue
    for thr in (None, .25, .5):
        try:
            g = genus_profile(x, b, thr)
            if g is None: print('skip', src_name, thr, 'a camel has zero depth'); continue
            ids = meta.index[age.notna()]
            for n_rep in (3, 10):
                res += metrics(cv_age(g, ids, n_rep), ids, src_name, thr, n_rep, g)
            print('done', src_name, thr, flush=True)
        except Exception: traceback.print_exc()
age_m = pd.DataFrame(res); age_m.to_csv(OUT / 'age_metrics.tsv', sep='\t', index=False)
if len(age_m):
    pub = age_m[(age_m.source == 'published') & (age_m.threshold == 'none') & (age_m.n_repeats == 3)].set_index('model').R2
    ref = {'linear': .212, 'random_forest': .234}
    print('\nREPRODUCTION CHECK (published tables, 3 repeats) vs notebook report:')
    for k, v in ref.items(): print(f'  {k}: this run {pub.get(k, np.nan):.3f} | notebook {v:.3f} | diff {pub.get(k, np.nan) - v:+.3f}')

# ---- 2. concordance with the published tables, richness ---------------------------------
if args.mode == 'full':
    conc, gen_rows = [], []
    for name in [s for s in sources if s != 'published']:
        xm, bm = sources[name]
        for s in completed[name]:
            a, c = xp[s].to_numpy(), xm[s].to_numpy(); both = (a > 0) & (c > 0)
            pa, pm = (bp[s] >= .25).to_numpy(), (bm[s] >= .25).to_numpy()
            conc.append(dict(source=name, Camel_ID=s, spearman_all=spearmanr(a, c)[0], n_detected_both=int(both.sum()),
                             pearson_log10_both=np.corrcoef(np.log10(a[both] / a.sum()), np.log10(c[both] / c.sum()))[0, 1] if both.sum() > 3 else np.nan,
                             depth_ratio_mine_over_pub=c.sum() / a.sum(),
                             presence25_jaccard=(pa & pm).sum() / max((pa | pm).sum(), 1),
                             richness25_pub=int(pa.sum()), richness25_mine=int(pm.sum()),
                             richness50_pub=int((bp[s] >= .5).sum()), richness50_mine=int((bm[s] >= .5).sum())))
        have = completed[name]
        if len(have) >= 10:
            A, C = xp[have].to_numpy(), xm[have].to_numpy(); rr = []
            for i in range(A.shape[0]):
                if (A[i] > 0).sum() >= 10 and (C[i] > 0).sum() >= 10: rr.append(spearmanr(A[i], C[i])[0])
            gen_rows.append(dict(source=name, n_genomes=len(rr), median_rho=np.median(rr), q25=np.quantile(rr, .25), q75=np.quantile(rr, .75)))
    pd.DataFrame(conc).to_csv(OUT / 'concordance_per_sample.tsv', sep='\t', index=False)
    pd.DataFrame(gen_rows).to_csv(OUT / 'concordance_per_genome_summary.tsv', sep='\t', index=False); print(pd.DataFrame(gen_rows))
    summ = pd.DataFrame(conc).groupby('source').agg(['median', 'min', 'max']).round(3); summ.to_csv(OUT / 'concordance_summary.tsv', sep='\t')
    print('\nCONCORDANCE vs published (median across samples):'); print(pd.DataFrame(conc).groupby('source')[['spearman_all', 'pearson_log10_both', 'depth_ratio_mine_over_pub', 'presence25_jaccard']].median().round(3))

    # ---- 3. per-sample QC and host fraction ----------------------------------------------
    qc = []
    for s in meta.index:
        d = RUN / 'out' / s
        if not (d / 'DONE').exists(): continue
        r = dict(Camel_ID=s)
        try:
            j = json.load(open(d / 'fastp.json')); sb, sa = j['summary']['before_filtering'], j['summary']['after_filtering']
            fr = j['filtering_result']; r.update(pairs_raw=sb['total_reads'] // 2, pairs_after_fastp=sa['total_reads'] // 2, q30_before=sb['q30_rate'], q30_after=sa['q30_rate'],
                       adapter_trimmed_reads=j.get('adapter_cutting', {}).get('adapter_trimmed_reads'), low_quality=fr['low_quality_reads'], too_short=fr['too_short_reads'],
                       low_complexity=fr['low_complexity_reads'], dup_rate=j.get('duplication', {}).get('rate'))
        except Exception as e: r['fastp_error'] = str(e)[:80]
        try:
            t = (d / 'bowtie2_host.log').read_text(); r['bowtie2_overall_alignment_rate_pct'] = float(re.search(r'([\d.]+)% overall alignment rate', t).group(1))
            nh = int(pd.read_csv(d / 'seqkit_hostdepleted_R1.tsv', sep='\t').num_seqs.iloc[0]); r['pairs_host_depleted'] = nh
            r['host_pairs_removed_frac'] = 1 - nh / r['pairs_after_fastp']
        except Exception as e: r['host_error'] = str(e)[:80]
        try:
            r['quality_symbols_first_5000_reads'] = int((d / 'quality_symbols.txt').read_text().strip())
            tm = pd.read_csv(d / 'timing.tsv', sep='\t', header=None, names=['stage', 't']); r['wall_minutes'] = (tm.t.iloc[-1] - tm.t.iloc[0]) / 60
        except Exception: pass
        qc.append(r)
    pd.DataFrame(qc).to_csv(OUT / 'qc_per_sample.tsv', sep='\t', index=False)
    print('\nQC rows:', len(qc))
print('\nDONE', flush=True)
