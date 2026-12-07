"""Scar state by search radius and two details of the overlay with the landslide geologically sensitive areas (2018-2025, broadleaf).
1. Bare against revegetated landslide scars with search radii of 0, 50 and 100 m. The models of stage s9 for the radii of 0 and 100 m
   (section S2 of an27_main.py, bootstrap labels 'sens:r0:<range>' and 'sens:r100:<range>') and the main model (section S1, label
   'main:<range>') are refitted with the event-level bootstrap of lib27.py (2,000 replicates, one random stream per bootstrap label).
   The registered odds ratios and intervals (registers/main27_v5.json) must be reproduced, and the ratio of class 2 to class 1 is the
   difference of the two coefficients in every replicate (the rule of 'bare_vs_scar' in section S1).
2. Class 1 cases inside and outside the inventory polygons (the point inside the polygon, search radius 0 m).
3. Legacy cases outside the sensitive areas on all slopes under the definitions shared by the two periods (as stage s10), with the
   component 'scar newer than the zone plan' split into its two conditions: a newer inventory scar within 50 m, or a newer scar polygon
   that contains the point.
4. Cases and controls by phase of the zone plans (plans of 2014-2016 and plans of 2021-2025).
Writes scar_state_zoning_v1.json."""
import json, math, os, sys, time
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
H = '@WORK@'
sys.path.insert(0, os.path.join(H, 'v27', 'code'))
T0 = time.time()
def say(*a): print(f'[{time.time() - T0:7.1f}s]', *a, flush=True)
NS = {'__name__': 'lib27_s12'}
exec(compile(open(os.path.join(H, 'v27', 'code', 'lib27.py'), encoding='utf-8').read(), 'lib27', 'exec'), NS)
_M = open(os.path.join(H, 'v27', 'code', 'an27_main.py'), encoding='utf-8').read(); _a, _b = _M.index('def close('), _M.index('def s0():')
NS.update({'DOBOOT': True, 'math': math}); exec(compile(_M[_a:_b], 'an27_main_helpers', 'exec'), NS)     # MM, comb, strip, classes_from, set_classes
REG = json.load(open(os.path.join(H, 'reference', 'main27_v5.json'), encoding='utf-8'))
E = NS['load_event']('v5'); B = E[E.ft == NS['BRO']].copy(); RNG = NS['RNG']; MM, comb, strip, cf, sc = NS['MM'], NS['comb'], NS['strip'], NS['classes_from'], NS['set_classes']
def same(a, b, path=''):
    if isinstance(a, dict):
        assert set(a) == set(b), (path, sorted(set(a) ^ set(b))); [same(a[k], b[k], f'{path}/{k}') for k in a]
    elif isinstance(a, (list, tuple)):
        assert len(a) == len(b), path; [same(x, y, f'{path}[{i}]') for i, (x, y) in enumerate(zip(a, b))]
    elif isinstance(a, float) or isinstance(b, float):
        assert abs(a - b) <= 1e-9 * max(1.0, abs(a), abs(b)), (path, a, b)
    else: assert a == b, (path, a, b)
    return True
R = {'script': 'scar_state_zoning.py', 'bare_vs_revegetated': {}, 'validation': {}}
# 1. ratio of class 2 to class 1 by search radius
for rg, sel in RNG.items():
    d0 = sel(B)
    rows = {'0m': (sc(d0, cf(d0.class1_0m.values, d0.bare_at_cutoff_0m.values, d0.lt_detected.values)), f'sens:r0:{rg}', ('S2', 'radius0')),
            '100m': (sc(d0, cf(d0.class1_100m.values, d0.bare_at_cutoff_50m.values, d0.lt_detected.values)), f'sens:r100:{rg}', ('S2', 'radius100')),
            '50m': (d0, f'main:{rg}', ('S1', None))}
    out = {}
    for rad, (d, lab, (sec, key)) in rows.items():
        o = MM(d, ['sc1', 'sc2', 'sc3'], lab); bv = comb(o, {'sc2': 1, 'sc1': -1}); s_ = NS['clean'](strip(o))
        reg = REG[sec][rg]['classes'] if sec == 'S1' else REG[sec][key][rg]
        R['validation'][f'{rad}:{rg}_equals_register'] = same({k: v for k, v in reg.items() if k != 'bare_vs_scar'}, s_)
        if sec == 'S1': R['validation'][f'{rad}:{rg}_bare_vs_scar_equals_register'] = same(reg['bare_vs_scar'], NS['clean'](bv))
        dd = o['_m'][2]; ca = dd[dd.case == 1]; co = dd[dd.case == 0]
        out[rad] = {'OR_sc1': s_['OR']['sc1']['OR'], 'OR_sc2': s_['OR']['sc2']['OR'], 'bare_vs_revegetated': NS['clean'](bv), 'boot': s_['boot'],
                    'cases_sc1': int(ca.sc1.sum()), 'cases_sc2': int(ca.sc2.sum()), 'control_rows_sc1': int(co.sc1.sum()), 'control_rows_sc2': int(co.sc2.sum())}
        say(rg, rad, round(bv['OR'], 4), [round(x, 4) for x in bv['ci_boot']], 'reproduced')
    R['bare_vs_revegetated'][rg] = out
# 2. class 1 cases inside and outside the inventory polygons
R['class1_polygon'] = {}
for rg, sel in RNG.items():
    d, _ = NS['drop_uninf'](sel(B)); ca = d[(d.case == 1) & (d.site_class4 == 1)]; co = d[(d.case == 0) & (d.site_class4 == 1)]
    R['class1_polygon'][rg] = {'cases': int(len(ca)), 'cases_inside_polygon': int((ca.class1_0m == 1).sum()), 'cases_outside_polygon': int((ca.class1_0m == 0).sum()),
                               'control_rows': int(len(co)), 'control_rows_inside_polygon': int((co.class1_0m == 1).sum())}
say('class 1', R['class1_polygon'])
# 3 and 4. geologically sensitive areas, all slopes (code of stage s10)
Z = pd.read_csv(os.path.join(H, 'g5', 'zoning_out_v1.csv'), dtype={'uid': str}); GAP = json.load(open(os.path.join(H, 'reference', 'gsa_gap_register_v2.json'), encoding='utf-8'))
M = B.copy(); M['R1'] = (M.class1_50m == 1).astype(int); M['R3'] = ((M.lt_detected == 1) & (M.R1 == 0)).astype(int); M['legacy_s'] = ((M.R1 == 1) | (M.R3 == 1)).astype(int)
M = M.merge(Z, on='uid', how='left'); M['zin'] = M.gsmma_inside.fillna(0).astype(int)
L = M[M.slope >= 0].copy()
P = pd.concat([M[['uid', 'x', 'y']], pd.read_csv(NS['REPS']['v1'], usecols=['uid', 'x', 'y'], low_memory=False)]).drop_duplicates('uid').merge(Z, on='uid', how='inner')
ins = P[P.gsmma_inside == 1].dropna(subset=['gsmma_zone']); tree = cKDTree(ins[['x', 'y']].values); dist, j = tree.query(L[['x', 'y']].values)
L['zone'] = np.where(L.zin == 1, L.gsmma_zone, ins.gsmma_zone.values[j]); plan = {z: pd.Timestamp(v['plan_date']) for z, v in GAP['zones'].items()}
L['plan_date'] = L.zone.map(plan); assert L.plan_date.notna().all()
L['phase'] = np.where(L.plan_date < pd.Timestamp('2018-01-01'), 'plan_2014_2016', 'plan_2021_2025')
for col in ('scar_50m_first_after', 'scar_0m_first_after'): L[col] = pd.to_datetime(L[col])
cl = L[(L.case == 1) & (L.legacy_s == 1)].copy(); out = cl[cl.zin == 0].copy()
n50 = out.scar_50m_first_after > out.plan_date; n0 = (out.class1_0m == 1) & (out.scar_0m_first_after > out.plan_date)
gap = np.select([out.R3 == 1, n50 | n0, out.class1_0m == 1], ['disturbance_without_catalogue_scar', 'scar_newer_than_zone_plan', 'older_scar_polygon_contains_point'], 'older_scar_within_50m_polygon_not_containing_point')
comp = {k_: int(v) for k_, v in pd.Series(gap).value_counts().items()}
R['gsa_components'] = {'legacy_cases_outside': int(len(out)), 'by_component': comp,
                       'newer_all_scars_within_50m': int(((out.R3 == 0) & n50).sum()),
                       'newer_scars_containing_point_only': int(((out.R3 == 0) & ~n50 & n0).sum()),
                       'newer_scars_containing_point_and_within_50m': int(((out.R3 == 0) & n50 & n0).sum()),
                       'newer_scars_containing_point_any': int(((out.R3 == 0) & n0).sum()),
                       'newer_within_50m_not_containing_point': int(((out.R3 == 0) & n50 & (out.class1_0m == 0)).sum())}
assert R['gsa_components']['newer_all_scars_within_50m'] + R['gsa_components']['newer_scars_containing_point_only'] == comp['scar_newer_than_zone_plan']
cov = {}
for ph, g in L.groupby('phase'):
    kk = g[g.case == 1]; ct = g[g.case == 0]
    cov[ph] = {'cases': int(len(kk)), 'cases_inside': int(kk.zin.sum()), 'control_rows': int(len(ct)), 'control_rows_inside': int(ct.zin.sum()), 'zones': int(g.zone.nunique())}
R['coverage_by_phase'] = cov
R['coverage_all'] = {'cases': int((L.case == 1).sum()), 'cases_inside': int(L[L.case == 1].zin.sum()), 'control_rows': int((L.case == 0).sum()), 'control_rows_inside': int(L[L.case == 0].zin.sum())}
say('overlay', R['gsa_components'], cov)
os.makedirs(os.path.join(H, 'v27', 'an'), exist_ok=True)
json.dump(R, open(os.path.join(H, 'v27', 'an', 'scar_state_zoning_v1.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1); say('written scar_state_zoning_v1.json')
