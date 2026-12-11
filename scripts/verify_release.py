#!/usr/bin/env python3
"""Audit published data accounting; optional independent primary-test check with SciPy.
This is not a full rerun of model inference, bootstrap, permutation, clustering or docking.
"""
import csv, json, math, hashlib, argparse
from pathlib import Path
from collections import Counter, defaultdict
ROOT=Path(__file__).resolve().parents[1]
def read(rel):
    with (ROOT/rel).open(newline='', encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def check(cond,msg):
    if not cond: raise RuntimeError(msg)
def yes(x): return str(x).strip().lower() in ('yes','true','1')
def bh(p):
    order=sorted(range(len(p)),key=lambda i:p[i]);q=[1.0]*len(p);v=1.0
    for j in reversed(range(len(p))):
        i=order[j];v=min(v,p[i]*len(p)/(j+1));q[i]=v
    return q

def audit(recompute=False):
    p=read('data/parent_manifest.csv');u=read('data/analysis_units.csv');c=read('chemotypes/chemotype_characterization.csv');a=read('statistics/primary_chemotype_associations.csv');r=read('statistics/robustness_summary.csv');m=read('toxicity/input_manifest.csv');t=read('toxicity/toxicity_predictions_long.csv');md=read('chemotypes/medoids.csv')
    check(len(p)==len({x['parent_id'] for x in p})==2625,'parent count/uniqueness')
    check(len(u)==len({x['tox_id'] for x in u})==len({x['connectivity_key'] for x in u})==1724,'constitutional units')
    ids={x['tox_id']:x for x in u}; cks={x['connectivity_key'] for x in u}
    check({x['connectivity_key'] for x in p}==cks,'parent connectivity bridge')
    primary={x['tox_id'] for x in u if yes(x['primary_universe_member'])}
    check(len(primary)==1723,'primary universe')
    check(len(c)==24 and sum(int(x['member_count']) for x in c)==847,'chemotype size')
    seen=set()
    for x in c:
        members=set(x['member_tox_ids'].split('|'))
        check(len(members)==int(x['member_count']) and not (seen & members),'chemotype count/disjointness')
        check(members=={z['tox_id'] for z in u if z['chemotype_cluster']==x['chemotype_cluster']},'chemotype membership')
        check(x['medoid_tox_id'] in members,'medoid membership');seen |= members
    check(len(md)==24 and {x['tox_id'] for x in md}=={x['medoid_tox_id'] for x in c},'medoids')
    for x in md:
        z=ids[x['tox_id']];check(x['canonical_smiles']==z['canonical_smiles'] and x['connectivity_key']==z['connectivity_key'],'medoid identity')
    check(len(m)==1725 and len({x['input_variant_id'] for x in m})==1725,'model input variants')
    check(len(t)==32775,'prediction rows')
    endpoints={'DILI','AMES','Carcinogens_Lagunin','hERG','LD50_Zhu'}
    pred=defaultdict(dict)
    for x in t:
        if x['model_id']=='admet-ai_v2.0.1' and x['endpoint_id'] in endpoints and x['tox_id'] in primary:
            check(x['execution_status']=='SUCCESS','primary prediction failed')
            d=pred[x['endpoint_id']];check(x['tox_id'] not in d,'duplicate primary prediction');v=float(x['raw_output']);check(math.isfinite(v),'nonfinite score');d[x['tox_id']]=v
    check(set(pred)==endpoints and all(set(v)==primary for v in pred.values()),'primary prediction completeness')
    key=lambda x:(x['endpoint_id'],x['chemotype_cluster'])
    check(len(a)==len(r)==120 and len({key(x) for x in a})==120 and {key(x) for x in a}=={key(x) for x in r},'120-test family')
    q=bh([float(x['p_value']) for x in a]);check(all(math.isclose(v,float(x['q_primary']),rel_tol=1e-9,abs_tol=1e-14) for v,x in zip(q,a)),'BH recomputation')
    sig=[x for x in a if float(x['q_primary'])<.05];check(len(sig)==80,'primary discoveries')
    check(sum(float(x['effect_size'])>0 for x in sig)==47,'positive effects')
    check(sum(float(x['p_perm'])<.05 for x in sig)==63,'nominal permutation support')
    rmap={key(x):x for x in r};phys=over=neighbor=inter=0
    for x in sig:
        z=rmap[key(x)];p0=yes(z['physchem_adjusted_fdr_pass']) and yes(z['physchem_sign_concordant']);o=yes(z['training_overlap_robust']);n=yes(z['cluster_definition_direction_robust']);phys+=p0;over+=o;neighbor+=n;inter+=(p0 and o and n)
    check((phys,over,neighbor,inter)==(52,80,31,22),'robustness counts')
    report={'parent_structures':len(p),'constitutional_units':len(u),'primary_units':len(primary),'chemotypes':len(c),'primary_chemotype_members':len(seen),'model_inputs':len(m),'prediction_rows':len(t),'primary_tests':len(a),'primary_BH_discoveries':len(sig),'positive_effects':47,'negative_effects':33,'nominal_permutation_support':63,'physicochemical_robust':phys,'overlap_robust':over,'neighbor_direction_robust':neighbor,'intersection':inter,'per_endpoint_discoveries':dict(Counter(x['endpoint_id'] for x in sig))}
    if recompute:
        from scipy.stats import mannwhitneyu
        import statistics
        for x in a:
            ep,chem=key(x);inside=[v for k,v in pred[ep].items() if ids[k]['chemotype_cluster']==chem];outside=[v for k,v in pred[ep].items() if ids[k]['chemotype_cluster']!=chem]
            u0,p0=mannwhitneyu(inside,outside,alternative='two-sided',method='asymptotic')
            effect=2*u0/(len(inside)*len(outside))-1
            check(len(inside)==int(x['analyzed_n_cluster']) and len(outside)==int(x['analyzed_n_rest']),'MWU sample sizes')
            check(math.isclose(effect,float(x['effect_size']),abs_tol=1e-10),'MWU effect')
            check(math.isclose(statistics.median(inside)-statistics.median(outside),float(x['median_diff']),abs_tol=1e-10),'median difference')
            check(math.isclose(p0,float(x['p_value']),rel_tol=1e-7,abs_tol=1e-14),'MWU p-value')
        report['independent_primary_MWU_recomputation']='PASS (120 tests)'
    return report

def verify_hashes():
    for line in (ROOT/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
        digest,rel=line.split('  ',1);p=ROOT/rel
        check(p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==digest,'checksum mismatch: '+rel)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--recompute-primary',action='store_true');args=ap.parse_args()
    verify_hashes();print(json.dumps(audit(args.recompute_primary),indent=2,ensure_ascii=False));print('RELEASE_AUDIT_PASS')
