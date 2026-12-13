"""Bind the nine new rank-six r=3 certificates to the exact M8 obligations.

Rechecks every file hash and each original selected minor.  It does not
claim completion of the 68-obligation rank-six list.
"""
import json
from pathlib import Path

from flag_audit_positive_F_certificate import sha, original_minor


def main():
    obligation_path=Path('flag_induction_support_v1_checks.json')
    obligations=json.loads(obligation_path.read_text())['n6_positive_HH_checks_for_M8']
    allowed={(x['n'],x['k'],tuple(x['highest_weight']),x['r'],x['s']) for x in obligations}
    rows=[]
    for s in range(5,14):
        path=Path('flag_audit_sl6_2theta_r3_s%d.json'%s)
        record=json.loads(path.read_text())
        key=(record['n'],record['positive_HH_degree'],
             tuple(record['highest_weight_parameter']),record['r'],record['s'])
        assert key in allowed
        assert record['status']=='CERTIFIED_VANISHING'
        assert record['rational_cohomology_vanishes']
        assert record['cohomology_dimension_upper_bound']==0
        for name,digest in record['source_sha256'].items():assert sha(name)==digest
        assert sha(record['operator_cache'])==record['operator_cache_sha256']
        assert sha(record['operator_audit_path'])==record['operator_audit_sha256']
        basis=record['basis_artifact'];assert sha(basis['path'])==basis['sha256']
        ranks=[];determinants=[]
        for kind in ('incoming','outgoing'):
            differential=record['differentials'][kind]
            artifact=differential['artifact']
            assert sha(artifact['path'])==artifact['sha256']
            witness=differential['original_minor']
            checked=original_minor(artifact['path'],witness['original_rows'],
                                   witness['original_columns'],witness['prime'])
            assert checked['determinant_mod_p']==witness['determinant_mod_p']
            assert checked['minor_size']==differential['modular_rank']
            ranks.append(differential['modular_rank'])
            determinants.append(checked['determinant_mod_p'])
        assert sum(ranks)==record['chain_dimensions'][1]
        rows.append({'r':3,'s':s,'F_degree':record['cohomological_degree'],
                     'chain_dimensions':record['chain_dimensions'],
                     'modular_ranks':ranks,'prime':1009,
                     'original_minor_determinants_mod_p':determinants,
                     'certificate':str(path),'certificate_sha256':sha(path)})
    result={'status':'PASS','n':6,'positive_HH_degree':2,
            'highest_weight_parameter':[2,0,0,0,0,-2],
            'completed_obligations':len(rows),'all_rank6_obligations':len(allowed),
            'remaining_obligations':len(allowed)-len(rows),
            'rank8_center_invariance_claimed':False,
            'scope':'The r=3, s=5..13, highest-label 2theta part of the conditional M8 list only',
            'obligations_path':str(obligation_path),
            'obligations_sha256':sha(obligation_path),
            'source_sha256':{name:sha(name) for name in
                             ('flag_audit_summarize_n6_r3.py',
                              'flag_audit_positive_F_certificate.py',
                              'flag_audit_positive_F.py')},
            'all_original_minors_reverified':True,'cases':rows}
    Path('flag_audit_sl6_r3_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
