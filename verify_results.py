"""Verify the published snapshot and report key counts. Uses only Python's standard library."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import sys

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / 'results'

def verify(ok, message):
    if not ok:
        sys.exit('Check failed: ' + message)

def table(filename):
    with (RESULTS / 'tables' / (filename + '.tsv')).open(encoding='utf-8', newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))

def main():
    hashes = (ROOT / 'SHA256SUMS').read_text(encoding='utf-8').splitlines()
    for row in hashes:
        digest, filename = row.split('  ', 1)
        file = ROOT / filename
        verify(file.is_file() and hashlib.sha256(file.read_bytes()).hexdigest() == digest, filename)
    print(f'Checksums verified for {len(hashes)} files.')
    loci = table('Table_S1_DKD_Loci_Classification')
    verify(len(loci) == 44 and len({r['locus_id'] for r in loci}) == 44, 'loci')
    verify(len(list((RESULTS / 'tables').glob('*.tsv'))) == 20, 'tables')
    for ext in ['png', 'pdf']:
        verify(len(list((RESULTS / 'figures').glob('Fig*.' + ext))) == 4, ext)
    expected = {
        'susie_single_eur_dkd': (44, 4, 4),
        'susiex_trackA': (44, 4, 4),
        'susiex_trackB': (44, 26, 32),
        'susiex_trackB_uacr': (8, 8, 11),
        'susie_dm_egfr': (44, 30, 36),
    }
    for dirname, counts in expected.items():
        runs = sorted((RESULTS / dirname).glob('*.snp'))
        observed = []
        for f in runs:
            lines = f.with_suffix('.summary').read_text().splitlines()[1:]
            n_sets = 0 if lines == ['NULL'] else len(lines) - 1
            membership = f.with_suffix('.cs').read_text().splitlines()
            sizes = Counter(x.split('\t')[0] for x in membership[1:])
            verify(n_sets == len(sizes), f.name)
            for row in lines[1:]:
                idx, n = row.split('\t')[:2]
                verify(sizes[idx] == int(n), f.name)
            observed.append(n_sets)
        verify((len(runs), sum(n > 0 for n in observed), sum(observed)) == counts, dirname)
        print(dirname, 'runs / regions with sets / total sets:', *counts)
    de = table('gse195460_dkd_celltype_de')
    nuclei = table('gse195460_celltype_counts')
    verify(sum(int(x['n_nuclei']) for x in nuclei) == 41146, 'nuclei')
    verify(len(de) == 191 and sum(float(x['fdr']) < .05 for x in de) == 23, 'expression')
    mr = table('kidney_compartment_cismr')
    passing = Counter(x['outcome'] for x in mr if float(x['mr_fdr']) < .05 and x['steiger_correct_dir'] == 'True')
    verify(len(mr) == 135 and passing == {'Clinical_DKD_FinnGen': 10, 'DM_eGFR_CKDGen': 37, 'DM_UACR_CKDGen': 5}, 'cis-MR')
    score = table('dkd_target_scorecard')
    verify(len(score) == 30 and sum(int(x['total_score_max6']) >= 4 for x in score) == 23, 'gene scores')
    print('Snapshot checks passed. These checks do not validate inferential assumptions.')

if __name__ == '__main__':
    main()
