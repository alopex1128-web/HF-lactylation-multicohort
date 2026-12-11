# ==============================================================================
# 13_strict_ld_clumping.py | Strict-linkage-disequilibrium clumping of the instruments of the five nominally significant genes (r2 < 0.001, ranked by exposure P value)
# Part of the re-check analysis of the manuscript (December 2026).
# Provenance: Taken unchanged from the authors' earlier supplementary code package. The fixed-effect baseline estimates of all 26 genes in Table S16 come from the Mendelian randomization script of the main pipeline (M6).
# Inputs: inputs/S10_MR_instruments.csv; pairwise r2 from the Ensembl REST API (1000 Genomes phase 3, EUR)
# Outputs: output/: strictLD_clumping_log.txt, strictLD_pairwise_r2.json (Table S16, strict-clumping columns)
# Runtime: 1 min; internet access required: Yes
# Comments and console messages are in English. The analysis code is the version that produced the outputs; only comments and message texts were translated.
# ==============================================================================
# ==============================================================================
# Strict-LD clumping sensitivity for the five nominally significant MR genes
# (Supplementary Table S16). Greedy clumping at r2 < 0.001, ranked by the
# EXPOSURE eQTL p-value (no outcome information in instrument selection).
# Pairwise LD r2 via Ensembl REST (1000 Genomes phase-3 EUR).
# Input : S10_MR_instruments.csv (per-variant exposure/outcome effects)
# Output: strictLD_clumping_log.txt, strictLD_pairwise_r2.json
# Note  : strictLD_clumping_log.txt in this folder is the verbatim console
#         output of THIS script version (cache hits make it deterministic).
# ==============================================================================
import csv, json, time, os, urllib.request
from scipy import stats

IN_FILE = 'S10_MR_instruments.csv'
R2_MAX = 0.001
GENES = ['SOD1', 'H2AZ1', 'ACAT2', 'LDHB', 'EIF4G1']

inst = {}
with open(IN_FILE) as f:
    rows = list(csv.reader(f))
hdr = rows[3]
idx = {c: i for i, c in enumerate(hdr)}
for r in rows[4:]:
    if len(r) <= max(idx.values()) or not r[0].strip():
        continue
    be, se = float(r[idx['beta_e']]), float(r[idx['se_e']])
    inst.setdefault(r[idx['gene']], []).append(
        {'rsid': r[idx['rsid']], 'p_e': 2 * stats.norm.sf(abs(be / se))})

cache = {}
if os.path.exists('strictLD_pairwise_r2.json'):
    cache = json.load(open('strictLD_pairwise_r2.json'))

def ld_pair(rs1, rs2):
    key = '|'.join(sorted([rs1, rs2]))
    if key in cache:
        return cache[key]
    url = (f'https://rest.ensembl.org/ld/human/pairwise/{rs1}/{rs2}'
           '?population=1000GENOMES:phase_3:EUR;content-type=application/json')
    req = urllib.request.Request(url, headers={'Content-Type': 'application/json'})
    for _ in range(3):
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read())
            vals = [float(d['r2']) for d in data if d.get('r2') is not None]
            if not vals:
                raise RuntimeError(
                    f'Ensembl returned no r2 for {rs1}/{rs2} '
                    f'(payload: {str(data)[:200]}) - refusing to score as r2=0')
            r2 = max(vals)
            cache[key] = r2
            json.dump(cache, open('strictLD_pairwise_r2.tmp', 'w'))
            os.replace('strictLD_pairwise_r2.tmp', 'strictLD_pairwise_r2.json')
            time.sleep(0.25)
            return r2
        except Exception:
            time.sleep(3)
    raise RuntimeError(f'LD query failed for {rs1}/{rs2} after 3 attempts - refusing to treat unknown r2 as clumpable')

lines = ['Strict-LD clumping log (r2 < 0.001, greedy, ranked by exposure eQTL p-value; outcome-blind)',
         'Pairwise LD r2 from Ensembl REST 1000 Genomes phase-3 EUR (archived in strictLD_pairwise_r2.json)', '']
for g in GENES:
    d = sorted(inst[g], key=lambda x: x['p_e'])
    lines.append(f'== {g} ({len(d)} candidate instruments, ranked by exposure eQTL P) ==')
    kept = []
    for i, s in enumerate(d):
        pruned_by = None; vs = []
        for k in kept:
            r2 = ld_pair(s['rsid'], k['rsid'])   # raises on query failure
            if r2 > R2_MAX:
                pruned_by = k['rsid']; vs.append(f'{k["rsid"]}: r2={r2:.4f}')
            else:
                vs.append(f'{k["rsid"]}: r2={r2:.4f}')
        if pruned_by:
            lines.append(f'  [{i+1}] {s["rsid"]} (P_e={s["p_e"]:.3g}) -- pruned (proxy of {pruned_by})')
        else:
            kept.append(s)
            lines.append(f'  [{i+1}] {s["rsid"]} (P_e={s["p_e"]:.3g}) -- RETAINED'
                         + ('; vs prior kept: ' + '; '.join(vs) if vs else ''))
    lines.append('  -> final IV set: ' + ', '.join(s['rsid'] for s in kept))
    lines.append('')
open('strictLD_clumping_log.txt', 'w').write('\n'.join(lines))
print('\n'.join(lines))

if __name__ == '__main__':
    pass  # module-level code already runs the clumping and writes the log
