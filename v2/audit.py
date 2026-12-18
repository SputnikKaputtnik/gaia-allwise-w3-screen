"""Offline release checks. No external files required."""
from pathlib import Path
import numpy as np,csv,hashlib
from collections import Counter
root=Path(__file__).resolve().parent
def read(n):
 with (root/(n+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def audit():
 assert hashlib.sha256((root/'selection.csv').read_bytes()).hexdigest()=='cf76f1b4c0b44f2dfe1946896d7cf96cb753606f939de446df12e5ab47417a03'
 sample={r['source_id'] for r in read('sample')}
 assert len(sample)==160 and sample=={r['source_id'] for r in read('selection')}
 assert sample.isdisjoint(r['source_id'] for r in read('reference'))
 rows=read('validation')
 originals={r['gaia']:r for r in rows if r['arcsec']=='0'}
 assert len(originals)==160 and set(originals)==sample
 assert len(set((r['gaia'],r['arcsec'],r['orientation']) for r in rows))==len(rows)
 for r in rows:
  a,b,c=[int(r[j]) for j in ('legacy','core','combined')]
  assert c==(1 if 1 in (a,b) else min(a,b))
  if b!=-1:assert b==int(float(r['score'])>2.541440495142383)
 clean=sorted(k for k in sample if originals[k]['combined']=='0')
 assert len(rows)==160+16*len(clean)
 rng=np.random.default_rng(20261218)
 lines=['# Validation on new stars','','Codes in validation.csv are 1 for an alert, 0 for no alert and −1 for inconclusive. The 160 stars are distinct from the W4 development fields. Unchanged images have no verified truth labels.','','| Input | Images | Legacy alerts / open | Core alerts / open | Combined alerts / open |','|---|---:|---:|---:|---:|']
 notes=[]
 for d in ('0','3','5'):
  sub=[r for r in rows if r['arcsec']==d]
  line='| '+('Unchanged' if d=='0' else d+'″')+f' | {len(sub)} |'
  for j in ['legacy','core','combined']:
   c=Counter(r[j] for r in sub)
   line+=f" {c['1']} / {c['-1']} |"
  lines.append(line)
  if d=='0':continue
  assert Counter(r['gaia'] for r in sub)==Counter({k:8 for k in clean})
  gain=np.array([np.mean([int(r['combined']=='1')-int(r['legacy']=='1') for r in sub if r['gaia']==k]) for k in clean])
  low,high=np.percentile(rng.choice(gain,size=(10000,len(gain))).mean(axis=1),[2.5,97.5])
  notes.append(f"{d}″ · Added detections {100*gain.mean():.1f} percentage points (95% star bootstrap {100*low:.1f} to {100*high:.1f}).")
 lines+=['',f'{len(clean)} stars passed both checks on the unchanged image. Each contributed eight angles at each separation. Inconclusive is counted as no detection for this comparison.','']+notes+['','The bootstrap describes sampling variation among the selected fields only. Synthetic equal-flux pairs with a fixed W1 position cannot establish the fraction of true contaminants. Additional alerts on unchanged fields require review.']
 return '\n'.join(lines)+'\n'
if __name__=='__main__':
 print(audit().encode('ascii','replace').decode())
 if (root/'SHA256SUMS').exists():
  for line in (root/'SHA256SUMS').read_text().splitlines():
   sha,name=line.split('  ',1)
   assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
  assert audit()==(root/'VALIDATION.md').read_text(encoding='utf8')
  a=read('followup');s={r['gaia'] for r in a}
  assert len(s)==len(a)==558 and s.isdisjoint(r['source_id'] for r in read('sample'))
  assert all(int(r['red_rounds'])>=2375 and int(r['rounds'])==2500 for r in a)
  b={r['gaia'] for r in a if r['status']=='no_image_alert'}
  assert len(b)==18 and b=={r['gaia'] for r in read('variability')}=={r['gaia'] for r in read('visits')}
  assert sum(int(r['trials']) for r in read('development'))==186575
  alerts={r['gaia'] for r in read('validation') if r['arcsec']=='0' and r['combined']=='1' and r['legacy']!='1'}
  assert len(alerts)==6 and alerts=={r['gaia'] for r in read('review')}=={r['gaia'] for r in read('extra_alerts')}
  assert sorted(int(r['alerts']) for r in read('review'))==[1,2,3,4,7,9]
  print('Integrity and cross-table checks passed')
