"""Independent V4 table recheck. Only confidence-bound floats allow 1e-12 absolute variation."""
import json,sys
from pathlib import Path
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path('hopids').resolve()
sys.path.insert(0,str(root/'src'))
from markgray.hopID.structural_controls_run import summarize
from markgray.hopID.structural_evaluation import matched_contrast
r=root/'reports/hopID/structural-watermark';count=n=contrasts=0;maximum=0
for p in ['development-v2/controls-challenges.json','validation/controls.json']:
 d=json.load(open(r/p))
 for x in d['rows']:
  assert x['exact']==(x['status']=='read' and x['observed']==x['target'])
 a=summarize(d['rows']);b=d['summaries'];assert len(a)==len(b)
 for x,y in zip(a,b):
  assert x.keys()==y.keys()
  for k in x:
   if x[k]!=y[k]:
    assert k=='conditional_key_draw_upper_95' and abs(x[k]-y[k])<1e-12,(k,x[k],y[k])
    n+=1;maximum=max(maximum,abs(x[k]-y[k]))
 count+=len(d['rows'])
for p in ['benchmark-final.json','validation/benchmark.json']:
 d=json.load(open(r/p))
 for protein in d.get('proteins',d).values():
  for c in protein['contrasts']:
   base=c['contrast'].removeprefix('multihop-minus-')
   group=[x for x in protein['trials'] if all(x[k]==c[k] for k in ['beta','step','budget','sigma'])]
   def sel(m):return [{'pair':x['seed'],'rmsd':x['rmsd'] if x['written'] else None,'max_displacement':x['max_displacement'],'exact':x['exact']} for x in group if x['method']==m]
   q=matched_contrast(sel('multihop'),sel(base),protein['settings']['rmsd_tolerance'],protein['settings']['maximum_tolerance'])
   assert json.loads(json.dumps(q))=={k:c[k] for k in q}
   contrasts+=1
print(json.dumps(dict(control_rows=count,contrast_rows=contrasts,confidence_bound_float_differences=n,maximum_absolute_difference=maximum,status='matched with 1e-12 numerical tolerance for confidence bounds only'),indent=2))
