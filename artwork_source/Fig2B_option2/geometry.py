from pathlib import Path
import sys,json,os, numpy as np
ROOT=Path.cwd();base=Path(os.environ.get('HOPIDS_ROOT','hopids')).resolve();sys.path.insert(0,str(base/'src'))
from markgray.hopID.structural_watermark import load_structure
from markgray.hopID.structural_protocol import ProtocolConfig,channels
R=base/'reports/hopID/structural-watermark/development-final';data=json.load(open(R/'development.json'))
o=load_structure(base/data['panel']['1HRC']['source']);h=load_structure(R/'marked/1HRC/multihop/H.cif')
P={a.key:np.array(a.xyz) for a in o.atoms};PH={a.key:np.array(a.xyz) for a in h.atoms}
ch=channels(o,bytes.fromhex(data['key_hex']),ProtocolConfig(**data['config']).site_policy)[6]
g=json.load(open(Path(__file__).resolve().parent.parent/'Fig2B_geometry.json'))
B=np.array(g['view_basis']);d=P[ch.donor]
# Use actual complete heavy-atom backbone of the three residues, with Thr19 sidechain.
# Adjacent side chains are omitted from the display for visual focus, not from the model.
ats=[a for a in o.atoms if a.polymer and a.key.chain=='A' and a.key.seq in (18,19,20) and (a.key.name in ('N','CA','C','O') or a.key.seq==19)]
def project(x):return ((x-d)@B).tolist()
nodes=[]
for a in ats:
 nodes.append(dict(seq=a.key.seq,name=a.key.name,element=a.element,original=project(P[a.key]),marked=project(PH[a.key])))
bonds=[]
for i,a in enumerate(ats):
 for j,b in enumerate(ats[i+1:],i+1):
  dist=np.linalg.norm(P[a.key]-P[b.key]); same=a.key.seq==b.key.seq
  peptide=(a.key.seq+1==b.key.seq and a.key.name=='C' and b.key.name=='N') or (b.key.seq+1==a.key.seq and b.key.name=='C' and a.key.name=='N')
  if (same or peptide) and 1<dist<1.85:bonds.append((i,j))
x=np.array([p['original'] for p in nodes])
# Consistent physical extent for each render
xmin,xmax=x[:,0].min()-.65,x[:,0].max()+.65;ymin,ymax=x[:,1].min()-.65,x[:,1].max()+.65
# Choose extent with ratio 1.45.
cx,cy=(xmin+xmax)/2,(ymin+ymax)/2; w=max(xmax-xmin,(ymax-ymin)*1.45);height=w/1.45
g.update(nodes=nodes,bonds2=bonds,extent2=[cx-w/2,cx+w/2,cy-height/2,cy+height/2])
Path(__file__).with_name('geometry.json').write_text(json.dumps(g))
print('geometry',len(nodes),'atoms',len(bonds),'bonds',g['extent2'])
