from pathlib import Path
import sys, json, hashlib, os
import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.ndimage import gaussian_filter1d
root=Path.cwd();base=Path(os.environ.get('HOPIDS_ROOT','hopids')).resolve()
sys.path.insert(0,str(base/'src'))
from markgray.hopID.structural_watermark import load_structure
d=json.load(open(base/'reports/hopID/structural-watermark/development-final/development.json'))
src=base/d['panel']['1HRC']['source']
assert hashlib.sha256(src.read_bytes()).hexdigest()==d['panel']['1HRC']['sha256']
o=load_structure(src)
atoms=[a for a in o.atoms if a.polymer and a.key.chain=='A' and 58<=a.key.seq<=69]
P={(a.key.seq,a.key.name):np.array(a.xyz) for a in atoms}
A=P[62,'CA'];B=P[65,'CA'];origin=(A+B)/2
dist=np.linalg.norm(A-B);assert abs(dist-5.0231968904274495)<1e-9
def norm(v):return v/np.maximum(np.linalg.norm(v,axis=-1,keepdims=True),1e-9)
u=norm(B-A);local=np.array([P[i,'CA'] for i in range(58,70)]);v=local[-1]-local[0];v=norm(v-(v@u)*u);w=np.cross(u,v)
# Aim the view so highlighted side chains are jointly visible, with the CA pair horizontal.
best=None
for angle in np.linspace(-np.pi,np.pi,181):
 y=v*np.cos(angle)+w*np.sin(angle);z=np.cross(u,y);basis=np.stack([u,y,z],axis=1)
 sc=np.array([P[i,n]-P[i,'CA'] for i,n in P if i in (62,65) and n not in ('N','C','O','CA')])@basis
 # Positive sidechain height and minimal projection of other backbone onto the hop.
 score=np.mean(sc[:,1])+0.6*np.min(sc[:,1])
 if best is None or score>best[0]:best=(score,basis,angle)
basis=best[1]
def proj(v):return (np.array(v)-origin)@basis
print('distance',dist,'rotation',best[2])
nodes=[]
for a in atoms:
 i,n=a.key.seq,a.key.name
 if n in ('N','CA','C','O') or i in (62,65):
  nodes.append(dict(seq=i,name=n,element=a.element,xyz=proj(P[i,n]).tolist()))
bonds=[]
for i,a in enumerate(nodes):
 for j,b in enumerate(nodes[i+1:],i+1):
  same=a['seq']==b['seq']
  pep=(a['seq']+1==b['seq'] and a['name']=='C' and b['name']=='N') or (b['seq']+1==a['seq'] and b['name']=='C' and a['name']=='N')
  dd=np.linalg.norm(np.array(a['xyz'])-np.array(b['xyz']))
  if (same or pep) and 1<dd<1.92:bonds.append([i,j])
# 3-D Cα trace: sampled curve follows archived local coordinates.
q=proj(local);t=np.linspace(0,11,160);den=make_interp_spline(np.arange(12),q,k=3)(t)
tan=norm(np.gradient(den,axis=0));axis=norm(np.gradient(gaussian_filter1d(den,9,axis=0),axis=0))
along=norm(axis-(axis*tan).sum(1)[:,None]*tan);n=norm(np.cross(tan,[0,0,1]))
helix=np.zeros(12,bool)
for line in src.read_text().splitlines():
 if line.startswith('HELIX '):
  hs,he=int(line[21:25]),int(line[33:37]);helix|=(np.arange(58,70)>=hs)&(np.arange(58,70)<=he)
h=np.interp(t,np.arange(12),helix.astype(float));vec=norm(n*(1-h[:,None])+along*h[:,None]);normal=norm(np.cross(tan,vec));width=.38+.79*h;th=.28-.15*h
verts=[];faces=[];N=12
for i in range(len(den)):
 for j in range(N):
  a=2*np.pi*j/N;verts.append((den[i]+width[i]*np.cos(a)*vec[i]+th[i]*np.sin(a)*normal[i]).tolist())
for i in range(len(den)-1):
 for j in range(N):
  faces.append([N*i+j,N*i+(j+1)%N,N*(i+1)+(j+1)%N,N*(i+1)+j])
arr=np.array([n['xyz'] for n in nodes]);target=np.array([n['xyz'] for n in nodes if n['seq'] in (62,65)]);sel=np.array([n['xyz'] for n in nodes if 61<=n['seq']<=66])
def bounds(a,ratio=1.45,pad=1):
 low=a.min(0)[:2]-pad;hi=a.max(0)[:2]+pad;cx,cy=(low+hi)/2;w=max(hi[0]-low[0],(hi[1]-low[1])*ratio);h=w/ratio;return [cx-w/2,cx+w/2,cy-h/2,cy+h/2]
data=dict(nodes=nodes,bonds=bonds,vertices=verts,faces=faces,anchors=proj([A,B]).tolist(),dist=dist,full_bounds=bounds(np.concatenate([arr,np.array(verts)]),1.45,0.85),local_bounds=bounds(sel,1.45,0.75),pair_bounds=bounds(target,1.6,0.75),source_sha256=d['panel']['1HRC']['sha256'])
Path(__file__).with_name('geometry.json').write_text(json.dumps(data));print('nodes',len(nodes),'bounds',data['local_bounds'],data['pair_bounds'],data['full_bounds'])
