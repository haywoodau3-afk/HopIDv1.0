"""Plot archived HopID-S results; no simulation or refitting."""
from pathlib import Path
import sys, os, json, csv, math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.collections import LineCollection
from scipy.interpolate import make_interp_spline
BASE=Path(os.environ.get('HOPIDS_ROOT','hopids')).resolve()
R=BASE/'reports/hopID/structural-watermark'; PROJECT=Path(__file__).resolve().parents[2]; OUT=PROJECT/'figures'; DATA=PROJECT/'supporting_data'/'data'
DATA.mkdir(exist_ok=True)
sys.path.insert(0,str(BASE/'src'))
from markgray.hopID.structural_watermark import load_structure
from markgray.hopID.structural_protocol import ProtocolConfig,channels,channel_value,quantize,read_payload,path_measurements
D=[json.load(open(R/'development-final/development.json')),json.load(open(R/'validation/study/development.json'))]
C=[json.load(open(R/'development-v2/controls-challenges.json')),json.load(open(R/'validation/controls.json'))]
cfg=ProtocolConfig(**D[0]['config']); key=bytes.fromhex(D[0]['key_hex'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.titlesize':9,'axes.labelsize':8.3,'xtick.labelsize':7.8,'ytick.labelsize':7.8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white'})
navy='#215568'; blue='#51778B'; teal='#288B7D'; gold='#B87528'; purple='#78549A'; dark='#243239'; muted='#616E74'; light='#F1F5F5'; gray='#CBD4D5'; red='#B95F50'
def save(f,name):
 for ext in ['png','svg','pdf']:f.savefig(OUT/f'{name}.{ext}',dpi=450 if ext=='png' else 300)
 plt.close(f)
def box(ax,x,y,w,h,fill=light,edge=gray):ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.008,rounding_size=.013',facecolor=fill,edgecolor=edge,lw=.75))
def txt(ax,x,y,s,fs=8.5,col=dark,weight='normal',ha='center',**kw):ax.text(x,y,s,fontsize=fs,color=col,fontweight=weight,ha=ha,va='center',**kw)
def arrow(ax,a,b,col=navy):ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=9,lw=1,color=col))
def frame(ax):ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
def panel(ax,s):ax.set_title(s,loc='left',fontweight='bold',color=dark,fontsize=9.6,pad=6)
def count(r):return sum(x['exact'] for x in r),len(r)
def rows(c,m,control,challenge):return [x for x in c['rows'] if x['method']==m and x['payload'] in ('H','alternate') and x['control']==control and x['challenge']==challenge]
orig=load_structure(BASE/D[0]['panel']['1HRC']['source'])
P={a.key:np.array(a.xyz) for a in orig.atoms}
# Volumetric C-alpha ribbon derived solely from archived coordinates. Secondary structure
# comes from the PDB HELIX records. Projected strip geometry is for visualization,
# not a second molecular model. Alternating colors indicate coincident coordinates.
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from scipy.ndimage import gaussian_filter1d
ca=sorted([a for a in orig.atoms if a.polymer and a.key.name=='CA' and a.key.chain=='A'],key=lambda a:a.key.seq)
xyz=np.array([a.xyz for a in ca]); mid=xyz.mean(0); _,_,vt=np.linalg.svd(xyz-mid); basis=vt.T
# Choose portrait orientation and a mild 3-D viewing rotation.
basis=basis[:,[1,0,2]]; basis[:,0]*=-1
ang=.27; basis=basis@np.array([[np.cos(ang),0,np.sin(ang)],[0,1,0],[-np.sin(ang),0,np.cos(ang)]])
ca_seq=np.array([x.key.seq for x in ca]); helix=np.zeros(len(ca),bool)
for line in (BASE/D[0]['panel']['1HRC']['source']).read_text().splitlines():
 if line.startswith('HELIX '):
  hs,he=int(line[21:25]),int(line[33:37]);helix|=(ca_seq>=hs)&(ca_seq<=he)
hemes=[a for a in orig.atoms if not a.polymer and a.residue=='HEM']
def proj(q,B=basis,origin=mid):return (np.asarray(q)-origin)@B
def norm(a):return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-9)
def ribbon(ax,xyz,seqs=None,B=basis,origin=mid,mode='plain',tone=blue,fit=True):
 Q=proj(xyz,B,origin); idx=np.arange(len(Q)); tt=np.linspace(0,len(Q)-1,12*len(Q))
 dense=make_interp_spline(idx,Q,k=3)(tt); tang=norm(np.gradient(dense,axis=0)); smooth=gaussian_filter1d(dense,13,axis=0); axis=norm(np.gradient(smooth,axis=0))
 normal=norm(np.cross(tang,np.array([0.,0.,1.]))); along=norm(axis-(axis*tang).sum(1)[:,None]*tang)
 hh=np.interp(tt,idx,np.array([helix[np.where(ca_seq==n)[0][0]] for n in (ca_seq if seqs is None else seqs)],float))
 vec=norm(normal*(1-hh[:,None])+along*hh[:,None])
 width=.44+.72*hh
 # rounded cross section for loops; flat helix strips with subtle bevel.
 polys=[]; cols=[]; depths=[]
 for k in range(len(dense)-1):
  r=int(round(tt[k])); col=teal if (mode=='overlay' and (r//4)%2) else tone
  rgb=np.array(to_rgb(col)); face_n=norm(np.cross(tang[k],vec[k])); shade=.74+.26*abs(face_n[2])
  for u,v in [(-1,-.48),(-.48,.46),(.46,1)]:
   a=dense[k]+u*width[k]*vec[k];b=dense[k]+v*width[k]*vec[k];c=dense[k+1]+v*width[k+1]*vec[k+1];d=dense[k+1]+u*width[k+1]*vec[k+1]
   polys.append([a[:2],b[:2],c[:2],d[:2]])
   fact=shade*(.82 if u<-.9 else (1.13 if u<0 else .96))
   cols.append(np.clip(rgb*fact,0,1));depths.append((a[2]+b[2]+c[2]+d[2])/4)
 ii=np.argsort(depths);ax.add_collection(PolyCollection([polys[j] for j in ii],facecolors=[cols[j] for j in ii],edgecolors=[cols[j] for j in ii],linewidths=.25,antialiased=True))
 ax.set_aspect('equal');ax.axis('off')
 if fit:
  lo=Q[:,:2].min(0);hi=Q[:,:2].max(0);ax.set(xlim=(lo[0]-2.5,hi[0]+2.5),ylim=(lo[1]-2.5,hi[1]+2.5))
 return Q
def sticks(ax,seq,col,B=basis,origin=mid,coords=P,alpha=1,lw=1.6,ms=12,include_backbone=False):
 ats=[a for a in orig.atoms if a.polymer and a.key.chain=='A' and a.key.seq==seq and (include_backbone or a.key.name not in ('N','C','O','OXT'))]
 for i,x in enumerate(ats):
  for y in ats[i+1:]:
   dist=np.linalg.norm(coords[x.key]-coords[y.key]); 
   if 1.0<dist<1.90:
    q=proj([coords[x.key],coords[y.key]],B,origin);ax.plot(*q[:,:2].T,color=col,lw=lw,alpha=alpha,zorder=5,solid_capstyle='round')
 for a in ats:
  q=proj(coords[a.key],B,origin);ax.scatter(*q[:2],s=ms,c=col,edgecolor='white',linewidth=.3,zorder=6,alpha=alpha)
def marker(ax,xyz,col,B=basis,origin=mid,s=32):
 q=proj(xyz,B,origin);ax.scatter(*q[:2],s=s,c=col,edgecolor='white',linewidth=.8,zorder=8);return q
def title(ax,letter,s):
 fig=ax.figure; orig=ax.get_position(original=True); fig.text(orig.x0,.961,letter,fontsize=10,fontweight='bold',color=dark,ha='left',va='top');fig.text(orig.x0+.034,.961,s,fontsize=8.4,fontweight='bold',color=dark,ha='left',va='top')
def note(f,x,y,s,fs=7.2,col=muted,weight='normal'):f.text(x,y,s,ha='center',va='center',fontsize=fs,color=col,fontweight=weight)
def atom(seq,name):return next(k for k in P if k.chain=='A' and k.seq==seq and k.name==name)
# E8 original coordinates are identical to the HopID-S original, verified by hash.
# The ciphertext preview is from the archived E8 meaningful / AES-GCM / no compression case.
# The 64-point occupancy records are not available: display analytical initial states
# and actual recorded frame size, not invented measured traces.
e8data=json.load(open(DATA/'ticket-61_evidence_e8-results.json'));e8audit=json.load(open(DATA/'ticket-61_evidence_e8-audit.json'))
assert e8audit['source_host_sha256']==D[0]['panel']['1HRC']['sha256']
case=e8data['case_results']['meaningful/aes_gcm/compress=false']; assert case['source_payload_bytes']==13 and case['sidecar_count']==424 and case['clean_round_trip']['exact_plaintext_recovery']
d1=atom(62,'CA'); a1=atom(65,'CA'); dist=np.linalg.norm(P[d1]-P[a1])
# V6 publication layout: evidence-drawn vector figures, no heading fragments.
# Render actual positions; visual offsets appear only in the enlarged inset.
from matplotlib.patches import Circle, PathPatch, Arc, ConnectionPatch
from matplotlib.path import Path as MPath
from matplotlib.lines import Line2D
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,'xtick.labelsize':7.3,'ytick.labelsize':7.3})
navy='#173F53'; blue='#577F95'; teal='#27837B'; gold='#C08A38'; purple='#78629B'; dark='#25282A'; muted='#687276'; gray='#CFD5D7'; light='#F3F6F6'
def tag(f,x,y,letter):f.text(x,y,letter,fontsize=11,fontweight='bold',color='black',va='top',ha='left')
def clean_bond(ax,seq,col,B=basis,origin=mid,Q=P,ms=15,lw=2,alpha=1,z=7,backbone=False):
    ats=[a for a in orig.atoms if a.polymer and a.key.chain=='A' and a.key.seq==seq and (backbone or a.key.name not in ('N','C','O','OXT'))]
    for i,x in enumerate(ats):
        for y in ats[i+1:]:
            if 1.0<np.linalg.norm(Q[x.key]-Q[y.key])<1.9:
                q=proj([Q[x.key],Q[y.key]],B,origin)
                ax.plot(*q[:,:2].T,c=col,lw=lw+0.9,alpha=.24*alpha,zorder=z,solid_capstyle='round')
                ax.plot(*q[:,:2].T,c=col,lw=lw,alpha=alpha,zorder=z+.1,solid_capstyle='round')
    for a in ats:
        q=proj(Q[a.key],B,origin)
        ec=col
        fill=col if a.element not in ('O','N','S') else {'O':'#C65950','N':'#6489AC','S':'#C4A245'}[a.element]
        ax.scatter(*q[:2],s=ms,c=fill,edgecolor='white',linewidth=.40,zorder=z+.2,alpha=alpha)
    return ats
def callout(ax,p,s,offset,col=dark,fontsize=7.3,ha='center',weight='normal'):
    ax.annotate(s,p[:2],xytext=offset,textcoords='offset points',ha=ha,va='center',fontsize=fontsize,color=col,fontweight=weight,zorder=30,
      bbox=dict(facecolor='white',edgecolor='none',alpha=.88,pad=.5),arrowprops=dict(arrowstyle='-',lw=.65,color=col,shrinkA=1.4,shrinkB=1.0))
def line3(ax,pts,B,O,col,ls='-',lw=1.4,z=10):
    q=proj(pts,B,O);ax.plot(*q[:,:2].T,c=col,ls=ls,lw=lw,zorder=z,solid_capstyle='round');return q
def lock(ax,x,y,s=.075,col=navy):
    ax.add_patch(Arc((x,y+s*.19),s*.7,s*.9,theta1=0,theta2=180,color=col,lw=1.25))
    ax.add_patch(FancyBboxPatch((x-s*.48,y-s*.44),s*.96,s*.70,boxstyle='round,pad=.002,rounding_size=.012',fc=col,ec='none'))
    ax.add_patch(Circle((x,y-s*.12),s*.09,fc='white',ec='none'))
    ax.plot([x,x],[y-s*.11,y-s*.29],color='white',lw=.7,solid_capstyle='round')
def down(ax,y0,y1,x=.5):ax.add_patch(FancyArrowPatch((x,y0),(x,y1),arrowstyle='-|>',mutation_scale=9,lw=.9,color=muted))
# Figure 1: a real aligned ribbon, local atom geometry, and an authentic cryptographic frame.
# Use a broad local helix view (58–69) and orient the CA separation horizontally.
f=plt.figure(figsize=(7.3,2.46))
a=f.add_axes([.018,.17,.27,.80]); b=f.add_axes([.295,.13,.34,.83]); c=f.add_axes([.653,.06,.335,.89]);frame(c)
for x,l in [(.012,'A'),(.307,'B'),(.652,'C')]:tag(f,x,.985,l)
ribbon(a,xyz,mode='overlay'); 
fe=next(a for a in orig.atoms if a.element=='FE' and not a.polymer)
q=marker(a,fe.xyz,'#9B9290',s=17);callout(a,q,'Heme Fe',(12,-9),muted,6.5,'left')
for k,col in [(d1,gold),(a1,purple)]:marker(a,P[k],col,s=23)
note(f,.152,.13,'104/104 Cα positions coincide',7.5,navy,'bold')
note(f,.152,.055,'0 Å displacement',9.5,navy,'bold')
# Selected Option 1: archived local ball-and-stick geometry in a matched scientific style.
# Projection along the anchor separation vector, rendered orthographically in Blender.
# Only the local backbone and Glu62/Met65 side chains are shown.
from PIL import Image
art=Path(__file__).resolve().parent
g=json.load(open(art/'geometry.json'))
assert g['source_sha256']==D[0]['panel']['1HRC']['sha256']
assert abs(g['dist']-dist)<1e-9
A0,B0=np.array(g['anchors'])[:,:2]
x0,x1,y0,y1=g['local_bounds']
b.set_position([.302,.16,.337,.77])
b.imshow(Image.open(art/'local.png').convert('RGBA'),extent=[x0,x1,y0,y1],origin='upper',interpolation='bilinear',zorder=2)
b.set(xlim=(x0,x1),ylim=(y0,y1)); b.set_aspect('equal'); b.axis('off')
u=(B0-A0)/np.linalg.norm(B0-A0)
q0=A0+u*.31; q1=B0-u*.31
b.plot([q0[0],q1[0]],[q0[1],q1[1]],c=navy,lw=1.4,ls=(0,(3,2.2)),zorder=5)
b.annotate(f'{dist:.2f} Å',(A0+B0)/2,xytext=(0,9),textcoords='offset points',ha='center',va='center',fontsize=9.0,fontweight='bold',color=navy,bbox=dict(fc='white',ec='none',pad=.2,alpha=.96),zorder=10)
for q,label,col,off,ha in [(A0,'Glu62 Cα',gold,(-8,-9),'right'),(B0,'Met65 Cα',purple,(8,-9),'left')]:
 b.annotate(label,q,xytext=off,textcoords='offset points',ha=ha,va='center',c=col,fontsize=7.1,fontweight='bold',bbox=dict(fc='white',ec='none',alpha=.95,pad=.12),arrowprops=dict(arrowstyle='-',color=col,shrinkA=1.0,shrinkB=2.5,lw=.65),zorder=10)
note(f,.47,.083,'Virtual one-hop path',7.3,muted)
# Cryptographic panel: all hex bytes recorded in the archive, grouped as ciphertext and tag.
# Concise white-panel layout; no lock icon or invented bit runs.
txt(c,.50,.945,'AES-256-GCM',8.5,navy,'bold')
txt(c,.50,.823,'Ciphertext + tag',7.1,muted,'normal')
hexstr=case['ciphertext_and_tag_hex']
for j,st in enumerate([hexstr[:20],hexstr[20:40],hexstr[40:]]):
    txt(c,.50,.750-j*.066,' '.join(st[k:k+2] for k in range(0,len(st),2)),6.0,navy,'normal',fontfamily='monospace')
c.plot([.03,.97],[.535,.535],color=gray,lw=.75)
txt(c,.50,.484,'424 authenticated one-bit records',7.2,navy,'bold')
txt(c,.50,.422,'64 occupancies / record',6.8,muted)
down(c,.38,.30)
txt(c,.50,.27,'HMAC verify → AES-GCM decrypt',6.9,dark)
down(c,.225,.174)
c.add_patch(FancyBboxPatch((.055,.028),.89,.125,boxstyle='round,pad=.01,rounding_size=.025',fc='#E8F4F0',ec='#B7DAD0',lw=.8))
txt(c,.50,.113,'MEET AT 09:30',10.2,navy,'bold',fontfamily='monospace')
txt(c,.50,.052,'13/13 bytes recovered',6.8,teal,'bold')
save(f,'Fig1_E8_zero_displacement_v6_3')
