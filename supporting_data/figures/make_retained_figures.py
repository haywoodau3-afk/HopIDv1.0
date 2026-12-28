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
R=BASE/'reports/hopID/structural-watermark'; OUT=Path(__file__).resolve().parent; DATA=OUT.parent/'data'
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
summary=[]; metrics=[]
for j,d in enumerate(D):
 for p in d['panel']:
  rr={'panel':['Development','Provisional'][j],'protein':p}
  for m in ['distance','single-hop','multihop']:
   for length, payloads in [(1,['1bit','1bit-alt']),(4,['4bit','4bit-alt']),(8,['H','alternate'])]:
    rs=[q for q in d['results'] if q['protein']==p and q['method']==m and q['payload'] in payloads]
    rr[f'{m}_{length}bit_written']=sum(q['status']=='written' for q in rs)
    for q in rs:
     metrics.append(dict(panel=rr['panel'],protein=p,method=m,payload=q['payload'],bits=length,status=q['status'],rmsd=q.get('distortion',{}).get('rmsd'),max_shift=q.get('distortion',{}).get('max_displacement'),new_clashes=q.get('geometry',{}).get('new_severe_clashes')))
  summary.append(rr)
def outcsv(name,rs):
 with (DATA/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
control=[]
for j,c in enumerate(C):
 for m in ['distance','single-hop','multihop']:
  for con in ['marked-correct-key','unmarked-correct-key','marked-wrong-key','unmarked-wrong-key','alternate-against-target']:
   for ch in sorted(set(x['challenge'] for x in c['rows'] if x['control']==con)):
    n,N=count(rows(c,m,con,ch))
    if N:control.append(dict(panel=['Development','Provisional'][j],method=m,control=con,challenge=ch,exact=n,attempts=N))
# Actual source and both marked copies.
orig=load_structure(BASE/D[0]['panel']['1HRC']['source']); src=R/'development-final/marked/1HRC/multihop'
H=load_structure(src/'H.cif'); A=load_structure(src/'alternate.cif')
P={a.key:np.array(a.xyz) for a in orig.atoms}; PH={a.key:np.array(a.xyz) for a in H.atoms}; PA={a.key:np.array(a.xyz) for a in A.atoms}
names={a.key:a.residue for a in orig.atoms}; chs=channels(orig,key,cfg.site_policy)[:8]
slotrows=[]
for i,ch in enumerate(chs):
 row={'slot':i+1,'relay':names[ch.mobile]+str(ch.mobile.seq),'atom':ch.mobile.name,'donor_CA':ch.donor.seq,'acceptor_CA':ch.acceptor.seq}
 for label,s,Q in [('original',orig,P),('H',H,PH),('A',A,PA)]:
  v=channel_value(s,ch,'multihop',cfg);q=quantize(v,cfg.path_step,cfg.minimum_margin)
  row.update({f'{label}_score':v,f'{label}_index':q.index,f'{label}_bit':q.bit,f'{label}_margin':q.margin,f'{label}_mobile_shift_A':float(np.linalg.norm(Q[ch.mobile]-P[ch.mobile]))})
 slotrows.append(row)
assert read_payload(H,key,'multihop',8,cfg)==(0,1,0,0,1,0,0,0)
assert read_payload(A,key,'multihop',8,cfg)==(0,1,0,0,0,0,0,1)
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
e8=Path(os.environ.get('E8_ROOT','hopid_external/reports/hopID/ticket-61/evidence'))
if not e8.exists():
 import zipfile
 with zipfile.ZipFile(OUT.parent/'evidence/hopID-chemcomm-poc-evidence-package.zip') as z:
  path=next(k for k in z.namelist() if k.endswith('/ticket-61/evidence/e8-results.json'));e8data=json.loads(z.read(path));e8audit=json.loads(z.read(path.replace('e8-results','e8-audit')))
else:
 e8data=json.load(open(e8/'e8-results.json'));e8audit=json.load(open(e8/'e8-audit.json'))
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
# Figure 3: Nature-style axes, uppercase panel letters and no panel titles.
f=plt.figure(figsize=(7.3,2.22)); gs=f.add_gridspec(1,3,left=.075,right=.981,bottom=.32,top=.86,wspace=.49,width_ratios=[1.18,1,1])
a,b,c=[f.add_subplot(gs[0,i]) for i in range(3)]
for ax,l in zip((a,b,c),'ABC'):
    bb=ax.get_position();tag(f,bb.x0-.032,.988,l)
def aggregate(m,ch):
    ns=[count(rows(dd,m,'marked-correct-key',ch)) for dd in C];return sum(n for n,N in ns),sum(N for n,N in ns)
for j,(m,col) in enumerate([('distance',blue),('multihop',teal)]):
 for i,ch in enumerate(['composed','cif-2','cif-1']):
    n,N=aggregate(m,ch);x=i+(j-.5)*.35
    a.bar(x,n/N,.31,color=col,lw=0)
    a.text(x,n/N+.033+(0.073 if j==1 and n in (0,N) else 0),f'{n}/{N}',ha='center',fontsize=6.7,color=dark)
a.set(xticks=[0,1,2],xticklabels=['Composed\nexchange','2 decimals','1 decimal'],ylim=(0,1.24),yticks=[0,.5,1],ylabel='Exact byte recovery');a.tick_params(axis='x',labelsize=6.8)
sig=[0,.01,.03,.05,.1]
for m,col in [('distance',blue),('multihop',teal)]:
    vals=[aggregate(m,f'noise-{s:g}') for s in sig];b.plot(sig,[n/N for n,N in vals],marker='o',ms=3.5,c=col,lw=1.45,markeredgecolor='white',markeredgewidth=.35)
b.set(xlabel='σ (Å per axis)',ylabel='Exact byte recovery',ylim=(-.06,1.08),xticks=[0,.03,.05,.1],yticks=[0,.5,1]);b.axvline(.03,ls=':',color=muted,lw=.8)
for j in range(2):
    for m,col in [('distance',blue),('multihop',teal)]:
        rr=[x for x in metrics if x['panel']==['Development','Provisional'][j] and x['method']==m and x['bits']==8 and x['status']=='written'];c.scatter([x['rmsd'] for x in rr],[x['max_shift'] for x in rr],marker='o' if j==0 else 's',s=23,facecolor=col,edgecolor='white',linewidth=.5,zorder=3)
c.set(xlabel='Heavy-atom RMSD (Å)',ylabel='Maximum shift (Å)',xlim=(0,.032),ylim=(0,.75));c.grid(alpha=.13,lw=.5)
f.legend([Line2D([],[],color=blue,lw=3),Line2D([],[],color=teal,lw=3),Line2D([],[],marker='o',color=muted,ls='None',ms=4),Line2D([],[],marker='s',color=muted,ls='None',ms=4)],['Distance','Multihop','Development','Provisional'],loc='lower center',ncol=4,frameon=False,fontsize=7,bbox_to_anchor=(.52,.012),handlelength=1.6)
save(f,'Fig3_exchange_noise_distortion_v6')
# Supplementary wrong-key data: a single panel, no descriptive heading.
f,ax=plt.subplots(figsize=(4.0,2.28));f.subplots_adjust(left=.18,bottom=.18,top=.90,right=.95)
for j,dd in enumerate(C):
 for i,con in enumerate(['marked-wrong-key','unmarked-wrong-key']):
    n,N=count(rows(dd,'multihop',con,'clean'));x=i+(j-.5)*.30
    ax.bar(x,n/N,.27,color=[blue,teal][j]);ax.text(x,n/N+.022+(0.045 if n==0 and j==1 else 0),f'{n}/{N}',fontsize=7.7,ha='center',color=dark)
ax.set(xticks=[0,1],xticklabels=['Marked','Unmarked'],ylim=(0,.46),ylabel='Fraction matching target');ax.legend([Rectangle((0,0),1,1,color=blue),Rectangle((0,0),1,1,color=teal)],['Development','Provisional'],fontsize=7.5,loc='upper right',frameon=False)
save(f,'FigS3_wrong_key_matches_v6')
# Fig. S1: separate original and annotated ribbon views and their coincident overlay.
f=plt.figure(figsize=(7.3,2.4))
for i,(color,overlay) in enumerate([(blue,False),(teal,False),(blue,True)]):
    x=.025+i*.326; a=f.add_axes([x,.16,.30,.78]);tag(f,x,.985,'ABC'[i])
    if overlay:ribbon(a,xyz,mode='overlay')
    else:ribbon(a,xyz,tone=color)
    if i>0:
        for k,col in [(d1,gold),(a1,purple)]:marker(a,P[k],col,s=28)
    if i==2:
        note(f,x+.15,.070,'104/104 Cα positions coincide',7.6,navy,'bold')
        note(f,x+.15,.015,'0 Å displacement',8.3,navy,'bold')
save(f,'FigS1_E8_coordinates_v6')
