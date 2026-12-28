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
R=BASE/'reports/hopID/structural-watermark'; PROJECT=Path(__file__).resolve().parent.parent.parent; OUT=PROJECT/'figures'; DATA=PROJECT/'supporting_data'/'data'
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
# existing ledgers retained
control=[]
for j,c in enumerate(C):
 for m in ['distance','single-hop','multihop']:
  for con in ['marked-correct-key','unmarked-correct-key','marked-wrong-key','unmarked-wrong-key','alternate-against-target']:
   for ch in sorted(set(x['challenge'] for x in c['rows'] if x['control']==con)):
    n,N=count(rows(c,m,con,ch))
    if N:control.append(dict(panel=['Development','Provisional'][j],method=m,control=con,challenge=ch,exact=n,attempts=N))
# existing control ledger retained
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
# existing slot ledger retained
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
 with zipfile.ZipFile(PROJECT/'supporting_data/evidence/hopID-chemcomm-poc-evidence-package.zip') as z:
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
# Figure 2A. Place actual side-chain sticks at all eight sites, with external leader labels.
# Choose a rotation with separated projected mobile atoms while retaining ribbon portrait proportions.
mob=np.array([P[ch.mobile] for ch in chs])
best=None
for az in np.linspace(-.9,.9,19):
 for tilt in np.linspace(-.6,.6,13):
    rz=np.array([[np.cos(az),0,np.sin(az)],[0,1,0],[-np.sin(az),0,np.cos(az)]])
    rx=np.array([[1,0,0],[0,np.cos(tilt),-np.sin(tilt)],[0,np.sin(tilt),np.cos(tilt)]])
    B0=basis@rz@rx
    qp=proj(mob,B0,mid)[:,:2]; qp0=proj(xyz,B0,mid)[:,:2]
    ds=np.linalg.norm(qp[:,None]-qp[None,:],axis=2);ds[np.diag_indices(8)]=100
    ratio=np.ptp(qp0[:,0])/np.ptp(qp0[:,1]); score=np.min(ds)+.16*np.mean(np.min(ds,axis=1))-(max(0,ratio-.9)*2.0)
    if best is None or score>best[0]:best=(score,B0)
Bglob=best[1]
f=plt.figure(figsize=(7.3,2.65))
a=f.add_axes([.018,.12,.345,.79]);b=f.add_axes([.373,.23,.31,.69]);c=f.add_axes([.694,.09,.294,.83]);frame(c)
for x,l in [(.012,'A'),(.374,'B'),(.694,'C')]:tag(f,x,.985,l)
ribbon(a,xyz,B=Bglob,origin=mid,tone='#B0C2CD',fit=False)
q=proj(xyz,Bglob,mid); qm=proj(mob,Bglob,mid); span=np.ptp(q[:,1]); qlo=q.min(0);qhi=q.max(0)
# Actual residue balls/sticks create a physical connection between backbone and mobile sites.
for i,ch in enumerate(chs):
    col=teal if slotrows[i]['H_mobile_shift_A']>.001 else purple
    clean_bond(a,ch.mobile.seq,col,Bglob,mid,ms=12,lw=1.5,z=8)
    marker(a,P[ch.mobile],col,Bglob,mid,25)
# Non-overlapping leaders at the margins, sorted vertically; color corresponds to H edit.
# The label rows are independent of the coordinates; leader starts are projected atom positions.
order_x=np.argsort(qm[:,0])
for side,ids in [(-1,order_x[:4]),(1,order_x[4:])]:
    ids=sorted(ids,key=lambda i:qm[i,1],reverse=True)
    yy=np.linspace(qhi[1]-.08*span,qlo[1]+.08*span,4)
    xedge=qlo[0]-1.2 if side<0 else qhi[0]+1.2
    xt=qlo[0]-2.1 if side<0 else qhi[0]+2.1
    for i,y in zip(ids,yy):
        col=teal if slotrows[i]['H_mobile_shift_A']>.001 else purple
        a.plot([qm[i,0],xedge,xt],[qm[i,1],y,y],c=col,lw=.65,zorder=15,alpha=.95)
        a.text(xt+( -.45 if side<0 else .45),y,f'{i+1}  {slotrows[i]["relay"].title()}',c=dark,ha='right' if side<0 else 'left',va='center',fontsize=6.8,zorder=20,fontweight='normal')
a.set(xlim=(qlo[0]-12,qhi[0]+12),ylim=(qlo[1]-1.8,qhi[1]+1.8))
note(f,.185,.079,'0.011 Å heavy-atom RMSD',7.6,navy,'bold');note(f,.185,.026,'Backbone and heme unchanged',7,muted)
# Two pared-back 2B alternatives, generated using exact archived coordinates.
from PIL import Image
ART=Path(__file__).resolve().parent
g=json.load(open(ART/'geometry.json'));r={k:np.array(v) for k,v in g['roles'].items()}
assert chs[6].mobile == atom(19,'OG1')
for k,coord in [('D',P[atom(20,'CA')]),('A',P[atom(18,'CA')]),('F',P[atom(19,'CA')]),('M',P[atom(19,'OG1')]),('MH',PH[atom(19,'OG1')])]:
    assert np.allclose(np.linalg.norm(r[k]-r['D']),np.linalg.norm(coord-P[atom(20,'CA')]),atol=1e-8)
rows_dist=[]
for state,positions in [('original',P),('H',PH)]:
    for start,end,route in [(atom(20,'CA'),atom(19,'CA'),'fixed'),(atom(19,'CA'),atom(18,'CA'),'fixed'),(atom(20,'CA'),atom(19,'OG1'),'mobile'),(atom(19,'OG1'),atom(18,'CA'),'mobile')]:
        rows_dist.append({'state':state,'route':route,'start':f'{start.seq}:{start.name}','end':f'{end.seq}:{end.name}','distance_A':float(np.linalg.norm(positions[start]-positions[end]))})
outcsv('HopID-S_1HRC_Thr19_distances.csv',rows_dist)
print(rows_dist)
b.remove()
mode='2'
def draw_local(ax, state, paths, labels, mobile):
    im=Image.open(ART/(state+'.png')).convert('RGBA')
    im=Image.alpha_composite(Image.new('RGBA',im.size,'white'),im).convert('RGB')
    ax.imshow(im,extent=g['extent2'],origin='upper',interpolation='bilinear',zorder=2)
    ax.set_xlim(-2.8,8.7);ax.set_ylim(-1.95,4.85);ax.set_aspect('equal');ax.axis('off')
    for keys,col in paths:
        for k,l in zip(keys[:-1],keys[1:]):
            u,v=r[k][:2],r[l][:2];z=(v-u)/np.linalg.norm(v-u)
            a0,a1=u+z*.24,v-z*.24
            ax.plot([a0[0],a1[0]],[a0[1],a1[1]],c=col,lw=.95,ls=(0,(2.6,2.1)),solid_capstyle='round',dash_capstyle='round',zorder=4)
    for k,lab,col,off in labels:
        ax.annotate(lab,r[k][:2],xytext=off,textcoords='offset points',ha='center',va='center',fontsize=6.4,c=col,fontweight='semibold',bbox=dict(fc='white',ec='none',alpha=.94,pad=.12),zorder=7)
    # Mobile-hop distances from the 3-D coordinates, not projected lengths.
    # Offsets place both values on the outside of the virtual hop triangle.
    for i,(u,v) in enumerate([('D',mobile),(mobile,'A')]):
        p=(r[u]+r[v])/2
        value=np.linalg.norm(r[u]-r[v])
        ax.annotate(f'{value:.2f} Å',p[:2],xytext=[(-15,7),(16,6)][i],textcoords='offset points',ha='center',va='center',fontsize=6.6,c=paths[1][1],fontweight='semibold',bbox=dict(fc='white',ec='none',alpha=.96,pad=.1),zorder=8)
# Same viewing geometry and scale for both views.
a_top=f.add_axes([.378,.52,.302,.358])
a_bottom=f.add_axes([.378,.073,.302,.358])
fixed='#79888D'
if mode=='2':
    for ax,y,st,k,col,title in [(a_top,.929,'original','M',blue,'Original'),(a_bottom,.482,'marked','MH',teal,'HopID-S marked (H)')]:
        note(f,.529,y,title,7.9,col,'bold')
        labs=[('D','Val20 Cα',gold,(-1,-9)),('A','His18 Cα',gold,(0,-8)),('F','Thr19 Cα',fixed,(0,-9)),(k,'Thr19 Oγ1',col,(0,9))]
        draw_local(ax,st,[(('D','F','A'),fixed),(('D',k,'A'),col)],labs,k)
# Quantitative scores and bit readouts are deliberately omitted from B.
# Panel C: readout grid; consistent compact monospace numerals, no extra title.
txt(c,.02,.955,'Site',7.4,muted,ha='left');txt(c,.49,.955,'Original',7.3,muted);txt(c,.72,.955,'H',7.8,teal,'bold');txt(c,.91,.955,'A',7.8,teal,'bold')
for i,row in enumerate(slotrows):
    y=.866-i*.088
    txt(c,.015,y,f'{i+1}  {row["relay"].title()}',7.0,dark,ha='left')
    for x,k,col in [(.49,'original_bit',blue),(.72,'H_bit',teal),(.91,'A_bit',teal)]:
        bit=row[k];c.add_patch(Rectangle((x-.064,y-.032),.128,.064,facecolor='#DCE9E8' if bit==1 and col==teal else ('#DDE5EB' if bit==1 else 'white'),edgecolor=col,lw=.65))
        txt(c,x,y,'–' if bit is None else str(bit),7.6,navy,'bold',fontfamily='monospace')
c.plot([.01,.99],[.177,.177],c=gray,lw=.65)
txt(c,.5,.126,'H  01001000',8.1,navy,'bold',fontfamily='monospace')
txt(c,.5,.045,'A  01000001',8.1,navy,'bold',fontfamily='monospace')
save(f,'Fig2_1HRC_intrinsic_v6_3')
