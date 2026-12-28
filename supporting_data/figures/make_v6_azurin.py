from pathlib import Path
import os,sys,csv,importlib.util
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from scipy.interpolate import make_interp_spline
from PIL import Image
BASE=Path(os.environ.get('HOPID_EVIDENCE','chemical_benchmarks')).resolve()
ROOT=BASE/'reports/hopID'
OUT=Path(__file__).resolve().parent
DATA=OUT.parent/'data';DATA.mkdir(exist_ok=True)
IMG=Path(os.environ.get('HOPID_E8_IMAGE','inputs/image(20261224-025605).webp'))
sys.path.insert(0,str(BASE/'src'))
sp=importlib.util.spec_from_file_location('pairparser',ROOT/'ticket-185/assess_ai_pairs.py'); m=importlib.util.module_from_spec(sp);sys.modules[sp.name]=m;sp.loader.exec_module(m)
from markgray.hopID.structure_metrics import compare_structure_pair,_kabsch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':9,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white'})
navy='#215568'; blue='#51778B'; teal='#288B7D'; gold='#B87528'; purple='#78549A'; dark='#243239'; muted='#616E74'; light='#F1F5F5'; gray='#CBD4D5'; orange='#BD7043'
def save(f,name):
 for ext in ('png','pdf','svg'): f.savefig(OUT/f'{name}.{ext}',dpi=450 if ext=='png' else 300)
 plt.close(f)
def box(ax,x,y,w,h,fill=light,edge=gray):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.008,rounding_size=.013',facecolor=fill,edgecolor=edge,lw=.8))
def txt(ax,x,y,s,fs=9,color=dark,weight='normal',ha='center',**kw):
 ax.text(x,y,s,fontsize=fs,color=color,fontweight=weight,ha=ha,va='center',**kw)
def arrow(ax,a,b,color=navy):
 ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=10,lw=1.1,color=color))
def panel(ax,label,title):ax.set_title(label.upper(),loc='left',fontweight='bold',color='black',pad=7,fontsize=11)
def frame(ax):ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
# Expanded experimental geometry panel: matched chain A azurin structures relative to 1JZF.
ids=['1JZF','1JZG','1JZH','1JZI','1JZJ','2I7O','6MJR','6MJS','6MJT']
def structure(pdb):
 atoms=m.atom_rows(ROOT/'ticket-169/structures'/f'{pdb.lower()}.cif')
 pp=m.choose_atoms(atoms,'A','ATOM')
 candidates=[a for a in atoms if a.chain=='A' and a.group=='HETATM' and a.element in ['CU','RU','RE','OS']]
 # Exclude adventitious copper in IME/IMF; for multiple alternate Os positions retain DOS, matching source register.
 cu=max([a for a in candidates if a.element=='CU' and a.residue_name in ('CU','CU1')],key=lambda a:(a.occupancy,a.alt_id=='',a.alt_id=='A'))
 label_candidates=[a for a in candidates if a.element in ('RU','RE','OS')]
 tag=max(label_candidates,key=lambda a:(a.occupancy,a.residue_name=='DOS',a.alt_id=='',a.alt_id=='A'))
 return pp,np.array([cu.coordinate,tag.coordinate]),tag.element.title()
ref,site_ref,_=structure('1JZF')
ca_keys=sorted(k for k in ref if k[1]=='CA')
rows=[]; overlays={}
for pdb in ids[1:]:
 p,site,element=structure(pdb)
 keys=sorted(k for k in ref if k in p and (k[1]=='CA' or ref[k].residue_name==p[k].residue_name))
 rr=np.array([ref[k].coordinate for k in keys]); mm=np.array([p[k].coordinate for k in keys]);ca=[i for i,k in enumerate(keys) if k[1]=='CA']
 local=[i for i,c in enumerate(rr) if min(np.linalg.norm(c-site_ref[0]),np.linalg.norm(c-site_ref[1]))<=8]
 metric=compare_structure_pair(rr,mm,ca_indices=ca,local_indices=local,reference_site_pair=site_ref,model_site_pair=site,contact_cutoff_angstrom=8)
 rot,trans=_kabsch(mm[ca],rr[ca])
 ca_r=rr[ca];ca_m=mm[ca]@rot+trans
 overlays[pdb]=(ca_r,ca_m,site_ref,site@rot+trans,element)
 rows.append(dict(pdb=pdb,reference='1JZF',label=element,matched_ca=len(ca),matched_atoms=len(keys),local_atoms=len(local),CA_RMSD_A=metric.ca_rmsd_angstrom,heavy_RMSD_A=metric.all_atom_rmsd_angstrom,local_RMSD_A=metric.local_rmsd_angstrom,contact_J=metric.contact_jaccard,metal_distance_A=metric.model_site_distance_angstrom,metal_distance_change_A=metric.site_distance_change_angstrom))
print(*rows,sep='\n')
hi=max(rows,key=lambda r:r['contact_J']);low=min(rows,key=lambda r:r['contact_J'])
def line_trace(ax,P,col,width=2.1,alpha=1,z=3):
 dense=make_interp_spline(np.arange(len(P)),P,k=3)(np.linspace(0,len(P)-1,len(P)*7))
 segs=np.stack([dense[:-1,:2],dense[1:,:2]],axis=1)
 order=np.argsort((dense[:-1,2]+dense[1:,2])/2)
 ax.add_collection(LineCollection(segs[order],colors=col,linewidths=width,capstyle='round',alpha=alpha,zorder=z))
def inset(ax,row,L,which):
 r,model,sr,sm,element=overlays[row['pdb']]
 center=r.mean(0); e1=sr[1]-sr[0];e1/=np.linalg.norm(e1)
 a=r-center; v=a-(a@e1)[:,None]*e1
 _,_,vt=np.linalg.svd(v); e2=vt[0];e2-=np.dot(e2,e1)*e1;e2/=np.linalg.norm(e2);e3=np.cross(e1,e2)
 basis=np.array([e1,e2,e3]).T
 r=(r-center)@basis;model=(model-center)@basis;sr=(sr-center)@basis;sm=(sm-center)@basis
 ax.set_aspect('equal');ax.axis('off')
 line_trace(ax,r,blue,2.3,.55,2);line_trace(ax,model,teal,1.3,.85,3)
 ax.plot(sr[:,0],sr[:,1],ls='--',color=blue,lw=1.2,zorder=5);ax.plot(sm[:,0],sm[:,1],ls='-',color=teal,lw=1.4,zorder=5)
 ax.scatter(sm[:,0],sm[:,1],s=34,c=[gold,purple],edgecolor='white',lw=.7,zorder=7)
 ax.scatter(sr[:,0],sr[:,1],s=41,facecolor='none',edgecolor=blue,lw=.9,zorder=6)
 for i,lab in enumerate(['Cu',element]):ax.annotate(lab,sm[i,:2],xytext=(0,6),textcoords='offset points',ha='center',fontweight='bold',fontsize=8,color=[gold,purple][i])
 mn=np.vstack([r,model,sr,sm])[:,:2].min(0);mx=np.vstack([r,model,sr,sm])[:,:2].max(0);span=mx-mn
 ax.set_xlim(mn[0]-span[0]*.13,mx[0]+span[0]*.17);ax.set_ylim(mn[1]-span[1]*.1,mx[1]+span[1]*.15)
 ax.set_title(L.upper(),loc='left',fontsize=11,fontweight='bold',color='black',pad=1);ax.text(.98,.06,row['pdb'],transform=ax.transAxes,ha='right',va='bottom',fontsize=7.5,color=dark)

# Figure 3: no protein-only predictions; matched experimental metal-containing structures.
f=plt.figure(figsize=(7.3,3.26))
gs=f.add_gridspec(2,3,width_ratios=[1.13,1.05,1.22],height_ratios=[1,1],left=.115,right=.975,top=.895,bottom=.23,wspace=.47,hspace=.34)
a=f.add_subplot(gs[:,0]);b=f.add_subplot(gs[:,1])
y=np.arange(len(rows)); elements={'Ru':blue,'Re':teal,'Os':purple}
for i,r in enumerate(rows):
 c=elements[r['label']];a.plot([r['CA_RMSD_A'],r['local_RMSD_A']],[i,i],color=gray,lw=1.3)
 a.scatter(r['CA_RMSD_A'],i,color=c,s=27,zorder=3);a.scatter(r['local_RMSD_A'],i,marker='D',facecolor='white',edgecolor=c,s=26,zorder=3)
 b.scatter(r['contact_J'],i,color=c,s=30,zorder=3)
 b.annotate(f"{r['metal_distance_A']:.1f} Å",(r['contact_J'],i),xytext=(5,0),textcoords='offset points',fontsize=7.1,color=muted,va='center')
a.set_yticks(y,[r['pdb'] for r in rows]);b.set_yticks(y,[]);a.invert_yaxis();b.invert_yaxis();a.set_xlim(0,max(max(r['local_RMSD_A'],r['CA_RMSD_A']) for r in rows)*1.11);b.set_xlim(min(r['contact_J'] for r in rows)-.022,1.026)
for ax in (a,b): ax.grid(axis='x',color='#E0E6E6',lw=.7);ax.set_axisbelow(True);ax.set_ylim(7.5,-.5)
a.set_xlabel('RMSD (Å)');b.set_xlabel('Contact Jaccard');panel(a,'a','Protein geometry');panel(b,'b','Contact agreement')
f.legend([Line2D([0],[0],marker='o',color=dark,ls=''), Line2D([0],[0],marker='D',color=dark,mfc='white',ls='')],['Cα','Local'],loc='lower left',bbox_to_anchor=(.09,.018),ncol=2,fontsize=7.4,frameon=False,handletextpad=.2,columnspacing=.8)

inset(f.add_subplot(gs[0,2]),hi,'c','Highest J');inset(f.add_subplot(gs[1,2]),low,'d','Lowest J')
f.text(.73,.04,'1JZF  ',color=blue,fontsize=7.7,fontweight='bold');f.text(.82,.04,'Comparator',color=teal,fontsize=7.7,fontweight='bold')
save(f,'FigS2_metal_containing_azurin_v6')
