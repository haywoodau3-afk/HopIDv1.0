from pathlib import Path
import json,bpy
from mathutils import Vector
p=Path(__file__).parent;g=json.load(open(p/'geometry.json'))
bpy.ops.object.select_all(action='SELECT');bpy.ops.object.delete(use_global=False)
def mat(n,c):
 m=bpy.data.materials.new(n);m.use_nodes=True;b=m.node_tree.nodes.get('Principled BSDF');b.inputs['Base Color'].default_value=(*c,1);b.inputs['Roughness'].default_value=.33;return m
gray=mat('backbone carbon',(.56,.64,.67));oxygen=mat('oxygen',(.63,.21,.19));nitrogen=mat('nitrogen',(.20,.36,.58));gold=mat('virtual C-alpha endpoints',(.86,.47,.12));fixed=mat('fixed relay',(.46,.56,.60));blue=mat('original side chain',(.13,.31,.46));teal=mat('marked side chain',(.035,.48,.40))
def sph(n,x,r,m):
 bpy.ops.mesh.primitive_uv_sphere_add(segments=28,ring_count=16,radius=r,location=x);o=bpy.context.object;o.name=n;o.data.materials.append(m)
 for f in o.data.polygons:f.use_smooth=True
 return o
def cyl(n,a,b,r,m):
 a,b=Vector(a),Vector(b);v=b-a
 if v.length<.005:return None
 bpy.ops.mesh.primitive_cylinder_add(vertices=24,radius=r,depth=v.length,location=(a+b)/2);o=bpy.context.object;o.name=n;o.rotation_euler=v.to_track_quat('Z','Y').to_euler();o.data.materials.append(m)
 for f in o.data.polygons:f.use_smooth=True
 return o
def mobile(a):return a['seq']==19 and a['name'] in ('CB','CG2','OG1')
def color(a,state):
 if a['name']=='CA':return fixed if a['seq']==19 else gold
 if mobile(a):return blue if state=='original' else teal
 return {'O':oxygen,'N':nitrogen}.get(a['element'],gray)
def group(state,mode):
 obs=[]
 for i,a in enumerate(g['nodes']):
  if (mode=='backbone' and mobile(a)) or (mode=='sidechain' and not mobile(a)):continue
  r=.23 if a['name']=='CA' else (.19 if a['name']=='OG1' else .15)
  obs.append(sph(f"{state} {a['seq']} {a['name']}",a[state],r,color(a,state)))
 for i,j in g['bonds2']:
  a,b=g['nodes'][i],g['nodes'][j];mob=mobile(a) or mobile(b)
  if (mode=='backbone' and mob) or (mode=='sidechain' and not mob):continue
  mid=(Vector(a[state])+Vector(b[state]))/2;r=.10 if mob else .075
  ob=cyl(f"{state} bond",a[state],mid,r,color(a,state));obs.append(ob)
  ob=cyl(f"{state} bond",mid,b[state],r,color(b,state));obs.append(ob)
 return [x for x in obs if x]
bb=group('original','backbone');orig=group('original','sidechain');mark=group('marked','sidechain')
scene=bpy.context.scene;scene.render.engine='CYCLES';scene.cycles.samples=64;scene.cycles.use_denoising=False
scene.render.resolution_x=1160;scene.render.resolution_y=800;scene.render.resolution_percentage=100
scene.render.image_settings.file_format='PNG';scene.render.image_settings.color_mode='RGBA';scene.render.film_transparent=True
scene.world.color=(.36,.36,.36)
xmin,xmax,ymin,ymax=g['extent2'];ctr=Vector(((xmin+xmax)/2,(ymin+ymax)/2,0))
def light(n,delta,power,sz):
 l=bpy.data.lights.new(n,'AREA');l.energy=power;l.shape='DISK';l.size=sz;o=bpy.data.objects.new(n,l);scene.collection.objects.link(o);o.location=ctr+Vector(delta);o.rotation_euler=(ctr-o.location).to_track_quat('-Z','Y').to_euler()
light('key',(-8,13,20),2200,13);light('fill',(12,7,14),1000,12);light('rim',(0,-10,10),700,9)
bpy.ops.object.camera_add(location=(ctr.x,ctr.y,45));cam=bpy.context.object;cam.rotation_euler=(0,0,0);cam.data.type='ORTHO';cam.data.ortho_scale=xmax-xmin;scene.camera=cam
scene.view_settings.view_transform='AgX';scene.view_settings.look='AgX - Medium High Contrast'
for n,vis_o,vis_h in [('original',True,False),('marked',False,True),('overlay',True,True)]:
 # marked CB and CA-CB are shared; keep original ones only if necessary with correct original coordinates.
 for ob in orig:ob.hide_render=not vis_o
 for ob in mark:ob.hide_render=not vis_h
 if vis_h and not vis_o:
  for ob in orig:
   if ob.name.startswith('original 19 CB'):ob.hide_render=False
 # marked CB-Ca connection included explicitly in all state views via original geometry.
 scene.render.filepath=str(p/(n+'.png'));bpy.ops.render.render(write_still=True)
