from pathlib import Path
import bpy,json,math
from mathutils import Vector
p=Path(__file__).parent;g=json.load(open(p/'geometry.json'))
bpy.ops.object.select_all(action='SELECT');bpy.ops.object.delete(use_global=False)
def mat(n,c):
 m=bpy.data.materials.new(n);m.use_nodes=True;b=m.node_tree.nodes.get('Principled BSDF');b.inputs['Base Color'].default_value=(*c,1);b.inputs['Roughness'].default_value=.31;return m
back=mat('backbone',(.55,.62,.66));rib=mat('cool gray protein ribbon',(.43,.54,.60));oxygen=mat('oxygen',(.66,.14,.11));nitro=mat('nitrogen',(.13,.31,.55));sulfur=mat('sulfur',(.77,.52,.10));gold=mat('Glu62',(.82,.44,.09));purple=mat('Met65',(.43,.26,.58))
def sph(n,a,r,m):
 bpy.ops.mesh.primitive_uv_sphere_add(segments=28,ring_count=16,radius=r,location=a);o=bpy.context.object;o.name=n;o.data.materials.append(m)
 for f in o.data.polygons:f.use_smooth=True
 return o
def cyl(n,a,b,r,m):
 a,b=Vector(a),Vector(b);v=b-a
 if v.length<.001:return
 bpy.ops.mesh.primitive_cylinder_add(vertices=20,radius=r,depth=v.length,location=(a+b)/2);o=bpy.context.object;o.name=n;o.rotation_euler=v.to_track_quat('Z','Y').to_euler();o.data.materials.append(m)
 for f in o.data.polygons:f.use_smooth=True
 return o
def site(a):return gold if a['seq']==62 else purple if a['seq']==65 else back
def anchor(a):return a['seq'] in (62,65) and a['name']=='CA'
def side(a):return a['seq'] in (62,65) and a['name'] not in ('N','C','O')
def atommat(a):return site(a) if anchor(a) or side(a) and a['element']=='C' else {'N':nitro,'O':oxygen,'S':sulfur}.get(a['element'],back)
def addnodes(ids,group):
 ns=g['nodes'];objs=[]
 for i in ids:
  a=ns[i];objs.append(sph(f"{group} {a['seq']} {a['name']}",a['xyz'],.29 if anchor(a) else .19,atommat(a)))
 for i,j in g['bonds']:
  if i in ids and j in ids:
   a,b=ns[i],ns[j];m=site(a) if side(a) and side(b) and a['seq']==b['seq'] else back
   o=cyl(group+' bond',a['xyz'],b['xyz'],.10,m)
   if o:objs.append(o)
 return objs
local=addnodes({i for i,a in enumerate(g['nodes']) if 61<=a['seq']<=66},'local')
pair=addnodes({i for i,a in enumerate(g['nodes']) if side(a)},'pair')
context=addnodes({i for i,a in enumerate(g['nodes']) if side(a)},'context')
mesh=bpy.data.meshes.new('Local protein ribbon');mesh.from_pydata(g['vertices'],[],g['faces']);mesh.update();ob=bpy.data.objects.new('Residues 58–69 ribbon',mesh);bpy.context.collection.objects.link(ob);ob.data.materials.append(rib)
for f in mesh.polygons:f.use_smooth=True
context.append(ob)
scene=bpy.context.scene;scene.render.engine='CYCLES';scene.cycles.samples=48;scene.cycles.use_denoising=False
scene.render.threads_mode='FIXED';scene.render.threads=8
scene.render.resolution_percentage=100;scene.render.image_settings.file_format='PNG';scene.render.image_settings.color_mode='RGBA';scene.render.film_transparent=True;scene.world.color=(.32,.32,.32)
def light(n,loc,power,sz):
 l=bpy.data.lights.new(n,'AREA');l.energy=power;l.shape='DISK';l.size=sz;o=bpy.data.objects.new(n,l);scene.collection.objects.link(o);o.location=loc;o.rotation_euler=(-o.location).to_track_quat('-Z','Y').to_euler()
light('key',(-8,12,20),2000,12);light('fill',(12,6,15),1300,10);light('rim',(0,-12,13),1000,10)
bpy.ops.object.camera_add(location=(0,0,50));cam=bpy.context.object;cam.rotation_euler=(0,0,0);cam.data.type='ORTHO';scene.camera=cam
scene.view_settings.view_transform='AgX';scene.view_settings.look='AgX - Medium High Contrast'
for n,group,bb in [('local',local,'local_bounds'),('pair',pair,'pair_bounds'),('ribbon',context,'full_bounds')]:
 for o in local+pair+context:o.hide_render=(o not in group)
 x0,x1,y0,y1=g[bb];cam.location.x=(x0+x1)/2;cam.location.y=(y0+y1)/2;cam.data.ortho_scale=x1-x0
 scene.render.resolution_x=950;scene.render.resolution_y=round(950*(y1-y0)/(x1-x0))
 scene.render.filepath=str(p/(n+'.png'));bpy.ops.render.render(write_still=True)
