from pathlib import Path
import math
D=Path(__file__).resolve().parent
base=(D.parent/'double_slit.scene').read_text()
room=base[base.index('# --- table,'):base.index('# --- the coherent source:')]
cam=next(x for x in base.splitlines() if x.startswith('camera '))
pbr=base[base.index('pbr floor'):base.index('# wave cache:')]
header='material blk absorber\nmaterial table_m absorber\nmaterial steel ideal_mirror\nmaterial pl constant 1.5\n'
class Mesh:
 def __init__(self):self.v=[];self.f=[]
 def quad(self,a,b,c,d):
  n=len(self.v);self.v += [a,b,c,d];self.f += [(n,n+1,n+2),(n,n+2,n+3)]
 def rect(self,x0,y0,x1,y1):self.quad((x0,y0,0),(x1,y0,0),(x1,y1,0),(x0,y1,0))
 def save(self,name):
  p=D/(name+'.obj');p.write_text('o '+name+'\n'+''.join('v %.15g %.15g %.15g\n'%tuple(v) for v in self.v)+''.join('f '+' '.join(str(i+1) for i in f)+'\n' for f in self.f));return p.name
mono='wavelength 532e-9'
def write_ap(name,plate,aps,irr,lines,hu=.02,hv=.005,step=.0002):
 geom='';mats='';names=[]
 for i,m in enumerate(aps):
  n=f'{name}_opening{i+1}';names.append(n);geom+=f'mesh {n} material vacuum obj {m.save(n)}\n';mats+=f'pbr {n} virtual\n'
 text=header+f'mesh plate material blk obj {plate.save(name+"_plate")}\n'+geom+room+f'light plane_wave beam direction 0 0 1 position 0 0 -0.03 {lines} amplitude 1\n'+cam+'\npbr plate diffuse 0.02 0.02 0.025\n'+mats+pbr+f'wave light beam screen card center 0 0 0.3 normal 0 0 1 u 1 0 0 half {hu} {hv} step {step} irradiance {irr} pitch 2e-6 surfaces '+' '.join(names)+'\n'
 (D/(name+'.scene')).write_text(text)
def rects(name,centers,a,b,irr,lines,**kwargs):
 plate=Mesh();last=-.06;aps=[]
 for c in centers:
  l,r=c-a/2,c+a/2;plate.rect(last,-.02,l,.04);plate.rect(l,-.02,r,-b/2);plate.rect(l,b/2,r,.04);last=r
  m=Mesh();m.rect(l,-b/2,r,b/2);aps.append(m)
 plate.rect(last,-.02,.06,.04);write_ap(name,plate,aps,irr,lines,**kwargs)
rects('single_slit',[0],20e-6,100e-6,4e4,mono)
rects('triple_slit',[-100e-6,0,100e-6],20e-6,100e-6,1e4,mono)
rects('diffraction_grating',[i*40e-6 for i in range(-3,4)],8e-6,100e-6,1.3e4,'lines 6 450e-9 1 480e-9 1 510e-9 1 540e-9 1 590e-9 1 650e-9 1',hv=.004,step=.00025)
r=25e-6;angles=sorted({2*math.pi*j/64 for j in range(64)}|{math.atan2(y,x)%(2*math.pi) for x in [-.06,.06] for y in [-.02,.04]});inner=[];outer=[]
for t in angles:
 c,s=math.cos(t),math.sin(t);R=min(.06/abs(c) if abs(c)>1e-15 else math.inf,(.04 if s>0 else .02)/abs(s) if abs(s)>1e-15 else math.inf);inner.append((r*c,r*s,0));outer.append((R*c,R*s,0))
plate=Mesh();ap=Mesh();ap.v=[(0,0,0)]+inner
for j in range(len(angles)):
 k=(j+1)%len(angles);plate.quad(inner[j],outer[j],outer[k],inner[k]);ap.f.append((0,j+1,k+1))
write_ap('circular_aperture',plate,[ap],2e5,mono,.015,.012,.00025)
# Darker room for seeing the weak Airy rings.
p=D/'circular_aperture.scene';p.write_text(p.read_text().replace('pbr lamp emissive 25 23 20','pbr lamp emissive 5 4.6 4'))
def interferometer(name,mach):
 L=.0015;D0=.025;diag=(math.sqrt(.5),0,math.sqrt(.5));vy=(0,1,0);alpha=.0025;geom=[];mats=[]
 def add(n,c,u,v,a,b,mt,pbr):
  m=Mesh();m.quad(*[tuple(c[i]+su*a*u[i]+sv*b*v[i] for i in range(3)) for su,sv in [(-1,-1),(1,-1),(1,1),(-1,1)]]);geom.append(f'mesh {n} material {mt} obj {m.save(name+"_"+n)}');mats.append(f'pbr {n} {pbr}')
 add('bs1',(0,0,0),diag,vy,.00055,.00040,'bs','splitter 0.5')
 if mach:
  add('mirrorA',(0,0,L),diag,vy,.00050,.00040,'steel','mirror');u=(math.cos(math.pi/4+alpha),0,math.sin(math.pi/4+alpha));add('mirrorB',(L,0,0),u,vy,.00050,.00040,'steel','mirror');add('bs2',(L,0,L),diag,vy,.00055,.00040,'bs','splitter 0.5');center=(L+D0,0,L);normal=(1,0,0);axis=(0,0,1);camera='camera pinhole position 0.0238 0.0011 0.0030 look_at 0.0265 0 0.0015 up 0 1 0 vfov_deg 30 size 960 600'
 else:
  add('mirrorA',(0,0,L),(1,0,0),vy,.00050,.00040,'steel','mirror');add('mirrorB',(L,0,0),(-math.sin(alpha),0,math.cos(alpha)),vy,.00050,.00040,'steel','mirror');center=(0,0,-D0);normal=(0,0,-1);axis=(1,0,0);camera='camera pinhole position -0.0015 0.0011 -0.0223 look_at 0 0 -0.025 up 0 1 0 vfov_deg 30 size 960 600'
 add('card',center,axis,vy,.00055,.00045,'blk','wave_screen 0.82 0.82 0.80');geom+=['plane floor material blk point 0 -0.00065 0 normal 0 1 0','sphere lamp material blk center 0.012 0.018 -0.009 radius 0.007','sphere ball material steel center -0.003 -0.00035 0.003 radius 0.0003'];mats+=['pbr floor checker 0.45 0.45 0.45 0.13 0.14 0.16 0.003','pbr lamp emissive 15 15 15','pbr ball metal 0.75 0.7 0.6 rough 0.18'];xyz=lambda t:' '.join(str(v) for v in t)
 text=header+'material bs splitter 0.5\n'+'\n'.join(geom)+'\nlight gaussian beam position -0.003 0 0 direction 1 0 0 waist 0.00015 wavelength 532e-9 amplitude 1\n'+camera+'\n'+'\n'.join(mats)+'\nsky 0.03 0.04 0.055\nspp 128\ndepth 8\nexposure 1\n'+f'wave light beam screen card center {xyz(center)} normal {xyz(normal)} u {xyz(axis)} half 0.00055 0.00045 step 0.00002 irradiance 8 pitch 0.00001 transport_depth 5 surfaces bs1\n';(D/(name+'.scene')).write_text(text)
interferometer('michelson',False);interferometer('mach_zehnder',True)
(D/'thin_film.scene').write_text(header+'''plane floor material blk point 0 -0.03 0 normal 0 1 0
sphere filmA material pl center -0.034 -0.005 0.04 radius 0.025
sphere filmB material pl center 0.020 -0.005 0.035 radius 0.025
sphere filmC material pl center 0.073 -0.005 0.05 radius 0.025
sphere light1 material blk center -0.16 0.15 -0.10 radius 0.055
sphere light2 material blk center 0.14 0.09 -0.05 radius 0.045
camera pinhole position 0.02 0.045 -0.17 look_at 0.018 -0.006 0.04 up 0 1 0 vfov_deg 37 size 960 600
pbr floor checker 0.2 0.22 0.25 0.05 0.06 0.08 0.025
pbr filmA thinfilm 1.38 2.4 190e-9
pbr filmB thinfilm 1.38 2.4 300e-9
pbr filmC thinfilm 1.38 2.4 420e-9
pbr light1 emissive 8 8 8
pbr light2 emissive 5 5 5
sky 0.6 0.6 0.6
spp 256
depth 7
exposure 1.0
''')
