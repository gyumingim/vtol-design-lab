import zipfile,re,sys,json,numpy as np,trimesh,hashlib,os
from manifold3d import Manifold,Mesh
B='C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/body/'
A=np.pi*1.75**2/4
def objs(z):
    t=z.read('3D/3dmodel.model').decode('utf8') ; extra=[n for n in z.namelist() if n.startswith('3D/Objects')]
    txt={'':t}; [txt.update({n:z.read(n).decode('utf8')}) for n in extra]
    M={}
    for f,s in txt.items():
        for m in re.finditer(r'<object id="(\d+)"[^>]*>\s*<mesh>(.*?)</mesh>',s,re.S):
            v=np.array(re.findall(r'<vertex x="([^"]+)" y="([^"]+)" z="([^"]+)"',m[2]),float); q=np.array(re.findall(r'<triangle v1="(\d+)" v2="(\d+)" v3="(\d+)"',m[2]),int); M[f.lstrip('/'),m[1]]=(v,q)
    C={}
    for m in re.finditer(r'<object id="(\d+)"[^>]*>\s*<components>(.*?)</components>',t,re.S):
        C[m[1]]=[(re.search(r'path="([^"]+)"',c)[1].lstrip('/') if 'path=' in c else '',re.search(r'objectid="(\d+)"',c)[1],re.search(r'transform="([^"]+)"',c)[1] if 'transform=' in c else None) for c in re.findall(r'<component [^>]*>',m[2])]
    I={re.search(r'objectid="(\d+)"',c)[1]:np.array(re.search(r'transform="([^"]+)"',c)[1].split(),float).reshape(4,3) for c in re.findall(r'<item [^>]*>',t)}
    return M,C,I
NARC=[0]
def gcode(z):
    n=[a for a in z.namelist() if a.endswith('.gcode')]; g=z.read(n[0]).decode('utf8','replace').splitlines(); X=Y=0.;Z=0.;ob=None;ft='';L=[]
    for l in g:
        if l.startswith('; start printing object'): ob=int(l.rsplit(':',1)[1])
        elif l.startswith('; stop printing object'): ob=None
        elif l.startswith('; Z_HEIGHT:'): Z=float(l.split(':')[1])
        elif l.startswith('; FEATURE:'): ft=l[10:].strip()
        elif l[:3] in('G0 ','G1 ','G2 ','G3 '):
            m=dict(re.findall(r'([XYEIJ])(-?\d*\.?\d+)',l.split(';')[0])); x,y,e=float(m.get('X',X)),float(m.get('Y',Y)),float(m.get('E',0))
            if e>0 and l[1] in '23' and ('I' in m or 'J' in m):
                NARC[0]+=1; cx,cy=X+float(m.get('I',0)),Y+float(m.get('J',0)); a0=np.arctan2(Y-cy,X-cx); da=np.arctan2(y-cy,x-cx)-a0; r_=np.hypot(X-cx,Y-cy)
                if l[1]=='3': da=da%(2*np.pi) or 2*np.pi
                else: da=-((-da)%(2*np.pi) or 2*np.pi)
                k_=max(1,int(np.ceil(abs(da)*r_/.3))); t_=a0+da*np.arange(k_+1)/k_; px,py=cx+r_*np.cos(t_),cy+r_*np.sin(t_); px[-1],py[-1]=x,y
                for q_ in range(k_): L.append((px[q_],py[q_],px[q_+1],py[q_+1],round(Z,3),e*A/k_,ob or -1,ft))
            elif e>0 and(x!=X or y!=Y): L.append((X,Y,x,y,round(Z,3),e*A,ob or -1,ft))
            X,Y=x,y
    print('arcs',NARC[0]); return n,L,g
def man(v,q): return Manifold(Mesh(v.astype(np.float32),q.astype(np.uint32)))
def run(f):
    print('=====',f); z=zipfile.ZipFile(B+f); M,C,I=objs(z); n,L,g=gcode(z); ms=z.read('Metadata/model_settings.config').decode(); ps=json.loads(z.read('Metadata/project_settings.config')); si=z.read('Metadata/slice_info.config').decode()
    raw=z.read(n[0]); md=[a for a in z.namelist() if a.endswith('.md5')]; print('gcode md5 ok',[z.read(a).decode().strip().lower()==hashlib.md5(raw).hexdigest() for a in md], 'time/weight',re.findall(r'key="(?:prediction|weight)" value="([^"]+)"',si),'warn',re.findall(r'<warning[^>]*>',si))
    print({k:ps.get(k) for k in('printer_model','nozzle_diameter','layer_height','initial_layer_print_height','curr_bed_type','nozzle_temperature','textured_plate_temp','enable_support','brim_type','brim_width','wall_loops','xy_hole_compensation','xy_contour_compensation','elefant_foot_compensation','filament_type','filament_flow_ratio','filament_settings_id','sparse_infill_density')})
    a=np.array([l[:6] for l in L]); ex=[(i,l) for i,l in enumerate(L) if l[7] not in('Custom',)]; b=np.array([l[:4] for i,l in ex]); print('gcode XY range',b[:,[0,2]].min().round(1),b[:,[0,2]].max().round(1),b[:,[1,3]].min().round(1),b[:,[1,3]].max().round(1))
    idn=dict((x,y) for y,x in re.findall(r'<object identify_id="(\d+)" name="([^"]*)"',si))
    out={}
    for m in re.finditer(r'<object id="(\d+)">(.*?)</object>',ms,re.S):
        o,s=m[1],m[2]; nm=re.search(r'key="name" value="([^"]*)"',s)[1]; head=s.split('<part')[0]; print('--',nm,dict((k,v) for k,v in re.findall(r'key="([^"]+)" value="([^"]*)"',head) if k not in('name','extruder')),'mods',re.findall(r'subtype="(\w+)">\s*<metadata key="name" value="([^"]*)"',s))
        p,c,tr=C[o][0]; v,q=M[(p,c)] if (p,c) in M else M[('',c)]; T=np.array((tr or '1 0 0 0 1 0 0 0 1 0 0 0').split(),float).reshape(4,3); v=v@T[:3]+T[3]; w=v@I[o][:3]+I[o][3]
        t=trimesh.Trimesh(w,q,process=False); mm=man(w,q); D=sorted(mm.decompose(),key=lambda d:-d.volume()); print('   watertight',t.is_watertight,'status',mm.status(),'vol',round(mm.volume(),1),'bodies',[round(d.volume(),3) for d in D],'bbox',t.bounds.round(2).tolist())
        for sp in ('test/stl/' if '시험' in f else 'stl/',)+(('stl/',) if '시험' in f else ()):
            fp=B+sp+nm+'.stl'
            if os.path.exists(fp):
                s_=trimesh.load(fp); s_.merge_vertices(); v0=v-[*(v.min(0)+v.max(0))[:2]/2,v[:,2].min()]; sv=s_.vertices-[*(s_.vertices.min(0)+s_.vertices.max(0))[:2]/2,s_.vertices[:,2].min()]
                m1=man(v0,q); m2=man(sv,s_.faces); print('   vs',sp+nm,'stl wt',s_.is_watertight,'vol',round(m2.volume(),1),'symdiff',round((m1-m2).volume()+(m2-m1).volume(),3),'mm3')
        i=int(idn.get(nm,-1)); S=[l for l in L if (l[6]==i or len(idn)==1) and l[7] not in ('Brim','Custom')]; vol=sum(l[5] for l in S); print('   extruded',round(vol*1.24e-3,1),'g; / solid =',round(vol/mm.volume(),3),'features',{k:round(sum(l[5] for l in S if l[7]==k)*1.24e-3,1) for k in sorted({l[7] for l in S})})
        zs=sorted({l[4] for l in S}); V={}; [V.__setitem__(l[4],V.get(l[4],0)+l[5]) for l in S]; r=[]
        for k,zz in enumerate(zs):
            hh=zz-(zs[k-1] if k else 0); ar=mm.slice(float(zz-hh/2)).area(); r.append(V[zz]/hh/max(ar,1e-6))
        r=np.array(r); print('   layers',len(zs),'z0',zs[0],'top',zs[-1],'per layer fill min/med/max',r.min().round(3),np.median(r).round(3),r.max().round(3),'min at z',zs[int(r.argmin())],'contact area',round(mm.slice(.1).area()))
        # unsupported: area of layer not over previous grown by .45 mm
        U=[]; pv=None
        for zz in np.arange(.1,mm.bounding_box()[5]-.05,.2):
            c=mm.slice(float(zz))
            if pv is not None:
                u=(c-pv.offset(.45)); 
                if u.area()>.5: U.append((round(float(zz)+.1,1),round(u.area(),1),[tuple(np.round(np.array(p).ptp(0) if hasattr(np.array(p),'ptp') else np.ptp(np.array(p),axis=0),1)) for p in u.to_polygons() if len(p)>2][:4]))
                isl=[p for p in c.decompose() if (p^pv).area()<1e-3 and p.area()>.01]
                if isl: print('   ISLAND z',round(zz+.1,1),[(round(p.area(),2),np.round(p.bounds(),1).tolist()) for p in isl])
            pv=c
        print('   overhang layers',len(U),U[:14]); out[nm]=(v0 if 'v0' in dir() else v,q)
if __name__=="__main__":
    for f in sys.argv[1:]: run(f)
