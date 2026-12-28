import zipfile,re,numpy as np,trimesh,glob,os,xml.etree.ElementTree as ET
J='C:/Users/a3162/Documents/GitHub/vtol-design-lab-thin/concept_thin/cad/joints'
for f in sorted(glob.glob(J+'/3mf/C[346]*.3mf')):
    z=zipfile.ZipFile(f); ms=z.read('Metadata/model_settings.config').decode(); T=ET.fromstring(ms); M={}
    for n in z.namelist():
        if n.endswith('.model'):
            for ob in re.findall(r'<object id="(\d+)"[^>]*>(.*?)</object>',z.read(n).decode(),re.S):
                v=np.array(re.findall(r'<vertex x="([^"]+)" y="([^"]+)" z="([^"]+)"',ob[1]),float); t=np.array(re.findall(r'<triangle v1="(\d+)" v2="(\d+)" v3="(\d+)"',ob[1]),int)
                if len(v): M[n,ob[0]]=trimesh.Trimesh(v,t,process=False)
    print(os.path.basename(f),len(M),'meshes')
    for o in T.findall('object'):
        nm=[m.get('value') for m in o.findall('metadata') if m.get('key')=='name'][0]; pr={m.get('key'):m.get('value') for m in o.findall('metadata') if m.get('key') in('wall_loops','sparse_infill_density')}; s=trimesh.load(f'{J}/stl/{nm}.stl')
        cand=[m for m in M.values() if len(m.faces)==len(s.faces)]; ok=[m for m in cand if abs(m.volume-s.volume)<1e-3*s.volume and np.allclose(np.sort(m.extents),np.sort(s.extents),atol=2e-3)]
        dm=min([np.abs((m.vertices-m.bounds.mean(0))[m.faces].reshape(-1,3)-(s.vertices-s.bounds.mean(0))[s.faces].reshape(-1,3)).max() for m in ok],default=9)
        parts=[(p.get('subtype'),[m.get('value') for m in p.findall('metadata') if m.get('key')=='name'][0],{m.get('key'):m.get('value') for m in p.findall('metadata') if m.get('key') in('wall_loops','sparse_infill_density','sparse_infill_pattern')}) for p in o.findall('part')]
        print('  ',nm,pr,'same mesh',len(ok)>0,'max vertex diff',round(float(dm),4),'watertight',s.is_watertight,s.extents.round(1),'mods',[(a[1],a[2].get('sparse_infill_density'),a[2].get('wall_loops')) for a in parts if a[0]!='normal_part'])
