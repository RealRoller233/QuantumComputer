"""Extract base geometry from the repository's Blender 5.0 assembly, with Python 3.14.
Reads SDNA fields of this specific file. Does not execute embedded code or evaluate
modifiers. The original Blender file remains the source for editing and rendering.
"""
import compression.zstd as z, struct, re, math, json
from pathlib import Path
from collections import Counter
import gzip, hashlib
p=Path('results/ce-assembly/vacuum_bench.blend')
b=z.decompress(p.read_bytes())
assert b.startswith(b'BLENDER17-01v0500')
pos=17
blocks={}
sequence=[]
bycode={}
while pos<len(b):
    code,sdna,ptr,size,num=struct.unpack_from('<4sIQQQ',b,pos)
    code=code.rstrip(b'\0')
    offset=pos+32
    sequence.append((offset,size,sdna,num,ptr))
    blocks[ptr]=(offset,size,sdna,num)
    bycode.setdefault(code,[]).append(ptr)
    pos=offset+size
pos=blocks[bycode[b'DNA1'][0]][0]+4
def u(fmt='H'):
    global pos
    n=struct.unpack_from('<'+fmt,b,pos)[0];pos+=struct.calcsize('<'+fmt)
    return n
def marker(m):
    global pos
    while b[pos:pos+1]==b"\0":pos+=1
    assert b[pos:pos+4]==m,(pos,b[pos:pos+4])
    pos+=4
def strings(m):
    global pos
    marker(m); out=[]
    for _ in range(u('I')):
        end=b.index(b'\0',pos)
        out.append(b[pos:end].decode())
        pos=end+1
    return out
names=strings(b'NAME')
types=strings(b'TYPE')
marker(b'TLEN')
sizes=[u() for t in types]
marker(b'STRC')
dna={}
order=[]
for _ in range(u('I')):
    n=types[u()];order.append(n)
    fields=dna[n]={};ofs=0
    for _ in range(u()):
        t,name=u(),names[u()]
        size=(8 if name.startswith(('*','(*')) else sizes[t])*math.prod(map(int,re.findall(r'\[(\d+)\]',name)))
        fields[name.strip('*').split('[')[0]]=(ofs,types[t],size)
        ofs+=size
def field(offset,kind,name,fmt='Q'):
    start=offset+dna[kind][name][0]
    if fmt=='s':return b[start:b.index(b'\0',start)].decode()
    if fmt=='off':return start
    return struct.unpack_from('<'+fmt,b,start)[0]
def label(ptr):
    return field(blocks[ptr][0],'ID','name','s')[2:]
def off(ptr):return blocks[ptr][0]
def ob(k,f,fmt='Q'):return field(off(k),'Object',f,fmt)
def vec(o,k,n):return struct.unpack_from('<3f',b,field(o,k,n,'off'))
def mat(m):
    ptr=field(off(m),order[blocks[m][2]],'mat')
    return label(struct.unpack_from('<Q',b,off(ptr))[0]) if ptr else ''

def array(ptr,fmt,count):
    return struct.unpack_from('<'+str(count)+fmt,b,off(ptr))

index={r[0]:i for i,r in enumerate(sequence)}
def mesh(ptr):
    o=off(ptr)
    def count(n):return field(o,'Mesh',n,'i')
    # Blender reuses temporary attribute pointers during serialization.
    # Resolve the named data blocks inside each individual mesh.
    props={}
    for i in range(index[o]+1,len(sequence)):
        pos,size,typ,n,k=sequence[i]
        if order[typ]=='Mesh':break
        if size in (9,13) and b[pos:pos+size] in (b'position\0',b'.corner_vert\0'):
            props[b[pos:pos+size-1]]=sequence[i+1][:2]
    def values(name,fmt,n):
        pos,size=props[name]
        assert size==4*n
        return struct.unpack_from('<'+str(n)+fmt,b,pos)
    vertices=values(b'position','f',count('totvert')*3)
    corners=values(b'.corner_vert','i',count('totloop'))
    assert min(corners)>=0 and max(corners)<count('totvert')
    offsets=array(field(o,'Mesh','poly_offset_indices'),'i',count('totpoly')+1)
    faces=[]
    for start,end in zip(offsets,offsets[1:]):
        for i in range(start+1,end-1):
            faces.extend((corners[start],corners[i],corners[i+1]))
    return dict(v=[round(x,8) for x in vertices],i=faces)

def curve(ptr):
    o=off(ptr)
    n=off(field(o,'Curve','nurb'))
    is_bezier=bool(field(n,'Nurb','bezt'))
    h=field(n,'Nurb','bezt' if is_bezier else 'bp')
    stride=sizes[types.index('BezTriple' if is_bezier else 'BPoint')]
    coords=[list(struct.unpack_from('<9f' if is_bezier else '<3f',b,off(h)+i*stride))
            for i in range(field(n,'Nurb','pntsu','i'))]
    return dict(path=coords,radius=field(o,'Curve','ext2','f'))

scene=dict(sha256=hashlib.sha256(p.read_bytes()).hexdigest(),meshes=[],objects=[],
           palette={label(k):vec(off(k),'Material','r') for k in bycode[b'MA']})
cache={}
for k in bycode[b'OB']:
    kind=ob(k,'type','h')
    if kind not in (1,2): continue
    m=ob(k,'data')
    material=mat(m)
    geom=mesh(m) if kind==1 else curve(m)
    digest=hashlib.sha256(json.dumps(geom).encode()).hexdigest()
    if digest not in cache:
        cache[digest]=len(cache)
        scene['meshes'].append(geom)
    record=dict(name=label(k),material=material,mesh=cache[digest],timed=bool(ob(k,'adt')),
                position=vec(off(k),'Object','loc'),rotation=vec(off(k),'Object','rot'),
                scale=vec(off(k),'Object','size'))
    if material=='Atoms':
        scene['atom']=record['mesh']
    elif material not in ('Midnight','Grid','Address'):
        scene['objects'].append(record)
print(len(scene['objects']),len(cache),Counter(o['material'] for o in scene['objects']))
target=Path('ui/bench.json.gz')
target.write_bytes(gzip.compress(json.dumps(scene,separators=(',',':')).encode(),mtime=0))
print(target,target.stat().st_size)
