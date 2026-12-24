// Blender base geometry is baked once by export_bench.py. All lengths in the
// gate scene are micrometres, while the apparatus uses Blender's metres.
import * as T from './vendor/three.module.min.js'
import {OrbitControls} from './vendor/OrbitControls.js'

const V = (x,y,z) => new T.Vector3(x,y,z)
const simple = (color,opacity=1) => new T.MeshBasicMaterial({
  color,transparent:opacity<1,opacity,depthWrite:opacity===1,side:T.DoubleSide
})
function add(parent,geometry,material,position){
  const mesh=new T.Mesh(geometry,material)
  if(position)mesh.position.copy(position)
  parent.add(mesh)
  return mesh
}
function segment(parent,a,b,r,material){
  const d=b.clone().sub(a)
  const beam=add(parent,new T.CylinderGeometry(r,r,d.length(),16),material,a.clone().lerp(b,.5))
  beam.quaternion.setFromUnitVectors(V(0,1,0),d.normalize())
  return beam
}
function ring(parent,pos,r,col,opacity=.9){
  const item=add(parent,new T.TorusGeometry(r,r*.042,8,64),simple(col,opacity),pos)
  item.rotation.x=Math.PI/2
  return item
}
function haloTexture(){
  const canvas=document.createElement('canvas')
  canvas.width=canvas.height=128
  const ctx=canvas.getContext('2d')
  const g=ctx.createRadialGradient(64,64,0,64,64,64)
  for(const [i,a] of [[0,1],[.17,.83],[.4,.31],[.7,.08],[1,0]])g.addColorStop(i,'rgba(255,255,255,'+a+')')
  ctx.fillStyle=g;ctx.fillRect(0,0,128,128)
  return new T.CanvasTexture(canvas)
}
function geometry(m){
  if(m.path){
    const path=new T.CurvePath()
    const at=(point,i=0)=>V(...point.slice(i,i+3))
    for(let i=1;i<m.path.length;i++){
      const a=m.path[i-1],b=m.path[i]
      path.add(a.length===9?new T.CubicBezierCurve3(at(a,3),at(a,6),at(b),at(b,3)):
                              new T.LineCurve3(at(a),at(b)))
    }
    return new T.TubeGeometry(path,Math.max(40,m.path.length*3),m.radius,8)
  }
  const geo=new T.BufferGeometry()
  geo.setAttribute('position',new T.Float32BufferAttribute(m.v,3))
  geo.setIndex(m.i)
  geo.computeVertexNormals()
  return geo
}
function buildBench(model,shapes){
  const group=new T.Group(), lights=[], byShape=new Map()
  group.rotation.x=-Math.PI/2
  for(const o of model.objects){
    const k=o.mesh+'-'+o.material+(o.timed?'-'+o.name:'')
    if(!byShape.has(k))byShape.set(k,[])
    byShape.get(k).push(o)
  }
  for(const list of byShape.values()){
    const {mesh,material,name,timed}=list[0]
    const color=new T.Color(...model.palette[material])
    const glass=/cutaway|Viewport/.test(material)
    const mat=timed?simple(color):new T.MeshPhongMaterial({
      color,shininess:42,specular:0x363f4e,flatShading:true,
      transparent:glass,opacity:glass?.43:1,depthWrite:!glass,side:glass?T.DoubleSide:T.FrontSide
    })
    const part=new T.InstancedMesh(shapes[mesh],mat,list.length)
    list.forEach((o,i)=>{
      const rotation=new T.Quaternion().setFromEuler(new T.Euler(...o.rotation,'ZYX'))
      part.setMatrixAt(i,new T.Matrix4().compose(V(...o.position),rotation,V(...o.scale)))
    })
    part.userData.names=list.map(o=>o.name)
    group.add(part)
    if(timed)lights.push({part,name,material})
  }
  return {group,lights}
}
function illuminate(bench,e,overview){
  const active={load:/mot|push|repump/i,move:/slm|aod/i,cz:/420|1013/,
    syndrome:/420|1013|global_raman|imaging/i,
    modmul:/420|1013/,iqft:/420|1013|global_raman/,
    readout:/imaging|collection/i,postprocess:/imaging|collection/i,
    hold:/slm/i,h:/global_raman/,x:/global_raman/}
  for(const {part,name} of bench.lights){
    part.visible=overview||!!active[e.kind]?.test(name)||
      (e.kind==='h'&&name===(/^h-/.test(e.event_id)?e.event_id:'h-1'))
  }
}
function trackAt(samples,t){
  let j=samples.findIndex(a=>a[0]>=t)
  if(j<0)return samples.at(-1)[1]
  if(j===0)return samples[0][1]
  const [x,y]=samples[j-1],[u,v]=samples[j]
  return y+(t-x)/(u-x)*(v-y)
}
function makeGate(data,events,atomShape,texture){
  const group=new T.Group(), points=new Map(),atoms=new Map(),moves=[]
  const array=!!data.sites, size=array?1:.29
  const xyz=([x,y,z])=>array?V(y*1e6-11.4,z*1e6,x*1e6):V(x*1e6-3,z*1e6,-y*1e6)
  const grid=new T.GridHelper(array?60:12,array?30:24,0x3c618b,0x203b5f)
  grid.position.y=-.6*size
  grid.material.transparent=true;grid.material.opacity=.62
  group.add(grid)
  if(array){
    for(const s of data.sites){
      const pos=xyz([s.x_um*1e-6,s.y_um*1e-6,0])
      ring(group,pos,1.32,s.atom_id?0x49dee0:0x48698e)
      if(s.atom_id)points.set(s.atom_id,pos)
    }
    events.forEach((e,i)=>{
      if(e.kind!=='move')return
      const a=xyz(e.start_xyz_m),b=xyz(e.end_xyz_m)
      ring(group,b,1.18,0xbba1ff)
      moves.push({a,b,id:e.atom_ids[0],i})
    })
  }else{
    for(const row of data.moves){
      const a=xyz(JSON.parse(row.start_xyz_m)), b=xyz(JSON.parse(row.end_xyz_m))
      points.set(row.atom_id,a)
      ring(group,a,.47,0x49dee0)
      if(a.distanceTo(b)>.01)ring(group,b,.47,0xbba1ff)
      moves.push({a,b,id:row.atom_id,i:events.findIndex(e=>e.kind==='move')})
    }
  }
  for(const m of moves){
    const path=new T.Line(new T.BufferGeometry().setFromPoints([m.a,m.b]),
      new T.LineDashedMaterial({color:0x79a7d6,transparent:true,opacity:.5,dashSize:size*.5,gapSize:size*.36}))
    path.computeLineDistances();group.add(path)
    m.path=path
  }
  for(const [id,pos] of points){
    const node=new T.Group()
    node.position.copy(pos)
    const core=add(node,atomShape,simple(0xd9fff9))
    core.scale.setScalar(size*3.7)
    const glow=new T.Sprite(new T.SpriteMaterial({map:texture,color:0x21f5f5,transparent:true,
      blending:T.AdditiveBlending,depthWrite:false}))
    glow.scale.setScalar(size*5.2);node.add(glow)
    const target=ring(node,V(0,0,0),size*1.55,0xffbd64)
    const beam=segment(node,V(0,0,0),V(0,size*9,0),.22*size,simple(0xffb057,.67))
    const envelope=segment(node,V(0,0,0),V(0,size*9,0),.84*size,simple(0xffc16b,.13))
    atoms.set(id,{node,target,glow,beam,envelope});group.add(node)
  }
  const bridge=add(group,new T.CylinderGeometry(.14*size,.14*size,1,20),simple(0xe5adff))
  const colors={move:0x51e1fe,h:0xffb253,x:0xf182ff,cz:0xbba1ff,readout:0xff729a}
  function update(i,u){
    const e=events[i],pulse=Math.sin(Math.PI*u)
    for(const m of moves){
      const obj=atoms.get(m.id).node
      m.path.material.opacity=i===m.i?.98:i<m.i?.45:.12
      if(i<m.i)obj.position.copy(m.a)
      else if(i>m.i)obj.position.copy(m.b)
      else if(data.tracks?.[m.id]){
        const x=trackAt(data.tracks[m.id],e.start_s+e.duration_s*u)
        obj.position.copy(m.a).addScaledVector(m.b.clone().sub(m.a).normalize(),x)
      }else obj.position.lerpVectors(m.a,m.b,u*u*u*(10-15*u+6*u*u))
    }
    for(const [id,obj] of atoms){
      const site=data.optics?.[i]?.sites?.[id]
      if(site?.xyz_m)obj.node.position.copy(xyz(site.xyz_m))
      const moving=e.kind!=='move'||moves.some(m=>m.id===id&&m.i===i&&m.a.distanceTo(m.b)>.001)
      const active=moving&&e.atom_ids.includes(id)&&!!colors[e.kind]
      obj.target.visible=obj.beam.visible=obj.envelope.visible=active
      obj.glow.material.color.setHex(active?colors[e.kind]:0x26edff)
      if(active){
        for(const part of [obj.target,obj.beam,obj.envelope])part.material.color.setHex(colors[e.kind])
        obj.beam.material.opacity=.45+.5*pulse
        obj.target.scale.setScalar(1+.18*pulse)
      }
    }
    bridge.visible=e.kind==='cz'
    if(bridge.visible){
      const [a,b]=e.atom_ids.map(id=>atoms.get(id).node.position)
      bridge.position.lerpVectors(a,b,.5)
      const d=b.clone().sub(a)
      bridge.scale.set(1+pulse,d.length(),1+pulse)
      bridge.quaternion.setFromUnitVectors(V(0,1,0),d.normalize())
    }
  }
  return {group,update}
}
function makeShorGate(data,events,atomShape,texture){
  const group=new T.Group(),atoms=new Map(),moveMap=new Map(),paths=[],patchFrames=new Map()
  const is102=!!data.encoded_6logical_layout
  const size=is102?.42:.82
  const xyz=([x,y,z])=>V(x*1e6,z*1e6,-y*1e6)
  const maxAbsX=Math.max(14,...data.sites.map(s=>Math.max(Math.abs(s.x_um),Math.abs(s.target_x_um??s.x_um))))
  const gridSize=Math.ceil((maxAbsX*2+26)/10)*10
  const grid=new T.GridHelper(gridSize,Math.max(20,Math.round(gridSize/2)),0x3c618b,0x203b5f)
  grid.position.y=-.6*size
  grid.material.transparent=true;grid.material.opacity=.58
  group.add(grid)

  // Optional 3D patch boundary frames for 6 x d=3 (102-atom) surface-code layout
  if(Array.isArray(data.patch_boxes)){
    for(const pb of data.patch_boxes){
      const hw=pb.half_w_um,hh=pb.half_h_um,cx=pb.cx_um,cy=pb.cy_um
      const pts=[
        xyz([(cx-hw)*1e-6,(cy-hh)*1e-6,0]),
        xyz([(cx+hw)*1e-6,(cy-hh)*1e-6,0]),
        xyz([(cx+hw)*1e-6,(cy+hh)*1e-6,0]),
        xyz([(cx-hw)*1e-6,(cy+hh)*1e-6,0]),
        xyz([(cx-hw)*1e-6,(cy-hh)*1e-6,0]),
      ]
      const baseCol=pb.is_control?0xc89eff:0x3ec8df
      const mat=new T.LineBasicMaterial({color:baseCol,transparent:true,opacity:.82})
      const loop=new T.Line(new T.BufferGeometry().setFromPoints(pts),mat)
      loop.position.y=-.15
      group.add(loop)
      // Translucent floor plate per patch
      const plateMat=simple(baseCol,.09)
      const plate=add(group,new T.PlaneGeometry(hw*2,hh*2),plateMat,V(cx,-0.22,-cy))
      plate.rotation.x=-Math.PI/2
      patchFrames.set(pb.patch_index,{loop,mat,plate,plateMat,baseCol})
    }
  }

  const roleColor={work:0x49dee0,control:0xffbd64,reuse_ctrl:0xbba1ff,z_anc:0x52b6ff,x_anc:0xffc66d}
  const roleGlow={work:0x26edff,control:0xffbe55,reuse_ctrl:0xc2a3ff,z_anc:0x3b9eff,x_anc:0xffb84d}
  const moveIdx=events.findIndex(e=>e.kind==='move'&&e.moves?.length)

  for(const s of data.sites){
    const startPos=xyz([s.x_um*1e-6,s.y_um*1e-6,0])
    const endPos=xyz([(s.target_x_um??s.x_um)*1e-6,(s.target_y_um??s.y_um)*1e-6,0])
    const isAnc=s.role==='z_anc'||s.role==='x_anc'
    const rScale=is102?(isAnc?.45:.58):1.0
    if(startPos.distanceTo(endPos)>.05){
      ring(group,startPos,1.02*rScale,0x456386,.55)
      const path=new T.Line(new T.BufferGeometry().setFromPoints([startPos,endPos]),
        new T.LineDashedMaterial({color:roleColor[s.role]||0x79a7d6,transparent:true,opacity:.36,dashSize:.45,gapSize:.35}))
      path.computeLineDistances();group.add(path)
      paths.push(path)
    }
    ring(group,endPos,1.16*rScale,roleColor[s.role]||0x49dee0,isAnc?.62:.9)
    moveMap.set(s.atom_id,{a:startPos,b:endPos,role:s.role})
    const node=new T.Group()
    node.position.copy(startPos)
    const core=add(node,atomShape,simple(isAnc?roleColor[s.role]:0xd9fff9))
    core.scale.setScalar(size*(isAnc?2.7:3.6))
    const glow=new T.Sprite(new T.SpriteMaterial({map:texture,color:roleGlow[s.role]||0x21f5f5,transparent:true,
      blending:T.AdditiveBlending,depthWrite:false}))
    glow.scale.setScalar(size*(isAnc?3.6:5.0));node.add(glow)
    const target=ring(node,V(0,0,0),size*(isAnc?1.25:1.55),roleColor[s.role]||0xffbd64)
    const beam=segment(node,V(0,0,0),V(0,size*9.2,0),.2*size,simple(0xffb057,.65))
    const envelope=segment(node,V(0,0,0),V(0,size*9.2,0),.76*size,simple(0xffc16b,.12))
    atoms.set(s.atom_id,{node,core,target,glow,beam,envelope,role:s.role,isAnc})
    group.add(node)
  }

  const maxLinks=Math.max(1,Math.min(180,Math.max(...events.map(e=>(e.links||[]).length))))
  const bridges=[]
  const pulses=[]
  const pulseGeo=new T.SphereGeometry(.22*size,10,10)
  for(let k=0;k<maxLinks;k++){
    const b=add(group,new T.CylinderGeometry(.11*size,.11*size,1,12),simple(0xe5adff,.88))
    b.visible=false
    bridges.push(b)
    if(k<24){
      const p=add(group,pulseGeo,simple(0xffffff,.95))
      p.visible=false
      pulses.push(p)
    }
  }
  const colors={move:0x51e1fe,h:0xffb253,x:0xf182ff,cz:0xbba1ff,syndrome:0x4ce0ff,modmul:0xc996ff,iqft:0x66e3ff,readout:0xff729a,postprocess:0x5be6b4}

  function update(i,u){
    const e=events[i],pulse=Math.sin(Math.PI*u)
    const smooth=u*u*u*(10-15*u+6*u*u)
    for(const path of paths){
      path.material.opacity=moveIdx>=0?(i===moveIdx?.92:i<moveIdx?.42:.12):.12
    }
    for(const [id,m] of moveMap){
      const node=atoms.get(id).node
      if(moveIdx<0||i>moveIdx)node.position.copy(m.b)
      else if(i<moveIdx)node.position.copy(m.a)
      else node.position.lerpVectors(m.a,m.b,smooth)
    }
    const meas=e.measured_map||null
    const firedSet=e.fired_ancillas?.length?new Set(e.fired_ancillas):null
    const corrSet=e.corrected_patches?.length?new Set(e.corrected_patches):null
    const errSet=e.error_patches?.length?new Set(e.error_patches):null

    // Highlight 3D patch boundary frames for PyMatching corrections / residual errors
    for(const [pIdx,pf] of patchFrames){
      if(errSet?.has(pIdx)){
        pf.mat.color.setHex(0xff4d6d);pf.plateMat.color.setHex(0xff4d6d);pf.plateMat.opacity=.24+.14*pulse
      }else if(corrSet?.has(pIdx)){
        pf.mat.color.setHex(0x34e89e);pf.plateMat.color.setHex(0x34e89e);pf.plateMat.opacity=.22+.14*pulse
      }else if(e.stage_meta?.target_patch===pIdx||((e.kind==='modmul'||e.kind==='readout')&&pIdx===0)){
        pf.mat.color.setHex(0xd6a6ff);pf.plateMat.color.setHex(0xd6a6ff);pf.plateMat.opacity=.18+.08*pulse
      }else{
        pf.mat.color.setHex(pf.baseCol);pf.plateMat.color.setHex(pf.baseCol);pf.plateMat.opacity=.09
      }
    }

    for(const [id,obj] of atoms){
      const inEvent=e.atom_ids.includes(id)
      const isFired=!!firedSet?.has(id)
      const active=(inEvent&&!!colors[e.kind])||isFired
      const mVal=meas&&Object.prototype.hasOwnProperty.call(meas,id)?meas[id]:null
      if(mVal!==null){
        if(mVal===1){
          obj.core.material.color.setHex(0xffe1ee)
          obj.glow.material.color.setHex(0xff649c)
          obj.glow.scale.setScalar(size*(5.8+1.1*pulse))
          obj.target.visible=obj.beam.visible=obj.envelope.visible=true
          for(const part of [obj.target,obj.beam,obj.envelope])part.material.color.setHex(0xff649c)
          obj.beam.material.opacity=.48+.45*pulse
          obj.target.scale.setScalar(1+.2*pulse)
        }else if(mVal===0){
          obj.core.material.color.setHex(0x526a8b)
          obj.glow.material.color.setHex(0x284369)
          obj.glow.scale.setScalar(size*2.9)
          obj.target.visible=obj.beam.visible=obj.envelope.visible=false
        }else{
          obj.core.material.color.setHex(0x6d404d)
          obj.glow.material.color.setHex(0x5c303c)
          obj.glow.scale.setScalar(size*2.5)
          obj.target.visible=obj.beam.visible=obj.envelope.visible=false
        }
        continue
      }
      if(isFired){
        obj.core.material.color.setHex(0xfff0d4)
        obj.glow.material.color.setHex(0xff4e2a)
        obj.glow.scale.setScalar(size*(7.2+2.2*pulse))
        obj.target.visible=obj.beam.visible=obj.envelope.visible=true
        for(const part of [obj.target,obj.beam,obj.envelope])part.material.color.setHex(0xff4e2a)
        obj.beam.material.opacity=.58+.4*pulse
        obj.target.scale.setScalar(1.25+.35*pulse)
        continue
      }
      const evCol=colors[e.kind]
      obj.core.material.color.setHex(obj.isAnc?roleColor[obj.role]:0xd9fff9)
      obj.glow.scale.setScalar(size*(active?(obj.isAnc?4.8:5.4):(obj.isAnc?3.2:4.5)))
      const showBeam=active&&(!is102||!obj.isAnc||e.kind==='syndrome')
      obj.target.visible=active
      obj.beam.visible=obj.envelope.visible=showBeam
      obj.glow.material.color.setHex(active?evCol:(roleGlow[obj.role]||0x26edff))
      if(active){
        for(const part of [obj.target,obj.beam,obj.envelope])part.material.color.setHex(evCol)
        obj.beam.material.opacity=(is102?.22:.38)+.42*pulse
        obj.target.scale.setScalar(1+.18*pulse)
      }
    }
    const links=e.links||[]
    const bridgeColor=e.kind==='iqft'?0x66e3ff:e.kind==='syndrome'?0x48d8ff:0xd8a8ff
    for(let k=0;k<bridges.length;k++){
      const br=bridges[k]
      if(k<links.length){
        const [aid,bid]=links[k]
        const oa=atoms.get(aid),ob=atoms.get(bid)
        if(oa&&ob){
          const a=oa.node.position,b=ob.node.position,d=b.clone().sub(a)
          const firedLink=firedSet&&(firedSet.has(aid)||firedSet.has(bid))
          br.visible=true
          br.material.color.setHex(firedLink?0xff6a3d:bridgeColor)
          br.material.opacity=firedLink?.92:(e.kind==='syndrome'?.38+.25*pulse:.75+.2*pulse)
          br.position.lerpVectors(a,b,.5)
          br.scale.set(1+.55*pulse,Math.max(.01,d.length()),1+.55*pulse)
          br.quaternion.setFromUnitVectors(V(0,1,0),d.normalize())
          if(k<pulses.length){
            const pb=pulses[k]
            pb.visible=(e.kind==='modmul'||e.kind==='iqft'||firedLink)&&u>0&&u<1
            if(pb.visible){
              pb.position.lerpVectors(a,b,u)
              pb.material.color.setHex(firedLink?0xffb347:0xffffff)
            }
          }
          continue
        }
      }
      br.visible=false
      if(k<pulses.length)pulses[k].visible=false
    }
  }
  return {group,update,span:Math.max(24,maxAbsX*2+12)}
}
let benchModelPromise
function fetchBenchModel(){
  if(!benchModelPromise){
    benchModelPromise=fetch('/bench.json').then(r=>{
      if(!r.ok)throw Error('无法读取 Blender 模型')
      return r.json()
    })
  }
  return benchModelPromise
}
export async function createViewer(canvas,onPick){
  const model=await fetchBenchModel()
  const renderer=new T.WebGLRenderer({canvas,antialias:true,alpha:true})
  renderer.setPixelRatio(Math.min(devicePixelRatio,2))
  const scene=new T.Scene(),eye=new T.PerspectiveCamera(33,1,.001,400)
  const controls=new OrbitControls(eye,canvas)
  controls.zoomToCursor=true
  const shapes=model.meshes.map(geometry),bench=buildBench(model,shapes),texture=haloTexture()
  const key=new T.DirectionalLight(0xfff0dd,2.25);key.position.set(3,7,5)
  const rim=new T.DirectionalLight(0x9cbcff,1.45);rim.position.set(-5,3,-4)
  scene.add(new T.HemisphereLight(0xdceaff,0x4b5570,1.55),key,rim,bench.group)
  let mode='bench',data,gate
  function paint(){if(canvas.clientWidth)renderer.render(scene,eye)}
  function resize(){
    if(!canvas.clientWidth)return
    eye.aspect=canvas.clientWidth/canvas.clientHeight
    eye.updateProjectionMatrix()
    renderer.setSize(canvas.clientWidth,canvas.clientHeight,false);paint()
  }
  function home(close=false){
    const wide=Math.max(1,1.5/eye.aspect)
    const sSpan=gate?.span||36
    const [target,delta]=mode==='bench'
      ?close?[V(0,0,0),V(-.157,.195,-.21)]:[V(0,-.124,.16),V(.77,.92,1.02)]
      :data?.shor_layout?close?[V(0,0,0),V(0,sSpan*.42,sSpan*.54)]:[V(0,0,0),V(0,sSpan*.68,sSpan*.86)]
      :data?.sites?close?[V(18.6,0,0),V(6,10,14)]:[V(0,0,0),V(7,32,43)]
        :[V(0,0,0),V(1.4,5.6,7.5)]
    controls.minDistance=mode==='bench'?.018:1
    controls.maxDistance=mode==='bench'?6:220
    controls.target.copy(target);eye.position.copy(target).addScaledVector(delta,wide)
    controls.update();paint()
  }
  function setView(which,close=false){
    mode=which
    bench.group.visible=which==='bench'
    if(gate)gate.group.visible=!bench.group.visible
    resize();home(close)
  }
  function update(i,u=1,all=false){
    if(!gate)return
    illuminate(bench,gate.events[i],all)
    gate.update(i,u)
    paint()
  }
  function load(d,ev){
    if(gate){
      scene.remove(gate.group)
      gate.group.traverse(o=>{
        if(o.geometry&&!o.isSprite&&o.geometry!==shapes[model.atom])o.geometry.dispose()
        o.material?.dispose()
      })
    }
    data=d
    gate=d.shor_layout?makeShorGate(d,ev,shapes[model.atom],texture):makeGate(d,ev,shapes[model.atom],texture)
    gate.events=ev
    scene.add(gate.group)
    setView(mode);update(0,1,true)
  }
  controls.addEventListener('change',paint)
  new ResizeObserver(resize).observe(canvas)
  let down
  canvas.addEventListener('pointerdown',e=>{down=[e.clientX,e.clientY]})
  canvas.addEventListener('click',e=>{
    if(mode!=='bench'||!down||Math.hypot(e.clientX-down[0],e.clientY-down[1])>4)return
    const rect=canvas.getBoundingClientRect(), ray=new T.Raycaster()
    ray.setFromCamera(new T.Vector2(2*(e.clientX-rect.left)/rect.width-1,1-2*(e.clientY-rect.top)/rect.height),eye)
    const hit=ray.intersectObjects(bench.group.children.filter(o=>o.visible),false)[0]
    if(hit)onPick?.(hit.object.userData.names[hit.instanceId])
  })
  function highlight(matches){
    for(const part of bench.group.children){
      part.userData.names.forEach((name,i)=>part.setColorAt(i,new T.Color(matches(name)?0x33ffff:0xffffff)))
      part.instanceColor.needsUpdate=true
    }
    paint()
  }
  return {load,update,setView,home,resize,highlight}
}
