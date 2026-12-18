// Static, reproducible benchmark snapshots. Applying one changes only the draft.
let benchmarkData, activeArray
const profileNames={
  base53:'原始参数',best53:'高成功率',fast53:'短周期',upgrade53:'器件升级假设',
  base70:'原始参数',cold70:'仅冷却',best70:'低温联合优化'
}
async function benchmarks(){
  if(!benchmarkData)benchmarkData=await api('/performance.json')
  return benchmarkData
}
function workspace(i){
  select('workspaces',i)
  ;['bench','performance','large','qecLab'].forEach((id,j)=>$(id).hidden=i!==j)
  if(!i)viewer?.resize()
  window.scrollTo(0,0)
}
async function applyProfile(id){
  try{
    const report=await benchmarks()
    if(!current||$('params').disabled)return
    workspace(0)
    stop()
    sync(report.profiles[id].params)
    inspect('transport')
    change()
    if(!equal(current.params,params()))note('已应用「'+profileNames[id]+'」。点击运行仿真生成新报告。')
  }catch(e){handleError(e)}
}
$('recommend').onclick=()=>applyProfile($('mode').value==='53S'?'best53':'best70')
function profilePanel(report){
  $('method').textContent=report.evaluations+' 次候选评估 · 5 个独立复验种子 · 每条线路每种子 20,000 次。结果为模型预测，尚未实验标定。'
  const p=report.profiles
  const action=k=>'<button data-profile="'+k+'">应用设置</button>'
  const rate=r=>percent(r.rate)+'<small>'+r.wilson95.map(percent).join(' – ')+'</small>'
  const temp=r=>r.params.values['traps.after_cooling_uk']??(r.params.cold?5:201.98)
  const row53=k=>{
    const r=p[k]
    return [profileNames[k],temp(r)+' μK',r.params.values['timing.load_ms']??120,
      percent(r.load),percent(r.fidelity),rate(r.bell),r.per_load_second.toFixed(3),action(k)]
  }
  const row70=k=>{
    const r=p[k]
    return [profileNames[k],temp(r)+' μK',r.params.move,r.params.exposure,
            percent(r.fidelity),rate(r.bell),rate(r.grover),action(k)]
  }
  $('profiles').innerHTML='<section class="card panel"><h2>53S · 从装载开始</h2>'+
    table(['方案','温度','装载 ms','单站装载','条件态保真度','全程可读偶宇称','可读偶宇称 / 装载秒',''],['base53','best53','fast53','upgrade53'].map(row53))+
    '<p>高成功率方案假设冷却至 1 μK、两束光镊各 16 mW。短周期方案缩短装载等待。每装载秒的可读偶宇称次数未计冷却、复位等开销。器件升级还假设更高透过率、量子效率及更低噪声。</p></section>'+
    '<section class="card panel"><h2>70S · 固定五原子布局，双比特线路</h2>'+
    table(['方案','温度','搬运 μs','曝光 μs','条件态保真度','布局内可读偶宇称','Grover 命中率',''],['base70','cold70','best70'].map(row70))+
    '<p>使用像素相机，不计装载。可读偶宇称统计所有尝试中读出 00 或 11 的比例，单凭此项不能确认纠缠。原始高温组有 1 个种子超出 ARC 数据范围，只统计其余 80,000 次。小字为按尝试次数计算的 Wilson 95% 区间，不包含模型或标定误差。</p></section>'
  for(const b of $('profiles').querySelectorAll('button')){
    b.disabled=!current||$('params').disabled
    b.onclick=()=>applyProfile(b.dataset.profile)
  }
}
function renderArray(a=benchmarkData.arrays[+$('size').value]){
  activeArray=a
  const g=a.ghz,e=a.example
  $('sideN').value=a.side
  $('targetN').value=a.width
  $('loadP').value=+(a.p*100).toFixed(8)
  $('arraySeed').value=a.seed
  $('arrayStatus').textContent='当前结果 · '+a.side**2+' 个储备位 → '+a.width**2+' 个目标位，种子 '+a.seed+'。GHZ 单独模拟，假设阵列已备好。'
  const step=benchmarkData.hops.find(r=>r.passed)
  $('route').max=e?.moves.length??0
  for(const id of ['route','routeStart','routeEnd'])$(id).disabled=!e
  $('route').value=$('route').max
  $('arrayLabel').textContent=a.side**2+' 个光镊 · '+(e?e.occupied.length+' 个已装载原子':'无排满样本')
  $('routing').innerHTML='<h2>01　装载与几何重排</h2>'+
    table(['指标','模型值'],[['假设独立单站装载',percent(a.p)],['排满次数',a.geometric.successes+' / '+a.geometric.total],
    ['排满率 95% 区间',a.geometric.wilson95.map(percent).join(' – ')],
    ['平均步数 · 顺序贪心 → 最小匹配',a.mean_moves?a.mean_moves[0].toFixed(1)+' → '+a.mean_moves[2].toFixed(1):'—'],
    ['阵列有效光功率',a.array_mw.toFixed(1)+' mW'],['单步筛选 · 3.6 μm',step.us+' μs']])+
    '<p>单站装载率为独立输入，预设取自 53S 推荐值，在 850 nm、1 mK 阵列上模拟。拖动滑块查看一次实际几何规划。单步用 5 μK 高斯阱模型筛选，排满率未计累积损失、串扰或光路效率。</p>'
  $('ghz').innerHTML='<h2>02　'+g.qubits+' 比特 GHZ · 条件线路测试</h2>'+
    '<p>'+(e?'独立线路基准，假设目标已排满。':'本组未得到排满样本。下方仅为假设已排满时的独立线路基准。')+'装载率和重排路径不参与 GHZ 采样。</p>'+
    table(['指标','模型值'],[['近邻 CZ 门 / 并行层',g.gates+' / '+g.layers],['Z 基全同概率',percent(g.z_agreement.rate)],
    ['X 基偶宇称概率',percent(g.x_even.rate)],['独立门无泄漏估计',percent(g.survival_independent)]])+
    '<p>按行列扩展纠缠，X、Z 基各采样 20,000 次。采用 70S 冷态参考（搬运 205 μs）CZ 条件 Pauli 通道，假设理想单比特门和测量。两项概率均不能直接当作整机成功率或态保真度。</p>'
  drawSites()
}
function drawSites(){
  const a=activeArray,e=a.example
  if(!e){
    $('sites').innerHTML='<text x="220" y="220" text-anchor="middle" fill="white">未排满，试试增加储备位或减少目标位</text>'
    $('filled').textContent=$('progressText').textContent=''
    return
  }
  const n=+$('route').value, seen=new Set(e.occupied), targets=new Set(e.target)
  for(const [from,to] of e.moves.slice(0,n)){seen.delete(from);seen.add(to)}
  $('progressText').textContent=n+' / '+e.moves.length+' 步'
  $('filled').textContent='目标区 '+e.target.filter(i=>seen.has(i)).length+' / '+targets.size
  const d=420/a.side, m=10+(a.side-a.width)*d/2
  let svg='<rect x="'+m+'" y="'+m+'" width="'+a.width*d+'" height="'+a.width*d+'" rx="5" fill="#153e51" stroke="#6bdcca" stroke-dasharray="4 3"/>'
  for(let i=0;i<a.side**2;i++){
    const color=seen.has(i)?(targets.has(i)?'#5ae2cd':'#88aeff'):'#415773'
    svg+='<circle cx="'+(10+(i%a.side+.5)*d)+'" cy="'+(10+(Math.floor(i/a.side)+.5)*d)+'" r="'+d*(seen.has(i)?.28:.085)+'" fill="'+color+'"/>'
  }
  $('sites').innerHTML=svg
}
$('size').onchange=()=>renderArray()
$('arrayParams').oninput=()=>{$('arrayStatus').textContent='参数待计算，下方仍为上一组结果。'}
$('arraySave').onclick=()=>{
  const link=document.createElement('a')
  link.href=URL.createObjectURL(new Blob([JSON.stringify(activeArray,null,2)],{type:'application/json'}))
  link.download='array-'+activeArray.seed+'.json'
  link.click()
  setTimeout(()=>URL.revokeObjectURL(link.href),1000)
}
$('resample').onclick=async()=>{
  for(const input of $('arrayParams').querySelectorAll('input'))if(!input.reportValidity())return
  const params={side:+$('sideN').value,width:+$('targetN').value,probability:+$('loadP').value/100,seed:+$('arraySeed').value}
  if(params.width>params.side){$('arrayStatus').textContent='目标边长不能超过储备边长。';return}
  $('size').disabled=$('arrayParams').disabled=true
  $('arrayStatus').textContent='正在计算布局、最短匹配和 GHZ 双基测量…'
  try{
    const data=await api('/array',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(params)})
    const list=benchmarkData.arrays
    list[4]=data
    $('size').options[4]=new Option('自定义 · '+data.side**2+' → '+data.width**2,4)
    $('size').value=4
    renderArray(data)
  }catch(e){$('arrayStatus').textContent='阵列计算失败，请检查 Python 仿真依赖及服务状态。'}
  finally{$('size').disabled=$('arrayParams').disabled=false}
}
$('route').oninput=drawSites
$('routeStart').onclick=()=>{$('route').value=0;drawSites()}
$('routeEnd').onclick=()=>{$('route').value=$('route').max;drawSites()}
Array.from($('workspaces').children).forEach((b,i)=>b.onclick=async()=>{
  if(!i)return workspace(0)
  if(i===3){stop();workspace(i);return openQec()}
  try{
    const report=await benchmarks()
    stop()
    if(i===1)profilePanel(report)
    else{
      if(!$('size').options.length){
        report.arrays.forEach((a,j)=>$('size').add(new Option(a.side+' × '+a.side+' → '+a.width+' × '+a.width,j)))
        $('size').value=report.arrays.length-1
      }
      renderArray()
    }
    workspace(i)
  }catch(e){handleError(e)}
})
