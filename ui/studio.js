// The editable draft is separate from the report currently on screen.
let axisMode
let fields={}, values={}, section='transport', baseline, axisFields={}
const modules={
  transport:['场景与搬运','TRANSPORT',/transport/i],
  mot_each:['磁光阱 · MOT','PREPARATION',/mot|coil/i],
  static_slm:['静态光镊 · SLM','STATIC TRAP',/slm/i],
  moving_aod:['动态光镊 · AOD','MOVING TRAP',/aod/i],
  global_raman:['全局 Raman','GLOBAL RAMAN',/global.raman/i],
  local_raman:['局部 Raman','LOCAL RAMAN',/raman|^h-\d/i],
  blue420:['蓝光 · 420 nm','RYDBERG I',/420/i],
  infrared1013:['红外 · 1013 nm','RYDBERG II',/1013/i],
  local_imaging:['照明光路','ILLUMINATION',/local.imaging/i],
  camera:['成像与相机','DETECTION',/camera|imag|collection|objective/i],
  solver:['求解设置','MONTE CARLO',/$^/]
}
const groups={实验:['transport'],光学系统:['mot_each','static_slm','moving_aod','global_raman','local_raman','blue420','infrared1013'],读出:['local_imaging','camera'],计算:['solver']}
function partGroup(name){return Object.keys(modules).find(k=>modules[k][2].test(name))}
function highlight(){viewer?.highlight(name=>partGroup(name)===section)}
function pickPart(name){
  const group=partGroup(name)
  if(group)inspect(group)
  $('guide').textContent=name+(group?' · '+modules[group][0]:' · 结构件')
}
function inspect(group){
  section=group
  refresh()
  highlight()
  $('guide').textContent=help
}
function active(f){return f.scope==='53S'?$('mode').value==='53S':camera}
function getValue(k){return values[k]??fields[k].default}
function putValue(obj,k,v){
  if(v===fields[k].default)delete obj[k]
  else obj[k]=v
}
function refresh(){
  const p=params(), array=p.mode==='70S'
  $('scope').textContent=array?'固定布局 p04_t0000 · 5 个原子':'模拟装载 · '+getValue('traps.after_cooling_uk')+' μK · 像素相机'
  const buildTree=!$('tree').childElementCount
  if(buildTree){
    for(const [title,keys] of Object.entries(groups)){
      const h=document.createElement('small')
      h.textContent=title
      $('tree').append(h)
      for(const k of keys){
        const b=document.createElement('button')
        b.textContent=modules[k][0]
        b.onclick=()=>inspect(k)
        $('tree').append(b)
      }
    }
  }
  Array.from($('tree').querySelectorAll('button')).forEach((b,i)=>{
    const k=Object.keys(modules)[i]
    b.classList.toggle('selected',section===k)
    b.classList.toggle('edited',Object.keys(values).some(v=>fields[v]?.group===k))
    b.classList.toggle('locked',k!=='transport'&&!Object.values(fields).some(f=>f.group===k&&active(f)))
  })
  $('section').textContent=modules[section][0]
  const hint=$('moduleHint')
  if(hint.dataset.group!==section){
    hint.dataset.group=section
    hint.open=false
  }
  hint.querySelector('summary').textContent=section==='solver'?'一次尝试怎么算？':'这一步做什么？'
  hint.querySelector('p').textContent=moduleHelp[section]
  $('path').textContent=p.mode+'   /   '+modules[section][1]
  $('options').hidden=!array||section!=='transport'
  $('moveBox').hidden=section!=='transport'
  $('exposureBox').hidden=!camera||!['camera','transport'].includes(section)
  $('timeHint').hidden=$('moveBox').hidden&&$('exposureBox').hidden
  $('moveTip').hidden=$('moveBox').hidden
  $('exposureTip').hidden=$('exposureBox').hidden
  for(const k of ['move','exposure'])$(k+'N').value=p[k]
  const list=Object.entries(fields).filter(([,f])=>f.group===section&&active(f))
  const schema=section+':'+list.map(([k])=>k).join(',')
  if($('fields').dataset.schema!==schema){
    $('fields').dataset.schema=schema
    $('fields').replaceChildren()
    for(const [k,f] of list){
      const row=document.createElement('div')
      row.className='field'+(k in values?' modified':'')
      row.innerHTML='<label>'+(k==='precision.shots'?'每条线路重复次数':f.label)+' <input type="number" step="'+(f.integer?1:'any')+'" min="'+f.min+'" max="'+f.max+'"></label><small>'+f.unit+'</small><button title="恢复 '+f.default+'">↺</button>'
      const input=row.querySelector('input')
      input.dataset.path=k
      input.title=f.min+' – '+f.max+' '+f.unit
      input.onchange=()=>{
        if(!valid(input)){input.value=getValue(k);return}
        putValue(values,k,+input.value)
        change()
      }
      row.querySelector('button').onclick=()=>{delete values[k];change()}
      $('fields').append(row,fieldGuide(k,f))
    }
  }
  for(const input of $('fields').querySelectorAll('input')){
    const k=input.dataset.path
    input.value=getValue(k)
    input.closest('.field').classList.toggle('modified',k in values)
  }
  let info=''
  if(section==='transport')info=array?'70S 使用固定布局和预计算的门通道。整机为 53S 装置参考。':'在动态光镊中设置冷却后温度。53S 仅运行 Bell 线路。'
  else if(section==='solver'&&array)info='70S 使用固定参考包，20,000 次尝试，种子 42。'
  else if(!list.length)info=Object.values(fields).some(f=>f.group===section&&f.scope==='53S')?'70S 使用独立的制备、输运及门模型。切换至 53S 可编辑。':'独立读出不使用此光路。请在场景与搬运中选择拉曼 + 相机。'
  else if(section==='camera')info='曝光时间也控制读出时长。相机自动确定判亮阈值。'
  else if(section==='solver')info='较少的尝试次数适合试算，统计波动更大。'
  else {
    const laser=k=>getValue('lasers.'+section+'.'+k)
    const power=laser('power_mw')*laser('transmission')*(section==='local_raman'?getValue('control.raman_efficiency'):1)
    info='<small>传输后功率 · P × η</small><strong>'+Number(power.toPrecision(6))+' mW</strong>'
    if(section==='local_raman')info+='含中继效率'
    if(['moving_aod','static_slm'].includes(section))info+='<small>峰值光强 · 2P / πw²</small><strong>'+(2*power*1e9/(Math.PI*laser('waist_um')**2)).toExponential(3)+' W/m²</strong>'
  }
  $('derived').innerHTML=info
  const shots=array?20000:getValue('precision.shots')
  $('attemptExample').textContent=attemptsHelp
  $('attemptAdvice').textContent=array?'70S 的 Bell 和 Grover 各尝试 20,000 次，次数固定。':'53S 只运行 Bell。可在求解设置中改次数，先用 500 次熟悉流程。'
  $('runInfo').textContent=p.mode+'  ·  每条线路重复 '+fmt(shots)+' 次'
  const diff=current?differences(current.params,p):[]
  $('changes').textContent=diff.length?'待运行 · '+diff.join('，'):''
  axes()
}
function valid(input){
  if(input.value!==''&&input.validity.valid)return true
  note('请输入 '+input.min+' 到 '+input.max+' 之间的有效值。',true)
  return false
}
for(const k of ['move','exposure']){
  const n=$(k+'N')
  n.onchange=()=>{if(valid(n)){$(k).value=n.value;change()}else n.value=$(k).value}
}
$('revert').onclick=()=>{
  for(const k in values)if(fields[k].group===section)delete values[k]
  if(section==='transport'){
    $('move').value=$('mode').value==='53S'?100:205
    if($('mode').value==='70S'){cold=false;camera=true}
  }
  if(['transport','camera'].includes(section))$('exposure').value=150
  change()
}
function differences(a,b){
  const labels={mode:'场景',cold:'温度',camera:'门与读出',move:'搬运',exposure:'曝光'}
  const display=(k,v)=>k==='cold'?(v?'5 μK':'201.98 μK'):k==='camera'?(v?'拉曼 + 相机':'理想 H + 独立'):v+(['move','exposure'].includes(k)?' μs':'')
  return [...Object.keys(labels).filter(k=>a[k]!==b[k]).map(k=>labels[k]+' '+display(k,a[k])+' → '+display(k,b[k])),
    ...Object.keys(fields).filter(k=>a.values?.[k]!==b.values?.[k]).map(k=>modules[fields[k].group][0]+' · '+fields[k].label+' '+(a.values?.[k]??fields[k].default)+' → '+(b.values?.[k]??fields[k].default)+' '+fields[k].unit)]
}
function tab(i){
  select('tabs',i)
  ;['metrics','comparison','sweep','sequence'].forEach((k,j)=>$(k).hidden=i!==j)
}
Array.from($('tabs').children).forEach((b,i)=>b.onclick=()=>tab(i))
$('pin').onclick=()=>{
  if(!current)return
  baseline={data:current,id:key}
  analysis()
  tab(1)
}
function scores(a){return [a.fidelity??a.marked_probability,a.conditional_success?.rate??null,(a.given_layout_success||a.full_success).rate]}
const percent=v=>v==null?'—':(100*v).toFixed(2)+'%'
function table(headers,rows){
  return '<table><thead><tr>'+headers.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</tbody></table>'
}
function analysis(){
  const alg=grover?'grover':'bell'
  $('eventTable').innerHTML=table(['步骤','操作','开始','持续','原子'],events().map((e,i)=>[i+1,captions[e.kind]||e.kind,duration(e.start_s),duration(e.duration_s),e.atom_ids.join(', ')]))
  $('eventTable').querySelectorAll('tbody tr').forEach((row,i)=>row.onclick=()=>{stop();$('step').value=i;progress=1;draw()})
  const panel=$('compareData')
  if(!baseline){panel.textContent='先将当前报告设为对照，再切换实验记录。';return}
  if(current.params.mode!==baseline.data.params.mode){panel.textContent='两种场景的成功率统计口径不同，请选择相同场景。';return}
  const a=scores(baseline.data[alg]),b=scores(current[alg])
  const diff=differences(baseline.data.params,current.params)
  panel.innerHTML='<small>'+alg.toUpperCase()+' · '+baseline.id+' → '+key+'</small>'+table(['指标','对照','当前','差值 / 百分点'],[grover?'标记态概率':'Bell 保真度',grover?'可读命中率':'可读偶宇称',grover?'给定布局命中率':(current.sites?'布局内可读偶宇称':'全程可读偶宇称')].map((label,i)=>[label,percent(a[i]),percent(b[i]),a[i]==null||b[i]==null?'—':((b[i]-a[i])*100).toFixed(2)]))+'变化项 · '+(diff.join('，')||'参数相同')
}
function axes(){
  axisFields={move:{label:'搬运时间',unit:'μs',min:50,max:300,integer:true}}
  if(camera)axisFields.exposure={label:'曝光时间',unit:'μs',min:50,max:500,integer:true}
  for(const [k,f] of Object.entries(fields))if(active(f)&&f.group!=='solver')
    axisFields[k]={...f,label:modules[f.group][0]+' · '+f.label}
  const old=$('axis').value
  $('axis').replaceChildren()
  for(const [k,f] of Object.entries(axisFields))$('axis').add(new Option(f.label+' '+f.unit,k))
  if(axisMode===$('mode').value&&old in axisFields)$('axis').value=old
  else $('axis').onchange()
  axisMode=$('mode').value
}
$('axis').onchange=()=>{
  const k=$('axis').value,f=axisFields[k],v=params()[k]??getValue(k)
  const step=f.integer?10:Math.max(.00001,Math.abs(v)*.05||.1)
  $('lo').value=+Math.max(f.min,v-step*2).toPrecision(7)
  $('hi').value=+Math.min(f.max,v+step*2).toPrecision(7)
  $('inc').value=+step.toPrecision(7)
  scanPoints()
}
function scanPoints(){
  const k=$('axis').value,f=axisFields[k]
  const [lo,hi,inc]=['lo','hi','inc'].map(id=>$(id).valueAsNumber)
  const n=Math.floor((hi-lo)/inc+1e-9)+1
  const ok=lo>=f.min&&hi<=f.max&&inc>0&&n>=2&&n<=40&&(!f.integer||[lo,hi,inc].every(Number.isInteger))
  $('count').textContent=ok?n+' 组 · 按步长递增，依次执行，每组独立保存':'范围 '+f.min+' – '+f.max+'，正步长，2 至 40 组'+(f.integer?'，仅整数':'')
  $('launch').disabled=!ok
  if(!ok)return []
  return Array.from({length:n},(_,i)=>{
    const p=params(),v=Number((lo+i*inc).toPrecision(12))
    if(k in p)p[k]=v
    else putValue(p.values,k,v)
    return p
  })
}
for(const id of ['lo','hi','inc'])$(id).oninput=scanPoints
$('launch').onclick=()=>{const points=scanPoints();if(points.length)submitRun(points)}
$('cancel').onclick=async()=>{
  try{await api('/cancel',{method:'POST',headers:{'Content-Type':'application/json'},body:'{}'});note('正在停止任务…')}
  catch(e){handleError(e)}
}
async function plotBatch(job){
  if(!(job.total>1&&job.completed.length>1))return
  const reports=[]
  try{
    for(const id of job.completed)reports.push(await api('/result/'+id))
  }catch(e){$('curve').textContent='扫描记录无法加载 · '+e.message;return}
  const [a,b]=reports.map(r=>r.params)
  const k=['move','exposure',...Object.keys(fields)].find(k=>a[k]!==b[k]||a.values?.[k]!==b.values?.[k])
  if(!k)return
  const f=fields[k]
  const title=f?modules[f.group][0]+' '+f.label+' '+f.unit:(k==='move'?'搬运':'曝光')+' μs'
  const rows=reports.map(r=>[r.params[k]??r.params.values?.[k]??f.default,...scores(r.bell)])
  const headers=[title,'Bell 保真度','可读偶宇称',a.mode==='53S'?'全程可读偶宇称':'布局内可读偶宇称']
  const line=rows.map((r,i)=>(45+530*i/(rows.length-1))+','+(122-110*r[3])).join(' ')
  const best=rows.reduce((x,y)=>x[3]>=y[3]?x:y)
  $('curve').innerHTML='<hr><b>最近扫描 · Bell · '+headers[3]+'最高 '+percent(best[3])+'（'+title+' = '+best[0]+'）</b><svg viewBox="0 0 600 148"><path d="M45 12H575M45 67H575M45 122H575" stroke="#dae1ed"/><g font-size="11" fill="#61718a"><text x="5" y="16">100%</text><text x="10" y="71">50%</text><text x="18" y="125">0%</text><text x="45" y="141">'+rows[0][0]+'</text><text text-anchor="end" x="575" y="141">'+rows.at(-1)[0]+'</text></g><polyline points="'+line+'" stroke="#3166d5" stroke-width="2" fill="none"/></svg>'+table(headers,rows.map(([v,...rates])=>[v,...rates.map(percent)]))+'<button id="csv">导出 CSV</button>'
  $('csv').onclick=()=>{
    const link=document.createElement('a')
    link.href=URL.createObjectURL(new Blob(['\ufeff'+[headers,...rows].map(r=>r.join(',')).join('\n')],{type:'text/csv'}))
    link.download='scan-'+job.key+'.csv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000)
  }
}
const attemptsHelp='量子线路是一串操作指令。一次尝试就是按这套指令模拟一次实验，中途失败也计入总数。例如尝试 500 次，只有 30 次读到结果，其中 24 次符合目标，则可读样本中有 80% 符合目标，但全部尝试中只有 4.8% 成功。'
const moduleHelp={
  transport:'先确定原子开始搬运时的温度，再设置每次搬运时长。70S 中「拉曼 + 相机」模拟光脉冲和像素读出；「理想 H + 独立」同时简化了门和读出。研究温度时请固定这组选项。',
  mot_each:'磁光阱用激光和磁场捕获、冷却原子。若 53S 的装载失败很多，可以从这里检查初始条件。',
  static_slm:'静态光镊把原子限制在固定位置。先保持束腰不变，只改功率，观察下方峰值光强。',
  moving_aod:'动态光镊用移动的光斑搬运原子。这里调光斑和冷却条件，搬运时长在「场景与搬运」里设置。',
  global_raman:'全局光束覆盖多个原子，与局部光束配合驱动量子态变化。先保持局部参数固定，再改变全局功率。',
  local_raman:'局部光束选中要操作的原子。脉冲时间和光强共同影响旋转角度，可观察 Bell 保真度的变化。',
  blue420:'420 nm 蓝光与 1013 nm 红外光配合激发原子，用于双原子门。先固定红外光参数，再调蓝光。',
  infrared1013:'1013 nm 红外光与 420 nm 蓝光配合激发原子。先固定蓝光参数，再调红外光。',
  local_imaging:'照明光使原子发出荧光。相机收集这些光来判断状态。可固定曝光时间，改变照明功率观察读出。',
  camera:'相机把原子荧光转换成像素信号。先只改曝光时间，观察可读次数和判错次数，再研究噪声。',
  solver:attemptsHelp
}
const fieldHelp={
  load_ms:'从原子源开启到进入搬运的等待时间。延长等待能提高装载概率，但会减少每秒可做的实验次数。',
  speed_y_m_s:'原子束沿差分管的平均速度。太慢时重力下落显著，太快时可能超过磁光阱捕获速度。',
  power_mw:'激光器输出的功率。经过光路后通常会有损耗，可在下方查看传输后功率。',
  transmission:'光通过这段光路后保留的比例。0.25 表示保留 25%。',
  waist_um:'光束最窄处的特征半径。功率相同时，束腰越小，中心光强越高。',
  current_a:'流过磁光阱线圈的电流，影响捕获原子所用的磁场。',
  capture_temperature_uk:'描述捕获阶段原子热运动的温度。与搬运前的冷却后温度分开设置。',
  after_cooling_uk:'原子冷却后、开始输运时的温度。μK 是百万分之一开尔文。可观察输运损失。',
  raman_efficiency:'局部 Raman 光经过中继系统后保留的比例。0.8 表示保留 80%。',
  raman_pulse_ns:'单次 Raman 脉冲持续多久。1 ns 是十亿分之一秒。过长或过短都可能使旋转角度偏离目标。',
  qe:'平均每个入射光子转化为可检测电子的效率。0.78 表示约 78%。',
  read_noise_e:'读取像素信号时引入的随机噪声，以电子数表示。数值越大，微弱信号越难辨认。',
  background_photons_px_s:'每个像素每秒接收的背景光子数。曝光越久，累积的背景通常越多。',
  defocus_um:'相对最佳焦面的偏移量。先用 0，再比较偏离焦面时的相机帧。',
  magnification:'物体在像面上被放大的倍数，会改变原子像覆盖的像素范围。',
  detuning_mhz:'照明光频率相对原子共振频率的偏差。负值表示低于共振频率。',
  shots:'选 500 次可先检查流程。要比较小差别，可从默认 20,000 次开始，并检查实际可读数。次数多通常波动更小、耗时更长。',
  seed:'随机数序列的起点。先固定为 42，便于复现实验。想检查结论是否受随机波动影响，可只改种子再跑几次。'
}
function fieldGuide(k,f){
  const name=k.split('.').pop()
  const details=document.createElement('details')
  details.className='hint'
  const summary=document.createElement('summary')
  summary.textContent=name==='shots'?'重复多少次才够？':name==='seed'?'为什么是 42？':f.label+'是什么意思？'
  const body=document.createElement('p')
  body.textContent=fieldHelp[name]
  const limits=document.createElement('small')
  limits.textContent='默认 '+f.default+' · 范围 '+f.min+' – '+f.max+' '+f.unit
  details.append(summary,body,limits)
  return details
}
function explainReport(a,cond,all){
  const good=all.successes, read=cond.total
  const target=grover?'11':'00 或 11'
  $('readResults').querySelector('summary').textContent=grover?'标记态概率和实际命中率有什么区别？':'为什么保真度高，成功率却可能很低？'
  const before=grover?'标记态概率描述测量前目标状态 11 的概率。':'Bell 保真度描述量子态与目标纠缠态有多接近。仅凭测到 00 或 11 不能确认纠缠。'
  const ratio=read?fmt(cond.successes)+' ÷ '+fmt(read)+' = '+percent(cond.rate):'没有可读样本，暂时无法计算'
  $('explainResults').innerHTML='<p><b>读出前</b>　'+before+'这里只统计存活且未离开逻辑态的样本。</p>'+
    '<p><b>读出后</b>　共尝试 '+fmt(a.attempts)+' 次，其中 '+fmt(read)+' 次有可读结果。把 '+target+' 算作命中，可读样本中的命中率为 '+ratio+'。</p>'+
    '<p><b>算上损失</b>　'+(a.given_layout_success?'70S 从给定布局开始，不计装载失败。':'53S 把装载失败也计入总次数。')+'成功率为 '+fmt(good)+' ÷ '+fmt(a.attempts)+' = '+percent(all.rate)+'。下方「尝试结果」显示其他尝试在哪一步结束。</p>'
}
let jumpTimer
for(const button of document.querySelectorAll('[data-jump]')){
  button.onclick=()=>{
    if(!current)return
    const id=button.dataset.jump
    if(id==='section'){inspect('solver');$('moduleHint').open=true;$('shotInfo').open=false}
    if(id==='moveN')inspect('transport')
    if(id==='metrics'){tab(0);$('readResults').open=true}
    const target=$(id)
    document.querySelector('.jumpTarget')?.classList.remove('jumpTarget')
    clearTimeout(jumpTimer)
    target.classList.add('jumpTarget')
    if(id==='metrics'||id==='section')target.tabIndex=-1
    target.focus({preventScroll:true})
    target.scrollIntoView({block:'center'})
    jumpTimer=setTimeout(()=>target.classList.remove('jumpTarget'),3000)
  }
}
connect()
