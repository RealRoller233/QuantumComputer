let qData
const qNames={optimized:'70S 优化组 · 相机估算',camera:'70S 原低温组 · 相机估算',active:'实验台记录 · 相机估算',cold:'70S · 5 μK',warm:'70S · 201.98 μK',stress:'1% 退极化',ideal:'无门和空闲噪声'}
const qPct=x=>(100*x).toFixed(5)+'%'
function qCell(result){
  return '<b>'+result.errors+' / '+fmt(result.shots)+'</b>　'+qPct(result.rate)+
    '<small>'+result.wilson95.map(qPct).join(' – ')+'</small>'
}
function qSetup(){
  const model=$('qModel').value,active=model==='active',linked=active||['optimized','camera'].includes(model)
  const available=current?.params.mode==='70S'&&current.params.camera
  $('qPeriodField').hidden=$('qMeasureField').hidden=linked
  $('qPeriod').disabled=$('qMeasure').disabled=linked
  $('qIdle').disabled=model==='ideal'
  $('qReference').disabled=active
  $('qRun').disabled=active&&!available
  $('qGuide').textContent=active&&!available?'请先在实验台打开已完成的 70S 相机记录，再返回本页。':
    linked?(active?'使用已打开的记录 '+key+'，不读取未运行的参数。':model==='optimized'?'5 μK · 搬运 80 μs · 曝光 95 μs。':'5 μK · 搬运 205 μs · 曝光 150 μs。')+
    '测量误差取自双原子相机仿真，每轮按曝光加四层 CZ 估算。空闲翻转率仍为假设。':
    (model==='stress'?'1% 是人为设定的独立双比特退极化概率，用于测试解码器。':model==='ideal'?'门与空闲噪声关闭，可单独测试测量误差。':'门噪声取自已有 70S 仿真。')+
    '测量翻转与每轮用时手动指定，不使用相机。'
}
function qAudit(data){
  const p=data.physical
  $('qRisk').hidden=!p
  $('qSummary').textContent='每轮 '+data.round_us.toFixed(2)+' μs · 空闲翻转 '+data.idle_rate_hz+' Hz · 测量翻转 '+qPct(data.measurement)+' · 种子 '+data.seed
  if(!p){
    $('qAudit').textContent=data.model==='stress'?'人工设置每个 CX 后以 1% 概率施加随机非恒等 Pauli 操作，不使用 70S 物理模型。':'无门和空闲噪声的对照实验。'
    return
  }
  $('qAudit').innerHTML=table(['物理仿真记录','热样本保留','CX 条件非恒等概率','每门泄漏','CZ 平均态失真（含泄漏）'],
    [[p.source+' · '+p.temperature_uk.toFixed(2)+' μK',p.retained+' / '+p.pairs,qPct(data.gate_probability),qPct(p.leakage),qPct(p.cz_infidelity)]])+
    '<p>仅对搬运后保留的原子对模拟 CZ 演化。将未泄漏部分近似为随机 Pauli 错误，再用理想 H 门转换为 CX。三项指标定义不同，不能相加。未包含自发衰变、散射、激光噪声和跨门相关性。</p>'+
    (data.camera_proxy?'<p>相机仿真共 '+fmt(p.calibration_pairs)+' 对读数，按错位数估算单比特测量翻转。每轮用时 = '+p.exposure_us.toFixed(1)+' μs 曝光 + 4 × '+p.cz_us.toFixed(3)+' μs CZ。假设并行、独立、对称读出，忽略复位、处理延迟与对邻近比特的扰动。尚未验证可重复的中途测量。</p>':
    '<p>本次测量误差与轮时长由参数指定。原相机仿真曝光为 '+p.exposure_us.toFixed(1)+' μs，折算测量翻转为 '+qPct(p.camera_flip)+'，均未用于本次计算。</p>')
  $('qBudget').innerHTML=table(['码距','CX 次数','至少一次泄漏','保留且正确 · X','保留且正确 · Z'],
    data.codes.map(c=>['d = '+c.distance,c.cx_count,qPct(1-c.no_leakage_estimate),
      ...['x','z'].map(b=>qPct(c.no_leakage_estimate*(1-c.bases[b].decoded.rate)))]))
}
function qRender(data,reference){
  qData=data
  $('qOutput').hidden=false
  $('qExport').disabled=false
  $('qHeadline').textContent=qNames[data.model]+' · '+data.rounds+' 轮 / '+Math.round(data.duration_us)+' μs · 裸比特错误率 '+qPct(data.bare)
  qAudit(data)
  $('qRepeat').hidden=!data.audit
  if(data.audit){
    const v=data.audit
    $('qRepeatTable').innerHTML='<p>独立复核 · 每组重新模拟搬运、门通道和相机，按每个码距和基底各采样 '+fmt(v.shots[0])+' 次。裸比特平均错误率 '+qPct(v.bare)+'。这五组与上方单次报告分开统计。</p>'+
      table(['码距','X 基平均错误','Z 基平均错误','保留且正确 · 双基平均','五组保留且正确的范围'],
        v.codes.map(c=>['d = '+c.distance,...c.logical.map(qPct),qPct(c.kept_correct),c.span.map(qPct).join(' – ')]))+
      '<p>沿用独立泄漏即丢弃假设。范围为各组最小值到最大值，不是置信区间。种子 '+v.seeds.join('、')+'。</p>'
  }
  $('qTable').innerHTML=table(['码距','数据 + 辅助','X 基逻辑错误','Z 基逻辑错误','与裸比特比较'],data.codes.map(c=>{
    const spans=Object.values(c.bases).map(b=>b.decoded.wilson95)
    const verdict=spans.every(i=>i[1]<data.bare)?'两基均改善':spans.every(i=>i[0]>data.bare)?'两基均变差':'未确认双基改善'
    return ['d = '+c.distance,c.distance**2+' + '+(c.atoms-c.distance**2),qCell(c.bases.x.decoded),qCell(c.bases.z.decoded),verdict]
  }))
  $('qStatus').textContent=(reference?'已载入参考，参数栏用于下次计算。':'本次计算完成。')+' 每种码距、每个基底各 '+fmt(data.shots)+' 次。'
  qCases()
}
function selectedCode(){return qData.codes[+$('qDistance').value]}
function qCases(){
  const examples=selectedCode().bases[$('qBasis').value].examples
  const menu=$('qCase')
  menu.replaceChildren()
  for(const [id,name] of Object.entries({corrected:'成功修正',failed:'解码失败',detected:'检测到异常'}))
    if(examples[id])menu.add(new Option(name,id))
  if(!menu.length)menu.add(new Option('未检测到异常','none'))
  $('qFrame').max=qData.rounds
  qChoose()
}
function selectedShot(){return selectedCode().bases[$('qBasis').value].examples[$('qCase').value]}
function qChoose(){
  const sample=selectedShot()
  $('qFrame').value=sample?.events[0]?.[2]??0
  const result=selectedCode().bases[$('qBasis').value]
  $('qStory').innerHTML='<p>当前基底下，直接读取编码线路有 '+fmt(result.raw.errors)+' 次逻辑翻转，解码后剩余 '+fmt(result.decoded.errors)+' 次错误。</p>'+
    (sample?'<p>第 '+fmt(sample.shot)+' 次采样，共 '+sample.events.length+' 个检测事件。</p>'+
    table(['实际逻辑翻转','解码器预测','修正结果'],[[sample.actual,sample.prediction,sample.actual===sample.prediction?'正确':'错误']]):'<p>这组采样中没有可回放的异常。</p>')
  qDraw()
}
function qDraw(){
  const code=selectedCode(), frame=+$('qFrame').value
  const hits=(selectedShot()?.events??[]).filter(e=>e[2]===frame)
  $('qCount').textContent=code.atoms+' 个物理比特 → 1 个逻辑比特'
  $('qFrameLabel').textContent=(frame===qData.rounds?'最终读出':'第 '+(frame+1)+' 轮')+' · '+hits.length+' 个检测事件'
  const scale=146/code.distance
  $('qDiagram').innerHTML=code.layout.map(([x,y])=>{
    const hit=hits.some(e=>e[0]===x&&e[1]===y)
    const mark=x%2?'<circle r="6" fill="#d6e7ff"/>':'<rect x="-5" y="-5" width="10" height="10" transform="rotate(45)" fill="'+(hit?'#ffbb5a':'#59d7c3')+'"/>'
    return '<g transform="translate('+(24+x*scale)+' '+(24+y*scale)+')">'+mark+(hit?'<circle r="11" stroke="#ffbb5a" stroke-width="2" fill="none"/>':'')+'</g>'
  }).join('')
}
async function qLoad(reference){
  if($('qControls').disabled)return
  const model=$('qModel').value
  if(!reference)for(const input of $('qControls').querySelectorAll('input'))if(!input.reportValidity())return
  $('qControls').disabled=true
  $('qStatus').textContent=reference?'读取参考数据…':'正在采样并解码…'
  try{
    const data=reference?await api('/qec_'+model+'.json'):await api('/qec',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify({
      model,rounds:+$('qRounds').value,measurement:$('qMeasure').disabled?0:+$('qMeasure').value/100,
      ...(model==='active'?{source:key}:{}),...($('qPeriod').disabled?{}:{round_us:+$('qPeriod').value}),
      idle_hz:+$('qIdle').value,shots:+$('qShots').value,seed:+$('qSeed').value
    })})
    if(reference){
      $('qRounds').value=data.rounds
      if(!data.camera_proxy){
        $('qMeasure').value=data.measurement*100
        $('qPeriod').value=data.round_us
      }
      if(model!=='ideal')$('qIdle').value=data.idle_rate_hz
      $('qSeed').value=data.seed
      $('qShots').value=Math.min(data.shots,100000)
    }
    qRender(data,reference)
  }catch(e){$('qStatus').textContent='未完成。请检查纠错依赖和本地服务。已有报告保持不变。'}
  finally{$('qControls').disabled=false}
}
function openQec(){
  qSetup()
  if(!qData&&$('qModel').value!=='active')return qLoad(true)
  if($('qModel').value==='active'&&key!==qData?.physical?.source)$('qStatus').textContent='实验记录已切换，点击重新计算后更新下方报告。'
}
$('qModel').onchange=qSetup
$('qControls').oninput=()=>{$('qStatus').textContent='设置已变更，点击重新计算。下方仍为上次结果。'}
$('qRun').onclick=()=>qLoad(false)
$('qReference').onclick=()=>qLoad(true)
$('qDistance').onchange=$('qBasis').onchange=qCases
$('qCase').onchange=qChoose
$('qFrame').oninput=qDraw
$('qExport').onclick=()=>{
  const link=document.createElement('a')
  link.href=URL.createObjectURL(new Blob([JSON.stringify(qData,null,2)],{type:'application/json'}))
  link.download='surface-'+qData.model+'-'+qData.seed+'.json'
  link.click()
  setTimeout(()=>URL.revokeObjectURL(link.href),1000)
}
