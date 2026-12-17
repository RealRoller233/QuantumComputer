"""Build the standalone Chinese guide from a verified assembly run."""
import base64
import json
from pathlib import Path
import sys

root=Path(sys.argv[1])
audit=json.loads((root/"assembly_check.json").read_text())
assert audit["supply_channels"]==13 and len(audit["components"])==20 and len(audit["frames"])==7
page="""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>双原子实验台 · 整机导览</title>
<style>
*{box-sizing:border-box}body{background:#f4f6f7;color:#172c3c;font:16px/1.75 system-ui;margin:0 auto;padding:32px 4vw;max-width:1320px}h1,h2,h3{line-height:1.3}h1{font-size:clamp(26px,4vw,43px);margin:7px 0 10px}small{letter-spacing:1px;color:#00695e}header{margin-bottom:24px}main{display:grid;grid-template-columns:1.45fr 1fr;gap:28px;align-items:start}figure{margin:0;position:relative}img{display:block;width:100%;border-radius:8px}
button{cursor:pointer;color:inherit;border:0;background:transparent;font:inherit}figure button{position:absolute;transform:translate(-50%,-50%);color:white;background:#172c3c;border:2px solid white;border-radius:50%;width:clamp(26px,3.4vw,40px);aspect-ratio:1;line-height:1;box-shadow:0 3px 8px #0005}figure button.active{background:#ce4922}section{background:white;padding:20px 24px;border-radius:10px;margin:18px 0}nav{display:flex;flex-wrap:wrap;gap:6px}nav button{padding:5px 10px;background:#e2e8eb;border-radius:5px;font-size:14px}nav button.active{background:#0b665d;color:white}p{margin:10px 0}details{border-bottom:1px solid #d1dce2;padding:10px 0}summary{cursor:pointer;font-weight:600}aside h2{font-size:18px}table{border-collapse:collapse;width:100%;text-align:left}td,th{border-bottom:1px solid #dae2e6;padding:7px}th{color:#195f5c}strong{color:#136960}#scope{color:#914022}footer{font-size:14px} @media(max-width:830px){main{display:block}aside{padding-top:10px}body{padding:16px}td,th{font-size:14px;padding:4px}}@media print{section,figure{break-inside:avoid}details{display:block}}
</style><header><small>⁸⁷Rb　/　双原子 Bell 实验　·　整机导览</small><h1>从原子源到相机读出</h1>点选俯视图上的编号查看部件。坐标原点在科学腔中心，图中向右为 +X，向上为 +Y。台面为 750 × 770 mm。</header>
<main><figure id="map"><img src="@top_view@" alt="带编号的实验台俯视图"></figure>
<aside><nav id="menu"></nav>
<section aria-live="polite"><small id="kind"></small><h2 id="name"></h2><p id="body"></p><p id="scope"></p></section>
<h2>在 Blender 中查看</h2>
<p>打开 01 Optical bench，第 0 帧显示整机。按空格播放，主用光束随事件切换。选择 02 Gate replay 查看微米尺度的双原子、光斑和逻辑态布居。两个场景使用相同帧号。</p>
<p><strong>图例</strong>　红色为冷却，青绿为光镊，橙色为拉曼，蓝色和紫色为双光子激发，玫红为成像。细曲线表示光纤或线缆走向。颜色和显示线宽不能用于判断实际功率或波长。</p>
</aside></main>
<section><h2>整机与时序</h2><img src="@vacuum_bench@" alt="整机轴测图"><p>上图左侧为光源，右下为驱动控制。中间的真空管连接相距 400 mm 的两座气室。下图沿 +X 一侧观察，左为原子源，右为科学腔。</p><img src="@side_view@" alt="沿负 X 方向观察的侧视图">
<table><tr><th>帧</th><th>事件与持续时间</th><th>观察内容</th></tr>
<tr><td>1</td><td>装载　120 ms</td><td>2D MOT、推送光和科学腔六束冷却光</td></tr>
<tr><td>25</td><td>搬运　100 µs</td><td>a0 由 SLM 保持，a1 从 6 µm 移至约 3.4 µm</td></tr>
<tr><td>86 / 110</td><td>H　各 100 ns</td><td>先寻址 a0，再寻址 a1</td></tr>
<tr><td>134</td><td>CZ　441.7 ns</td><td>420 nm 与 1013 nm 门光同时作用</td></tr>
<tr><td>158</td><td>H　100 ns</td><td>再次寻址 a1</td></tr>
<tr><td>182</td><td>读出　150 µs</td><td>荧光经上方物镜送至相机</td></tr></table>
<p>回放按事件拉伸时间。120 ms 与 100 ns 在画面中不能直接比较。第 0 帧是各通道的合成示意。</p></section>
<section><h2>科学腔与门区</h2><img src="@science_optics@" alt="科学腔与拉曼光路"><p>局部拉曼由光纤端面经准直透镜、AOD、35 mm 与 55 mm 中继透镜、二向色镜及 25 mm 物镜进入门区。橙色轮廓按高斯束半径绘制。下图每个场景单位为 1 µm，圆点大小为示意。</p><img src="@gate_replay@" alt="门区回放"></section>
<section><h2>怎样解读相机结果</h2><img src="@camera@" alt="像素读出与混淆矩阵"><p>上排是四个已知态的独立模拟帧，左下为可读帧均值，右下为分类结果。亮态更易因反冲加热而损失，需同时检查留存率。偶校验不能单独证明纠缠。</p></section>
<section><h2>完整性核查与剩余边界</h2><p>已回读 20 项几何配置，核对 13 条供光关系和 7 个时序事件。此处的完整性指双原子仿真的功能覆盖。控制机箱、光纤、源区附加光路、滤片、真空计和阀门为示意。仅检查过局部拉曼光束与登记竖直支柱的净距。尚未验证所有器件间的机械干涉、真空密封、偏振及像差、完整接线或加工公差。</p><div id="list"></div></section>
<footer>输入为 configs/experiment.json。运行目录中的 assembly_check.json 和 supply_map.json 可用于追溯核查。所示功率与尺寸为本次设计输入，未经实测标定。</footer>
<script>
const entries=[
[50,78,"原子源","A1 · 真空与冷却","铷源与 2D MOT","半透明腔体两侧与上下各设一对横向冷却光头。下方推送光沿 +Y 把原子送入差分管，侧臂表示铷源。","冷却和推送器件为示意。计算从给定原子束通量、初速度与发散开始。"],
[50,57,"真空传输","A0 / A1 · 真空系统","差分管、波纹管和泵组","直管沿 Y 轴。图中右侧接离子泵、真空计及隔离阀，端部法兰表示接口。","计算采用管径、飞行时间和重力筛选。未计算抽速、真空度演化或密封。"],
[50,32,"科学腔","A0 / C0 · 捕获","3D MOT 与科学腔","六束冷却光沿 ±X、±Y、±Z 入射。上下两只反向线圈产生磁场梯度。科学腔是实验室坐标原点。","计算光强和磁场梯度，再用经验模型估算装载。共轴端口为符号标记。"],
[16,61,"光源","C1 · 光源分配","九路光源与信号调制","俯视从上往下依次为 420、1013、全局拉曼、成像、静态镊、移动镊、MOT、再泵浦及推送。局部拉曼独立布置在上方。","功率预算采用有效透过率，隔离器、半波片、声光调制器及光纤不逐件求解。"],
[31,31,"拉曼","C0 · 单比特控制","局部拉曼 4f 中继","左端为 795 nm 光源，沿 +X 到二向色镜后折向 +Z。AOD 频率选择目标原子。","近轴主光线和高斯 q 参数参与计算，未包含完整像差、衍射边缘及偏振演化。"],
[55,36,"光镊","C3 · 科学腔下方","SLM 静态镊与交叉 AOD","从下方物镜形成两个光阱。静态镊 852 nm，移动镊 850 nm，各自输入 8 mW，有效到达 2 mW。俯视存在遮挡，请结合侧视与局部图。","按光强计算标量阱深和运动，未计算完整 SLM 相位全息图。"],
[60,32,"双比特门","C0 · 里德堡激发","420 nm 与 1013 nm 门光","蓝光从左侧进入，红外从右侧经二向色镜进入。位置、速度和局部光强影响双原子门。","采用九能级 53S 有效模型，仍需实验标定。"],
[50,27,"读出","E0 / E1 · 成像","上方物镜、滤片、筒镜与 CMOS","成像照明从侧面进入，收集轴向上。相机以 24 × 32 像素窗口记录信号。","像素由独立物理程序计算，滤片和筒镜采用等效透过率和倍率。"],
[82,51,"时序控制","C2 · 控制电子学","七个控制机箱","由下至上为 FPGA 时序、射频合成、AOD 放大、线圈电源、激光锁定、相机采集和真空控制。","光束开关与控制事件相连。机箱与部分线缆仅说明功能分工，未仿真内部电路。"]
];
const el=id=>document.getElementById(id);
function select(i){let e=entries[i];['kind','name','body','scope'].forEach((id,j)=>el(id).textContent=e[j+3]);document.querySelectorAll('button').forEach(b=>b.classList.toggle('active',+b.dataset.id===i))}
entries.forEach(([x,y,label,kind,name,body,scope],i)=>{
 for(const id of ['map','menu']){let b=document.createElement('button');b.dataset.id=i;b.title=name;b.textContent=id==='map'?i+1:(i+1)+' '+label;b.setAttribute('aria-label',name);b.style.left=x+'%';b.style.top=y+'%';b.onclick=()=>select(i);el(id).append(b)}
 let item=document.createElement('details');item.innerHTML='<summary>'+(i+1)+'　'+name+'</summary>'+body+' '+scope;el('list').append(item)
});select(0);
</script></html>"""
for name in ("top_view","vacuum_bench","side_view","science_optics","gate_replay","camera"):
    page=page.replace('@'+name+'@','data:image/png;base64,'+base64.b64encode((root/(name+'.png')).read_bytes()).decode())
(root/'整机装配与光路导览.html').write_text(page,encoding='utf-8')
