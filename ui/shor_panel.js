// AtomLab Shor factoring workspace (vanilla JS + SVG, zero external dependencies).
(() => {
  const byId = id => document.getElementById(id);
  const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const numFmt = n => (n == null || Number.isNaN(n)) ? '—' : Number(n).toLocaleString('en-US');
  const pct = n => (n == null || Number.isNaN(n)) ? '—' : (100 * n).toFixed(2) + '%';

  let shorPresets = {};
  let physicsSources = [];
  let shorRuns = [];
  let currentShor = null;
  let currentShorKey = null;
  let shorTabIdx = 0;
  let shorWatching = false;
  let estTimer = null;
  let latestEstimate = null;
  let shorReplay = null;
  let shorViewer = null;
  let shorView = 'gate';
  let shorProgress = 1;
  let shorTimer = null;
  let shor3dStarting = false;
  let shorWorkspaceVisible = false;

  const root = byId('shorWorkspace');
  if (!root) return;

  root.innerHTML = `
    <div class="shorBanner">
      <strong>Shor 因子分解实验台 · 模型输出（validation: physical_validation_pending）</strong>
      <span>严格非作弊受控模乘（不硬编码因子或阶 r）· 明确区分算法总位数 / Beauregard 编译器位数 / 实际态矢量位数 · 物理级仿真（非纠错执行）</span>
    </div>
    <div class="row heading">
      <div class="flex">
        <label for="shorHistory">Shor 记录</label>
        <select id="shorHistory"><option value="">尚未运行（请先选择预设并运行）</option></select>
      </div>
      <div class="flex">
        <span id="shorStatusTag" class="muted"></span>
        <button id="shorCancel" disabled>■ 停止</button>
        <button id="shorRunBtn" class="primaryBtn">▶ 运行 Shor 仿真</button>
      </div>
    </div>
    <div class="shorLayout">
      <aside class="card shorSidebar">
        <fieldset id="shorForm">
          <h2>模数与线路架构</h2>
          <div class="shorPresets" id="shorPresets"></div>
          <div class="shorGrid2">
            <label>模数 N（奇合数）<input id="shorN" type="number" min="15" max="1000000000" step="2" value="21"></label>
            <label>底数 a（与 N 互素）<input id="shorA" type="number" min="2" max="999999999" step="1" value="2"></label>
          </div>
          <div id="shorBaseChips" class="shorChips"></div>
          <label class="caption" for="shorArch">量子线路架构</label>
          <select id="shorArch">
            <option value="standard_qpe">标准 QPE（全态矢量 m+n ≤ 20，N ≤ 63）</option>
            <option value="semiclassical_qft">半经典 QFT（1 复用控制 + n 工作，N ≤ 4095）</option>
            <option value="beauregard_gate_by_gate">Beauregard 逐门原生 1Q+CZ（2n+3 比特真实逐门，N ≤ 63）</option>
          </select>
          <div class="shorGrid2">
            <label>控制位数 m<input id="shorM" type="number" min="4" max="24" step="1" value="11"></label>
            <label>抽样次数 shots<input id="shorShots" type="number" min="5" max="20000" step="5" value="2000"></label>
          </div>
          <div class="shorGrid2">
            <label>随机种子 seed<input id="shorSeed" type="number" min="0" max="2147483647" step="1" value="20261223"></label>
            <label>连分数倍数上限<input id="shorMaxMult" type="number" min="1" max="16" step="1" value="4"></label>
          </div>
          <div id="shorEstBox" class="shorEstBox">正在估算资源…</div>
          <hr>
          <h2>L1–L5 物理噪声与边界</h2>
          <label class="caption" for="shorScope">噪声注入路径</label>
          <select id="shorScope">
            <option value="ideal">理想基准（无 L1–L5 物理损耗）</option>
            <option value="qft_only">物理噪声 · 逐门逆 QFT（不含模乘门噪）</option>
            <option value="beauregard_gate_budget_surrogate">物理噪声 · Beauregard 门预算聚合代理</option>
          </select>
          <div id="shorPhysBox">
            <label class="caption" for="shorPhysSrc">上游 L1–L5 运行源</label>
            <select id="shorPhysSrc"></select>
            <div class="shorGrid2">
              <label>L2 装载接入
                <select id="shorLoadMode">
                  <option value="not_connected">未接入（不掩盖）</option>
                  <option value="bernoulli_from_l2">接入 L2 Bernoulli</option>
                </select>
              </label>
              <label>L2 储备位点数<input id="shorResSites" type="number" min="1" max="10000" value="44" disabled></label>
            </div>
            <label class="caption" for="shorRearrMode">L3 几何重排接入</label>
            <select id="shorRearrMode">
              <option value="not_connected">未接入（严守全流程 null，不掩盖）</option>
              <option value="native_shor_planner">原生 Shor 2D 几何重排求解器（L3 planner）</option>
              <option value="d100_p50_extrapolation">外部百原子批次外推（d100 p50）</option>
              <option value="rb5000_extrapolation">外部 RB5000 五千原子批次外推（PR #26）</option>
            </select>
            <details class="hint" id="shorOvDetails">
              <summary>高级：噪声参数覆盖（探索阈值用）</summary>
              <div class="shorGrid2">
                <label>CZ 误差缩放<input id="ovCzScale" type="number" step="0.1" min="0" max="10" placeholder="默认 1.0"></label>
                <label>泄漏缩放<input id="ovLeakScale" type="number" step="0.1" min="0" max="10" placeholder="默认 1.0"></label>
                <label>亮态留存覆写<input id="ovBright" type="number" step="0.01" min="0" max="1" placeholder="留空按相机"></label>
                <label>读出翻转覆写<input id="ovFlip" type="number" step="0.005" min="0" max="0.5" placeholder="留空按相机"></label>
              </div>
            </details>
          </div>
          <label class="shorCheck"><input id="shorEncoded6L" type="checkbox"> 同步运行 6 逻辑位 (102 物理原子) 装置耦合逐轮纠错 Shor-21（裸 vs 编码对照）</label>
          <label class="shorCheck"><input id="shorFiveQec" type="checkbox"> 同步运行独立 5-patch d=3 存储对照（85 物理比特，未耦合 Shor）</label>
          <div id="shorNotice" role="status"></div>
        </fieldset>
      </aside>
      <div class="shorMain">
        <section class="stage shorStage" id="shorStage">
          <div class="top row">
            <div class="flex">
              <h2 id="shorSceneTitle">Shor 阶段级执行回放</h2>
              <span class="badge" id="shorReplayBadge">阶段级架构回放 · 53S 参考台面</span>
            </div>
            <span id="shorReplayMeta" class="muted"></span>
          </div>
          <div class="row viewtools">
            <div class="segment" id="shorViews">
              <button type="button">整机 3D</button>
              <button type="button" class="on">门区 3D</button>
              <button type="button">二维图</button>
            </div>
            <div class="flex">
              <button type="button" class="tool" id="shorPreviewBtn" title="按左侧参数预览寄存器与阶段回放">预览当前参数</button>
              <button type="button" class="tool" id="shorFocusGate">门区特写</button>
              <button type="button" class="tool" id="shorHome">复位</button>
              <button type="button" class="tool" id="shorExpand">放大</button>
            </div>
          </div>
          <div class="shorFrame" id="shorFrame">
            <canvas id="shorWorld" aria-label="Shor 三维阶段回放，拖动旋转，滚轮缩放，右键平移"></canvas>
            <div id="shorGuide">正在准备 Shor 三维舞台…</div>
            <svg hidden id="shorDiagram" viewBox="0 0 800 280" role="img" aria-label="Shor 控制寄存器与工作寄存器二维阶段示意图"></svg>
          </div>
          <div id="shorCaption">
            <span id="shorEventText"></span>
            <small id="shorEventDetail"></small>
          </div>
          <div id="shorShortcuts"></div>
          <div class="flex" id="shorPlayback">
            <button type="button" id="shorPrev" aria-label="上一步">‹</button>
            <button type="button" id="shorPlay" aria-label="播放">▶</button>
            <button type="button" id="shorNext" aria-label="下一步">›</button>
            <input id="shorStep" type="range" min="0" value="0" aria-label="Shor 阶段事件">
            <span id="shorStepLabel"></span>
          </div>
          <div id="shorDisclaimer" class="shorStageDisclaimer"></div>
        </section>
        <div class="flex tabs" id="shorTabs">
          <button class="on">结果总览与测量谱</button>
          <button>数学与资源口径</button>
          <button>L1–L5 溯源表</button>
          <button>噪声阈值扫描</button>
          <button>纠错与编码 Shor 对照</button>
        </div>
        <section class="card shorPanel" id="shorTab0"></section>
        <section class="card shorPanel" id="shorTab1" hidden></section>
        <section class="card shorPanel" id="shorTab2" hidden></section>
        <section class="card shorPanel" id="shorTab3" hidden></section>
        <section class="card shorPanel" id="shorTab4" hidden></section>
      </div>
    </div>
  `;

  function shorNote(text, isErr = false) {
    const el = byId('shorNotice');
    el.textContent = text;
    el.className = isErr ? 'shorNotice error' : 'shorNotice';
  }

  function shorFmtDur(s) {
    if (s == null || Number.isNaN(s)) return '—';
    const [unit, scale] = s >= 0.001 ? ['ms', 1e3] : s >= 1e-6 ? ['μs', 1e6] : ['ns', 1e9];
    return +(s * scale).toFixed(2) + ' ' + unit;
  }

  function stopShorPlay() {
    cancelAnimationFrame(shorTimer);
    shorTimer = null;
    const btn = byId('shorPlay');
    if (btn) {
      btn.textContent = '▶';
      btn.setAttribute('aria-label', '播放');
    }
  }

  function chooseShorView(which, close = false) {
    shorView = which;
    const flat = which === 'flat';
    Array.from(byId('shorViews').children).forEach((b, i) => {
      const on = ['bench', 'gate', 'flat'][i] === which;
      b.classList.toggle('on', on);
      b.setAttribute('aria-pressed', on);
    });
    byId('shorWorld').hidden = flat;
    byId('shorDiagram').toggleAttribute('hidden', !flat);
    byId('shorFocusGate').hidden = byId('shorHome').hidden = flat;
    byId('shorFocusGate').textContent = which === 'bench' ? '科学腔' : '门区特写';
    byId('shorGuide').hidden = flat && !!shorViewer;
    if (shorViewer) {
      byId('shorGuide').textContent = '拖动旋转 · 滚轮缩放 · 右键平移 · 阶段级示意';
      if (!flat) shorViewer.setView(which, close);
    }
    if (shorReplay) drawShorStep();
  }

  async function startShor3d() {
    if (shorViewer || shor3dStarting || !shorWorkspaceVisible) return;
    shor3dStarting = true;
    try {
      const {createViewer} = await import('/viewer.js');
      shorViewer = await createViewer(byId('shorWorld'), name => {
        byId('shorGuide').textContent = name + ' · 53S 参考光学台器件';
      });
      if (shorReplay) {
        shorViewer.load(shorReplay, shorReplay.events);
      }
      chooseShorView(shorView);
      if (shorReplay) drawShorStep();
    } catch (e) {
      console.error(e);
      chooseShorView('flat');
      byId('shorGuide').textContent = '三维加载失败，已自动切换至二维阶段示意图。';
    } finally {
      shor3dStarting = false;
    }
  }

  function renderShorDiagram(rep, idx) {
    const ev = rep.events[idx];
    const moveIdx = rep.events.findIndex(e => e.kind === 'move' && e.moves?.length);
    const moved = moveIdx < 0 || idx >= moveIdx;
    const sites = rep.sites || [];
    const is102 = !!rep.encoded_6logical_layout;
    const maxAbsX = Math.max(14, ...sites.map(s => Math.max(Math.abs(s.x_um), Math.abs(s.target_x_um ?? s.x_um))));
    const scaleX = (is102 ? 330 : 320) / (maxAbsX + (is102 ? 6 : 3));
    const mapXY = (xUm, yUm) => [400 + xUm * scaleX, 144 - yUm * (is102 ? 5.6 : 6.4)];

    const posMap = new Map();
    let svg = `<defs>
      <pattern id="shorDots" width="18" height="18" patternUnits="userSpaceOnUse"><circle cx="9" cy="9" r=".8" fill="#5477aa" opacity=".36"/></pattern>
      <radialGradient id="shorGlowWork"><stop stop-color="#fff"/><stop offset=".25" stop-color="#6cecff"/><stop offset="1" stop-color="#2594ff" stop-opacity="0"/></radialGradient>
      <radialGradient id="shorGlowCtrl"><stop stop-color="#fff"/><stop offset=".25" stop-color="#ffcb74"/><stop offset="1" stop-color="#ff9933" stop-opacity="0"/></radialGradient>
      <radialGradient id="shorGlowBright"><stop stop-color="#fff"/><stop offset=".28" stop-color="#ff72a6"/><stop offset="1" stop-color="#ff2e7a" stop-opacity="0"/></radialGradient>
      <radialGradient id="shorGlowFire"><stop stop-color="#fff"/><stop offset=".3" stop-color="#ff6a3d"/><stop offset="1" stop-color="#ff2e00" stop-opacity="0"/></radialGradient>
    </defs><rect width="800" height="280" fill="url(#shorDots)"/>`;

    const firedSet = ev.fired_ancillas?.length ? new Set(ev.fired_ancillas) : null;
    const corrSet = ev.corrected_patches?.length ? new Set(ev.corrected_patches) : null;
    const errSet = ev.error_patches?.length ? new Set(ev.error_patches) : null;

    if (is102 && rep.patch_boxes?.length) {
      for (const pb of rep.patch_boxes) {
        const [x1, y1] = mapXY(pb.cx_um - pb.half_w_um, pb.cy_um + pb.half_h_um);
        const [x2, y2] = mapXY(pb.cx_um + pb.half_w_um, pb.cy_um - pb.half_h_um);
        const col = errSet?.has(pb.patch_index) ? '#ff4d6d' : corrSet?.has(pb.patch_index) ? '#34e89e' : (pb.is_control ? '#c89eff' : '#49dee0');
        svg += `<rect x="${x1.toFixed(1)}" y="${y1.toFixed(1)}" width="${(x2 - x1).toFixed(1)}" height="${(y2 - y1).toFixed(1)}" rx="6" stroke="${col}" stroke-width="${(errSet?.has(pb.patch_index) || corrSet?.has(pb.patch_index)) ? 2.2 : 1.2}" fill="${col}18"/>`;
        svg += `<text x="${((x1 + x2) / 2).toFixed(1)}" y="${(y1 - 4).toFixed(1)}" fill="${col}" text-anchor="middle" font-size="10" font-weight="600">${esc(pb.label)}</text>`;
      }
    } else {
      // Gate zone frame
      svg += `<rect x="44" y="76" width="712" height="132" rx="14" stroke="#6f89c455" fill="#233b6626" stroke-dasharray="6 5"/>`;
      svg += `<text x="58" y="94" fill="#ffcf82" font-size="11">${rep.qft_architecture === 'semiclassical_qft' ? '复用控制比特 (1 比特 Griffiths–Niu 迭代)' : `控制寄存器 (${rep.counting_qubits} 比特 · c0..c${rep.counting_qubits - 1})`}</text>`;
      svg += `<text x="58" y="198" fill="#6ae6eb" font-size="11">工作寄存器 (${rep.work_qubits} 比特 · w0..w${rep.work_qubits - 1} · N=${rep.modulus})</text>`;
    }

    for (const s of sites) {
      const [sx, sy] = mapXY(s.x_um, s.y_um);
      const [tx, ty] = mapXY(s.target_x_um ?? s.x_um, s.target_y_um ?? s.y_um);
      const cur = moved ? [tx, ty] : [sx, sy];
      posMap.set(s.atom_id, cur);
      const ringCol = s.role === 'work' ? '#49dee0' : s.role === 'reuse_ctrl' ? '#bba1ff' : s.role === 'z_anc' ? '#52b6ff' : '#ffbd64';
      if (Math.hypot(tx - sx, ty - sy) > 1) {
        svg += `<line x1="${sx.toFixed(1)}" y1="${sy.toFixed(1)}" x2="${tx.toFixed(1)}" y2="${ty.toFixed(1)}" stroke="${ringCol}" stroke-dasharray="3 4" opacity="${idx === moveIdx ? 0.85 : 0.2}"/>`;
      }
      if (!is102) {
        svg += `<circle cx="${sx.toFixed(1)}" cy="${sy.toFixed(1)}" r="7" fill="none" stroke="#456386" stroke-width="1"/>`;
        svg += `<circle cx="${tx.toFixed(1)}" cy="${ty.toFixed(1)}" r="9" fill="#172844" stroke="${ringCol}" stroke-width="1.3" opacity="0.85"/>`;
      }
    }

    // Active multi-atom interaction bridges
    const linkCol = ev.kind === 'iqft' ? '#66e3ff' : ev.kind === 'syndrome' ? '#48d8ff' : '#d29dff';
    for (const [a, b] of (ev.links || [])) {
      const pa = posMap.get(a), pb = posMap.get(b);
      if (!pa || !pb) continue;
      const isF = firedSet && (firedSet.has(a) || firedSet.has(b));
      svg += `<line x1="${pa[0].toFixed(1)}" y1="${pa[1].toFixed(1)}" x2="${pb[0].toFixed(1)}" y2="${pb[1].toFixed(1)}" stroke="${isF ? '#ff6a3d' : linkCol}" stroke-width="${is102 ? (isF ? 1.8 : 1.1) : 2.1}" opacity="${isF ? 0.92 : (ev.kind === 'syndrome' ? 0.42 : 0.85)}"/>`;
    }

    // Atoms
    const meas = ev.measured_map || null;
    for (const s of sites) {
      const [ax, ay] = posMap.get(s.atom_id);
      const isAnc = s.role === 'z_anc' || s.role === 'x_anc';
      const isFired = !!firedSet?.has(s.atom_id);
      const active = (ev.atom_ids || []).includes(s.atom_id) || isFired;
      const hasMeas = meas && Object.prototype.hasOwnProperty.call(meas, s.atom_id);
      const mVal = hasMeas ? meas[s.atom_id] : null;
      let glowId = isFired ? 'shorGlowFire' : (s.role === 'work' ? 'shorGlowWork' : 'shorGlowCtrl');
      let coreFill = isFired ? '#ffe6c7' : (isAnc ? (s.role === 'z_anc' ? '#67c8ff' : '#ffd178') : '#e2fbff');
      let bitTxt = '';
      if (mVal === 1) {
        glowId = 'shorGlowBright';
        coreFill = '#ffe0ee';
        bitTxt = '1';
      } else if (mVal === 0) {
        coreFill = '#566d8e';
        bitTxt = '0';
      } else if (mVal === -1) {
        coreFill = '#78414e';
        bitTxt = '×';
      }
      const rCore = is102 ? (isAnc ? 2.4 : 3.2) : 4.6;
      const rGlow = is102 ? (isFired ? 13 : (active ? 9 : 6)) : (active ? 19 : 13);
      if (mVal !== 0 && mVal !== -1) {
        svg += `<circle cx="${ax.toFixed(1)}" cy="${ay.toFixed(1)}" r="${rGlow}" fill="url(#${glowId})"/>`;
      }
      if (isFired || (!is102 && (active || mVal === 1))) {
        svg += `<circle cx="${ax.toFixed(1)}" cy="${ay.toFixed(1)}" r="${is102 ? 7 : 13}" fill="none" stroke="${isFired ? '#ff552e' : (mVal === 1 ? '#ff6fa0' : '#ffd899')}" stroke-width="1.5"/>`;
      }
      svg += `<circle cx="${ax.toFixed(1)}" cy="${ay.toFixed(1)}" r="${rCore}" fill="${coreFill}"/>`;
      if (!is102) {
        const ly = s.register === 'control' ? ay - 15 : ay + 21;
        svg += `<text x="${ax.toFixed(1)}" y="${ly.toFixed(1)}" fill="#cfe0f7" text-anchor="middle" font-size="10">${esc(s.label)}${bitTxt ? '=' + bitTxt : ''}</text>`;
      }
    }

    // Semi-classical accumulated bit register badge
    const bitsSoFar = ev.stage_meta?.bits_so_far || ev.stage_meta?.measured_bits;
    if (bitsSoFar) {
      svg += `<rect x="520" y="14" width="240" height="24" rx="6" fill="#142742" stroke="#5378ad"/>`;
      svg += `<text x="640" y="30" fill="#a8e6ff" text-anchor="middle" font-size="11" font-family="monospace">读出位串: ${esc(bitsSoFar)}</text>`;
    }
    byId('shorDiagram').innerHTML = svg;
  }

  function configureShorShortcuts() {
    const holder = byId('shorShortcuts');
    holder.replaceChildren();
    if (!shorReplay) return;
    const defs = [
      ['load', '装载'],
      ['move', '寄存器排布'],
      ['x', '置 |1⟩'],
      ['h', 'H 叠加'],
      ['syndrome', '稳定子综合征'],
      ['modmul', shorReplay.encoded_6logical_layout ? '横向 CNOT / 模乘 (×11)' : `受控模乘 (×${shorReplay.counting_qubits})`],
      ['iqft', '逆 QFT'],
      ['readout', shorReplay.encoded_6logical_layout ? '解码与读出' : '荧光读出'],
      ['postprocess', '连分数后处理'],
    ];
    for (const [kind, title] of defs) {
      const first = shorReplay.events.findIndex(e => e.kind === kind);
      if (first < 0) continue;
      const b = document.createElement('button');
      b.type = 'button';
      b.className = 'tool';
      b.textContent = title;
      b.dataset.kind = kind;
      b.onclick = () => {
        stopShorPlay();
        const cur = +byId('shorStep').value;
        const next = shorReplay.events.findIndex((e, j) => j > cur && e.kind === kind);
        byId('shorStep').value = next < 0 ? first : next;
        shorProgress = kind === 'move' ? 0.5 : 1;
        if (shorViewer && shorView !== 'flat' && kind !== 'load') chooseShorView('gate', kind !== 'move');
        drawShorStep();
      };
      holder.append(b);
    }
  }

  function drawShorStep() {
    if (!shorReplay || !shorReplay.events?.length) return;
    const i = +byId('shorStep').value;
    const list = shorReplay.events;
    const ev = list[i];
    shorViewer?.update(i, shorProgress, i === 0 && !shorTimer);
    renderShorDiagram(shorReplay, i);
    const kindNames = {
      load: '装载', move: '排布', x: 'X 门', h: 'H 门', syndrome: '综合征提取',
      modmul: '受控模乘', iqft: '逆 QFT', readout: '解码/读出', postprocess: '后处理',
    };
    byId('shorStepLabel').textContent = `${i + 1}/${list.length}  ${kindNames[ev.kind] || ev.kind} · ${shorFmtDur(ev.duration_s)}`;
    byId('shorEventText').textContent = ev.title || '';
    const extra = ev.stage_meta?.compiled_cz != null
      ? `（本阶段 Beauregard 精确编译 ${numFmt(ev.stage_meta.compiled_cz)} CZ，全线路 ${numFmt(shorReplay.total_compiled_cz)} CZ；画面为阶段级聚合示意）`
      : '';
    byId('shorEventDetail').textContent = (ev.detail || '') + extra;
    for (const b of byId('shorShortcuts').children) {
      b.classList.toggle('active', b.dataset.kind === ev.kind);
    }
  }

  function setShorReplay(rep, autoPlay = false) {
    stopShorPlay();
    shorReplay = rep;
    if (!rep) return;
    const archTxt = rep.encoded_6logical_layout
      ? `6 逻辑位 × d=3 表面码 · ${rep.rendered_atoms} 物理原子 (${rep.apparatus || 'apparatus'})`
      : (rep.qft_architecture === 'beauregard_gate_by_gate'
        ? `Beauregard 逐门原生 · ${rep.rendered_atoms}q (c* + ${rep.work_qubits}w + ${rep.work_qubits + 1}b + anc)`
        : (rep.qft_architecture === 'semiclassical_qft'
          ? `半经典 QFT · 1+${rep.work_qubits}=${rep.rendered_atoms} 示意原子 · ${rep.counting_qubits} 轮迭代`
          : `标准 QPE · ${rep.work_qubits}+${rep.counting_qubits}=${rep.rendered_atoms} 示意原子`));
    byId('shorSceneTitle').textContent = `N = ${rep.modulus}, a = ${rep.base} · ${rep.encoded_6logical_layout ? '102 原子编码 Shor 3D 实跑回放' : 'Shor 阶段回放'}`;
    byId('shorReplayMeta').textContent = archTxt + (rep.total_compiled_cz ? ` · 全线路编译 ${numFmt(rep.total_compiled_cz)} CZ` : '');
    const shot = rep.representative_shot;
    byId('shorReplayBadge').textContent = rep.is_preview
      ? (rep.encoded_6logical_layout ? '102 原子架构预览（点 ▶ 播放流程）' : '架构预览（点 ▶ 播放流程）')
      : (shot?.recovered
        ? `实测样本 #${shot.attempt}（已分解 ${shot.extended_factors || shot.direct_factors}）· ${rep.encoded_6logical_layout ? 'Stim+PyMatching 实采' : '阶段示意'}`
        : (shot ? `实测样本 #${shot.attempt}（${shot.terminal_status}）` : '阶段级架构回放'));
    byId('shorDisclaimer').textContent = rep.schematic_disclaimer || '';
    shorProgress = 1;
    byId('shorStep').max = Math.max(0, rep.events.length - 1);
    byId('shorStep').value = 0;
    configureShorShortcuts();
    shorViewer?.load(rep, rep.events);
    if (shorViewer && shorView !== 'flat') shorViewer.setView(shorView);
    drawShorStep();
    if (autoPlay && rep.events?.length > 1) {
      byId('shorPlay').click();
    }
  }

  async function loadShorPreview(autoPlay = false) {
    const nVal = parseInt(byId('shorN').value, 10);
    const aVal = parseInt(byId('shorA').value, 10);
    const mVal = parseInt(byId('shorM').value, 10);
    const arch = byId('shorArch').value;
    const enc6 = !!byId('shorEncoded6L')?.checked;
    if (Number.isNaN(nVal)) return;
    try {
      const rep = await api('/shor/preview', {
        method: 'POST',
        headers: {'Content-Type': 'application/json'},
        body: JSON.stringify({
          modulus: nVal,
          base: Number.isNaN(aVal) ? 2 : aVal,
          counting_qubits: Number.isNaN(mVal) ? null : mVal,
          qft_architecture: arch,
          include_encoded_6logical: enc6,
        }),
      });
      setShorReplay(rep, autoPlay);
    } catch (e) {
      shorNote('无法生成回放预览：' + e.message, true);
    }
  }

  Array.from(byId('shorViews').children).forEach((b, i) => {
    b.onclick = () => {
      chooseShorView(['bench', 'gate', 'flat'][i]);
      if (!shorViewer && i < 2) startShor3d();
    };
  });
  byId('shorPreviewBtn').onclick = () => loadShorPreview(true);
  byId('shorHome').onclick = () => shorViewer?.home();
  byId('shorFocusGate').onclick = () => shorViewer?.home(true);
  byId('shorExpand').onclick = () => {
    const big = byId('shorStage').classList.toggle('big');
    byId('shorExpand').textContent = big ? '收起' : '放大';
    shorViewer?.resize();
  };
  document.addEventListener('keydown', e => {
    if (e.key === 'Escape' && byId('shorStage').classList.contains('big')) byId('shorExpand').click();
  });
  byId('shorPrev').onclick = () => {
    stopShorPlay();
    shorProgress = 1;
    byId('shorStep').value = Math.max(0, +byId('shorStep').value - 1);
    drawShorStep();
  };
  byId('shorNext').onclick = () => {
    stopShorPlay();
    if (!shorReplay) return;
    shorProgress = 1;
    byId('shorStep').value = Math.min(shorReplay.events.length - 1, +byId('shorStep').value + 1);
    drawShorStep();
  };
  byId('shorStep').oninput = () => {
    stopShorPlay();
    shorProgress = 1;
    drawShorStep();
  };
  byId('shorPlay').onclick = () => {
    if (shorTimer) return stopShorPlay();
    if (!shorReplay || !shorReplay.events?.length) return;
    const lastIdx = shorReplay.events.length - 1;
    if (+byId('shorStep').value === lastIdx && shorProgress === 1) byId('shorStep').value = 0;
    if (shorProgress === 1) shorProgress = 0;
    byId('shorPlay').textContent = 'Ⅱ';
    byId('shorPlay').setAttribute('aria-label', '暂停');
    let then = performance.now();
    function tick(t) {
      const i = +byId('shorStep').value;
      const ev = shorReplay.events[i];
      const stepMs = ev.kind === 'move' ? 1900 : ev.kind === 'syndrome' ? 950 : ev.kind === 'modmul' ? 1050 : ev.kind === 'iqft' ? 800 : ev.kind === 'readout' ? 900 : 1200;
      shorProgress = Math.min(1, shorProgress + Math.min(100, t - then) / stepMs);
      then = t;
      if (shorView !== 'flat') shorViewer?.update(i, shorProgress);
      if (shorProgress >= 1) {
        if (i === lastIdx) {
          stopShorPlay();
          drawShorStep();
          return;
        }
        shorProgress = 0;
        byId('shorStep').value = i + 1;
        if (i === 0 && shorView === 'bench' && shorViewer && shorReplay.events[i + 1].kind === 'move') {
          chooseShorView('gate');
        }
        drawShorStep();
      }
      shorTimer = requestAnimationFrame(tick);
    }
    shorTimer = requestAnimationFrame(tick);
    drawShorStep();
  };

  function setShorTab(idx) {
    shorTabIdx = idx;
    Array.from(byId('shorTabs').children).forEach((b, i) => b.classList.toggle('on', i === idx));
    for (let i = 0; i < 5; i++) byId('shorTab' + i).hidden = i !== idx;
  }
  Array.from(byId('shorTabs').children).forEach((b, i) => { b.onclick = () => setShorTab(i); });

  function togglePhysInputs() {
    const ideal = byId('shorScope').value === 'ideal';
    byId('shorPhysBox').style.opacity = ideal ? '0.6' : '1';
    byId('shorResSites').disabled = byId('shorLoadMode').value !== 'bernoulli_from_l2';
  }
  byId('shorScope').onchange = togglePhysInputs;
  byId('shorLoadMode').onchange = togglePhysInputs;

  function buildShorPayload(scanSpec = null) {
    const overrides = {};
    const ovMap = [
      ['ovCzScale', 'cz_error_scale'],
      ['ovLeakScale', 'leakage_scale'],
      ['ovBright', 'readout_bright_retention_override'],
      ['ovFlip', 'readout_flip_override'],
    ];
    for (const [id, key] of ovMap) {
      const raw = byId(id).value.trim();
      if (raw !== '') overrides[key] = Number(raw);
    }
    const loadMode = byId('shorLoadMode').value;
    const payload = {
      modulus: parseInt(byId('shorN').value, 10),
      base: parseInt(byId('shorA').value, 10),
      counting_qubits: parseInt(byId('shorM').value, 10),
      qft_architecture: byId('shorArch').value,
      noise_scope: byId('shorScope').value,
      physics_source: byId('shorPhysSrc').value || null,
      shots: parseInt(byId('shorShots').value, 10),
      seed: parseInt(byId('shorSeed').value, 10),
      max_multiplier: parseInt(byId('shorMaxMult').value, 10),
      loading_mode: loadMode,
      reservoir_sites: loadMode === 'bernoulli_from_l2' ? parseInt(byId('shorResSites').value, 10) : null,
      rearrangement_mode: byId('shorRearrMode').value,
      include_five_logical: byId('shorFiveQec').checked,
      include_encoded_6logical: byId('shorEncoded6L').checked,
      qec_shots: 5000,
      noise_overrides: overrides,
    };
    if (scanSpec) payload.scan = scanSpec;
    return payload;
  }

  async function refreshEstimate() {
    const nVal = parseInt(byId('shorN').value, 10);
    const aVal = parseInt(byId('shorA').value, 10);
    const mVal = parseInt(byId('shorM').value, 10);
    const arch = byId('shorArch').value;
    if (Number.isNaN(nVal)) return;
    try {
      const est = await api('/shor/estimate', {
        method: 'POST',
        headers: {'Content-Type': 'application/json'},
        body: JSON.stringify({modulus: nVal, base: Number.isNaN(aVal) ? 2 : aVal, counting_qubits: Number.isNaN(mVal) ? null : mVal, qft_architecture: arch}),
      });
      latestEstimate = est;
      const chips = byId('shorBaseChips');
      if (est.suggested_bases?.length) {
        chips.innerHTML = '<small>互素底数建议：</small>' + est.suggested_bases.map(b =>
          `<button type="button" class="chipBtn${b === est.base ? ' on' : ''}" data-base="${b}">${b}</button>`
        ).join('');
        chips.querySelectorAll('button').forEach(btn => {
          btn.onclick = () => { byId('shorA').value = btn.dataset.base; refreshEstimate(); };
        });
      } else {
        chips.innerHTML = '';
      }

      const box = byId('shorEstBox');
      if (!est.valid && !est.work_qubits) {
        box.innerHTML = `<span class="badge-off">输入无效</span> ${esc(est.error)}`;
        byId('shorRunBtn').disabled = true;
        return;
      }
      const czTxt = est.compiled_beauregard_cz != null
        ? `${numFmt(est.compiled_beauregard_cz)} CZ（精确编译）`
        : `${numFmt(est.analytic_estimate.estimated_native_cz_upper_bound)} CZ（解析上界）`;
      const ramTxt = est.simulated_statevector_ram_mib != null
        ? (est.simulated_statevector_ram_mib < 1 ? (est.simulated_statevector_ram_mib * 1024).toFixed(1) + ' KiB' : est.simulated_statevector_ram_mib.toFixed(2) + ' MiB')
        : '超出交互内存';
      const statusBadge = est.can_run_simulation
        ? '<span class="badge-ok">可直接量子仿真</span>'
        : (est.semiclassical_feasible && est.valid
          ? '<span class="badge-warn">需切换至半经典 QFT 架构</span>'
          : '<span class="badge-warn">超交互仿真上限 · 仅资源估算</span>');
      box.innerHTML = `
        <div>${statusBadge}${est.error ? ` <span class="errText">${esc(est.error)}</span>` : ''}</div>
        <div class="estRows">
          <span>算法总位数: <b>${est.algorithm_circuit_qubits}q (${est.work_qubits}+${est.counting_qubits})</b></span>
          <span>Beauregard 编译器: <b>${est.compiler_resource_qubits}q</b></span>
          <span>实际模拟态矢量: <b>${est.actually_simulated_statevector_qubits ?? '—'}q (${ramTxt})</b></span>
          <span>原生门预算: <b>${czTxt}</b></span>
          ${est.order_diagnostic ? `<span>诊断阶 r: <b>${est.order_diagnostic}</b></span>` : ''}
        </div>
      `;
      byId('shorRunBtn').disabled = shorWatching || !est.can_run_simulation;
    } catch (e) {
      byId('shorEstBox').textContent = '资源估算暂不可用：' + e.message;
    }
  }

  function scheduleEstimate() {
    clearTimeout(estTimer);
    estTimer = setTimeout(refreshEstimate, 180);
  }
  for (const id of ['shorN', 'shorA', 'shorM', 'shorArch']) {
    byId(id).oninput = scheduleEstimate;
    byId(id).onchange = () => {
      if (id === 'shorArch') {
        const sEl = byId('shorShots');
        if (byId('shorArch').value === 'beauregard_gate_by_gate' && +sEl.value > 200) sEl.value = 20;
        else if (byId('shorArch').value !== 'beauregard_gate_by_gate' && +sEl.value < 50) sEl.value = 600;
      }
      scheduleEstimate();
    };
  }

  function applyPreset(p) {
    byId('shorN').value = p.modulus;
    byId('shorA').value = p.base;
    byId('shorM').value = p.counting_qubits;
    byId('shorArch').value = p.qft_architecture;
    byId('shorScope').value = p.noise_scope;
    if (p.physics_source && Array.from(byId('shorPhysSrc').options).some(o => o.value === p.physics_source)) {
      byId('shorPhysSrc').value = p.physics_source;
    }
    byId('shorShots').value = p.shots;
    byId('shorSeed').value = p.seed;
    byId('shorMaxMult').value = p.max_multiplier;
    byId('shorLoadMode').value = p.loading_mode || 'not_connected';
    byId('shorResSites').value = p.reservoir_sites || 44;
    byId('shorRearrMode').value = p.rearrangement_mode || 'not_connected';
    byId('shorFiveQec').checked = !!p.include_five_logical;
    byId('shorEncoded6L').checked = !!p.include_encoded_6logical;
    togglePhysInputs();
    refreshEstimate();
    loadShorPreview(true);
  }
  byId('shorEncoded6L').onchange = () => loadShorPreview(true);

  function renderPresets() {
    const holder = byId('shorPresets');
    holder.replaceChildren();
    for (const [, p] of Object.entries(shorPresets)) {
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'presetBtn';
      btn.textContent = p.label;
      btn.onclick = () => applyPreset(p);
      holder.append(btn);
    }
    // Resource-only 5-digit decimal preset
    const bigBtn = document.createElement('button');
    bigBtn.type = 'button';
    bigBtn.className = 'presetBtn';
    bigBtn.textContent = 'N=10403 · 5位十进制资源估算 (31q)';
    bigBtn.onclick = () => {
      byId('shorN').value = 10403;
      byId('shorA').value = 2;
      byId('shorM').value = 28;
      byId('shorArch').value = 'semiclassical_qft';
      refreshEstimate();
    };
    holder.append(bigBtn);
  }

  function setBusy(on) {
    shorWatching = on;
    byId('shorForm').disabled = on;
    byId('shorHistory').disabled = on;
    byId('shorCancel').disabled = !on;
    byId('shorRunBtn').disabled = on || !(latestEstimate?.can_run_simulation);
    byId('shorRunBtn').textContent = on ? '仿真中…' : '▶ 运行 Shor 仿真';
  }

  async function launchShor(scanSpec = null) {
    let payload;
    try {
      payload = buildShorPayload(scanSpec);
    } catch (e) {
      shorNote(e.message, true);
      return;
    }
    setBusy(true);
    shorNote(scanSpec ? '正在提交 Shor 噪声阈值扫描…' : '正在提交 Shor 仿真任务…');
    try {
      const res = await api('/shor/run', {
        method: 'POST',
        headers: {'Content-Type': 'application/json'},
        body: JSON.stringify(payload),
      });
      currentShorKey = res.key;
      pollShor();
    } catch (e) {
      setBusy(false);
      shorNote(e.message, true);
    }
  }

  byId('shorRunBtn').onclick = () => launchShor(null);
  byId('shorCancel').onclick = async () => {
    try {
      await api('/cancel', {method: 'POST', headers: {'Content-Type': 'application/json'}, body: '{}'});
      shorNote('正在中止 Shor 任务…');
    } catch (e) {
      shorNote(e.message, true);
    }
  };

  async function pollShor() {
    try {
      const s = await api('/status');
      syncStatus(s);
      if (s.job.state === 'running' && s.job.kind === 'shor') {
        const dt = Math.floor(Date.now() / 1000 - s.job.started);
        byId('shorStatusTag').textContent = `${s.job.phase} · ${dt} s`;
        setTimeout(pollShor, 1000);
        return;
      }
      setBusy(false);
      byId('shorStatusTag').textContent = '';
      if (s.job.kind === 'shor') {
        if (s.job.state === 'done') {
          shorNote(`已完成并保存到 runs/ui/${s.job.key}/output/`);
          await loadShor(s.job.key, true);
        } else if (s.job.state === 'cancelled') {
          shorNote('任务已停止。');
        } else if (s.job.state === 'error') {
          shorNote(`运行失败：${s.job.message}（日志见 runs/ui/${s.job.key}/run.log）`, true);
        }
      }
    } catch (e) {
      setBusy(false);
      shorNote('服务连接失败：' + e.message, true);
    }
  }

  async function loadShor(runKey, autoPlay = false) {
    if (!runKey) return;
    try {
      const data = await api('/shor/result/' + runKey);
      currentShor = data;
      currentShorKey = runKey;
      byId('shorHistory').value = runKey;
      if (data.replay) setShorReplay(data.replay, autoPlay);
      renderAllTabs();
    } catch (e) {
      shorNote('加载 Shor 记录失败：' + e.message, true);
    }
  }
  byId('shorHistory').onchange = () => loadShor(byId('shorHistory').value, true);

  function fmtRateBox(rec, naText = '无可读样本') {
    if (!rec) return `<b>—</b><small>${esc(naText)}</small>`;
    const [lo, hi] = rec.wilson95;
    return `<b>${pct(rec.rate)}</b><small>${numFmt(rec.successes)} / ${numFmt(rec.total)} · Wilson 95%: ${pct(lo)}–${pct(hi)}</small>`;
  }

  function renderSpectrumSvg(spec) {
    if (!spec || !spec.Q) return '<p class="muted">无测量分布数据。</p>';
    const ideal = spec.bins_ideal;
    const obs = spec.bins_obs;
    const series = [ideal, obs].filter(Boolean);
    if (!series.length) return '<p class="muted">本次无可读样本，无法绘制实测分布（全部尝试在读出前损失或泄漏）。</p>';
    const maxY = Math.max(1e-6, ...series.flatMap(arr => arr.map(pt => pt[1]))) * 1.12;
    const W = 720, H = 195, padL = 44, padR = 12, padT = 14, padB = 26;
    const innerW = W - padL - padR, innerH = H - padT - padB;
    const xMap = x => padL + (x / Math.max(1, spec.Q - 1)) * innerW;
    const yMap = y => padT + innerH * (1 - y / maxY);

    let svg = `<svg class="shorSvg" viewBox="0 0 ${W} ${H}">
      <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="#ccd6e4"/>
      <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="#ccd6e4"/>
      <text x="${padL - 5}" y="${padT + 8}" text-anchor="end" font-size="10" fill="#5a6c83">${(100 * maxY).toFixed(1)}%</text>
      <text x="${padL - 5}" y="${H - padB}" text-anchor="end" font-size="10" fill="#5a6c83">0%</text>
      <text x="${padL}" y="${H - 7}" font-size="10" fill="#5a6c83">y = 0</text>
      <text x="${W - padR}" y="${H - 7}" text-anchor="end" font-size="10" fill="#5a6c83">y = ${numFmt(spec.Q - 1)}</text>`;
    if (ideal) {
      const pts = ideal.map(([x, y]) => `${xMap(x).toFixed(1)},${yMap(y).toFixed(1)}`).join(' ');
      svg += `<polyline points="${pts}" fill="none" stroke="#245bcc" stroke-width="1.4" opacity="0.85"/>`;
    }
    if (obs) {
      const barW = Math.max(1.2, innerW / Math.max(obs.length, 32));
      for (const [x, y] of obs) {
        if (y <= 0) continue;
        const px = xMap(x), py = yMap(y), bh = H - padB - py;
        svg += `<rect x="${(px - barW / 2).toFixed(1)}" y="${py.toFixed(1)}" width="${barW.toFixed(1)}" height="${bh.toFixed(1)}" fill="#d97724" opacity="0.72"/>`;
      }
    }
    svg += '</svg>';
    const legend = `<div class="shorLegendRow">` +
      (ideal ? `<span><i style="background:#245bcc"></i>理想理论 QPE 概率</span>` : '') +
      (obs ? `<span><i style="background:#d97724"></i>本次实测可读频率（${numFmt(spec.readable_shots)} 次可读）</span>` : '') +
      `</div>`;
    return legend + svg;
  }

  function renderTab0() {
    const el = byId('shorTab0');
    if (!currentShor) {
      el.innerHTML = '<p class="muted">请从左侧选择预设或自定义奇合数 N，点击顶部「运行 Shor 仿真」查看测量概率谱、10 桶守恒终态与因子恢复统计。</p>';
      return;
    }
    const s = currentShor.shor;
    const ra = s.resource_accounting || {};
    const tc = s.terminal_counts || {};
    const buckets = [
      ['factor_recovered', '因子恢复成功', '#2d7d6f'],
      ['continued_fraction_failed', '连分数/gcd 失败', '#6c8ebf'],
      ['gate_error', '门错误致未分解', '#457b9d'],
      ['readout_error', '读数错误致未分解', '#c97a2b'],
      ['readout_loss', '读出丢失', '#e09f3e'],
      ['gate_leakage', '门泄漏', '#b63a4c'],
      ['transport_loss', '运输损失', '#8e6c88'],
      ['transport_initially_unbound', '初态未束缚', '#5c677d'],
      ['rearrangement_failed', '重排失败', '#7f5539'],
      ['loading_insufficient', '装载不足', '#3d405b'],
    ];
    const barHtml = buckets.filter(([k]) => tc[k] > 0).map(([k, lbl, col]) =>
      `<div title="${lbl}: ${tc[k]}" style="background:${col};width:${(100 * tc[k] / s.attempts).toFixed(3)}%"></div>`
    ).join('');
    const legHtml = buckets.map(([k, lbl, col]) =>
      `<div><i style="background:${col}"></i>${lbl}<span>${numFmt(tc[k] || 0)}</span></div>`
    ).join('');

    const peaks = (currentShor.spectrum?.top_peaks?.length ? currentShor.spectrum.top_peaks : (s.top_observed_peaks || s.exact_theory?.top_peaks || [])).slice(0, 8);
    const peaksHtml = peaks.length
      ? '<table><thead><tr><th>测量值 y</th><th>概率 / 频率</th><th>渐近分母 r₀</th><th>直接因子</th><th>扩展因子</th></tr></thead><tbody>' +
        peaks.map(pk => `<tr><td>${numFmt(pk.y)}</td><td>${pct(pk.observed_probability ?? pk.probability)}</td><td>${pk.convergent_r ?? '—'}</td><td>${pk.direct_factors ? pk.direct_factors.join(' × ') : '—'}</td><td>${pk.extended_factors ? pk.extended_factors.join(' × ') : '—'}</td></tr>`).join('') +
        '</tbody></table>'
      : '<p class="muted">无可读峰值样本。</p>';

    const sampleRows = (currentShor.sample_attempts || []).slice(0, 12);
    const sampleHtml = sampleRows.length
      ? '<details class="hint"><summary>查看前 12 次逐次尝试抽样记录</summary><table><thead><tr><th>#</th><th>测量比特串</th><th>y</th><th>r₀</th><th>扩展因子</th><th>终态</th></tr></thead><tbody>' +
        sampleRows.map(r => `<tr><td>${r.attempt}</td><td>${esc(r.measured_bits || '—')}</td><td>${esc(r.measured_y || '—')}</td><td>${esc(r.convergent_r || '—')}</td><td>${esc(r.extended_factors || '—')}</td><td>${esc(r.terminal_status)}</td></tr>`).join('') +
        '</tbody></table></details>'
      : '';

    el.innerHTML = `
      <div class="row">
        <div>
          <h2>N = ${s.modulus}，底数 a = ${s.base} · ${esc(s.scope)}</h2>
          <small class="muted">算法 ${ra.algorithm_circuit_qubits ?? s.total_qubits}q (${s.work_qubits}+${s.counting_qubits}) · Beauregard 编译器 ${ra.compiler_resource_qubits ?? '—'}q · 实际模拟 ${ra.actually_simulated_statevector_qubits ?? '—'}q · seed=${s.seed} · 非纠错执行</small>
        </div>
        <div class="flex">
          <a href="/shor/report/${esc(currentShorKey)}" download="shor-report-${esc(currentShorKey)}.json">下载 JSON ↓</a>
          ${currentShor.has_csv ? `<a href="/shor/csv/${esc(currentShorKey)}" download="shor-attempts-${esc(currentShorKey)}.csv">下载 CSV ↓</a>` : ''}
        </div>
      </div>
      <div class="shorKpis">
        <div class="stat"><small>条件扩展分解率（÷ 可读样本）</small>${fmtRateBox(s.conditional_factor_success_extended, '无可读样本')}</div>
        <div class="stat"><small>给定布局直接分解率（÷ 布局就绪）</small>${fmtRateBox(s.given_layout_factor_success_direct, '无布局就绪样本')}</div>
        <div class="stat"><small>全流程扩展分解率（含 L2+L3）</small>${fmtRateBox(s.full_process_factor_success_extended, 'null（上游 L2/L3 未全接入）')}</div>
        <div class="stat"><small>均匀随机猜测直接基线</small><b>${pct(s.random_baseline?.direct_factor_probability)}</b><small>量子寻阶需显著超越此基线</small></div>
      </div>
      ${s.full_process_not_available_reason ? `<p class="muted">全流程分解率说明：${esc(s.full_process_not_available_reason)}</p>` : ''}
      <hr>
      <h3>测量概率谱</h3>
      ${renderSpectrumSvg(currentShor.spectrum)}
      <div class="statsGrid">
        <div>
          <div class="row"><b>10 桶互斥终态守恒</b><small>总尝试 ${numFmt(s.attempts)} 次（可读 ${numFmt(s.readable_shots)}）</small></div>
          <div class="loss">${barHtml}</div>
          <div class="legend">${legHtml}</div>
        </div>
        <div>
          <div class="row"><b>主要测量峰与连分数结果</b><small>最多展示前 8 峰</small></div>
          ${peaksHtml}
        </div>
      </div>
      ${sampleHtml}
    `;
  }

  function renderTab1() {
    const el = byId('shorTab1');
    if (!currentShor) { el.innerHTML = '<p class="muted">运行 Shor 后展示数学与资源口径审计。</p>'; return; }
    const s = currentShor.shor;
    const ra = s.resource_accounting || {};
    const oa = s.order_and_bit_order_audit || {};
    const ba = oa.bit_order_audit || {};
    const multRows = (oa.stage_multipliers || []).map((st, idx) =>
      `<tr><td>${st.control_qubit ?? idx}</td><td>2^${st.bit_weight ?? (s.counting_qubits - 1 - idx)}</td><td>${numFmt(st.exponent)}</td><td>${st.multiplier_mod_N}</td></tr>`
    ).join('');
    const dec = currentShor.resource_estimate?.decimal_5digit_estimate;
    const gbg = s.gate_by_gate_verification;
    const gbgHtml = gbg ? `
      <h3>Beauregard 原生 1Q+CZ 逐门执行核验（非代理）</h3>
      <table>
        <thead><tr><th>核验项</th><th>实测值</th></tr></thead>
        <tbody>
          <tr><td>实际逐门执行物理门总数</td><td><b>${numFmt(gbg.total_cz_executed)} CZ + ${numFmt(gbg.total_1q_executed)} 1Q</b></td></tr>
          <tr><td>单阶段受控模乘酉验证（×${gbg.stage_unitary_check?.multiplier} mod ${s.modulus}）</td><td>${gbg.stage_unitary_check?.passed ? '<span class="badge-ok">通过</span>' : '<span class="badge-off">失败</span>'} 最大振幅误差 <code>${gbg.stage_unitary_check?.max_amplitude_error?.toExponential(3)}</code></td></tr>
          <tr><td>辅助/累加寄存器解计算残留概率</td><td><code>${gbg.max_ancilla_residual_probability_ideal != null ? gbg.max_ancilla_residual_probability_ideal.toExponential(3) : '含噪运行（允许非零）'}</code></td></tr>
        </tbody>
      </table>` : '';
    el.innerHTML = `
      <h3>资源口径严格区分（杜绝 13 位与 16 位混标）</h3>
      <table>
        <thead><tr><th>口径项</th><th>数值 / 说明</th></tr></thead>
        <tbody>
          <tr><td>算法线路总位数 (work + control)</td><td><b>${ra.algorithm_circuit_qubits ?? s.total_qubits}</b> (${ra.algorithm_work_qubits ?? s.work_qubits} + ${ra.algorithm_control_qubits ?? s.counting_qubits})</td></tr>
          <tr><td>Beauregard (2003) 编译器资源位数 (2n+3)</td><td><b>${ra.compiler_resource_qubits ?? '—'}</b>（${esc(ra.compiler_architecture || '—')}）</td></tr>
          <tr><td>实际态矢量模拟位数</td><td><b>${ra.actually_simulated_statevector_qubits ?? '—'}</b></td></tr>
          <tr><td>实际执行方式</td><td><code>${esc(ra.simulation_execution_kind || s.scope)}</code>（逐门执行整条算法线路=${String(ra.is_gate_by_gate_algorithm_execution)}）</td></tr>
          <tr><td>纠错执行状态</td><td><b>shor_is_error_corrected = ${String(s.qec_execution_status?.shor_is_error_corrected ?? false)}</b>（${esc(s.qec_execution_status?.status || '—')}）</td></tr>
          <tr><td>不可直接等同声明</td><td>${esc(ra.non_equivalence_note || '—')}</td></tr>
        </tbody>
      </table>
      ${gbgHtml}
      <h3>数学核对（阶 r、逆 QFT 位序与受控模乘因子）</h3>
      <p>诊断乘法阶 <b>r = ${oa.base_order_r ?? '—'}</b> · 逆 QFT 校验：<code>${esc(ba.iqft_bit_order || '—')}</code>` +
      (ba.fft_cross_check_max_abs_error != null ? ` · FFT 交叉误差 <code>${ba.fft_cross_check_max_abs_error.toExponential(3)}</code>` : '') + `</p>
      <p class="muted">寄存器与测量位序：${esc(ba.register_order || '—')}；${esc(ba.measurement_bit_order || '—')}</p>
      <table><thead><tr><th>控制比特</th><th>位权</th><th>指数</th><th>模乘因子 a^exp mod N</th></tr></thead><tbody>${multRows}</tbody></table>
      ${dec ? `<p class="muted">5 位十进制附录（N=${dec.modulus}）：Beauregard 需 <b>${dec.beauregard_qubits} 比特</b>（${dec.beauregard_statevector_ram_gib.toFixed(1)} GiB，超出 20 比特全态矢量上限，仅做解析估算），原生 CZ 上界 <b>${numFmt(dec.estimated_native_cz_upper_bound)}</b>。</p>` : ''}
    `;
  }

  function renderTab2() {
    const el = byId('shorTab2');
    if (!currentShor) { el.innerHTML = '<p class="muted">运行 Shor 后展示 L1–L5 逐层输入溯源表。</p>'; return; }
    const prov = currentShor.noise_profile?.l1_l5_provenance;
    if (!prov) {
      el.innerHTML = `
        <p><span class="badge-warn">理想基准模式</span> 本次运行未连接 L1–L5 物理噪声与损耗（全流程分解率为 null）。</p>
        <p class="muted">如需查看完整 L1–L5 逐层溯源表，请在左侧将噪声路径切换为「物理噪声 · 逐门逆 QFT」或「Beauregard 门预算聚合代理」后重新运行。</p>`;
      return;
    }
    const keys = [
      'L1_optics_and_control', 'L2_preparation_and_loading', 'L3_rearrangement', 'L3_transport',
      'L4_single_qubit_gate', 'L4_two_qubit_gate', 'L5_readout', 'L5_qec_memory',
    ];
    const rows = keys.filter(k => prov[k]).map(k => {
      const p = prov[k];
      const badge = p.enters_shor_shot_decision
        ? '<span class="badge-ok">已接入</span>'
        : (p.connection_status === 'indirect_upstream_only'
          ? '<span class="badge-warn">仅上游间接</span>'
          : '<span class="badge-off">未接入</span>');
      return `<tr>
        <td><code>${esc(k)}</code></td>
        <td>${badge}<br><small>${esc(p.connection_status)}</small></td>
        <td>${(p.source_files || []).map(f => `<code>${esc(f)}</code>`).join(', ') || '无'}</td>
        <td>${esc((p.fields_consumed || []).join('; ') || '未消费')}</td>
        <td>${esc(p.default_assumptions || '')}</td>
      </tr>`;
    }).join('');
    const l1f = currentShor.noise_profile.l1_feasibility;
    const bhb = l1f?.bench_hard_bounds;
    const l1fHtml = l1f ? `
      <h3>L1 光学功率、视场与器件硬约束审计（${l1f.evaluated_reservoir_sites} 储备阱 → ${l1f.required_atoms} 目标原子）</h3>
      <table>
        <thead><tr><th>硬件包络项</th><th>当前光学台</th><th>评估需求 / 尺度</th><th>判定</th></tr></thead>
        <tbody>
          <tr><td>静态 SLM 850 nm 总功率</td><td>${l1f.delivered_slm_power_mw != null ? l1f.delivered_slm_power_mw.toFixed(2) + ' mW' : '缺失'}（源端上限 ${bhb?.source_850nm_ceiling_mw ?? 400} mW）</td><td>${l1f.required_slm_power_mw.toFixed(2)} mW (${l1f.trap_power_per_site_mw} mW/阱)</td><td>${l1f.slm_power_sufficient === true ? '<span class="badge-ok">满足线性包络</span>' : (l1f.slm_power_sufficient === false ? '<span class="badge-off">功率不足需升级</span>' : '<span class="badge-warn">待提供 L1</span>')}</td></tr>
          ${bhb ? `<tr><td>相机 ROI 与物镜 NA</td><td>${bhb.camera_roi_um.join('×')} μm (NA≈${bhb.objective_na})</td><td>储备阵 ${l1f.reservoir_extent_um.join('×')} μm (${l1f.reservoir_grid.join('×')})</td><td>${bhb.roi_covers_reservoir ? '<span class="badge-ok">ROI 覆盖</span>' : '<span class="badge-off">超出 ROI 需改造</span>'}</td></tr>
          <tr><td>850 nm 搬运 AOD 扫描范围</td><td>${bhb.moving_aod_scan_um} μm</td><td>储备阵跨度 ${Math.max(...l1f.reservoir_extent_um).toFixed(1)} μm</td><td>${bhb.aod_covers_reservoir ? '<span class="badge-ok">AOD 覆盖</span>' : '<span class="badge-off">超出 AOD 需更换</span>'}</td></tr>` : ''}
          <tr><td>Rydberg 束腰直径 (2w) vs 门区跨度</td><td>${l1f.rydberg_min_waist_um != null ? (2 * l1f.rydberg_min_waist_um).toFixed(1) + ' μm' : '缺失'}</td><td>${l1f.gate_zone_span_um.toFixed(1)} μm</td><td>${l1f.rydberg_waist_covers_gate_zone === true ? '<span class="badge-ok">覆盖门区</span>' : (l1f.rydberg_waist_covers_gate_zone === false ? '<span class="badge-off">需扩束或分区</span>' : '<span class="badge-warn">待提供 L1</span>')}</td></tr>
          <tr><td>成像束腰直径 (2w) vs 储备阵对角线</td><td>${l1f.imaging_waist_um != null ? (2 * l1f.imaging_waist_um).toFixed(1) + ' μm' : '缺失'}</td><td>${l1f.reservoir_diagonal_um.toFixed(1)} μm</td><td>${l1f.imaging_covers_reservoir === true ? '<span class="badge-ok">覆盖储备阵</span>' : (l1f.imaging_covers_reservoir === false ? '<span class="badge-off">需扩大视场</span>' : '<span class="badge-warn">待提供 L1</span>')}</td></tr>
        </tbody>
      </table>
      <p class="muted">${(l1f.hardware_upgrade_notes || []).map(esc).join(' ')}</p>` : '';
    const upBanner = currentShor.noise_profile.model_conditional_upgraded_target
      ? `<p><span class="badge-warn">升级硬件目标假设（非现行 70S-CE 台面实测）</span> ${esc(currentShor.noise_profile.upgraded_profile_label || '')}</p>`
      : '';
    el.innerHTML = `
      <h3>L1–L5 逐层输入溯源（未接入层绝不以 1.0 默认值掩盖）</h3>
      ${upBanner}
      <p class="muted">上游物理运行路径：<code>${esc(currentShor.noise_profile.source_run)}</code></p>
      <table>
        <thead><tr><th>层级</th><th>Shot 判定状态</th><th>实际消费文件</th><th>消费字段与单位</th><th>默认假设与边界</th></tr></thead>
        <tbody>${rows}</tbody>
      </table>
      ${l1fHtml}
    `;
  }

  function renderTab3() {
    const el = byId('shorTab3');
    const scanPresets = {
      cz_total_error: '0, 0.00001, 0.0001, 0.001, 0.01',
      readout_bright_retention: '0.5, 0.7, 0.85, 0.95, 1.0',
      readout_flip: '0, 0.01, 0.02, 0.06, 0.1',
    };
    let html = `
      <h3>单变量物理噪声阈值扫描</h3>
      <div class="flex scanrow">
        <select id="shorScanAxis">
          <option value="cz_total_error">每 CZ 门总误差 + 泄漏（其余理想）</option>
          <option value="readout_bright_retention">单原子亮态读出留存（其余理想）</option>
          <option value="readout_flip">单原子读出翻转率（其余理想）</option>
        </select>
        <label>扫描点（逗号分隔，2–12 点）<input id="shorScanPts" type="text" value="${scanPresets.cz_total_error}" style="width:240px"></label>
        <button id="shorScanBtn" class="primaryBtn">运行阈值扫描</button>
      </div>
      <small class="muted">扫描沿用左侧模数 N、底数 a、架构、shots 与上游物理源（若当前为理想模式，扫描自动采用 qft_only 路径）。</small>
    `;
    const scan = currentShor?.scan;
    if (scan?.rows?.length) {
      const rows = scan.rows;
      const W = 680, H = 180, padL = 44, padR = 16, padT = 16, padB = 28;
      const innerW = W - padL - padR, innerH = H - padT - padB;
      const ptsD = rows.map((r, i) => `${(padL + innerW * i / Math.max(1, rows.length - 1)).toFixed(1)},${(padT + innerH * (1 - r.direct_rate)).toFixed(1)}`).join(' ');
      const ptsE = rows.map((r, i) => `${(padL + innerW * i / Math.max(1, rows.length - 1)).toFixed(1)},${(padT + innerH * (1 - r.extended_rate)).toFixed(1)}`).join(' ');
      html += `<hr><b>扫描结果 · ${esc(scan.axis)}（${esc(scan.noise_scope)} · ${numFmt(scan.shots_per_point)} shots/点）</b>
        <div class="shorLegendRow"><span><i style="background:#245bcc"></i>直接分解率</span><span><i style="background:#2d7d6f"></i>扩展分解率</span></div>
        <svg class="shorSvg" viewBox="0 0 ${W} ${H}">
          <line x1="${padL}" y1="${padT}" x2="${padL}" y2="${H - padB}" stroke="#ccd6e4"/>
          <line x1="${padL}" y1="${H - padB}" x2="${W - padR}" y2="${H - padB}" stroke="#ccd6e4"/>
          <text x="${padL - 5}" y="${padT + 8}" text-anchor="end" font-size="10" fill="#5a6c83">100%</text>
          <text x="${padL - 5}" y="${H - padB}" text-anchor="end" font-size="10" fill="#5a6c83">0%</text>
          <polyline points="${ptsE}" fill="none" stroke="#2d7d6f" stroke-width="2" stroke-dasharray="4 3"/>
          <polyline points="${ptsD}" fill="none" stroke="#245bcc" stroke-width="2"/>
        </svg>
        <table><thead><tr><th>参数值</th><th>可读样本</th><th>直接分解率 (Wilson 95%)</th><th>扩展分解率 (Wilson 95%)</th></tr></thead><tbody>` +
        rows.map(r => `<tr><td>${r.param_value}</td><td>${numFmt(r.readable_shots)} / ${numFmt(r.attempts)}</td><td>${pct(r.direct_rate)} (${pct(r.direct_wilson95[0])}–${pct(r.direct_wilson95[1])})</td><td>${pct(r.extended_rate)} (${pct(r.extended_wilson95[0])}–${pct(r.extended_wilson95[1])})</td></tr>`).join('') +
        '</tbody></table><button id="shorScanCsv" type="button">导出扫描 CSV</button>';
    }
    el.innerHTML = html;
    const axisSel = byId('shorScanAxis');
    axisSel.onchange = () => { byId('shorScanPts').value = scanPresets[axisSel.value]; };
    byId('shorScanBtn').onclick = () => {
      const pts = byId('shorScanPts').value.split(',').map(x => Number(x.trim())).filter(x => !Number.isNaN(x));
      if (pts.length < 2 || pts.length > 12) { shorNote('请提供 2 至 12 个有效数值扫描点。', true); return; }
      launchShor({axis: axisSel.value, points: pts});
    };
    const csvBtn = byId('shorScanCsv');
    if (csvBtn && scan) {
      csvBtn.onclick = () => {
        const hdr = ['param_value', 'readable_shots', 'attempts', 'direct_rate', 'extended_rate'];
        const csv = '\ufeff' + [hdr, ...scan.rows.map(r => [r.param_value, r.readable_shots, r.attempts, r.direct_rate, r.extended_rate])].map(r => r.join(',')).join('\n');
        const a = document.createElement('a');
        a.href = URL.createObjectURL(new Blob([csv], {type: 'text/csv'}));
        a.download = `shor-scan-${currentShorKey}.csv`;
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 1000);
      };
    }
  }

  function renderTab4() {
    const el = byId('shorTab4');
    const enc6 = currentShor?.encoded_6logical;
    const mem = currentShor?.five_logical_memory;
    let enc6Html = '';
    if (enc6) {
      const eD = enc6.encoded_102q?.direct_factor_success_full_process || enc6.encoded_102q?.direct_factor_success_given_placement;
      const bD = enc6.bare_6q?.direct_factor_success_full_process || enc6.bare_6q?.direct_factor_success_given_placement;
      const rD = enc6.raw_102q_no_decoder?.direct_factor_success_full_process || enc6.raw_102q_no_decoder?.direct_factor_success_given_placement;
      const eE = enc6.encoded_102q?.extended_factor_success_full_process || enc6.encoded_102q?.extended_factor_success_given_placement;
      const bE = enc6.bare_6q?.extended_factor_success_full_process || enc6.bare_6q?.extended_factor_success_given_placement;
      const sd = enc6.syndrome_decoding_stats || {};
      const hostTxt = enc6.apparatus_can_physically_host_102_atoms
        ? `<span class="badge-ok">装置可实装 6×17=102 原子（可用主位点 ${numFmt(enc6.resource_accounting?.apparatus_available_main_sites)}）</span>`
        : `<span class="badge-off">装置仅 ${numFmt(enc6.resource_accounting?.apparatus_available_main_sites)} 位点 &lt; 102 原子裸下限（仅噪声通道耦合）</span>`;
      const verdictCls = enc6.verdict === 'MODEL_CONDITIONAL_ENCODED_SHOR_GAIN_PASS' ? 'badge-ok' : 'badge-off';
      enc6Html = `
        <div class="shorBanner" style="margin-bottom:10px">
          <strong>6 逻辑位 (102 物理原子) 装置耦合逐轮纠错 Shor-21（${esc(enc6.label)}）</strong>
          <span>物理裸下限 6×17 = 102 原子（已超 100 原子，不含路由与魔态）· 核验码距 d_eff = ${enc6.resource_accounting?.verified_graphlike_distance_d_eff ?? 3} · 每轮 Stim + PyMatching 解码直接作用于 6 逻辑位态矢量</span>
        </div>
        <p><span class="${verdictCls}">${esc(enc6.verdict)}</span> ${hostTxt}</p>
        <table>
          <thead><tr><th>分支（同随机种子）</th><th>直接分解 21=3×7 (Wilson 95%)</th><th>扩展分解 21=3×7</th><th>每轮错误率</th></tr></thead>
          <tbody>
            <tr><td><b>编码 102 原子（Stim + PyMatching）</b></td><td><b>${eD ? `${pct(eD.rate)} (${numFmt(eD.successes)}/${numFmt(eD.total)} · ${pct(eD.wilson95[0])}–${pct(eD.wilson95[1])})` : '—'}</b></td><td>${eE ? pct(eE.rate) : '—'}</td><td>${pct(sd.encoded_round_any_logical_error_rate?.rate)}</td></tr>
            <tr><td>裸 6 物理原子（等时长同门足迹）</td><td>${bD ? `${pct(bD.rate)} (${numFmt(bD.successes)}/${numFmt(bD.total)} · ${pct(bD.wilson95[0])}–${pct(bD.wilson95[1])})` : '—'}</td><td>${bE ? pct(bE.rate) : '—'}</td><td>${pct(sd.bare_round_any_error_rate?.rate)}</td></tr>
            <tr><td>未解码 102 原子（关闭 PyMatching 消融）</td><td>${rD ? `${pct(rD.rate)} (${numFmt(rD.successes)}/${numFmt(rD.total)})` : '—'}</td><td>—</td><td>X:${pct(sd.raw_undecoded_round_x_error_rate?.rate)} / Z:${pct(sd.raw_undecoded_round_z_error_rate?.rate)}</td></tr>
          </tbody>
        </table>
        <p class="muted">总探测子触发事件：${numFmt(sd.total_detector_events)} · 光子判读翻转事件：${numFmt(sd.total_photon_disagreements)} · 混合边界：${esc(enc6.hybrid_simulation_boundary)}</p>
        <hr>
      `;
    }
    if (!mem && !enc6) {
      el.innerHTML = `
        <p><span class="badge-warn">未在本次运行中启用纠错或编码 Shor-21 对照</span></p>
        <p class="muted">请在左侧勾选「同步运行 6 逻辑位 (102 物理原子) 装置耦合逐轮纠错 Shor-21」或「同步运行独立 5-patch d=3 存储对照」，选择装置/上游运行源（如 RB5000 或 70S-CE）后运行。</p>`;
      return;
    }
    if (!mem) {
      el.innerHTML = enc6Html;
      return;
    }
    const rows = [];
    for (const [ck, lbl] of [['conditional_pauli', '条件 CZ Pauli-twirl（无泄漏）'], ['extended_leakage_bound', '扩展（CZ + Raman 1Q + 相机翻转 + 泄漏上界）']]) {
      const ch = mem[ck];
      for (const b of ['x', 'z']) {
        const bd = ch.bases[b];
        const enc = bd.joint_all_patches_error_encoded;
        const bare = bd.joint_all_patches_error_bare;
        rows.push(`<tr>
          <td>${lbl}</td><td>${b.toUpperCase()}</td>
          <td>${pct(bd.mean_single_patch_encoded_rate)}</td>
          <td>${pct(enc.rate)} (${numFmt(enc.errors)}/${numFmt(enc.shots)} · ${pct(enc.wilson95[0])}–${pct(enc.wilson95[1])})</td>
          <td>${pct(bare.rate)} (${numFmt(bare.errors)}/${numFmt(bare.shots)})</td>
        </tr>`);
      }
    }
    const ft = mem.ft_bridge;
    let ftHtml = '';
    if (ft) {
      const cur = ft.current_hardware_assessment;
      const msRows = (ft.subthreshold_milestones || []).map(m => `<tr>
        <td>${(100 * m.physical_2q_error).toFixed(2)}%</td>
        <td>Λ = ${m.suppression_factor_lambda ?? '—'}</td>
        <td><b>d = ${m.required_odd_distance ?? '不可行'}</b></td>
        <td>${m.physical_qubits_per_patch ?? '—'}</td>
        <td>${numFmt(m.data_patch_physical_qubits_beauregard)}（13 逻辑位） / ${numFmt(m.data_patch_physical_qubits_standard_qpe)}（16 逻辑位）</td>
      </tr>`).join('');
      ftHtml = `
        <h3>容错 Shor-${ft.modulus} 门槛反推（${numFmt(ft.compiled_cz_count)} CZ · 解析资源外推，非逻辑 Shor 仿真）</h3>
        <p class="muted">目标每逻辑 CZ 错误上限 <b>${ft.required_logical_error_per_cz.toExponential(2)}</b>（按目标成功率 ${(100 * ft.target_algorithm_success).toFixed(0)}%）；当前 d=3 单 patch 均值 <b>${pct(ft.observed_d3_logical_error_per_cycle)}</b>（距目标差 <b>${ft.d3_to_target_gap_ratio ? ft.d3_to_target_gap_ratio.toFixed(0) + '×' : '—'}</b>）；当前物理 2Q 总误差+泄漏 <b>${cur ? pct(cur.physical_2q_error) : '—'}</b>（${cur?.below_threshold ? '<span class="badge-ok">低于 1% 阈值</span>' : '<span class="badge-off">高于 1% 阈值 · 增大 d 无法压低错误</span>'}）。</p>
        <table>
          <thead><tr><th>目标物理 2Q 误差</th><th>亚阈值压制比</th><th>所需奇数码距 d*</th><th>单逻辑位物理数</th><th>数据 patch 总物理原子数（不含魔态工厂）</th></tr></thead>
          <tbody>${msRows}</tbody>
        </table>
        <small class="muted">${esc(ft.scientific_boundary_note)}</small>`;
    }
    const cmp = mem.candidate_comparison;
    let cmpHtml = '';
    if (cmp?.candidates?.length) {
      cmpHtml = `<h3>多物理源五逻辑存储横向对比（${cmp.shots} shots/源）</h3>
        <table><thead><tr><th>物理运行源</th><th>2Q 误差+泄漏</th><th>X 单 patch</th><th>Z 单 patch</th><th>5-patch 联合 X</th><th>是否低于 1% 阈值</th></tr></thead><tbody>` +
        cmp.candidates.map(c => `<tr><td>${esc(c.candidate)}</td><td>${pct(c.physical_2q_error_plus_leakage)}</td><td>${pct(c.x_single_patch_rate)}</td><td>${pct(c.z_single_patch_rate)}</td><td>${pct(c.x_joint_5patch_rate)}</td><td>${c.below_threshold ? '<span class="badge-ok">低于阈值</span>' : '<span class="badge-off">高于阈值</span>'}</td></tr>`).join('') +
        '</tbody></table>';
    }
    const qa = mem.qec_acceptance;
    let qaHtml = '';
    if (qa) {
      const bx = qa.bases.x, bz = qa.bases.z;
      qaHtml = `<h3>纠错收益 5 条验收核查（当前运行源：d=3 vs d=5 vs 等时长裸原子）</h3>
        <p><span class="${qa.verdict === 'MODEL_CONDITIONAL_QEC_GAIN_PASS' ? 'badge-ok' : 'badge-off'}">${esc(qa.verdict)}</span>
        <small class="muted"> · 更高码距压制(d=5&lt;d=3): ${String(qa.criteria.c3_higher_distance_suppresses_error)} · 优于裸原子: ${String(qa.criteria.c5_beats_equal_duration_bare_idle)}</small></p>
        <table><thead><tr><th>基底</th><th>d=3 编码错误率</th><th>d=5 编码错误率</th><th>等时长裸原子</th></tr></thead><tbody>
          <tr><td>X</td><td>${pct(bx.by_distance.d3.logical_error?.rate)}</td><td>${pct(bx.by_distance.d5.logical_error?.rate)}</td><td>${pct(bx.bare_idle_only.rate)}</td></tr>
          <tr><td>Z</td><td>${pct(bz.by_distance.d3.logical_error?.rate)}</td><td>${pct(bz.by_distance.d5.logical_error?.rate)}</td><td>${pct(bz.bare_idle_only.rate)}</td></tr>
        </tbody></table>`;
    }
    const tx = mem.transversal_clifford;
    let txHtml = '';
    if (tx?.current && tx?.model_conditional_target) {
      const txRows = [tx.current, tx.model_conditional_target].map(item => `<tr>
        <td>${esc(item.label)}</td>
        <td><span class="${item.verdict === 'MODEL_CONDITIONAL_TRANSVERSAL_GAIN_PASS' ? 'badge-ok' : 'badge-off'}">${esc(item.verdict)}</span></td>
        <td>X:${item.bases.x.effective_distance_verified} / Z:${item.bases.z.effective_distance_verified}</td>
        <td>${pct(item.bases.x.joint_encoded.rate)} vs ${pct(item.bases.x.joint_bare.rate)}</td>
        <td>${pct(item.bases.z.joint_encoded.rate)} vs ${pct(item.bases.z.joint_bare.rate)}</td>
      </tr>`).join('');
      txHtml = `<h3>五逻辑位跨 Patch 横向逻辑门（85 物理原子：2 对逻辑 Bell + 1 逻辑存储，非 Shor 线路）</h3>
        <table><thead><tr><th>场景</th><th>判定</th><th>核验码距 d_eff</th><th>X 联合编码 vs 5 裸原子</th><th>Z 联合编码 vs 5 裸原子</th></tr></thead><tbody>${txRows}</tbody></table>`;
    }
    const lex = mem.logical_shor_extrapolation;
    let lexHtml = '';
    if (lex?.rows?.length) {
      lexHtml = `<h3>逻辑级 Shor-${lex.modulus} 纠错收益外推（p_2Q=${(100 * lex.physical_2q_error).toFixed(2)}% · ${lex.shots_per_distance} shots/点 · 非物理级 Stim Shor）</h3>
        <table><thead><tr><th>码距 d</th><th>数据 patch 物理数 (13 逻辑位)</th><th>等效每逻辑 CZ 误差 p_L(d)</th><th>直接分解率（无倍增）</th><th>扩展分解率</th></tr></thead><tbody>` +
        lex.rows.map(r => `<tr><td>${r.is_bare ? 'd=1（裸物理）' : 'd=' + r.distance}</td><td>${numFmt(r.data_patch_physical_qubits_beauregard)}</td><td>${r.effective_logical_2q_error.toExponential(2)}</td><td><b>${r.direct_factor_success ? pct(r.direct_factor_success.rate) : '—'}</b></td><td>${r.extended_factor_success ? pct(r.extended_factor_success.rate) : '—'}</td></tr>`).join('') +
        `</tbody></table><small class="muted">${esc(lex.disclaimer)}</small>`;
    }
    const ffa = mem.ft_full_architecture;
    let ffaHtml = '';
    if (ffa?.architecture_totals) {
      const at = ffa.architecture_totals;
      const nc = ffa.nonclifford_audit;
      const sc = ffa.stim_surface_code_scaling;
      ffaHtml = `<h3>完整容错 Shor-${ffa.modulus} 架构总账（真实 Stim d=3..7 拟合 + 路由 + 15-to-1 魔态工厂 + 1055 nm 功率）</h3>
        <table><thead><tr><th>架构项</th><th>数值 / 估算</th></tr></thead><tbody>
          <tr><td>实测 Stim 压制比 Λ_Stim（p_2Q=${(100 * sc.noise_inputs.p_2q).toFixed(2)}%）</td><td><b>${sc.lambda_stim ?? '—'}</b> → 所需数据码距 <b>d* = ${at.required_data_distance ?? '不可行'}</b></td></tr>
          <tr><td>非 Clifford 门与 Ross–Selinger 总 T 门数</td><td>精确 T: ${numFmt(nc.exact_t_rotations)} · 任意角: ${numFmt(nc.arbitrary_angle_rotations)} → 总 <b>${numFmt(nc.estimated_total_t_gates)} T</b></td></tr>
          <tr><td>总物理原子数（数据 + 路由 + 魔态工厂）</td><td><b>${numFmt(at.total_physical_qubits)}</b>（数据 ${numFmt(at.data_physical_qubits)} + 路由 ${numFmt(at.routing_physical_qubits)} + ${esc(at.magic_state_factory_description)}）</td></tr>
          <tr><td>50% 装载静态阱数 & 1055 nm 源端激光功率 (η=35%)</td><td>${numFmt(at.required_static_traps_at_p50)} 阱 · Rb87 <b>${ffa.nir_1055nm_rb87_budget?.required_source_power_W ?? '—'} W</b> / Cs133 <b>${ffa.nir_1055nm_cs133_budget?.required_source_power_W ?? '—'} W</b></td></tr>
          <tr><td>估算容错运行总时长（200 μs/轮，单工厂流）</td><td><b>${at.estimated_ft_runtime_s != null ? numFmt(at.estimated_ft_runtime_s) + ' s' : '—'}</b></td></tr>
        </tbody></table>
        <small class="muted">${esc(ffa.scientific_boundary_note)}</small>`;
    }
    el.innerHTML = `
      ${enc6Html}
      <div class="shorBanner" style="margin-bottom:10px">
        <strong>独立五逻辑存储 Patch 验证（5 × d=3 = 85 物理比特 ≤ 100 原子）</strong>
        <span>coupled_to_shor_circuit = False · shor_is_error_corrected = False（未接入逻辑 Shor 门与跨 patch 译码）</span>
      </div>
      <table>
        <thead><tr><th>噪声通道</th><th>基底</th><th>单 patch 均值</th><th>5-patch 联合逻辑错误率 (Wilson 95%)</th><th>5 裸原子等时长对照</th></tr></thead>
        <tbody>${rows.join('')}</tbody>
      </table>
      ${qaHtml}
      ${txHtml}
      ${cmpHtml}
      ${ftHtml}
      ${lexHtml}
      ${ffaHtml}
    `;
  }

  function renderAllTabs() {
    renderTab0();
    renderTab1();
    renderTab2();
    renderTab3();
    renderTab4();
  }

  function syncStatus(status) {
    if (status.shorPresets && !Object.keys(shorPresets).length) {
      shorPresets = status.shorPresets;
      renderPresets();
    }
    if (status.shorPhysicsSources) {
      physicsSources = status.shorPhysicsSources;
      const sel = byId('shorPhysSrc');
      const prev = sel.value;
      sel.replaceChildren();
      for (const src of physicsSources) sel.add(new Option(src.label, src.id));
      if (prev && physicsSources.some(s => s.id === prev)) sel.value = prev;
    }
    if (status.shorRuns) {
      shorRuns = status.shorRuns;
      const sel = byId('shorHistory');
      sel.replaceChildren();
      if (!shorRuns.length) {
        sel.add(new Option('暂无 Shor 运行记录', ''));
      } else {
        for (const k of shorRuns) {
          sel.add(new Option('Shor · ' + k.slice(5, 20), k));
        }
        if (currentShorKey && shorRuns.includes(currentShorKey)) sel.value = currentShorKey;
      }
    }
  }

  // Workspace switching (Optical Bench vs Shor)
  function switchWorkspace(which) {
    const isShor = which === 'shor';
    shorWorkspaceVisible = isShor;
    if (!isShor) stopShorPlay();
    else {
      const optPlay = byId('play');
      if (optPlay && optPlay.textContent === 'Ⅱ') optPlay.click();
    }
    byId('opticalWorkspace').hidden = isShor;
    byId('shorWorkspace').hidden = !isShor;
    Array.from(byId('wsSwitch').children).forEach((b, i) => {
      const on = (i === 1) === isShor;
      b.classList.toggle('on', on);
      b.setAttribute('aria-pressed', on);
    });
    if (isShor) {
      refreshEstimate();
      renderAllTabs();
      if (!shorViewer) startShor3d();
      else shorViewer.resize();
      if (!currentShor && shorRuns.length) loadShor(shorRuns[0], true);
      else if (!shorReplay) loadShorPreview(true);
    }
  }
  const sw = byId('wsSwitch');
  if (sw) {
    sw.children[0].onclick = () => switchWorkspace('optical');
    sw.children[1].onclick = () => switchWorkspace('shor');
  }

  togglePhysInputs();
  renderAllTabs();

  window.shorUI = {
    onStatus(status) {
      syncStatus(status);
      if (status.job?.state === 'running' && status.job?.kind === 'shor' && !shorWatching) {
        setBusy(true);
        pollShor();
      }
    },
    switchWorkspace,
  };
})();
