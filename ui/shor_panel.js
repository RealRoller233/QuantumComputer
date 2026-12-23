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
          </select>
          <div class="shorGrid2">
            <label>控制位数 m<input id="shorM" type="number" min="4" max="24" step="1" value="11"></label>
            <label>抽样次数 shots<input id="shorShots" type="number" min="50" max="20000" step="50" value="2000"></label>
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
              <option value="not_connected">未接入（仓库无 16q 专用求解器）</option>
              <option value="d100_p50_extrapolation">外部百原子批次外推（d100 p50）</option>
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
          <label class="shorCheck"><input id="shorFiveQec" type="checkbox"> 同步运行独立 5-patch d=3 存储对照（85 物理比特，未耦合 Shor）</label>
          <div id="shorNotice" role="status"></div>
        </fieldset>
      </aside>
      <div class="shorMain">
        <div class="flex tabs" id="shorTabs">
          <button class="on">结果总览与测量谱</button>
          <button>数学与资源口径</button>
          <button>L1–L5 溯源表</button>
          <button>噪声阈值扫描</button>
          <button>五逻辑存储对照</button>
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
    byId(id).onchange = scheduleEstimate;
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
    togglePhysInputs();
    refreshEstimate();
  }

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
          await loadShor(s.job.key);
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

  async function loadShor(runKey) {
    if (!runKey) return;
    try {
      const data = await api('/shor/result/' + runKey);
      currentShor = data;
      currentShorKey = runKey;
      byId('shorHistory').value = runKey;
      renderAllTabs();
    } catch (e) {
      shorNote('加载 Shor 记录失败：' + e.message, true);
    }
  }
  byId('shorHistory').onchange = () => loadShor(byId('shorHistory').value);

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
    el.innerHTML = `
      <h3>L1–L5 逐层输入溯源（未接入层绝不以 1.0 默认值掩盖）</h3>
      <p class="muted">上游物理运行路径：<code>${esc(currentShor.noise_profile.source_run)}</code></p>
      <table>
        <thead><tr><th>层级</th><th>Shot 判定状态</th><th>实际消费文件</th><th>消费字段与单位</th><th>默认假设与边界</th></tr></thead>
        <tbody>${rows}</tbody>
      </table>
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
    const mem = currentShor?.five_logical_memory;
    if (!mem) {
      el.innerHTML = `
        <p><span class="badge-warn">未在本次运行中启用五逻辑存储对照</span></p>
        <p class="muted">请在左侧勾选「同步运行独立 5-patch d=3 存储对照」并选择上游物理源后运行。说明：该验证仅模拟 5 个独立 d=3 存储循环（85 物理比特 ≤ 100 原子）与 5 裸原子对照，<b>不会</b>将 Shor 线路标记为纠错执行。</p>`;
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
    el.innerHTML = `
      <div class="shorBanner" style="margin-bottom:10px">
        <strong>独立五逻辑存储 Patch 验证（5 × d=3 = 85 物理比特 ≤ 100 原子）</strong>
        <span>coupled_to_shor_circuit = False · shor_is_error_corrected = False（未接入逻辑 Shor 门与跨 patch 译码）</span>
      </div>
      <table>
        <thead><tr><th>噪声通道</th><th>基底</th><th>单 patch 均值</th><th>5-patch 联合逻辑错误率 (Wilson 95%)</th><th>5 裸原子等时长对照</th></tr></thead>
        <tbody>${rows.join('')}</tbody>
      </table>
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
      if (!currentShor && shorRuns.length) loadShor(shorRuns[0]);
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
