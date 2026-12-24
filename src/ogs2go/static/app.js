'use strict';
const $ = (s) => document.querySelector(s),
  main = $('#main'),
  dialog = $('#dialog');
const esc = (x) =>
  String(x ?? '').replace(
    /[&<>"']/g,
    (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c],
  );
const fmt = (x) => Number(x).toLocaleString('en-US'),
  pct = (x, n) => (n ? ((x / n) * 100).toFixed(1) + '%' : '—');
const prob = (x) =>
  x == null ? '—' : x === 0 ? '<1e−300' : x < 0.001 ? x.toExponential(2) : x.toPrecision(3);
const symbols = {
  grid: 'M3 3h7v7H3zM14 3h7v7h-7zM3 14h7v7H3zM14 14h7v7h-7z',
  tree: 'M4 12h4V5h8M8 12v7h8M12 5v7h4M17 3h4v4h-4zM17 10h4v4h-4zM17 17h4v4h-4z',
  group: 'M12 2 2 7l10 5 10-5ZM2 12l10 5 10-5M2 17l10 5 10-5',
  dna: 'M5 3c0 11 14 7 14 18M19 3c0 11-14 7-14 18M6 5h12M8 9h8M8 15h8M6 19h12',
  book: 'M12 6c-2-2-6-3-10-2v15q6-1 10 2 4-3 10-2V4q-6-1-10 2v15',
  go: 'M4 3v18h17M9 16v-5m5 5V5m5 11V8',
  spark: 'M10 4q1 9 8 9-7 1-8 9-1-8-8-9 7 0 8-9ZM19 2v6m-3-3h6',
  link: 'M9 14l6-6M8 9l-4 4a5 5 0 007 7l4-4M16 15l4-4a5 5 0 00-7-7L9 8',
  share: 'M9 12a5 5 0 1 1 10 0 5 5 0 0 1-10 0ZM3 12a5 5 0 1 1 10 0 5 5 0 0 1-10 0Z',
  check: 'M5 12l4 4L19 6',
  arrow: 'M4 12h16m-6-6 6 6-6 6',
  up: 'M12 20V4M5 11l7-7 7 7',
  download: 'M12 3v12m-6-6 6 6 6-6M4 16v5h16v-5',
  send: 'M4 4l17 8-17 8 2-8zm2 8h15',
  history: 'M4 9a9 9 0 1 1 1 9M4 4v6h6M12 7v6l4 2',
  folder: 'M3 6q0-2 2-2h5l2 3h8q1 0 1 2v9q0 2-2 2H5q-2 0-2-2Z',
  close: 'M6 6l12 12M6 18 18 6',
  plus: 'M4 12h16m-8-8v16',
  chart: 'M3 18l5-6 5 2 7-10m-6 0h6v6',
  info: 'M12 11v6M12 7v.5M2 12a10 10 0 1 0 20 0 10 10 0 1 0-20 0',
};
const icon = (k) => `<svg class="ic" viewBox="0 0 24 24" aria-hidden="true"><path d="${symbols[k]}"/></svg>`;
const act = (a, v = '', tip = '') =>
  `data-action="${a}" data-value="${esc(v)}" ${tip ? 'data-tip="' + esc(tip) + '"' : ''}`;
const btn = (a, t, v = '', cl = '') => `<button class="${cl}" ${act(a, v)}>${t}</button>`;
const link = (a, t, v = '') => btn(a, t, v, 'link');
const opts = (items, current) =>
  items
    .map(([k, v]) => `<option value="${esc(k)}" ${k === current ? 'selected' : ''}>${esc(v)}</option>`)
    .join('');
const table = (headers, rows) =>
  `<div class="scroll"><table><thead><tr>${headers.map((h) => '<th>' + h + '</th>').join('')}</tr></thead><tbody>${rows.map((row) => '<tr>' + row.map((x) => '<td>' + x + '</td>').join('') + '</tr>').join('')}</tbody></table></div>`;
const tabs = {
  overview: ['grid', '分析概览'],
  groups: ['group', '同源组图谱'],
  tree: ['tree', '家族演化'],
  enrich: ['go', '功能富集'],
  evidence: ['spark', '证据解读'],
  history: ['history', '记录与数据'],
};
const kinds = { gain: '扩张', loss: '收缩', sigGain: '显著扩张', sigLoss: '显著收缩' },
  modes = { single: '单物种蛋白', cross: '跨物种同源', node: '节点家族' };
const flat = (n) => [n, ...n.children.flatMap(flat)],
  num = (s) => s.match(/<(\d+)>/)?.[1] || '',
  branchName = (s) => s.replace(/<(\d+)>/, (_, n) => ' N' + n).trim();
const head = (title, x = '', sub = '') =>
  `<div class="head"><div><h2>${title}</h2>${sub ? '<div class="sub">' + sub + '</div>' : ''}</div>${x}</div>`;
const seg = (a, items, active) =>
  `<div class="seg">${Object.entries(items)
    .map(([v, t]) => btn(a, t, v, active === v ? 'active' : ''))
    .join('')}</div>`;
let env,
  key,
  db,
  view = 'overview',
  nodes = [],
  focusNode,
  kind = 'gain',
  sp,
  mode = 'single',
  result,
  interpret,
  historyRecords = [],
  query = '',
  go = '',
  topic = '',
  proteins = '',
  filter = {},
  poll,
  timeout,
  version = 0,
  selected = [],
  sourceMode = 'local',
  datingMode = 'skip',
  busy = false;
function notify(msg) {
  $('#toast').textContent = msg;
  $('#toast').hidden = false;
  clearTimeout(timeout);
  timeout = setTimeout(() => ($('#toast').hidden = true), 5800);
}
async function api(path, body) {
  const upload = body instanceof FormData;
  const r = await fetch(
    '/api/' + path,
    body
      ? {
          method: 'POST',
          headers: { 'X-OGs2GO': '1', ...(upload ? {} : { 'Content-Type': 'application/json' }) },
          body: upload ? body : JSON.stringify(body),
        }
      : {},
  );
  const data = await r.json().catch(() => ({ error: '服务暂时不可用，请查看本机运行日志' }));
  if (!r.ok || (data.error && !data.state)) throw Error(data.error || '请求失败');
  return data;
}
function modal(title, html) {
  dialog.innerHTML = head(title, btn('close', icon('close'), '', 'quiet small')) + html;
  if (!dialog.open) dialog.showModal();
}
async function init(prefer) {
  clearInterval(poll);
  env = await api('projects');
  $('#version').textContent = 'v' + env.version + ' · 本地工作空间';
  const chosen = prefer || location.hash.slice(1).split('/')[0] || 'basal';
  key = env.projects.find((p) => p.key === chosen)?.key || env.projects[0]?.key;
  $('#projects').innerHTML =
    opts(
      env.projects.map((p) => [p.key, p.title + (p.key === 'basal' ? ' · 示例' : '')]),
      key,
    ) || '<option>暂无项目</option>';
  if (!key) {
    newProject();
    return;
  }
  const job = env.projects.find((p) => p.key === key);
  if (!['done', 'partial'].includes(job.state)) {
    jobPage(job);
    return;
  }
  const id = ++version;
  main.innerHTML = '<div class="loading">正在打开分析报告…</div>';
  const report = await api('report/' + key);
  if (id !== version) return;
  db = report;
  nodes = flat(db.tree).filter((n) => n.eligible !== undefined);
  sp = db.names.Auco ? 'Auco' : db.species[0].code;
  focusNode = nodes.find((n) => n.id.startsWith(sp + '<'))?.id || nodes[0]?.id;
  result = interpret = null;
  filter = {};
  query = go = topic = proteins = '';
  kind = 'gain';
  mode = 'single';
  const tab = prefer ? 'overview' : location.hash.slice(1).split('/')[1];
  const record = prefer ? null : location.hash.split('/')[2];
  if (record && /^[0-9a-f]{16}$/.test(record)) {
    try {
      await perform('saved', record);
      return;
    } catch {
      notify('未找到对应分析记录，已打开项目报告');
    }
  }
  await navigate(Object.hasOwn(tabs, tab) ? tab : 'overview');
}
function banner() {
  const demo = db.provenance.scope === 'demo';
  return `<div class="head"><div><div class="row"><h1>${esc(db.title)}</h1>${demo ? '<span class="flag">示例 · 人工时间树</span>' : db.provenance.exploratory ? '<span class="flag">探索性定年</span>' : '<span class="badge">分析报告</span>'}</div><p class="sub">${db.species.length} 个物种 &nbsp; / &nbsp; ${db.provenance.synthetic ? '离线教学示例 · 使用模拟表格，未运行外部分析工具' : 'OrthoFinder' + (db.cafe ? ' · CAFE5' : '') + ' · eggNOG-mapper'}</p></div><div class="row noprint">${btn('export', icon('download') + ' 导出报告')}</div></div>
 ${(env.projects.find((p) => p.key === key).issues || []).map((s) => '<div class="notice">' + esc(s) + '</div>').join('')}
 <nav class="tabs">${Object.entries(tabs)
   .map(([a, [i, t]]) => btn('nav', icon(i) + t, a, a === view ? 'active' : ''))
   .join('')}</nav>`;
}
async function navigate(tab) {
  view = tab;
  const activeRecord = (tab === 'evidence' ? interpret : tab === 'enrich' ? result : null)?.token;
  history.replaceState(null, '', '#' + key + '/' + view + (activeRecord ? '/' + activeRecord : ''));
  clearInterval(poll);
  main.innerHTML = banner() + '<section id="page"></section>';
  const page = $('#page');
  const current = ++version;
  if (tab === 'overview') page.innerHTML = overview();
  if (tab === 'tree') page.innerHTML = treePage();
  if (tab === 'groups') {
    page.innerHTML = groupPage();
    await browse();
  }
  if (tab === 'enrich') page.innerHTML = enrichPage();
  if (tab === 'evidence') page.innerHTML = evidencePage();
  if (tab === 'history') {
    historyRecords = (await api('history/' + key)).items;
    if (version === current) page.innerHTML = historyPage();
  }
  window.scrollTo(0, 0);
}
function stats() {
  const data = [
    ['tree', db.species.length, '物种', 'species'],
    ['dna', db.proteins, '输入蛋白', 'species'],
    ['group', db.groups, '同源组 (OG)', 'all'],
    ['share', db.shared, '全物种共有组', 'shared'],
    ['link', db.single, '共有单拷贝组', 'single'],
  ];
  return (
    '<div class="stats">' +
    data
      .map(([i, n, t, v]) =>
        btn('metric', `<i>${icon(i)}</i><div><b>${fmt(n)}</b><span>${t}</span></div>`, v, 'metric'),
      )
      .join('') +
    '</div>'
  );
}
function treeSVG(tree, showBars = true) {
  let leaves = flat(tree).filter((n) => !n.children.length),
    n = leaves.length,
    H = n * 37 + 42,
    W = 790;
  let end = showBars ? 385 : 540,
    idx = 0,
    maxDepth = 0;
  // Keep true zero-length edges. Use equal spacing only for a tree without branch lengths.
  const edge = flat(tree).some((n) => n !== tree && n.length > 0)
    ? (n) => Math.max(0, n.length ?? 0)
    : () => 1;
  const depth = (o, d) => {
    maxDepth = Math.max(maxDepth, d);
    o.children.forEach((c) => depth(c, d + edge(c)));
  };
  depth(tree, 0);
  let paths = '',
    labels = '',
    marks = '';
  const peak = Math.max(...leaves.map((r) => Math.max(r.gain || 0, r.loss || 0)), 1);
  function draw(o, d) {
    let x = 20 + (d / (maxDepth || 1)) * (end - 20),
      kids = o.children.map((c) => draw(c, d + edge(c)));
    let y = kids.length ? (kids[0].y + kids.at(-1).y) / 2 : 28 + idx++ * 37;
    if (kids.length) paths += `<path d="M${x} ${kids[0].y} V${kids.at(-1).y}"/>`;
    kids.forEach((k) => (paths += `<path d="M${x} ${k.y} H${k.x}"/>`));
    const id = o.id,
      name = id.split('<')[0],
      sel = id === focusNode;
    const tip =
      showBars && o.eligible !== undefined
        ? `${branchName(id)}\n扩张 +${fmt(o.gain)}  ·  收缩 −${fmt(o.loss)}\n显著扩张 ${fmt(o.sigGain)}  ·  显著收缩 ${fmt(o.sigLoss)}`
        : db.names[name] || name || '根节点';
    const action =
      showBars && o.eligible !== undefined
        ? act('branch', id, tip) + ' tabindex="0" role="button" aria-label="' + esc(tip) + '"'
        : `data-tip="${esc(tip)}"`;
    if (!kids.length) {
      if (x < end - 2) paths += `<path d="M${x} ${y} H${end}" stroke-dasharray="3 4" opacity=".45"/>`;
      const a = ((o.gain || 0) / peak) * 155,
        b = ((o.loss || 0) / peak) * 155;
      labels += `<g ${action}><rect class="hit" x="${end + 4}" y="${y - 16}" width="${W - end - 5}" height="32" rx="5" fill="${sel ? '#f0f9f7' : 'transparent'}"/><text x="${end + 13}" y="${y + 4}" style="font-size:13px;font-weight:600">${esc(name.length > 9 ? name.slice(0, 8) + '…' : name)}</text>${showBars ? `<rect x="476" y="${y - 9}" height="8" rx="2" width="${a}" fill="#168d83"/><rect x="476" y="${y + 2}" height="8" rx="2" width="${b}" fill="#ee9d63"/><text x="697" text-anchor="end" y="${y + 4}" style="fill:#087c77;font-weight:600">+${fmt(o.gain)}</text><text x="781" text-anchor="end" y="${y + 4}" style="fill:#bf652a;font-weight:600">−${fmt(o.loss)}</text>` : `<text x="630" y="${y + 4}" class="axis">${esc((db.names[name] || '').slice(0, 25))}</text>`}</g>`;
    }
    marks += `<g ${action}><circle cx="${x}" cy="${y}" r="${kids.length ? 11 : 8}" fill="transparent"/><circle class="edge" cx="${x}" cy="${y}" r="${sel ? 6 : kids.length ? 4.6 : 3.6}" fill="${sel || !kids.length ? '#148a81' : 'white'}" stroke="${sel ? '#9cd7ce' : '#578c93'}" stroke-width="${sel ? 3 : 1.8}"/>${kids.length && showBars ? `<text x="${x + 8}" y="${y - 7}" class="axis">N${num(id)}</text>` : ''}</g>`;
    return { x, y };
  }
  draw(tree, 0);
  const dated = showBars && db.provenance.scope !== 'demo';
  return `<svg class="viz" viewBox="0 0 ${W} ${H}" aria-label="物种树与分支统计"><g fill="none" stroke="#7395a2" stroke-width="1.55" stroke-linejoin="round">${paths}</g>${labels}${marks}
 ${dated ? `<path stroke="#b8c8cf" d="M20 ${H - 20}H${end}"/><text x="20" y="${H - 4}" class="axis">${Number(maxDepth.toPrecision(5))} ${esc(db.provenance.time_unit)}</text><text x="${end - 8}" y="${H - 4}" class="axis">0</text>` : ''}</svg>`;
}
function treeCard(phy = false) {
  const bars = db.cafe && !phy;
  return `<div class="panel treebox">${head(bars ? '物种树与家族变化' : 'OrthoFinder 物种树', bars ? '<div class="legend"><span><i></i>扩张</span><span><i class="loss"></i>收缩</span></div>' : '<span class="chip">拓扑视图</span>', bars ? '点击分支节点或物种，查看家族变化和富集分析' : '枝长为原始分析输出，不表示分化时间')}<div class="scroll">${treeSVG(bars ? db.tree : db.orthologyTree, bars)}</div>
 <div class="chart-foot"><span>${bars ? fmt(db.eligible) + ' 个 CAFE 候选家族 · ' + (db.provenance.scope === 'demo' ? '人工枝长仅用于流程演示' : esc(db.provenance.time_unit)) : 'OrthoFinder · 有根物种树'}</span>${view === 'overview' ? link('nav', '查看演化详情 →', 'tree') : btn('svg', '下载 SVG', '', 'small')}</div></div>`;
}
function assistant() {
  let summary = `共有 <strong>${fmt(db.shared)}</strong> 个同源组覆盖所有物种，其中 <strong>${fmt(db.single)}</strong> 个为单拷贝。${fmt(db.annotated)} 条蛋白${db.provenance.synthetic ? '具有模拟注释' : '获得 eggNOG 注释'}。`;
  if (db.cafe) {
    const lead = nodes.filter((n) => !n.children.length).sort((a, b) => b.gain - a.gain)[0];
    summary += `在${db.provenance.scope === 'demo' ? '演示树' : '当前树'}的末端分支中，<strong>${esc(lead.id.split('<')[0])}</strong> 的扩张家族数最多，达 ${fmt(lead.gain)} 个。`;
  }
  return `<div class="panel agent">${head('<i class="symbol">' + icon('spark') + '</i> 研究助手', '<span class="badge">' + (env.model ? '● 本地模型' : '规则模式') + '</span>')}<p class="text">${summary}</p><div class="suggest">${['查看共有单拷贝同源组', '比较跨物种同源蛋白的功能富集', '检索基因家族演化文献'].map((s, i) => btn('prompt', s + icon('arrow'), i)).join('')}</div><div class="spacer"></div><div class="ask"><textarea id="question" rows="2" placeholder="向助手提问，例如哪些分支扩张最多？" aria-label="向研究助手提问"></textarea><div class="row space"><small>${env.model ? 'Qwen3 4B · 本机推理' : '本地任务规划'}</small>${btn('ask', icon('up') + '<span hidden>提问</span>', '', 'primary')}</div></div><div id="routing" hidden></div></div>`;
}
function overview() {
  return (
    stats() +
    `<div class="grid">${treeCard()}${assistant()}</div><div class="grid even mt">${upset()}${heatmap()}</div>${speciesTable()}`
  );
}
function speciesTable() {
  return `<div class="panel mt" id="species">${head('物种与注释覆盖', link('nav', '查看输入审计 →', 'history'), '未分组和无注释蛋白均计入该物种的背景')}${table(
    [
      '物种',
      '学名',
      '输入蛋白',
      '已分组',
      '未分组',
      '同源组',
      '物种独有组',
      db.provenance.synthetic ? '模拟注释' : 'eggNOG 注释',
      'GO 覆盖率',
    ],
    db.species.map((o) => [
      link('species', esc(o.code), o.code),
      '<em>' + esc(o.name) + '</em>',
      fmt(o.proteins),
      fmt(o.assigned),
      fmt(o.proteins - o.assigned),
      fmt(o.groups),
      fmt(o.unique),
      fmt(o.annotated),
      `<span class="bar"><i style="width:${pct(o.mapped, o.proteins)}"></i></span>${pct(o.mapped, o.proteins)}`,
    ]),
  )}</div>`;
}
function upset() {
  const list = db.patterns.slice(0, 12),
    top = list[0][1],
    h = db.species.length * 19 + 154;
  return `<div class="panel">${head('同源组交集', '<span class="chip">UpSet</span>', '按独占交集大小排列，点击柱形筛选成员')}<div class="scroll"><svg class="viz" style="min-width:480px" viewBox="0 0 560 ${h}">${db.species.map((s, i) => `<rect x="0" y="${134 + i * 19}" width="556" height="19" fill="${i % 2 ? 'white' : '#f3f7f8'}"/><text x="6" y="${148 + i * 19}">${esc(s.code)}</text>`).join('')}${list
    .map(([bits, count], i) => {
      let x = 83 + i * 41,
        y = 120 - (92 * count) / top;
      return `<g ${act(
        'pattern',
        bits,
        db.species
          .filter((s, j) => bits[j] === '1')
          .map((s) => s.code)
          .join(' · ') +
          '\\n' +
          fmt(count) +
          ' 个独占交集 OG',
      )}><rect class="hit" x="${x - 18}" y="1" width="36" height="${h - 7}" fill="transparent"/><rect x="${x - 12}" y="${y}" width="24" height="${120 - y}" fill="${i ? '#5c8da9' : '#168d83'}" rx="3"/><text x="${x}" y="${y - 7}" text-anchor="middle" class="axis">${fmt(count)}</text><path stroke="#38697c" stroke-width="2" d="M${x} ${144 + bits.indexOf('1') * 19} V${144 + bits.lastIndexOf('1') * 19}"/>${[...bits].map((b, j) => `<circle cx="${x}" cy="${144 + j * 19}" r="4.5" fill="${b === '1' ? '#2b6778' : '#dce6ea'}"/>`).join('')}</g>`;
    })
    .join('')}</svg></div></div>`;
}
function heatmap() {
  let n = db.species.length,
    max = Math.max(...db.overlap.flat()),
    d = Math.max(35, Math.min(56, 405 / n));
  return `<div class="panel">${head('物种间共享同源组', link('nav', '查看全部 →', 'groups'), '点击单元格查看这两个物种共同拥有的同源组')}<div class="scroll"><svg class="viz" style="max-height:385px;min-width:${n * 42 + 85}px" viewBox="0 0 ${d * n + 76} ${d * n + 42}">${db.overlap.map((row, i) => `<text x="4" y="${i * d + 35 + d / 2}">${esc(db.species[i].code)}</text><text text-anchor="middle" x="${66 + i * d + d / 2}" y="18">${esc(db.species[i].code)}</text>` + row.map((v, j) => `<g ${act('pattern', row.map((_, k) => (k === i || k === j ? '1' : '*')).join(''), db.species[i].code + ' × ' + db.species[j].code + ' · ' + fmt(v))}><rect x="${66 + j * d}" y="${31 + i * d}" width="${d - 2}" height="${d - 2}" rx="4" fill="rgba(11,125,121,${0.06 + (0.93 * v) / max})"/><text text-anchor="middle" x="${65 + j * d + d / 2}" y="${34 + i * d + d / 2}" style="font-size:${d < 40 ? 9 : 11}px;fill:${v / max > 0.59 ? 'white' : '#1e4454'}">${v}</text></g>`).join('')).join('')}</svg></div></div>`;
}

function groupPage() {
  const note = filter.node
    ? branchName(filter.node) + ' · ' + kinds[filter.kind]
    : filter.single
      ? '所有物种均为单拷贝'
      : filter.pattern
        ? (filter.pattern.includes('*') ? '包含 ' : '仅包含 ') +
          db.species
            .filter((s, i) => filter.pattern[i] === '1')
            .map((s) => s.code)
            .join('、')
        : '';
  return `<div class="panel">${head('同源组拷贝数', btn('clear', '清空筛选', '', 'small'), '点击 OG 编号查看各物种蛋白成员和 GO 证据')}<form id="search" class="filters"><input id="searchQ" style="flex:1;min-width:175px" placeholder="搜索 OG 编号或原始蛋白 ID" value="${esc(filter.query)}"><select id="sort">${opts([['total', '总拷贝数 ↓'], ['id', 'OG 编号 ↑'], ...db.species.map((s) => [s.code, s.code + ' 拷贝数 ↓'])], filter.sort)}</select><button class="primary">搜索</button>${note ? '<span class="badge">' + esc(note) + '</span>' : ''}</form><div id="matches"></div></div><div class="grid even mt">${upset()}${heatmap()}</div>`;
}
async function browse() {
  const box = $('#matches');
  box.innerHTML = '<div class="loading">读取家族成员…</div>';
  const result = await api('browse/' + key, filter),
    off = filter.offset || 0;
  box.innerHTML =
    table(
      [
        '同源组',
        ...db.species.map((s) => link('sort', esc(s.code), s.code)),
        '总计',
        ...(filter.node ? ['拷贝变化', '分支概率'] : []),
      ],
      result.rows.map(([id, ...v]) => {
        const counts = v.slice(0, db.species.length);
        return [
          link('detail', id, id),
          ...counts.map(
            (k) =>
              `<span style="display:block;border-radius:4px;text-align:center;padding:3px;background:rgba(10,138,130,${Math.min(0.42, Math.log(1 + k) * 0.12)})">${k || '–'}</span>`,
          ),
          fmt(counts.reduce((a, b) => a + b)),
          ...(filter.node ? [v.at(-2), esc(prob(v.at(-1)))] : []),
        ];
      }),
    ) +
    `<div class="chart-foot"><span>${result.total ? fmt(off + 1) + '–' + fmt(off + result.rows.length) : '0'} / ${fmt(result.total)} 个同源组</span><div class="row">${off ? btn('offset', '上一页', off - 25, 'small') : ''}${off + 25 < result.total ? btn('offset', '下一页', off + 25, 'small') : ''}</div></div>`;
}
async function detail(og) {
  const res = await api('detail/' + key + '/' + og);
  modal(
    og + ' · ' + fmt(res.proteins.length) + ' 条蛋白',
    `<div class="head"><h3>物种成员</h3><span class="meta">点击物种按钮，用本组成员发起富集查询</span></div><div class="row tight">${[...new Set(res.proteins.map((p) => p[0]))].map((s) => btn('groupGenes', esc(s), og + '|' + s, 'small')).join('')}</div>
 <div class="scroll" style="max-height:310px">${table(
   ['物种', '原始蛋白 ID', 'GO 数量'],
   res.proteins.map(([s, p, n]) => [esc(s), esc(p) || '（原始标题为空）', n]),
 )}</div><h3 class="mt">本组注释支持 · 前 25 项</h3>${table(
   ['GO', '条目', '分类', '支持蛋白数'],
   res.terms.map(([g, t, c, n]) => [goLink(g), esc(t), c, n]),
 )}`,
  );
}
function goCredit(version) {
  const text = esc(version);
  if (!/\d{4}-\d{2}-\d{2}/.test(version)) return text;
  return text + ' · <a target="_blank" rel="noreferrer" href="https://geneontology.org/docs/go-citation-policy/">Gene Ontology Consortium</a> · <a target="_blank" rel="noreferrer" href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>';
}
function goLink(g) {
  return `<a target="_blank" rel="noreferrer" href="https://www.ebi.ac.uk/QuickGO/term/${encodeURIComponent(g)}">${esc(g)} ↗</a>`;
}
function nodeSelect() {
  return `<select id="node" class="full" aria-label="分支节点">${opts(
    nodes.map((n) => [
      n.id,
      branchName(n.id) +
        ' · ' +
        flat(n)
          .filter((t) => !t.children.length)
          .map((x) => x.id.split('<')[0])
          .join(' / '),
    ]),
    focusNode,
  )}</select>`;
}
function treePage() {
  if (!db.cafe)
    return (
      treeCard(true) +
      '<div class="notice">本项目没有可用的 CAFE 分支结果。新建分析时可选择 TimeTree 6 参考定年、导入已校准树或提供替换率树与 chronos 校准。</div>'
    );
  const n = nodes.find((x) => x.id === focusNode) || nodes[0];
  return `<div class="grid">${treeCard()}<div class="panel stack"><h2>分支详情</h2>${nodeSelect()}<div class="nodecard split">${Object.keys(
    kinds,
  )
    .map((k) =>
      btn(
        'listBranch',
        `<small>${kinds[k]} ↗</small><b class="${k.toLowerCase().includes('gain') ? 'green' : 'orange'}">${fmt(n[k])}</b>`,
        k,
      ),
    )
    .join(
      '',
    )}</div><p class="sub">全部变化背景 ${fmt(n.eligible)} OG<br>分支概率可用 ${fmt(n.evaluated)} OG</p>
 ${btn('nodeEnrich', icon('go') + ' 分析该节点的功能富集', '', 'primary full')}${btn('nodeExplain', icon('spark') + ' 结合文献解读该分支')}</div></div>${branchTables()}`;
}
function branchTables() {
  const p = db.provenance;
  return `<div class="panel mt">${head('所有分支的家族变化', btn('branchCSV', icon('download') + ' 下载统计', '', 'small'), '显著变化采用 CAFE 输出的分支概率 < 0.05，未做分支多重校正。根节点无入边。')}${table(
    ['节点', '后代物种', '扩张', '收缩', '显著扩张', '显著收缩', '分支可检验 OG'],
    nodes.map((r) => [
      link('branch', esc(branchName(r.id)), r.id),
      flat(r)
        .filter((o) => !o.children.length)
        .map((o) => esc(o.id.split('<')[0]))
        .join(' / '),
      ...Object.keys(kinds).map((k) => link('nodeList', fmt(r[k]), r.id + '|' + k)),
      fmt(r.evaluated),
    ]),
  )}</div>
 <div class="panel">${head('时间树与校准来源')}<p>${esc(p.method || '人工树 · 仅验证流程')} · ${esc(p.time_unit)}</p>${p.synthetic ? '<div class="notice">模拟数据仅演示分析操作，不支持生物学结论。</div>' : p.scope === 'demo' ? '<div class="notice">本例对多分叉做了人工解析，拓扑可能与 OrthoFinder 树不同。枝长无实际年代含义，分支变化不可用于演化推断。</div>' : ''}${table(
   ['节点 / 物种', '时间或区间', '依据'],
   (p.calibrations || []).map((c) => [
     esc((c.taxa || []).join(' / ')),
     esc(c.age ?? (c.age_min ? c.age_min + ' – ' + c.age_max : '—')),
     /^https:\/\/www\.timetree\.org\//.test(c.source)
       ? `<a target="_blank" rel="noreferrer" href="${esc(c.source)}">TimeTree 6 · ${esc(c.pair?.join(' / '))} ↗</a>`
       : esc(c.source),
   ]),
 )}</div>${treeCard(true)}`;
}
function enrichmentForm() {
  const node = mode === 'node';
  const form = node
    ? db.cafe
      ? `<label class="field">CAFE 分支${nodeSelect()}</label><label class="field">候选家族<select id="kind">${opts(Object.entries(kinds), kind)}</select></label><p class="sub">以实际参与该判定的 OG 为背景。每个 OG 汇总所有现生物种成员的 GO 并去重，包含无注释 OG。家族大小会影响注释覆盖。</p>`
      : '<p class="notice">本项目没有 CAFE 结果。</p>'
    : `<label class="field">起始物种<select id="speciesPick">${opts(
        db.species.map((s) => [s.code, s.code + ' · ' + s.name]),
        sp,
      )}</select></label><div class="row space tight"><h4>目标蛋白 ID</h4>${link('example', '填入示例')}</div><textarea id="proteins" rows="7" placeholder="粘贴 FASTA 原始蛋白编号，每行一个，保留 # 和 | 等字符">${esc(proteins)}</textarea><div class="meta" id="rule">${mode === 'cross' ? '按 OG 展开所有成员，包括起始物种中的其他拷贝。' : '直接使用输入蛋白，保留未分组蛋白。'}每个物种以全部输入蛋白为背景。</div>`;
  return `<div class="panel stack"><h2>设定前景与背景</h2>${form}<label class="field">GO 最小背景命中数<input type="number" min="1" max="1000000" value="${result?.minimum || 5}" id="minimum"></label>${node && !db.cafe ? '' : btn('calculate', icon('go') + ' 计算 GO 富集', '', 'primary full')}<div class="meta">单侧超几何检验 · 每个集合独立 BH 校正 · q ≤ 0.05<br>包含合格的零命中条目，不额外传播 GO 祖先。</div></div>`;
}
function enrichPage() {
  return `<div class="row space tight">${seg('mode', modes, mode)}${link('nav', '打开历史结果 →', 'history')}</div>
 <div class="grid reverse" style="align-items:start">${enrichmentForm()}<div id="enriched">${result ? resultsHTML(result) : `<div class="panel stack"><h2>${modes[mode]}富集</h2><div class="insight">${mode === 'single' ? '输入感兴趣的蛋白，检验它们在本物种中是否更常关联某些 GO 条目。' : mode === 'cross' ? '通过 OrthoFinder 将目标蛋白映射到 OG，再展开每个物种中的成员。报告将并列显示各物种的富集倍数和校正结果。' : '选择分支和拷贝变化方向，比较候选 OG 与该分支符合判定条件的全部 OG。'}</div><p class="sub">${mode === 'node' ? '普通扩张或收缩使用变化表覆盖的 OG。显著扩张或收缩仅使用具有有效分支概率的 OG。' : '支持原始 ID 粘贴和示例填充，结果可追踪到每个输入蛋白。未匹配编号将单独列出。'}</p>${db.cafe && mode === 'node' ? treeSVG(db.tree) : ''}</div>`}</div></div>`;
}
function downloads(r) {
  return `<div class="row noprint">${Object.entries({
    'terms.tsv': '全部检验',
    'targets.tsv': '前景成员',
    'background.tsv': '背景成员',
    ...(r.mode !== 'node' ? { 'mapping.tsv': '映射审计' } : {}),
    'result.json': 'JSON',
  })
    .map(([f, t]) => `<a class="btn small" href="/download/${key}/${r.token}/${f}">${t} ↓</a>`)
    .join('')}</div>`;
}
function compare(r) {
  const all = new Map();
  for (const t of r.tests)
    for (const row of t.comparison || t.rows) {
      if (!all.has(row[0])) all.set(row[0], { name: row[1], min: 1, items: {} });
      const x = all.get(row[0]);
      x.min = Math.min(x.min, row[7]);
      x.items[t.label] = row;
    }
  const list = [...all].sort((a, b) => a[1].min - b[1].min).slice(0, 14);
  return `<div class="panel">${head('跨物种 GO 比较', '', '颜色越深表示校正后 q 越小，圆点大小表示前景命中比例。空白代表未检验。')}<div class="scroll"><svg class="viz" style="min-width:650px" viewBox="0 0 ${335 + 52 * r.tests.length} ${55 + list.length * 29}">${r.tests.map((t, i) => `<text x="${340 + i * 52}" y="20" text-anchor="middle">${esc(t.label)}</text>`).join('')}${list
    .map(
      ([g, x], j) =>
        `<g transform="translate(0 ${47 + j * 29})"><text ${act('explainGO', g, x.name)} x="0" y="4">${esc(x.name.slice(0, 47))}</text>${r.tests
          .map((t, i) => {
            const a = x.items[t.label];
            return a
              ? `<circle cx="${340 + i * 52}" r="${3 + 9 * Math.sqrt(a[3] / t.n)}" fill="${a[7] > 0.05 ? '#ccd9e0' : '#087c77'}" opacity="${a[7] > 0.05 ? 1 : Math.min(1, 0.45 - Math.log10(a[7] || 1e-300) / 22)}" ${act('explainGO', g, t.label + ' · ' + g + ' ' + x.name + ' · ' + a[3] + '/' + t.n + ' · q ' + prob(a[7]))}/>`
              : '';
          })
          .join('')}</g>`,
    )
    .join('')}</svg></div></div>`;
}
function resultsHTML(r) {
  const tests = r.tests;
  return `<div class="panel">${head(modes[r.mode] + '结果', downloads(r), esc(r.context))}${r.mode === 'node' && db.provenance.scope === 'demo' ? '<div class="notice">人工时间树示例，节点结果仅用于软件验证。</div>' : ''}
 ${table(
   ['集合', '前景', '背景', '前景有 GO', '背景有 GO', '检验项', '显著项'],
   tests.map((t, i) => [
     link('test', esc(t.label), i),
     fmt(t.n),
     fmt(t.N),
     fmt(t.mapped),
     fmt(t.available),
     fmt(t.tested),
     fmt(t.significant),
   ]),
 )}
 ${
   r.mapping.length
     ? `<details><summary>ID 映射审计 · ${r.mapping.filter((m) => m[1] === '未找到').length} 个未找到 · ${r.mapping.filter((m) => m[1] === '未分组').length} 个未分组</summary><div class="scroll" style="max-height:285px">${table(
         ['输入', '状态', 'OG'],
         r.mapping.slice(0, 200).map((x) => x.map(esc)),
       )}</div></details>`
     : ''
 }
 <p class="meta">GO ${goCredit(r.goVersion)} · 最小背景命中 ${r.minimum} · 未注释成员计入分母</p></div>
 ${tests.length > 1 ? compare(r) : ''}<div id="terms" class="panel">${termTable(tests[0])}</div>`;
}
function termTable(t) {
  const top = t.rows.slice(0, 10);
  const peak = Math.max(1, ...top.map((a) => a[5]));
  return (
    head(
      esc(t.label) + ' · GO 富集',
      btn('toEvidence', '解读结果 →', top[0]?.[0] || '', 'small'),
      '按 BH q 排序 · 点击条目检索证据，点击命中数查看成员',
    ) +
    (t.reason
      ? `<div class="notice">${esc(t.reason)}</div>`
      : `${!t.significant ? '<div class="notice">没有条目通过 BH q ≤ 0.05。以下为探索性排序。</div>' : ''}
 <div class="scroll"><svg class="viz" style="min-width:580px" viewBox="0 0 710 ${top.length * 29 + 14}">${top.map(([g, l, c, k, K, f, p, q], i) => `<g ${act('explainGO', g, l + ' · ' + g + ' · q ' + prob(q))} transform="translate(0 ${21 + i * 29})"><text>${esc(l.slice(0, 47))}</text><rect x="333" y="-11" rx="3" width="${(300 * f) / peak}" height="13" fill="${q <= 0.05 ? '#208f84' : '#8ca7ba'}"/><text text-anchor="end" x="699">${f.toPrecision(3)}×</text></g>`).join('')}</svg></div>
 <div class="scroll" style="max-height:460px">${table(
   ['GO · 解读', '功能', '分类', '命中', '背景命中', '倍数', 'p', 'BH q'],
   t.rows.map(([g, l, c, k, K, f, p, q]) => [
     link('explainGO', g, g),
     esc(l),
     esc(c),
     k ? link('members', k, t.label + '|' + g) : k,
     K,
     f.toPrecision(3),
     esc(prob(p)),
     `<span class="${q <= 0.05 ? 'green' : ''}">${esc(prob(q))}</span>`,
   ]),
 )}</div>
 <p class="meta mt">页面列出前 ${t.rows.length} 项，完整检验表可下载。</p>`)
  );
}

function evidencePage() {
  return `<div class="grid reverse" style="align-items:start"><div class="panel stack"><h2>研究助手</h2>
 <label class="field">研究问题<textarea id="research" rows="4" placeholder="提出一个关于当前结果的问题">${esc(query)}</textarea></label>
 <label class="field">英文检索主题<input id="topic" value="${esc(topic)}" placeholder="gene family expansion"></label>
 <label class="field">GO 登录号（可选）<input id="go" value="${esc(go)}" placeholder="GO:0005267"></label>
 ${result ? `<div class="box sub">关联 ${esc(result.context)} ${link('unlink', '取消关联')}</div>` : ''}
 ${!result && db.cafe ? `<label class="field">关联分支<select id="evidenceNode">${opts([['', '仅项目概览'], ...nodes.map((n) => [n.id, branchName(n.id)])], interpret?.node ?? (/分支|节点|N\d+/i.test(query) ? focusNode : ''))}</select></label>` : ''}
 <label class="inline"><input type="checkbox" id="remote"> 检索公共数据库和文献</label>
 <p class="meta">联网时仅发送检索主题和 GO 编号。问题和项目统计在本机处理。结果将保存在项目记录中。</p>
 ${btn('explain', icon('spark') + ' 生成证据解读', '', 'primary full')}</div>
 <div id="evidenceOut">${interpret ? evidenceHTML(interpret) : `<div class="panel stack"><h2>本次分析依据</h2><p>${fmt(db.groups)} 个同源组 · ${db.species.length} 个物种 · ${fmt(db.annotated)} 条 ${db.provenance.synthetic ? '模拟' : 'eggNOG'} 注释</p><div class="insight">${result ? '已载入富集统计，可输入关注的 GO 登录号，核对各集合的命中、富集倍数和显著性。' : '助手会结合当前项目的统计结果，查询相关功能定义、蛋白条目及文献。可从富集表点击 GO 直接带入上下文。'}</div><p class="muted">QuickGO · UniProt · Europe PMC · Crossref</p>${btn('evidenceExample', '填入研究问题示例')}</div>`}</div></div>`;
}
function evidenceHTML(r) {
  return `<div class="panel stack">${head('证据解读', '<span class="badge">' + esc(r.engine) + '</span>', esc(r.question || r.topic))}
<h3>检索证据原文</h3>
 ${
   (r.support || [])
     .map((id) => {
       const s = r.sources.find((x) => x.id === id);
       return `<p><a href="#ref-${id}">[${id}] ${esc(s.source)}</a> · ${esc(s.text.slice(0, 250))}${s.text.length > 250 ? '…' : ''}</p>`;
     })
     .join('') || '<p class=meta>本次未载入外部摘要</p>'
 }
${r.checks ? `<small>同标识去重 ${r.checks.duplicate_identifiers} 条 · ${r.checks.definition_match === null ? '无 GO 名称比对' : r.checks.definition_match ? 'QuickGO 与本地 GO 名称一致' : '本地 GO 名称与 QuickGO 有差异，请核对版本'}</small>` : ''}
${r.interpretation ? `<h3>待验证的解释与研究建议</h3><div class="insight summary-text">${esc(r.interpretation)}</div><p class="meta">模型推断需人工核实，外部材料仅提供背景，未验证本项目的具体结论。</p>` : ''}
 ${r.warning ? '<div class="notice">' + esc(r.warning) + '</div>' : ''}
 <h3>项目统计依据</h3>${r.facts.map((s) => '<p>' + esc(s) + '</p>').join('')}
 <div class="row">${r.analysis ? btn('saved', '查看关联富集', r.analysis, 'small') : ''}<a class="btn small" href="/download/${key}/${r.token}/result.json">下载证据 JSON</a></div></div>
 <div class="panel"><h2>来源与检索记录</h2><p class="sub">${esc(r.topic)} · ${new Date(r.created).toLocaleString()}</p><div class="row mt">${
   Object.entries(r.providers)
     .map(([k, v]) => '<span class="chip">' + esc(k + ' · ' + v) + '</span>')
     .join('') || '仅使用本地结果'
 }</div>
 ${r.sources.map((x) => `<div class="source" id="ref-${x.id}"><div class="meta">[${x.id}] ${esc(x.source)} ${x.also ? ' · ' + esc(x.also) + ' 同标识' : ''} · ${esc(x.ref)} ${esc(x.year)}</div><a href="${esc(x.url)}" target="_blank" rel="noreferrer">${esc(x.title)} ↗</a>${x.text ? '<p>' + esc(x.text) + '</p>' : '<small> · 仅题名元数据</small>'}</div>`).join('')}</div>`;
}
function historyPage() {
  const names = {
    orthogroups: '同源组成员',
    ids: '蛋白 ID 对照',
    changes: 'CAFE 家族变化',
    tree: 'CAFE 时间树',
    annotations: 'eggNOG 原始注释',
    species_tree: 'OrthoFinder 物种树',
    provenance: '校准来源',
  };
  return `<div class="panel">${head('分析记录', '', '当前项目的富集与知识检索均可重新打开')}${
    historyRecords.length
      ? table(
          ['创建时间', '类型', '记录', ''],
          historyRecords.map((x) => [
            new Date(x.created).toLocaleString(),
            modes[x.mode] || '证据解读',
            esc(x.title),
            link('saved', '打开 →', x.token),
          ]),
        )
      : '<div class="empty">暂无分析记录</div>'
  }</div>
 <div class="panel">${head('输入审计', '', '点击物种查看标准化记录和输入校验值')}${db.audit.map((x) => `<details><summary>${esc(x.species || x.code)} · ${fmt(x.selected_proteins)} 条蛋白</summary><pre style="white-space:pre-wrap;overflow-wrap:anywhere">${esc(JSON.stringify(x, null, 2))}</pre></details>`).join('')}</div>
 <div class="panel">${head('分析文件', '', '下载原始结果并核验 SHA256')}${table(
   ['文件', 'SHA256'],
   Object.entries(db.sources).map(([k, v]) => [
     `<a href="/source/${key}/${k}">${esc(names[k] || k)} ↓</a>`,
     '<span class="mono">' + esc(v.sha256) + '</span>',
   ]),
 )}</div>`;
}
function newProject() {
  clearInterval(poll);
  version++;
  view = 'new';
  selected = [];
  sourceMode = 'upload';
  datingMode = 'skip';
  main.innerHTML = `${head('新建多物种分析', key ? btn('cancel', '返回项目') : '', '为每个真核物种提供一份蛋白 FASTA，建议每个基因保留一个代表蛋白。')}
 ${env.missing?.length ? '<div class="notice">当前缺少 ' + esc(env.missing.join('、')) + '。请按 README 安装真实分析环境，或先查看四物种交互演示。</div>' : ''}
 <div class="grid"><div class="panel stack"><h2>1　选择蛋白组</h2><div id="chooser"></div><div id="inputs"></div></div><div class="panel stack"><h2>2　设定分析</h2>
 <label class="field">项目名称<input id="title" value="跨物种基因家族分析" maxlength="80"></label>
 <label class="field">定年与 CAFE5<select id="dating">${opts(
   [
     ['skip', '暂不定年 · 先做同源和注释'],
     ['timetree', 'TimeTree 6 · 物种对参考年龄'],
     ['dated', '导入已校准时间树'],
     ['chronos', 'ape::chronos · 替换率树定年'],
   ],
   datingMode,
 )}</select></label>
 <div id="calib"></div><div class="box sub">${jobsText()}<p>后台按顺序运行，完整蛋白组可能需要数小时。可切换项目查看已完成的报告。</p></div>
 ${btn('submit', '提交分析 ' + icon('arrow'), '', 'primary full')}<div id="submitInfo"></div></div></div>`;
  chooser();
  inputList();
  calibration();
}
function jobsText() {
  return '原始 ID 留档，统一氨基酸大小写，末端 * 移除，点号转 X，空 ID 编号并记录。内部终止、重复 ID 和疑似核酸序列将提示修正。';
}
function chooser() {
  const box = $('#chooser');
  box.innerHTML =
    seg('source', { upload: '上传 FASTA', local: '本地物种', uniprot: 'UniProt' }, sourceMode) +
    '<div class="mt" id="picker"></div>';
  $('#picker').innerHTML =
    sourceMode === 'upload'
      ? `<label class="drop" id="drop">${icon('up')}<b>拖放多个蛋白文件，或点击选择</b><input type="file" multiple id="files" accept=".faa,.fa,.fasta,.pep,.fas"><small>每份文件对应一个物种</small></label>`
      : sourceMode === 'local'
        ? `<div class="split">${env.local.map((x) => btn('addLocal', esc(x.code) + ' · ' + fmt(x.count) + ' 条 ＋', x.code)).join('') || '<p>未安装本地物种数据，可使用 UniProt。</p>'}</div>`
        : `<form id="uniprot" class="row"><input id="uq" placeholder="学名，如 Danio rerio" style="flex:1"><button class="primary">检索蛋白组</button></form><div id="hits" class="mt"></div>`;
  if ($('#drop')) {
    $('#drop').ondragover = (e) => e.preventDefault();
    $('#drop').ondrop = (e) => {
      e.preventDefault();
      addFiles(e.dataTransfer.files);
    };
  }
}
function addFiles(files) {
  for (const file of files) {
    let name = file.name.replace(/\.[^.]+$/, '');
    selected.push({
      file,
      name,
      code:
        name
          .replace(/^[^a-z]+/i, '')
          .replace(/[^a-z0-9]/gi, '')
          .slice(0, 24) || 'Sp' + (selected.length + 1),
      type: 'upload',
    });
  }
  inputList();
}
function inputList() {
  $('#inputs').innerHTML =
    `<h3>已选物种 · ${selected.length}</h3><p class="sub">物种代号对应树叶名，使用字母开头的字母和数字组合。TimeTree 需填写 TaxID。</p>` +
    selected
      .map(
        (x, i) =>
          `<div class="row mt compact"><span class="chip">${esc(x.type)}</span><input style="width:104px" aria-label="代号" data-field="code" data-i="${i}" value="${esc(x.code)}" ${x.type === 'local' ? 'readonly' : ''}><input aria-label="物种名称" data-field="name" data-i="${i}" value="${esc(x.name)}" style="flex:1;min-width:140px" ${x.type === 'upload' ? '' : 'readonly'}><input style="width:108px" aria-label="NCBI TaxID" placeholder="TaxID" data-field="taxid" data-i="${i}" value="${esc(x.taxid)}" ${x.type === 'uniprot' ? 'readonly' : ''}>${btn('remove', '移除', i, 'small quiet')}</div>`,
      )
      .join('');
}
function calibration() {
  $('#calib').innerHTML =
    datingMode === 'skip'
      ? '<p class="sub">保留物种树和蛋白富集，不执行 CAFE。</p>'
      : datingMode === 'timetree'
        ? '<div class="notice">发送 NCBI TaxID 对至 TimeTree 6。按推断拓扑，每个内节点选两侧各一物种的研究中位年龄。仅限探索，可能用到代理类群。数据缺失或父子年龄冲突时跳过 CAFE。</div>'
        : `<label class="field">${datingMode === 'dated' ? '校准树 · Ma' : '有根替换率树 · substitutions/site'}<textarea id="nwk" placeholder="粘贴 Newick，叶名须与代号一致"></textarea></label>${datingMode === 'dated' ? '<label class="field">时间树来源和校准文献<input id="citation" placeholder="文献 DOI、节点校准与版本"></label>' : `<label class="field">校准 JSON<textarea rows="6" id="cal" placeholder='{"time_unit":"Ma","calibrations":[{"taxa":["SpA","SpB"],"age_min":10,"age_max":20,"source":"填写原始依据","kind":"empirical"}]}'></textarea></label>`}`;
}
async function submit() {
  if (selected.length < 2) throw Error('请至少选择两个物种');
  const body = new FormData(),
    dating = { mode: datingMode };
  if ($('#nwk')) {
    dating.newick = $('#nwk').value.trim();
    if (!dating.newick.endsWith(';')) throw Error('请填写完整的 Newick 树');
  }
  if ($('#citation')) {
    dating.source = $('#citation').value.trim();
    if (!dating.source) throw Error('请提供树的校准依据');
  }
  if ($('#cal')) dating.calibrations = JSON.parse($('#cal').value);
  if (datingMode === 'timetree' && selected.some((x) => !x.taxid)) throw Error('请填写全部物种的 NCBI TaxID');
  const items = selected.map(({ file, ...x }, i) => {
    if (file) body.append('file' + i, file);
    return x;
  });
  body.append('spec', JSON.stringify({ items, dating, title: $('#title').value.trim() }));
  $('#submitInfo').innerHTML = '<p class="loading">正在提交文件…</p>';
  try {
    let res = await api('submit', body);
    await init(res.key);
  } finally {
    if ($('#submitInfo')) $('#submitInfo').innerHTML = '';
  }
}
function jobPage(job) {
  clearInterval(poll);
  version++;
  view = 'job';
  history.replaceState(null, '', '#' + job.key);
  main.innerHTML = `<div class="panel">${head(esc(job.title), '<span class="badge">' + { queued: '排队中', running: '分析中', failed: '任务中止' }[job.state] + '</span>', '项目编号 ' + job.key)}
 ${env.stages.map((x, i) => `<div class="progress ${i === job.step ? 'current' : ''}">${i + 1}　${x} ${i === job.step && job.state === 'running' ? ' · 运行中' : ''}</div>`).join('')}
 ${job.progress ? '<p class="meta">' + esc(job.progress) + '</p>' : ''}
 ${[job.error, ...(job.issues || [])]
   .filter(Boolean)
   .map((s) => '<div class="notice">' + esc(s) + '</div>')
   .join(
     '',
   )}<p>${job.state === 'failed' ? '详细日志保存在 runs/web/' + job.key : '进度自动更新，可以切换到其他项目。'}</p></div>`;
  if (job.state !== 'failed')
    poll = setInterval(async () => {
      const r = await api('status/' + job.key);
      if (key !== job.key || view !== 'job') return;
      if (['done', 'partial'].includes(r.state)) await init(job.key);
      else jobPage(r);
    }, 4500);
}

function saveBlob(content, name, type) {
  const url = URL.createObjectURL(new Blob([content], { type })),
    a = document.createElement('a');
  a.href = url;
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 10000);
}
function reportBlock(records) {
  const blocks = records
    .map((r) => {
      const body = r.tests
        ? resultsHTML(r).replace('id="terms" class="panel"', 'class="panel reportterms"')
        : evidenceHTML(r).replaceAll('ref-R', 'ref-' + r.token + '-R');
      const note = r.analysis ? ' · 关联富集 ' + esc(r.analysis) : '';
      return (
        '<section class="mt"><p class="meta">记录 ' +
        esc(r.token) +
        note +
        ' · ' +
        new Date(r.created).toLocaleString() +
        '</p>' +
        body +
        '</section>'
      );
    })
    .join('');
  return (
    banner().split('<nav')[0] +
    stats() +
    treeCard() +
    speciesTable() +
    (db.cafe ? branchTables() : '') +
    '<div class="grid even mt">' +
    upset() +
    heatmap() +
    '</div>' +
    blocks +
    '<div class="panel mt"><h2>统计与来源</h2><p>蛋白富集以全部输入蛋白为背景，节点富集以分支上相应判定的全部合格 OG 为背景，汇总所有物种成员 GO 并去重。单侧超几何检验，按集合进行 BH 校正。预测注释不能替代实验验证。</p><p>OGs2GO ' +
    env.version +
    ' · GO ' +
    goCredit(db.goVersion) +
    ' · ' +
    new Date().toLocaleString() +
    '</p>' +
    table(
      ['输入或分析产物', 'SHA256'],
      Object.entries(db.sources).map(([k, x]) => [esc(k), '<span class="mono">' + esc(x.sha256) + '</span>']),
    ) +
    '</div>'
  );
}
async function chooseReport() {
  const here = version,
    items = (await api('history/' + key)).items;
  if (here !== version) return;
  modal(
    '导出综合报告',
    `<div class="stack"><p>包含项目概览、物种树、交集与共享矩阵、分支统计和勾选的分析记录。富集主表展示首个物种或 OG 的前 300 项，完整检验可在各记录内下载。</p>
 ${items.length ? `<div class="box" style="max-height:320px;overflow:auto"><h3>追加富集与解读</h3>${items.map((r) => `<label class="inline"><input name="append" type="checkbox" value="${r.token}" ${[result?.token, interpret?.token].includes(r.token) ? 'checked' : ''}> <span>${modes[r.mode] || '证据解读'} · ${esc(r.title)}<br><small>${new Date(r.created).toLocaleString()} · ${r.token}</small></span></label>`).join('')}</div>` : ''}
 <div class="row">${btn('html', '下载独立 HTML', '', 'primary')}${btn('print', '打印 / 保存 PDF')}</div></div>`,
  );
}
async function exportReport(print = false) {
  const here = version;
  const records = [];
  const selectedIds = Array.from(dialog.querySelectorAll('input[name=append]:checked'), (el) => el.value);
  for (const token of selectedIds.reverse()) {
    const r = await api('result/' + key + '/' + token);
    if (version !== here) return;
    records.push(r);
  }
  dialog.close();
  const box = document.createElement('div');
  box.innerHTML = reportBlock(records);
  box.querySelectorAll('button').forEach((b) => {
    if (b.classList.contains('metric') || (b.classList.contains('link') && b.closest('table'))) {
      let d = document.createElement('div');
      d.className = b.className;
      d.innerHTML = b.innerHTML;
      b.replaceWith(d);
    } else b.remove();
  });
  box.querySelectorAll('.noprint,.chart-foot,.btn,.tabs').forEach((b) => b.remove());
  box.querySelectorAll('[data-action]').forEach((b) => b.removeAttribute('data-action'));
  if (print) {
    const old = main.innerHTML;
    main.innerHTML = box.innerHTML;
    await new Promise((done) => requestAnimationFrame(() => requestAnimationFrame(done)));
    window.print();
    main.innerHTML = old;
    await navigate(view);
    return;
  }
  const css = await fetch('/assets/style.css').then((r) => r.text());
  if (here !== version) return;
  saveBlob(
    `<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>OGs2GO · ${esc(db.title)}</title><style>${css} .link{cursor:text}</style><main class="wrap">${box.innerHTML}</main></html>`,
    key + '-OGs2GO.html',
    'text/html;charset=utf-8',
  );
}
function clearEditedResult() {
  if (view !== 'enrich' || !result) return;
  result = interpret = null;
  history.replaceState(null, '', '#' + key + '/enrich');
  $('#enriched').innerHTML =
    '<div class="panel notice">输入已变更，请重新计算。上一份结果可从分析记录打开。</div>';
}
function setFilter(f) {
  filter = f;
  return navigate('groups');
}
async function ask() {
  const q = $('#question').value.trim();
  if (!q) return;
  const progress = $('#routing');
  progress.hidden = false;
  progress.innerHTML = '<span class="loading" style="padding:0">正在规划工具与参数…</span>';
  const here = version;
  try {
    const r = await api('route/' + key, { question: q, view });
    if (version !== here) return;
    query = q;
    if (r.unknownNode) throw Error('未找到对应入边，请在家族演化中选择节点');
    if (
      (r.node && focusNode !== r.node && mode === 'node') ||
      (r.species && sp !== r.species && mode !== 'node')
    )
      result = interpret = null;
    if (r.node) focusNode = r.node;
    if (r.species && sp !== r.species) {
      sp = r.species;
      proteins = '';
    }
    if (r.kind && ['node', 'tree'].includes(r.view)) {
      if (mode === 'node' && kind !== r.kind) result = interpret = null;
      kind = r.kind;
    }
    if (r.ids.length) proteins = r.ids.join('\n');
    if (r.og) {
      await setFilter({ query: r.og });
      if ($('#matches [data-action=detail]')?.dataset.value === r.og) await detail(r.og);
    } else if (r.view in modes) {
      mode = r.view;
      result = interpret = null;
      proteins = r.ids.join('\n');
      await navigate('enrich');
      if (r.run && db.cafe) await perform('calculate');
    } else if (r.view === 'evidence') {
      topic = r.topic;
      if (r.node && !result && !/分支|节点|N\d+/i.test(query)) query += '（分支 ' + branchName(r.node) + '）';
      go = q.match(/GO:\d{7}/i)?.[0]?.toUpperCase() || '';
      interpret = null;
      await navigate('evidence');
    } else if (r.view === 'groups' || q.includes('单拷贝'))
      await setFilter(q.includes('单拷贝') ? { single: true } : {});
    else if (r.view === 'tree') {
      if (/最多|最大/.test(q) && nodes.length) focusNode = [...nodes].sort((a, b) => b[kind] - a[kind])[0].id;
      await navigate('tree');
    } else {
      topic = r.topic;
      go = '';
      interpret = null;
      await navigate('evidence');
    }
    notify(r.engine + ' · 已定位到' + tabs[view][1]);
  } finally {
    progress.hidden = true;
  }
}
function restoreEnrichment(data) {
  result = data;
  if (!data) return;
  mode = data.mode;
  sp = data.species || sp;
  proteins = data.mapping.map((x) => x[0]).join('\n');
  focusNode = data.node || focusNode;
  kind = data.kind || kind;
}
let remoteHits = [];
async function perform(a, v, b) {
  if (a === 'close') {
    dialog.close();
    return;
  }
  if (a === 'cancel') return init(key);
  if (a === 'nav') {
    filter = {};
    return navigate(v);
  }
  if (a === 'metric') {
    if (v === 'species') return $('#species').scrollIntoView({ behavior: 'smooth' });
    return setFilter(
      v === 'shared' ? { pattern: '1'.repeat(db.species.length) } : v === 'single' ? { single: true } : {},
    );
  }
  if (a === 'pattern') return setFilter({ pattern: v });
  if (a === 'offset') {
    filter.offset = +v;
    await browse();
    $('#search').scrollIntoView();
    return;
  }
  if (a === 'sort') {
    filter.sort = v;
    filter.offset = 0;
    $('#sort').value = v;
    return browse();
  }
  if (a === 'clear') return setFilter({});
  if (a === 'detail') return detail(v);
  if (a === 'groupGenes') {
    const [og, s] = v.split('|');
    const d = await api('detail/' + key + '/' + og);
    dialog.close();
    sp = s;
    proteins = d.proteins
      .filter((p) => p[0] === s)
      .map((p) => p[1])
      .join('\n');
    mode = 'single';
    result = interpret = null;
    return navigate('enrich');
  }
  if (a === 'species') {
    sp = v;
    proteins = '';
    mode = 'single';
    result = interpret = null;
    return navigate('enrich');
  }
  if (a === 'branch') {
    focusNode = v;
    if (view === 'enrich') {
      result = interpret = null;
      return navigate('enrich');
    }
    if (mode === 'node') result = interpret = null;
    return navigate('tree');
  }
  if (a === 'nodeList') {
    if (mode === 'node') result = interpret = null;
    [focusNode, kind] = v.split('|');
    return setFilter({ node: focusNode, kind });
  }
  if (a === 'listBranch') {
    if (mode === 'node' && kind !== v) result = interpret = null;
    kind = v;
    return setFilter({ node: focusNode, kind });
  }
  if (a === 'nodeExplain') {
    result = interpret = null;
    go = '';
    topic = 'gene family evolution';
    query = '请解读 ' + branchName(focusNode) + ' 分支的扩张和收缩统计，指出比较限制和可验证的假设。';
    return navigate('evidence');
  }
  if (a === 'nodeEnrich') {
    mode = 'node';
    result = interpret = null;
    return navigate('enrich');
  }
  if (a === 'svg') {
    const svg = b.closest('.treebox').querySelector('svg').cloneNode(true);
    svg.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
    svg.setAttribute('style', 'font:12px sans-serif');
    saveBlob(new XMLSerializer().serializeToString(svg), key + '-tree.svg', 'image/svg+xml');
    return;
  }
  if (a === 'branchCSV') {
    return saveBlob(
      [
        'node\tgain\tloss\tsigGain\tsigLoss\teligible\tbranch_evaluated',
        ...nodes.map((n) => [n.id, n.gain, n.loss, n.sigGain, n.sigLoss, n.eligible, n.evaluated].join('\t')),
      ].join('\n'),
      key + '-branches.tsv',
      'text/tab-separated-values',
    );
  }
  if (a === 'mode') {
    mode = v;
    result = interpret = null;
    return navigate('enrich');
  }
  if (a === 'example') {
    clearEditedResult();
    const x = await api('examples/' + key + '/' + sp);
    proteins = x.ids.join('\n');
    $('#proteins').value = proteins;
    $('#rule').textContent = x.rule;
    return;
  }
  if (a === 'calculate') {
    result = interpret = null;
    const here = version,
      box = $('#enriched');
    box.innerHTML = '<div class="panel loading">计算合格背景和多重校正…</div>';
    const spec = {
      mode,
      minimum: Number($('#minimum').value),
      ...(mode === 'node' ? { node: focusNode, kind } : { species: sp, proteins }),
    };
    try {
      let x = await api('enrich/' + key, spec);
      if (here !== version) return;
      result = x;
      interpret = null;
      history.replaceState(null, '', '#' + key + '/enrich/' + x.token);
      box.innerHTML = resultsHTML(x);
      box.scrollIntoView({ block: 'nearest' });
    } catch (e) {
      box.innerHTML = '<div class="panel notice">' + esc(e.message) + '</div>';
    }
    return;
  }
  if (a === 'members') {
    const [label, g] = v.split('|'),
      here = version;
    const data = await api('members/' + key + '/' + result.token, { label, go: g });
    if (here !== version) return;
    modal(
      esc(label) + ' · ' + esc(g) + ' · ' + fmt(data.members.length) + ' 个命中',
      '<div class="stack"><p class="meta">' +
        (data.unit === 'OG' ? '点击 OG 查看各物种成员与注释。' : '本次前景中支持该条目的原始蛋白编号。') +
        '</p><div class="row" style="max-height:310px;overflow:auto">' +
        data.members
          .map((x) =>
            data.unit === 'OG' ? link('detail', esc(x), x) : '<span class="chip">' + esc(x) + '</span>',
          )
          .join('') +
        '</div><textarea readonly rows="6" aria-label="可复制命中清单">' +
        esc(data.members.join('\n')) +
        '</textarea></div>',
    );
    return;
  }
  if (a === 'test') {
    $('#terms').innerHTML = termTable(result.tests[+v]);
    $('#terms').scrollIntoView();
    return;
  }
  if (a === 'explainGO' || a === 'toEvidence') {
    const t =
      v &&
      result.tests.flatMap((r) => [...r.rows, ...(r.comparison || [])]).find((r) => (v ? r[0] === v : true));
    go = t?.[0] || '';
    topic = t?.[1] || '';
    query = go
      ? '结合本次富集统计，解释 ' + go + ' 的功能、证据和局限。'
      : '请解释本次富集的检验条件和局限。';
    interpret = null;
    return navigate('evidence');
  }
  if (a === 'evidenceExample') {
    $('#research').value = '如何理解钾离子通道活性及其证据局限？';
    $('#topic').value = 'potassium channel activity';
    $('#go').value = 'GO:0005267';
    return;
  }
  if (a === 'unlink') {
    result = null;
    interpret = null;
    return navigate('evidence');
  }
  if (a === 'explain') {
    interpret = null;
    const here = version,
      box = $('#evidenceOut');
    query = $('#research').value;
    topic = $('#topic').value.trim();
    go = $('#go').value.trim();
    box.innerHTML =
      '<div class="panel loading">正在核对项目指标、检索证据并生成解读，可能需要约一分钟…</div>';
    try {
      const r = await api('explain/' + key, {
        question: query,
        topic,
        go,
        token: result?.token,
        node: $('#evidenceNode')?.value || undefined,
        remote: $('#remote').checked,
      });
      if (here !== version) return;
      interpret = r;
      history.replaceState(null, '', '#' + key + '/evidence/' + r.token);
      box.innerHTML = evidenceHTML(r);
    } catch (e) {
      box.innerHTML = '<div class="panel notice">' + esc(e.message) + '</div>';
    }
    return;
  }
  if (a === 'saved') {
    const here = version,
      data = await api('result/' + key + '/' + v);
    if (here !== version) return;
    if (data.tests) {
      restoreEnrichment(data);
      interpret = null;
      return navigate('enrich');
    }
    const linked = data.analysis ? await api('result/' + key + '/' + data.analysis) : null;
    if (here !== version) return;
    interpret = data;
    query = data.question;
    if (data.node) focusNode = data.node;
    go = data.go;
    topic = data.topic;
    restoreEnrichment(linked);
    return navigate('evidence');
  }
  if (a === 'export') return chooseReport();
  if (a === 'html' || a === 'print') return exportReport(a === 'print');
  if (a === 'ask') return ask();
  if (a === 'prompt') {
    if (v === '0') return setFilter({ single: true });
    if (v === '1') {
      mode = 'cross';
      result = interpret = null;
      return navigate('enrich');
    }
    topic = 'gene family evolution';
    query = '请结合当前物种比较结果，说明基因家族演化分析的解释边界。';
    go = '';
    result = interpret = null;
    return navigate('evidence');
  }
  if (a === 'source') {
    sourceMode = v;
    return chooser();
  }
  if (a === 'addLocal' || a === 'addRemote') {
    const x =
      a === 'addLocal'
        ? { ...env.local.find((s) => s.code === v), type: 'local' }
        : { ...remoteHits[+v], type: 'uniprot', code: 'Sp' + remoteHits[+v].taxid };
    if (selected.some((o) => o.code === x.code)) throw Error('该物种已选');
    selected.push(x);
    return inputList();
  }
  if (a === 'remove') {
    selected.splice(+v, 1);
    return inputList();
  }
  if (a === 'submit') return submit();
}
function handleError(e) {
  notify(e.message || '操作失败');
  console.error(e);
}
document.addEventListener('click', async (e) => {
  const anchor = e.target.closest('a[href^="#ref-"]');
  if (anchor) {
    e.preventDefault();
    document.getElementById(anchor.hash.slice(1))?.scrollIntoView({ behavior: 'smooth' });
    return;
  }
  const b = e.target.closest('[data-action]');
  if (!b) return;
  if (b.disabled) return;
  $('#hover').hidden = true;
  b.disabled = true;
  try {
    await perform(b.dataset.action, b.dataset.value, b);
  } catch (e) {
    handleError(e);
  } finally {
    b.disabled = false;
  }
});
document.addEventListener('input', (e) => {
  const el = e.target;
  if (el.dataset.field) selected[+el.dataset.i][el.dataset.field] = el.value;
  if (el.id === 'proteins') proteins = el.value;
  if (el.id === 'proteins' || el.id === 'minimum') clearEditedResult();
});
document.addEventListener('change', (e) => {
  const id = e.target.id,
    v = e.target.value;
  if (id === 'projects') init(v).catch(handleError);
  if (id === 'files') {
    addFiles(e.target.files);
    e.target.value = '';
  }
  if (id === 'dating') {
    datingMode = v;
    calibration();
  }
  if (id === 'sort') {
    filter.sort = v;
    filter.offset = 0;
    browse().catch(handleError);
  }
  if (id === 'node') {
    focusNode = v;
    if (view === 'tree') {
      if (mode === 'node') result = interpret = null;
      navigate('tree');
    } else {
      result = interpret = null;
      navigate('enrich');
    }
  }
  if (id === 'kind') {
    kind = v;
    result = interpret = null;
    navigate('enrich');
  }
  if (id === 'speciesPick') {
    sp = v;
    proteins = '';
    result = interpret = null;
    navigate('enrich');
  }
});
document.addEventListener('submit', async (e) => {
  e.preventDefault();
  try {
    if (e.target.id === 'search') {
      filter.query = $('#searchQ').value.trim();
      filter.offset = 0;
      await browse();
    }
    if (e.target.id === 'uniprot') {
      const box = $('#hits');
      box.innerHTML = '<div class="loading">正在检索 UniProt…</div>';
      try {
        remoteHits = (await api('species', { q: $('#uq').value })).items;
        box.innerHTML =
          table(
            ['物种', '蛋白组', '蛋白数', ''],
            remoteHits.map((x, i) => [
              esc(x.name),
              esc(x.accession),
              fmt(x.count),
              btn('addRemote', '添加', i, 'small'),
            ]),
          ) + (remoteHits.length ? '' : '<p>未找到，请用英文物种学名检索。</p>');
      } catch (e) {
        box.textContent = e.message;
      }
    }
  } catch (e) {
    handleError(e);
  }
});
document.addEventListener('keydown', (e) => {
  if (e.key === 'Enter' && e.target.id === 'question' && !e.shiftKey && !e.isComposing) {
    e.preventDefault();
    $('[data-action=ask]').click();
  }
  if (e.key === 'Enter' && e.target.matches('svg [tabindex]'))
    e.target.dispatchEvent(new MouseEvent('click', { bubbles: true }));
});
document.addEventListener('pointermove', (e) => {
  const el = e.target.closest('[data-tip]'),
    box = $('#hover');
  box.hidden = !el;
  if (!el) return;
  box.textContent = el.dataset.tip.replaceAll('\\n', '\n');
  box.style.left = Math.max(5, Math.min(e.clientX + 13, innerWidth - box.offsetWidth - 8)) + 'px';
  box.style.top = Math.max(5, Math.min(e.clientY + 15, innerHeight - box.offsetHeight - 8)) + 'px';
});
$('#brand').onclick = () => init(key).catch(handleError);
$('#new').onclick = newProject;
$('#help').onclick = () =>
  modal(
    '使用指南',
    `<div class="prose"><h3>多物种输入</h3><p>新建分析时可混合上传、本地选择和检索 UniProt。每个物种使用唯一代号和一个蛋白文件。${jobsText()}</p><h3>物种树与家族演化</h3><p>有可靠时间树时推荐导入 Newick 并填写来源。缺少校准的任务保留同源和注释结果。演示数据的人工枝长不能支持真实年代或扩张结论。点击分支统计可定位家族。</p><h3>三种富集</h3><p>单物种直接选蛋白。跨物种先映射同源组，在各物种独立检验。节点以合格 OG 为背景。空白代表缺少证据或未检测，不能用来证明功能丢失。</p><h3>解释与导出</h3><p>点击 GO 条目后可编辑检索主题，按需联网并提交给本机模型。注意示例 KCN 列表按名称选择，相关富集具有选择偏差。历史任务可在记录与数据中打开，导出 HTML 或通过浏览器保存为 PDF。</p></div>`,
  );
init().catch((e) => {
  main.innerHTML = '<div class="notice">' + esc(e.message) + '</div>';
  handleError(e);
});
