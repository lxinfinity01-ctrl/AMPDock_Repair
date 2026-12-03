const apiBase = "/repair";

// Preserve bookmarks from the original standalone archive.
if (location.pathname.startsWith("/repair/")) {
  const view = location.hash.slice(1);
  location.replace("/#archive/" + (["results", "pairs", "tasks", "runs"].includes(view) ? view : "results"));
}

export function mountArchive(host, markup, initialView) {
  const root = host.attachShadow({ mode: "open" });
  const parsed = new DOMParser().parseFromString(markup, "text/html");
  const template = parsed.querySelector("#archive-template");
  const style = document.createElement("link");
  style.rel = "stylesheet";
  style.href = "/repair/styles.css";
  root.append(style, document.importNode(template.content, true));
  const $ = id => root.getElementById(id);
  let selected = initialView;

  const create = (tag, text, className) => {
    const node = document.createElement(tag);
    if (text !== undefined) node.textContent = text;
    if (className) node.className = className;
    return node;
  };
  const state = { results: [], pairs: [], tasks: [], jobs: [], env: null, token: "", job: "", taskPage: 0 };
  const pageSize = 25;
  const active = new Set(["pending", "running"]);
  const jobStatus = {
    pending: ["启动中", "busy"], running: ["运行中", "busy"], completed: ["已完成", "ok"],
    partial: ["部分完成", "warn"], failed: ["失败", "warn"], interrupted: ["已中断", "warn"]
  };
  const pairStatus = {
    COMPLETED: "已计算", SCREENED: "已筛查", SWARM0_VERIFIED: "通过单 swarm 验证",
    NOT_EXECUTED: "未运行", NOT_CLOSED: "未结案", COMPUTED_NO_ELIGIBLE_POSES: "无符合条件的构象"
  };

  async function request(path, body) {
    const options = body === undefined ? {} : {
      method: "POST",
      headers: { "Content-Type": "application/json", "X-AMPDock-Token": state.token },
      body: JSON.stringify(body)
    };
    const response = await fetch(apiBase + path, options);
    const data = await response.json();
    if (!response.ok) throw new Error(data.error || "请求失败");
    return data;
  }

  function notice(text = "") {
    $("notice").textContent = text;
    $("notice").hidden = !text;
  }

  function navigate(view) {
    selected = view;
    for (const page of root.querySelectorAll(".view")) page.hidden = page.id !== view;
    if (view === "runs") refreshJobs().catch(error => notice(error.message));
  }

  function statusBadge(text, tone) {
    const badge = create("span", text, "status");
    if (tone) badge.dataset.tone = tone;
    return badge;
  }

  function drawRows(id, rows, columns, empty) {
    const elements = rows.map(values => {
      const row = create("tr");
      for (const value of values) {
        const cell = create("td");
        if (value instanceof Node) cell.append(value);
        else cell.textContent = value === null || value === "" ? "—" : value;
        row.append(cell);
      }
      return row;
    });
    if (!elements.length) {
      const cell = create("td", empty);
      cell.colSpan = columns;
      const row = create("tr");
      row.append(cell);
      elements.push(row);
    }
    $(id).replaceChildren(...elements);
  }

  function filterRows(rows, field) {
    const query = $(field).value.trim().toLocaleLowerCase();
    return query ? rows.filter(row => Object.values(row).some(value => String(value).toLocaleLowerCase().includes(query))) : rows;
  }

  const fixed = (n, places) => n == null ? "—" : n.toFixed(places);
  const exponential = n => n == null ? "—" : n.toExponential(2);

  function artifactUrl(endpoint, source, result, kind) {
    return endpoint + "?" + new URLSearchParams({ source, result, kind });
  }

  function fileLinks(row, source, preview = true, kinds = ["pose", "qc", "stats"]) {
    const root = create("div", undefined, "file-links");
    if (preview && row.pose) {
      const button = create("button", "预览构象", "link-button");
      button.type = "button";
      button.addEventListener("click", () => showPose(row, source));
      root.append(button);
    }
    for (const [kind, title] of [["pose", "PDB"], ["qc", "质控 JSON"], ["stats", "质控明细"]]) {
      if (!row[kind] || !kinds.includes(kind)) continue;
      const link = create("a", title);
      link.href = artifactUrl(apiBase + "/api/download", source, row.id, kind);
      root.append(link);
    }
    return root;
  }

  function qualityRecord(row) {
    if (!row.qc && !row.stats && !row.verdict) return "暂无记录";
    const details = create("details", undefined, "quality-record");
    details.append(create("summary", "查看质控"));
    if (row.verdict) details.append(create("p", row.verdict));
    details.append(fileLinks(row, "archive", false, ["qc", "stats"]));
    return details;
  }

  function renderResults() {
    const rows = filterRows(state.results, "result-search").map(row => [
      row.pair, row.seed, row.score_failed ? "评分失败" : fixed(row.delta_g, 2),
      exponential(row.kd), fixed(row.jaccard, 3), qualityRecord(row), fileLinks(row, "archive", true, ["pose"])
    ]);
    drawRows("result-rows", rows, 7, "没有匹配的共识构象。");
  }

  function renderPairs() {
    const rows = filterRows(state.pairs, "pair-search").map(row => [
      row.pair_id, row.candidate, row.target, pairStatus[row.preparation] || row.preparation,
      pairStatus[row.admission] || row.admission, pairStatus[row.execution] || row.execution, pairStatus[row.closeout] || row.closeout
    ]);
    drawRows("pair-rows", rows, 7, "没有匹配的组合。");
  }

  function renderTasks() {
    const rows = filterRows(state.tasks, "task-search");
    const pages = Math.max(1, Math.ceil(rows.length / pageSize));
    state.taskPage = Math.min(state.taskPage, pages - 1);
    const start = state.taskPage * pageSize;
    drawRows("task-rows", rows.slice(start, start + pageSize).map(row => [
      row.pair_id, row.amp, row.protein, row.sample, row.strand, row.species
    ]), 6, "没有匹配的配对。");
    $("task-page-status").textContent = `共 ${rows.length} 条 · 第 ${state.taskPage + 1} / ${pages} 页`;
    $("previous").disabled = state.taskPage === 0;
    $("next").disabled = state.taskPage >= pages - 1;
  }

  function renderEnvironment() {
    const env = state.env;
    const badge = $("env-badge");
    badge.textContent = env ? (env.ok ? "命令可用" : "需处理") : "待检查";
    badge.dataset.tone = env ? (env.ok ? "ok" : "warn") : "";
    $("env-detail").textContent = env ? env.detail : "运行前检查 WSL 和 Repair 所需的工具。";
    updateStart();
  }

  function updateStart() {
    $("start").disabled = !state.env?.ok || !$("pair-select").value || state.submitting
      || state.jobs.some(job => active.has(job.state));
  }

  async function loadDashboard() {
    const data = await request("/api/dashboard");
    state.results = data.results;
    state.pairs = data.pairs;
    state.tasks = data.tasks;
    state.env = data.environment;
    state.token = data.token;
    $("metric-results").textContent = data.results.length;
    $("metric-scores").textContent = data.results.filter(row => row.delta_g != null).length;
    $("metric-pairs").textContent = data.pairs.length;
    const placeholder = create("option", data.choices.length ? "选择组合" : "没有可运行的组合");
    placeholder.value = "";
    $("pair-select").replaceChildren(placeholder, ...data.choices.map(pair => {
      const option = create("option", pair.replace("_", " × "));
      option.value = pair;
      return option;
    }));
    renderEnvironment();
    renderResults();
    renderPairs();
    renderTasks();
  }

  let refreshingJobs = false;
  async function refreshJobs() {
    if (refreshingJobs) return;
    refreshingJobs = true;
    try {
      state.jobs = await request("/api/jobs");
      drawRows("run-rows", state.jobs.map(job => {
        const button = create("button", "查看日志", "link-button");
        button.type = "button";
        button.addEventListener("click", async () => {
          state.job = job.id;
          try { await refreshJob(); }
          catch (error) { notice(error.message); }
        });
        return [job.pair.replace("_", " × "), new Date(job.submitted).toLocaleString(),
          statusBadge(...(jobStatus[job.state] || [job.state])), button];
      }), 4, "暂无从此工作台提交的任务。");
      updateStart();
      if (state.job) await refreshJob();
    } finally {
      refreshingJobs = false;
    }
  }

  async function refreshJob() {
    const id = state.job;
    const job = await request("/api/jobs/" + id);
    if (state.job !== id) return;
    const root = $("run-detail");
    const detailsOpen = new Set([...root.querySelectorAll("details[open]")].map(node => node.dataset.file));
    const content = [create("h2", job.pair.replace("_", " × ")), create("p", job.detail, "muted")];
    for (const row of job.results) {
      content.push(create("p", `${row.pair} · 预测 ΔG ${fixed(row.delta_g, 2)} kcal/mol`));
      content.push(fileLinks(row, job.id));
    }
    for (const log of job.logs) {
      const details = create("details");
      details.dataset.file = log.name;
      details.open = detailsOpen.has(log.name);
      details.append(create("summary", log.name), create("pre", log.text));
      content.push(details);
    }
    root.replaceChildren(...content);
    root.hidden = false;
  }

  const canvas = $("pose-canvas");
  const ctx = canvas.getContext("2d");
  const viewer = { chains: [], scale: 1, span: 1, yaw: .4, pitch: .35, drag: null, request: 0 };
  const colors = ["#70d3c4", "#f2b879", "#b3bcfa", "#f98fa9", "#c7dc7a", "#73b5ed"];

  function drawPose() {
    if (!$("pose-dialog").open) return;
    const ratio = window.devicePixelRatio || 1;
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    canvas.width = width * ratio;
    canvas.height = height * ratio;
    ctx.scale(ratio, ratio);
    const scale = Math.min(width, height) * .81 * viewer.scale / viewer.span;
    const sx = Math.sin(viewer.pitch), cx = Math.cos(viewer.pitch);
    const sy = Math.sin(viewer.yaw), cy = Math.cos(viewer.yaw);
    const project = ([x, y, z]) => {
      const rotatedZ = -x * sy + z * cy;
      return [width / 2 + (x * cy + z * sy) * scale, height / 2 - (y * cx - rotatedZ * sx) * scale];
    };
    viewer.chains.forEach((points, index) => {
      const color = colors[index % colors.length];
      ctx.strokeStyle = color;
      ctx.fillStyle = color;
      ctx.lineWidth = 1.35;
      ctx.beginPath();
      for (let i = 0; i < points.length; i++) {
        const [px, py] = project(points[i]);
        const contiguous = i > 0 && points[i].reduce((d, v, n) => d + (v - points[i - 1][n]) ** 2, 0) < 125;
        if (contiguous) ctx.lineTo(px, py);
        else ctx.moveTo(px, py);
      }
      ctx.stroke();
    });
  }

  async function showPose(row, source) {
    const dialog = $("pose-dialog");
    const sequence = ++viewer.request;
    viewer.chains = [];
    viewer.scale = 1;
    viewer.yaw = .4;
    viewer.pitch = .35;
    $("pose-title").textContent = row.pair;
    $("pose-info").textContent = row.verdict || "共识构象";
    $("pose-files").replaceChildren(fileLinks(row, source, false));
    $("viewer-note").textContent = "正在读取骨架…";
    dialog.showModal();
    drawPose();
    try {
      const data = await request(artifactUrl("/api/structure", source, row.id, "pose"));
      if (sequence !== viewer.request || !dialog.open) return;
      const chains = Object.values(data.chains);
      const points = chains.flat();
      if (!points.length) {
        $("viewer-note").textContent = "没有可预览的骨架点。可下载原始 PDB。";
        return;
      }
      const center = [0, 1, 2].map(axis => points.reduce((sum, p) => sum + p[axis], 0) / points.length);
      viewer.chains = chains.map(chain => chain.map(point => point.map((val, axis) => val - center[axis])));
      viewer.span = Math.max(1, ...viewer.chains.flat().map(point => 2 * Math.hypot(...point)));
      $("viewer-note").textContent = `${chains.length} 条链 · ${data.total} 个骨架点。拖动或用方向键旋转，滚轮缩放。`;
      drawPose();
    } catch (error) {
      $("viewer-note").textContent = error.message;
    }
  }

  canvas.addEventListener("pointerdown", event => {
    canvas.setPointerCapture(event.pointerId);
    viewer.drag = [event.clientX, event.clientY];
  });
  canvas.addEventListener("pointermove", event => {
    if (!viewer.drag) return;
    viewer.yaw += (event.clientX - viewer.drag[0]) * .012;
    viewer.pitch += (event.clientY - viewer.drag[1]) * .012;
    viewer.drag = [event.clientX, event.clientY];
    drawPose();
  });
  canvas.addEventListener("lostpointercapture", () => { viewer.drag = null; });
  canvas.addEventListener("wheel", event => {
    event.preventDefault();
    viewer.scale = Math.min(4, Math.max(.35, viewer.scale * (event.deltaY < 0 ? 1.13 : .88)));
    drawPose();
  }, { passive: false });
  canvas.addEventListener("keydown", event => {
    const turns = { ArrowUp: [0, -.15], ArrowDown: [0, .15], ArrowLeft: [-.15, 0], ArrowRight: [.15, 0] };
    if (!turns[event.key]) return;
    event.preventDefault();
    viewer.yaw += turns[event.key][0];
    viewer.pitch += turns[event.key][1];
    drawPose();
  });
  window.addEventListener("resize", drawPose);

  $("result-search").addEventListener("input", renderResults);
  $("pair-search").addEventListener("input", renderPairs);
  $("task-search").addEventListener("input", () => { state.taskPage = 0; renderTasks(); });
  $("previous").addEventListener("click", () => { state.taskPage--; renderTasks(); });
  $("next").addEventListener("click", () => { state.taskPage++; renderTasks(); });
  $("pair-select").addEventListener("change", updateStart);
  $("refresh").addEventListener("click", () => refreshJobs().catch(error => notice(error.message)));
  $("check").addEventListener("click", async () => {
    notice();
    $("check").disabled = true;
    $("env-badge").textContent = "检查中";
    $("env-badge").dataset.tone = "busy";
    try { state.env = await request("/api/environment", {}); }
    catch (error) { notice(error.message); }
    finally { $("check").disabled = false; renderEnvironment(); }
  });
  $("start-form").addEventListener("submit", async event => {
    event.preventDefault();
    notice();
    state.submitting = true;
    updateStart();
    try {
      const job = await request("/api/jobs", { pair: $("pair-select").value });
      state.jobs.unshift(job);
      state.job = job.id;
      await refreshJobs();
    } catch (error) {
      notice(error.message);
    } finally {
      state.submitting = false;
      updateStart();
    }
  });
  loadDashboard().catch(error => notice(error.message));
  const timer = setInterval(() => {
    if (selected === "runs") refreshJobs().catch(error => notice(error.message));
  }, 4000);
  return {navigate, async refresh() {
    await loadDashboard();
    if(selected==="runs")await refreshJobs();
  }, dispose() {
    clearInterval(timer);
    window.removeEventListener("resize", drawPose);
    if ($("pose-dialog").open) $("pose-dialog").close();
  }};
}
