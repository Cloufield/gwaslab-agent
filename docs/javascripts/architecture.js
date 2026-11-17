// Architecture overview (docs/reference/architecture.md): layers L5→L0 as bands of package bricks
// (width = lines of code), imports drawn on demand, a side panel for packages and modules, and a
// task (topic) highlight, then the one-step lifecycle. Data: architecture.json, written by `gwaslab dev docs`.
(function () {
  "use strict";

  const SVGNS = "http://www.w3.org/2000/svg";
  const LAYERS = ["L5", "L4", "L3", "L2", "L1", "L0"];
  const QUIET = new Set(["gwaslab.common"]); // used by everything: not lit by task highlight

  function el(tag, attrs, children) {
    const node = document.createElement(tag);
    Object.entries(attrs || {}).forEach(([k, v]) => {
      if (k === "text") node.textContent = v;
      else if (k === "class") node.className = v;
      else node.setAttribute(k, v);
    });
    (children || []).forEach((c) => node.append(c));
    return node;
  }
  const short = (name, pkg) => (name === pkg ? "(package)" : name.startsWith(pkg + ".") ? name.slice(pkg.length + 1) : name);
  const kfmt = (n) => (n >= 1000 ? (n / 1000).toFixed(1) + "k" : String(n));

  function init(root, data) {
    const pkgs = new Map(data.packages.map((p) => [p.id, p]));
    const mods = new Map(data.modules.map((m) => [m.name, m]));
    const imports = new Map(), importedBy = new Map();
    data.module_imports.forEach(([a, b]) => {
      (imports.get(a) || imports.set(a, []).get(a)).push(b);
      (importedBy.get(b) || importedBy.set(b, []).get(b)).push(a);
    });
    const topics = Array.from(new Set(data.modules.flatMap((m) => m.ops.flatMap((o) => o.topics)))).sort();
    const state = { pkg: null, mod: null, topic: "", all: false, upward: false };

    // ---------- layout
    const toolbar = el("div", { class: "arx-toolbar" });
    const topicSel = el("select", { class: "arx-select", "aria-label": "Highlight a task" },
      [el("option", { value: "", text: "Highlight a task: none" }), ...topics.map((t) => el("option", { value: t, text: t }))]);
    const allBox = el("label", { class: "arx-check" }, [el("input", { type: "checkbox" }), " show all imports"]);
    const upCount = data.package_imports.filter((e) => e.upward).length;
    const upBadge = el("button", { type: "button", class: "arx-badge " + (upCount ? "bad" : "good"),
      text: upCount ? `${upCount} upward imports` : "0 upward imports" });
    toolbar.append(topicSel, allBox, upBadge);

    const diagram = el("div", { class: "arx-diagram" });
    const svg = document.createElementNS(SVGNS, "svg");
    svg.setAttribute("class", "arx-edges");
    svg.innerHTML = ["uses", "usedby", "up", "all"].map((k) =>
      `<marker id="arx-m-${k}" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L8,4 L0,8 z" class="arx-mk-${k}"/></marker>`).join("");
    const entry = el("div", { class: "arx-entry" }, data.entry_points.map((e) => {
      const b = el("button", { type: "button", class: "arx-entry-box", title: e.detail },
        [el("strong", { text: e.title }), el("span", { text: e.detail })]);
      b.addEventListener("mouseenter", () => flash(e.packages));
      b.addEventListener("mouseleave", () => flash(null));
      b.addEventListener("focus", () => flash(e.packages));
      b.addEventListener("blur", () => flash(null));
      return b;
    }));
    diagram.append(svg, entry);
    const bricks = new Map();
    const layerTitle = Object.fromEntries(data.layers.map((l) => [l.id, l.title]));
    LAYERS.forEach((layer) => {
      const row = el("div", { class: "arx-row" });
      data.packages.filter((p) => p.layer === layer).sort((a, b) => a.rank - b.rank).forEach((p) => {
        const b = el("button", { type: "button", class: "arx-brick", "data-pkg": p.id }, [
          el("strong", { text: p.id.replace(/^gwaslab\./, ""), title: p.id }),
          el("span", { text: `${p.modules} modules · ${kfmt(p.lines)} lines` + (p.ops ? ` · ${p.ops} ops` : "") }),
        ]);
        b.style.flexGrow = Math.max(p.lines, 3500); // small packages stay readable
        b.addEventListener("click", () => selectPkg(state.pkg === p.id && !state.mod ? null : p.id));
        bricks.set(p.id, b);
        row.append(b);
      });
      diagram.append(el("div", { class: "arx-band" }, [
        el("div", { class: "arx-layer" }, [el("strong", { text: layer }), el("span", { text: layerTitle[layer] })]), row]));
    });
    const panel = el("aside", { class: "arx-panel", "aria-live": "polite" });
    const legend = el("div", { class: "arx-legend" }, [
      el("span", {}, [el("i", { class: "sw sel" }), "selected"]),
      el("span", {}, [el("i", { class: "sw uses" }), "imports (depends on)"]),
      el("span", {}, [el("i", { class: "sw usedby" }), "imported by"]),
      el("span", {}, [el("i", { class: "sw t0" }), "task: defines ops"]),
      el("span", {}, [el("i", { class: "sw t1" }), "task: implementation"]),
      el("span", { text: "brick width = lines of code" }),
    ]);
    const static_ = root.querySelector(".arx-static");
    root.append(glance(), toolbar, el("div", { class: "arx-body" }, [el("div", { class: "arx-main" }, [diagram, legend]), panel]));
    if (static_) static_.remove();
    root.classList.add("arx-ready");

    // ---------- highlighting
    function pkgEdges(id) {
      return data.package_imports.filter((e) => e.from === id || e.to === id);
    }

    // edges of the current focus: the selected module's own imports, else its package's
    function focusEdges() {
      if (!state.mod) return state.pkg ? pkgEdges(state.pkg) : [];
      const home = mods.get(state.mod).package, agg = new Map();
      const bump = (from, to) => {
        if (from === to) return;
        const k = from + ">" + to;
        agg.set(k, (agg.get(k) || 0) + 1);
      };
      (imports.get(state.mod) || []).forEach((x) => bump(home, mods.get(x).package));
      (importedBy.get(state.mod) || []).forEach((x) => bump(mods.get(x).package, home));
      return Array.from(agg.entries()).map(([k, count]) => {
        const [from, to] = k.split(">");
        return { from, to, count, upward: data.package_imports.some((e) => e.from === from && e.to === to && e.upward) };
      });
    }

    // t0: modules defining the task's ops; t1: modules those ops import in their body;
    // t2: what t1 imports from other packages above L0
    function topicSets(topic) {
      const t0 = new Set(), t1 = new Set(), t2 = new Set();
      data.modules.forEach((m) => m.ops.forEach((o) => {
        if (!o.topics.includes(topic)) return;
        t0.add(m.name);
        o.imports.forEach((x) => { if (mods.has(x) && !QUIET.has(mods.get(x).package)) t1.add(x); });
      }));
      t0.forEach((x) => t1.delete(x));
      t1.forEach((x) => (imports.get(x) || []).forEach((y) => {
        const py = mods.get(y).package;
        if (py !== mods.get(x).package && pkgs.get(py).layer !== "L0" && !t0.has(y) && !t1.has(y)) t2.add(y);
      }));
      return { t0, t1, t2 };
    }

    function paint() {
      const uses = new Set(), usedby = new Set();
      if (state.pkg) focusEdges().forEach((e) => (e.from === state.pkg ? uses.add(e.to) : usedby.add(e.from)));
      let t0p = new Set(), t1p = new Set();
      if (state.topic) {
        const { t0, t1, t2 } = topicSets(state.topic);
        t0.forEach((m) => t0p.add(mods.get(m).package));
        [...t1, ...t2].forEach((m) => { const p = mods.get(m).package; if (!t0p.has(p)) t1p.add(p); });
      }
      bricks.forEach((b, id) => {
        b.className = "arx-brick";
        if (state.pkg) b.classList.add(id === state.pkg ? "sel" : uses.has(id) ? "uses" : usedby.has(id) ? "usedby" : "dim");
        else if (state.topic) b.classList.add(t0p.has(id) ? "t0" : t1p.has(id) ? "t1" : "dim");
        if (state.upward && data.package_imports.some((e) => e.upward && (e.from === id || e.to === id))) b.classList.add("up");
      });
      drawEdges();
    }

    function flash(ids) {
      if (state.pkg || state.topic) return;
      bricks.forEach((b, id) => b.classList.toggle("dim", !!ids && !ids.includes(id)));
    }

    function drawEdges() {
      Array.from(svg.querySelectorAll("path.arx-edge")).forEach((p) => p.remove());
      const box = diagram.getBoundingClientRect();
      svg.setAttribute("viewBox", `0 0 ${box.width} ${box.height}`);
      let list = [];
      if (state.pkg) list = focusEdges().map((e) => [e, e.upward ? "up" : e.from === state.pkg ? "uses" : "usedby"]);
      else if (state.all) list = data.package_imports.map((e) => [e, e.upward ? "up" : "all"]);
      else if (state.upward) list = data.package_imports.filter((e) => e.upward).map((e) => [e, "up"]);
      list.forEach(([e, kind]) => {
        const a = bricks.get(e.from), b = bricks.get(e.to);
        if (!a || !b) return;
        const ra = a.getBoundingClientRect(), rb = b.getBoundingClientRect();
        const ax = ra.left + ra.width / 2 - box.left, bx = rb.left + rb.width / 2 - box.left;
        let d;
        if (rb.top >= ra.bottom - 1) {          // target in a lower band
          const y1 = ra.bottom - box.top, y2 = rb.top - box.top, my = (y1 + y2) / 2;
          d = `M${ax},${y1} C${ax},${my} ${bx},${my} ${bx},${y2 - 2}`;
        } else if (rb.bottom <= ra.top + 1) {   // target in a higher band (upward)
          const y1 = ra.top - box.top, y2 = rb.bottom - box.top, my = (y1 + y2) / 2;
          d = `M${ax},${y1} C${ax},${my} ${bx},${my} ${bx},${y2 + 2}`;
        } else {                                 // same band: arc under the bricks
          const y = ra.bottom - box.top;
          d = `M${ax},${y} C${ax},${y + 22} ${bx},${y + 22} ${bx},${y + 2}`;
        }
        const path = document.createElementNS(SVGNS, "path");
        path.setAttribute("d", d);
        path.setAttribute("class", `arx-edge arx-edge-${kind}`);
        path.setAttribute("stroke-width", (0.8 + Math.log2(1 + e.count) * (kind === "all" ? 0.35 : 0.6)).toFixed(2));
        path.setAttribute("marker-end", `url(#arx-m-${kind})`);
        const title = document.createElementNS(SVGNS, "title");
        title.textContent = `${e.from} → ${e.to}: ${e.count} imports`;
        path.append(title);
        svg.append(path);
      });
    }

    // ---------- panel
    function chipList(items, onPick) {
      if (!items.length) return el("p", { class: "arx-muted", text: "none" });
      return el("div", { class: "arx-chips" }, items.map(([id, label]) => {
        const c = el("button", { type: "button", class: "arx-chip", text: label });
        c.addEventListener("click", () => onPick(id));
        return c;
      }));
    }

    function glance() {
      const nOps = data.modules.reduce((n, m) => n + m.ops.length, 0);
      const lines = data.packages.reduce((n, p) => n + p.lines, 0);
      return el("section", { class: "arx-glance" }, [
        el("h3", { class: "arx-h", text: "GWASLab at a glance" }),
        el("div", { class: "arx-stats" }, [
          ["layers", data.layers.length], ["packages", data.packages.length], ["modules", data.modules.length],
          ["lines", kfmt(lines)], ["ops", nOps], ["imports", data.module_imports.length]].map(([k, v]) =>
          el("div", {}, [el("strong", { text: String(v) }), el("span", { text: k })]))),
      ]);
    }

    function overview() {
      panel.replaceChildren(
        el("h3", { class: "arx-h", text: "Explore" }),
        el("p", { class: "arx-muted", text: "Every arrow points down: a package imports only from layers below it. Select a package for its imports, importers and modules; choose a task to see which packages implement it; hover an entry point to see where it enters." }),
      );
    }

    function showPkg(id) {
      const p = pkgs.get(id);
      const edges = pkgEdges(id).sort((a, b) => b.count - a.count);
      const ms = data.modules.filter((m) => m.package === id).sort((a, b) => a.name.localeCompare(b.name));
      const list = el("ul", { class: "arx-mods" }, ms.map((m) => {
        const li = el("li", {}, [
          el("button", { type: "button", class: "arx-modname", text: short(m.name, id) }),
          el("span", { class: "arx-modmeta", text: `${m.lines} lines` + (m.ops.length ? ` · ${m.ops.length} ops` : "") }),
          el("div", { class: "arx-modsum", text: m.summary || "" }),
        ]);
        li.querySelector("button").addEventListener("click", () => selectMod(m.name));
        return li;
      }));
      panel.replaceChildren(
        el("div", { class: "arx-head" }, [el("code", { class: "arx-title", text: id }), el("span", { class: "arx-tag", text: `${p.layer} · ${p.modules} modules · ${kfmt(p.lines)} lines` })]),
        el("p", { class: "arx-sum", text: p.summary }),
        el("div", { class: "arx-label", text: "Imports" }),
        chipList(edges.filter((e) => e.from === id).map((e) => [e.to, `${e.to} ${e.count}`]), selectPkg),
        el("div", { class: "arx-label", text: "Imported by" }),
        chipList(edges.filter((e) => e.to === id).map((e) => [e.from, `${e.from} ${e.count}`]), selectPkg),
        el("div", { class: "arx-label", text: `Modules (${ms.length})` }),
        list,
      );
    }

    function showMod(name) {
      const m = mods.get(name);
      const back = el("button", { type: "button", class: "arx-back", text: "← " + m.package });
      back.addEventListener("click", () => selectPkg(m.package));
      const grouped = (names) => names.slice().sort().map((n) => [n, n]);
      const parts = [
        back,
        el("div", { class: "arx-head" }, [el("code", { class: "arx-title", text: name }), el("span", { class: "arx-tag", text: `${m.lines} lines` })]),
        el("p", { class: "arx-sum", text: m.summary || "" }),
      ];
      if (m.ops.length) {
        parts.push(el("div", { class: "arx-label", text: `Ops (${m.ops.length})` }));
        parts.push(el("div", { class: "arx-chips" }, m.ops.map((o) =>
          el("a", { class: "arx-chip", href: `../explorer/#op=${o.id}`, text: o.id }))));
      }
      parts.push(el("div", { class: "arx-label", text: "Imports" }), chipList(grouped(imports.get(name) || []), selectMod));
      parts.push(el("div", { class: "arx-label", text: "Imported by" }), chipList(grouped(importedBy.get(name) || []), selectMod));
      panel.replaceChildren(...parts);
    }

    function showTopic(topic) {
      const { t0, t1, t2 } = topicSets(topic);
      const byPkg = (set) => {
        const g = new Map();
        set.forEach((m) => { const p = mods.get(m).package; (g.get(p) || g.set(p, []).get(p)).push(m); });
        return Array.from(g.entries()).sort((a, b) => pkgs.get(a[0]).rank - pkgs.get(b[0]).rank);
      };
      const block = (title, set) => [el("div", { class: "arx-label", text: title }),
        ...byPkg(set).map(([p, ms]) => el("div", { class: "arx-group" }, [el("code", { text: p }),
          chipList(ms.sort().map((m) => [m, short(m, p)]), selectMod)]))];
      panel.replaceChildren(
        el("div", { class: "arx-head" }, [el("code", { class: "arx-title", text: topic }),
          el("a", { class: "arx-tag", href: "../explorer/", text: "feature explorer" })]),
        el("p", { class: "arx-muted", text: "Where the task's ops are defined, the modules those ops call, and what those modules use from other packages (L0 left out)." }),
        ...block(`Defines ops (${t0.size})`, t0), ...block(`Implementation (${t1.size})`, t1),
        ...(t2.size ? block(`Uses from other packages (${t2.size})`, t2) : []));
    }

    // ---------- selection and URL
    function setHash() {
      const h = state.mod ? `mod=${state.mod}` : state.pkg ? `pkg=${state.pkg}` : state.topic ? `topic=${state.topic}` : "";
      history.replaceState(null, "", h ? "#" + h : location.pathname + location.search);
    }
    function selectPkg(id) {
      state.pkg = id; state.mod = null;
      if (id) { state.topic = ""; topicSel.value = ""; }
      paint(); id ? showPkg(id) : state.topic ? showTopic(state.topic) : overview(); setHash();
    }
    function selectMod(name) {
      const m = mods.get(name);
      if (!m) return;
      state.pkg = m.package; state.mod = name; state.topic = ""; topicSel.value = "";
      paint(); showMod(name); setHash();
    }
    topicSel.addEventListener("change", () => {
      state.topic = topicSel.value; state.pkg = null; state.mod = null;
      paint(); state.topic ? showTopic(state.topic) : overview(); setHash();
    });
    allBox.querySelector("input").addEventListener("change", (e) => { state.all = e.target.checked; drawEdges(); });
    upBadge.addEventListener("click", () => { state.upward = !state.upward; upBadge.classList.toggle("on", state.upward); paint(); });
    new ResizeObserver(drawEdges).observe(diagram);

    function fromHash() {
      const m = location.hash.match(/^#(pkg|mod|topic)=([\w.]+)$/);
      if (m && m[1] === "pkg" && pkgs.has(m[2])) selectPkg(m[2]);
      else if (m && m[1] === "mod" && mods.has(m[2])) selectMod(m[2]);
      else if (m && m[1] === "topic" && topics.includes(m[2])) { topicSel.value = m[2]; topicSel.dispatchEvent(new Event("change")); }
      else { state.pkg = state.mod = null; state.topic = ""; topicSel.value = ""; paint(); overview(); }
    }
    window.addEventListener("hashchange", fromHash);
    fromHash();
  }

  // text with `code` spans → nodes
  function rich(tag, cls, text) {
    const node = el(tag, cls ? { class: cls } : {});
    String(text || "").split("`").forEach((part, i) => node.append(i % 2 ? el("code", { text: part }) : part));
    return node;
  }

  // One step (data.step): stages as bricks in a row, log and meta as lanes under them, then the
  // three kinds of check and the rules. Below 60em each stage stacks with its own lane cells.
  function initStep(root, step) {
    const n = step.stages.length;
    const flow = el("div", { class: "arx-flow" });
    flow.style.setProperty("--arx-n", n);
    flow.append(el("div", { class: "arx-layer arx-lane-head" }, [el("strong", { text: "Step" }), el("span", { text: "@op" })]));
    step.stages.forEach((st, i) => {
      const card = el("div", { class: "arx-brick arx-stage" }, [
        el("strong", { text: `${i + 1} · ${st.title}` }), rich("span", "", st.by)]);
      if (st.detail) card.append(rich("span", "arx-stage-detail", st.detail));
      card.style.setProperty("--m", i * 3);
      flow.append(card);
    });
    step.lanes.forEach((lane, li) => {
      flow.append(el("div", { class: "arx-layer arx-lane-head" }, [el("strong", { text: lane.title }), el("span", { text: lane.detail })]));
      step.stages.forEach((st, i) => {
        const text = st[lane.id];
        const cell = el("div", { class: `arx-cell arx-cell-${lane.id}` + (text ? "" : " empty") }, [
          el("span", { class: "arx-cell-tag", text: lane.title }), rich("span", "", text || "—")]);
        cell.style.setProperty("--m", i * 3 + li + 1);
        flow.append(cell);
      });
    });

    const checks = el("div", { class: "arx-checks" }, step.checks.map((c) =>
      el("div", { class: `arx-brick arx-checkcard ${c.tone}` }, [
        el("strong", { text: c.kind }),
        rich("p", "arx-check-ex", c.example),
        el("dl", {}, [el("dt", { text: "Home" }), el("dd", {}, [rich("span", "", c.home)]),
          el("dt", { text: "On failure" }), el("dd", { text: c.failure })]),
      ])));

    const rules = el("ul", { class: "arx-rules" }, step.rules.map((r) => el("li", {}, [rich("span", "", r)])));

    root.querySelectorAll(".arx-static").forEach((t) => t.remove());
    root.append(
      rich("p", "arx-intro", step.intro),
      el("div", { class: "arx-label", text: "One op call, left to right" }), flow,
      el("div", { class: "arx-label", text: "Three kinds of check" }), checks,
      el("div", { class: "arx-label", text: "Rules" }), rules);
    root.classList.add("arx-ready");
  }

  function boot() {
    const root = document.getElementById("architecture");
    const stepRoot = document.getElementById("arx-step");
    if (!root || root.classList.contains("arx-ready")) return;
    fetch(root.dataset.json)
      .then((r) => r.json())
      .then((data) => {
        init(root, data);
        if (stepRoot && data.step && !stepRoot.classList.contains("arx-ready")) initStep(stepRoot, data.step);
      })
      .catch((err) => console.warn("architecture: could not load data", err));
  }

  if (typeof document$ !== "undefined") document$.subscribe(boot);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
