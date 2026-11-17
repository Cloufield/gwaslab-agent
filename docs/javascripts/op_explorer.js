// Feature explorer (docs/reference/explorer.md): search, filters and a detail card over the
// static topic tree that `gwaslab dev docs` writes into the page. Data: explorer.json.
(function () {
  "use strict";

  const INPUTS = { sumstats: "one study", multi: "multi-study", none: "no input" };
  const OWNER = {
    sumstats: "ss = gl.load(path, fmt=...)",
    multi: "ms = gl.load_multi([path1, path2], fmt=...)",
  };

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

  function chips(values, cls) {
    return el("div", { class: "opx-chips" }, values.map((v) => el("code", { class: cls || "", text: v })));
  }

  function codeLine(text) {
    const btn = el("button", { class: "opx-copy", type: "button", title: "Copy", "aria-label": "Copy" });
    btn.textContent = "Copy";
    btn.addEventListener("click", () => {
      if (navigator.clipboard) navigator.clipboard.writeText(text).then(() => {
        btn.textContent = "Copied";
        setTimeout(() => (btn.textContent = "Copy"), 1200);
      });
    });
    return el("div", { class: "opx-code" }, [el("code", { text: text }), btn]);
  }

  function init(root, data) {
    const ops = new Map(data.ops.map((o) => [o.id, o]));
    const tree = root.querySelector(".opx-tree");
    const items = Array.from(root.querySelectorAll(".opx-op"));
    const topics = Array.from(root.querySelectorAll(".opx-topic"));
    const state = { q: "", input: "all", tool: false, network: false, selected: null };

    // ---- toolbar
    const search = el("input", { type: "search", class: "opx-search", placeholder: "Search ops: clump, ldsc, manhattan, rsid", "aria-label": "Search ops" });
    const inputButtons = Object.entries({ all: "All", sumstats: "One study", multi: "Multi-study", none: "No input" })
      .map(([k, label]) => el("button", { type: "button", class: "opx-chip" + (k === "all" ? " on" : ""), "data-input": k, text: label }));
    const toolBox = el("label", { class: "opx-check" }, [el("input", { type: "checkbox" }), " needs an external tool"]);
    const netBox = el("label", { class: "opx-check" }, [el("input", { type: "checkbox" }), " needs network"]);
    const count = el("span", { class: "opx-counter" });
    const expand = el("button", { type: "button", class: "opx-link", text: "Expand all" });
    const collapse = el("button", { type: "button", class: "opx-link", text: "Collapse all" });
    const toolbar = el("div", { class: "opx-toolbar" }, [
      search,
      el("div", { class: "opx-filters" }, [...inputButtons, toolBox, netBox]),
      el("div", { class: "opx-meta" }, [count, expand, collapse]),
    ]);
    const card = el("aside", { class: "opx-card", "aria-live": "polite" });
    const body = el("div", { class: "opx-body" });
    root.insertBefore(toolbar, tree);
    root.insertBefore(body, tree);
    body.append(tree, card);
    root.classList.add("opx-ready");

    // ---- filtering
    function matches(li) {
      const o = ops.get(li.dataset.op);
      if (!o) return false;
      if (state.input !== "all" && o.input !== state.input) return false;
      const flags = li.dataset.flags.split(" ");
      if (state.tool && !flags.includes("tool")) return false;
      if (state.network && !flags.includes("network")) return false;
      if (!state.q) return true;
      const hay = [o.id, o.summary, o.module, o.cli, o.requires.join(" ")].join(" ").toLowerCase();
      return state.q.split(/\s+/).every((w) => hay.includes(w));
    }

    function apply() {
      const filtering = state.q || state.input !== "all" || state.tool || state.network;
      const shown = new Set();
      items.forEach((li) => {
        const ok = matches(li);
        li.hidden = !ok;
        if (ok) shown.add(li.dataset.op);
      });
      // innermost topics first, so a parent sees its children's counts
      topics.slice().reverse().forEach((d) => {
        const own = d.querySelectorAll(":scope > ul > .opx-op:not(.opx-also):not([hidden])").length;
        const kids = Array.from(d.querySelectorAll(":scope > .opx-topic")).reduce((n, c) => n + Number(c.dataset.visible || 0), 0);
        const alsoVisible = d.querySelectorAll(":scope > ul > .opx-also:not([hidden])").length;
        d.dataset.visible = own + kids;
        d.hidden = own + kids + alsoVisible === 0;
        d.querySelector(":scope > summary .opx-count").textContent = own + kids;
        if (filtering) d.open = !d.hidden;
      });
      count.textContent = `${shown.size} of ${ops.size} ops`;
    }

    // ---- detail card
    function emptyCard() {
      card.replaceChildren(el("p", { class: "opx-hint", text: "Pick an op to see how to call it, what it needs and what it requires." }));
    }

    function show(id, push) {
      const o = ops.get(id);
      if (!o) return emptyCard();
      state.selected = id;
      items.forEach((li) => li.classList.toggle("opx-selected", li.dataset.op === id));
      const head = el("div", { class: "opx-card-head" }, [
        el("code", { class: "opx-card-id", text: o.id }),
        el("span", { class: "opx-tag", text: INPUTS[o.input] + (o.n_inputs ? ` (${o.n_inputs})` : "") }),
      ]);
      const parts = [head, el("p", { class: "opx-card-sum", text: o.summary })];
      parts.push(el("div", { class: "opx-label", text: "Python" }));
      if (OWNER[o.input]) parts.push(codeLine(OWNER[o.input]));
      parts.push(codeLine(o.python));
      parts.push(el("div", { class: "opx-label", text: "Command line" }));
      parts.push(codeLine(o.cli + (o.input === "none" ? "" : " --in sumstats.gsf") + " --out result"));
      parts.push(el("div", { class: "opx-label", text: "Returns" }), el("p", { class: "opx-plain", text: o.output }));
      if (o.needs.length) parts.push(el("div", { class: "opx-label", text: "Needs columns" }), chips(o.needs));
      if (o.produces.length) parts.push(el("div", { class: "opx-label", text: "Adds or rewrites" }), chips(o.produces));
      if (o.requires.length) parts.push(el("div", { class: "opx-label", text: "Requires" }), chips(o.requires, "opx-req"));
      if (o.params.length) {
        parts.push(el("div", { class: "opx-label", text: `Parameters (${o.params.length})` }));
        parts.push(chips(o.params.map((p) => p.name + (p.required ? " *" : ""))));
      }
      const links = el("p", { class: "opx-links" }, [
        el("a", { href: o.cli_ref, text: "Parameters and usage" }),
        " · defined in ",
        el("a", { href: "../modules/", text: o.module }),
      ]);
      parts.push(links);
      card.replaceChildren(...parts);
      if (push) history.replaceState(null, "", "#op=" + id);
      if (window.matchMedia("(max-width: 59.9375em)").matches) card.scrollIntoView({ behavior: "smooth", block: "start" });
    }

    // ---- events
    search.addEventListener("input", () => { state.q = search.value.trim().toLowerCase(); apply(); });
    inputButtons.forEach((b) => b.addEventListener("click", () => {
      state.input = b.dataset.input;
      inputButtons.forEach((x) => x.classList.toggle("on", x === b));
      apply();
    }));
    toolBox.querySelector("input").addEventListener("change", (e) => { state.tool = e.target.checked; apply(); });
    netBox.querySelector("input").addEventListener("change", (e) => { state.network = e.target.checked; apply(); });
    expand.addEventListener("click", () => topics.forEach((d) => { if (!d.hidden) d.open = true; }));
    collapse.addEventListener("click", () => topics.forEach((d) => { d.open = false; }));
    items.forEach((li) => li.querySelector("a").addEventListener("click", (e) => {
      if (e.metaKey || e.ctrlKey || e.shiftKey || e.button !== 0) return; // new tab: follow the link
      e.preventDefault();
      show(li.dataset.op, true);
    }));

    // ---- initial state: #op=<id> opens and selects that op
    apply();
    const m = location.hash.match(/^#op=([\w.]+)$/);
    if (m && ops.has(m[1])) {
      const li = items.find((x) => x.dataset.op === m[1] && !x.classList.contains("opx-also"));
      for (let d = li && li.closest(".opx-topic"); d; d = d.parentElement.closest(".opx-topic")) d.open = true;
      show(m[1], false);
      if (li) li.scrollIntoView({ block: "center" });
    } else {
      emptyCard();
    }
  }

  function boot() {
    const root = document.getElementById("op-explorer");
    if (!root || root.classList.contains("opx-ready")) return;
    fetch(root.dataset.json)
      .then((r) => r.json())
      .then((data) => init(root, data))
      .catch((err) => console.warn("op explorer: could not load data", err));
  }

  if (typeof document$ !== "undefined") document$.subscribe(boot); // Material instant navigation
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
