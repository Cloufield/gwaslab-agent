// Feature explorer (docs/reference/explorer.md): search, filters and a detail card over the
// static topic tree that `gwaslab-agent dev docs` writes into the page. Data: explorer.json.
(function () {
  "use strict";

  const INPUTS = { sumstats: "one study", multi: "multi-study", none: "no input" };
  const OWNER = {
    sumstats: "ss = gl.load(path, fmt=...)",
    multi: "ms = gl.load_multi([path1, path2], fmt=...)",
  };

  function searchOps(data, query, topic, input) {
    const phrase = query.normalize("NFKC").toLowerCase().replace(/[\s._-]+/g, " ").trim();
    const terms = phrase ? phrase.split(" ") : [];
    const children = data.topics.find((entry) => entry.id === topic)?.children;
    const leaves = children?.length ? children.map((child) => child.id) : [topic];
    return data.ops.filter((op) =>
      (!input || input === op.input) &&
      (!topic || leaves.includes(op.topic) || leaves.includes(op.see_also)) &&
      terms.every((term) => op.search_text.includes(term))
    ).sort((a, b) =>
      Number(b.search_names.includes(phrase)) - Number(a.search_names.includes(phrase)) ||
      (a.id < b.id ? -1 : a.id > b.id ? 1 : 0)
    );
  }

  if (typeof module !== "undefined" && module.exports) {
    module.exports = { searchOps };
    return;
  }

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
    const state = { q: "", input: null, topic: null, tool: false, network: false, selected: null };

    // ---- toolbar
    const search = el("input", { type: "search", class: "opx-search", placeholder: "Search operations", "aria-label": "Search operations" });
    const inputButtons = Object.entries({ all: "All", sumstats: "One study", multi: "Multi-study", none: "No input" })
      .map(([k, label]) => el("button", { type: "button", class: "opx-chip" + (k === "all" ? " on" : ""), "data-input": k, text: label }));
    const topicChoices = data.topics.flatMap((topic) => [topic, ...(topic.children || [])]);
    const topicFilter = el("select", { class: "opx-topic-filter", "aria-label": "Filter by task" }, [
      el("option", { value: "", text: "All tasks" }),
      ...topicChoices.map((topic) => el("option", { value: topic.id, text: topic.title })),
    ]);
    const toolBox = el("label", { class: "opx-check" }, [el("input", { type: "checkbox" }), " needs an external tool"]);
    const netBox = el("label", { class: "opx-check" }, [el("input", { type: "checkbox" }), " needs network"]);
    const count = el("span", { class: "opx-counter", "aria-live": "polite" });
    const expand = el("button", { type: "button", class: "opx-link", text: "Expand all" });
    const collapse = el("button", { type: "button", class: "opx-link", text: "Collapse all" });
    const toolbar = el("div", { class: "opx-toolbar" }, [
      search,
      el("div", { class: "opx-filters" }, [topicFilter, ...inputButtons, toolBox, netBox]),
      el("div", { class: "opx-meta" }, [count, expand, collapse]),
    ]);
    const card = el("aside", { class: "opx-card", "aria-live": "polite" });
    const results = el("ul", { class: "opx-results", "aria-label": "Matching operations" });
    const body = el("div", { class: "opx-body" });
    root.insertBefore(toolbar, tree);
    root.insertBefore(body, tree);
    body.append(el("div", {}, [tree, results]), card);
    root.classList.add("opx-ready");

    // ---- filtering
    function apply() {
      const filtering = Boolean(state.q || state.input || state.topic || state.tool || state.network);
      tree.hidden = filtering;
      results.hidden = !filtering;
      expand.hidden = collapse.hidden = filtering;
      if (!filtering) {
        count.textContent = ops.size + " operations";
        return;
      }
      const found = searchOps(data, state.q, state.topic, state.input).filter((op) =>
        (!state.tool || op.requires.some((req) => req.startsWith("tool:"))) &&
        (!state.network || op.requires.includes("network"))
      );
      results.replaceChildren(...found.map((op) => {
        const link = el("a", { href: "../../" + op.links.reference }, [el("code", { text: op.id })]);
        link.addEventListener("click", (event) => select(event, op.id));
        const cls = "opx-op" + (state.selected === op.id ? " opx-selected" : "");
        return el("li", { class: cls, "data-op": op.id }, [link, el("span", { class: "opx-sum", text: op.summary })]);
      }));
      count.textContent = found.length + " of " + ops.size + " operations";
      if (state.selected && !found.some((op) => op.id === state.selected)) emptyCard();
    }

    // ---- detail card
    function emptyCard() {
      state.selected = null;
      card.replaceChildren(el("p", { class: "opx-hint", text: "Pick an op to see how to call it, what it needs and what it requires." }));
    }

    function show(id, push) {
      const o = ops.get(id);
      if (!o) return emptyCard();
      state.selected = id;
      root.querySelectorAll(".opx-op").forEach((li) => li.classList.toggle("opx-selected", li.dataset.op === id));
      const head = el("div", { class: "opx-card-head" }, [
        el("code", { class: "opx-card-id", text: o.id }),
        el("span", { class: "opx-tag", text: INPUTS[o.input] + (o.n_inputs ? ` (${o.n_inputs})` : "") }),
      ]);
      const parts = [head, el("p", { class: "opx-card-sum", text: o.summary })];
      parts.push(el("div", { class: "opx-label", text: "Python" }));
      parts.push(codeLine([o.python.import, OWNER[o.input], o.python.example].filter(Boolean).join("\n")));
      parts.push(el("div", { class: "opx-label", text: "Command line" }));
      parts.push(codeLine(o.cli.example));
      if (o.cli.input_formats.includes("raw")) {
        parts.push(el("p", { class: "opx-plain", text: "Accepts raw summary statistics or GSF." }));
        parts.push(chips(o.cli.input_options.map((option) => option.flag)));
      }
      parts.push(el("div", { class: "opx-label", text: "Returns" }), el("p", { class: "opx-plain", text: o.output }));
      if (o.needs.length) parts.push(el("div", { class: "opx-label", text: "Needs columns" }), chips(o.needs));
      if (o.produces.length) parts.push(el("div", { class: "opx-label", text: "Adds or rewrites" }), chips(o.produces));
      if (o.requires.length) parts.push(el("div", { class: "opx-label", text: "Requires" }), chips(o.requires, "opx-req"));
      if (o.params.length) {
        parts.push(el("div", { class: "opx-label", text: `Parameters (${o.params.length})` }));
        parts.push(chips(o.params.map((p) => p.name + (p.required ? " *" : ""))));
      }
      const links = el("p", { class: "opx-links" }, [
        el("a", { href: "../../" + o.links.reference, text: "Parameters and usage" }),
      ]);
      if (o.links.guide) links.append(" · ", el("a", { href: "../../" + o.links.guide, text: "Guide" }));
      if (o.links.example !== o.links.reference) {
        links.append(" · ", el("a", { href: "../../" + o.links.example, text: "Example" }));
      }
      parts.push(links);
      card.replaceChildren(...parts);
      if (push) history.replaceState(null, "", "#op=" + id);
      if (window.matchMedia("(max-width: 59.9375em)").matches) card.scrollIntoView({ behavior: "smooth", block: "start" });
    }

    // ---- events
    search.addEventListener("input", () => { state.q = search.value.trim(); apply(); });
    topicFilter.addEventListener("change", () => { state.topic = topicFilter.value || null; apply(); });
    inputButtons.forEach((b) => b.addEventListener("click", () => {
      state.input = b.dataset.input === "all" ? null : b.dataset.input;
      inputButtons.forEach((x) => x.classList.toggle("on", x === b));
      apply();
    }));
    toolBox.querySelector("input").addEventListener("change", (e) => { state.tool = e.target.checked; apply(); });
    netBox.querySelector("input").addEventListener("change", (e) => { state.network = e.target.checked; apply(); });
    expand.addEventListener("click", () => topics.forEach((d) => { if (!d.hidden) d.open = true; }));
    collapse.addEventListener("click", () => topics.forEach((d) => { d.open = false; }));
    function select(e, id) {
      if (e.metaKey || e.ctrlKey || e.shiftKey || e.altKey || e.button !== 0) return;
      e.preventDefault();
      show(id, true);
    }
    items.forEach((li) => li.querySelector("a").addEventListener("click", (e) => select(e, li.dataset.op)));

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
