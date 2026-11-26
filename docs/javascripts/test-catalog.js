(() => {
  "use strict";

  const LABELS = { passed: "Passed", failed: "Failed", skipped: "Skipped", "not run": "Not run" };
  const TONES = { passed: "success", failed: "warning", skipped: "info", "not run": "neutral" };
  const REPO = "https://github.com/Cloufield/gwaslab-agent";

  function element(tag, attrs = {}, ...children) {
    const node = document.createElement(tag);
    for (const [key, value] of Object.entries(attrs)) node.setAttribute(key, value);
    node.append(...children);
    return node;
  }

  function badge(status) {
    return element("span", { class: "gl-diagram-label", "data-tone": TONES[status] }, LABELS[status]);
  }

  const cellText = (value) => value === null ? "null" : typeof value === "string" ? value : JSON.stringify(value);

  function values(content) {
    const object = content && typeof content === "object" && !Array.isArray(content);
    if (object) {
      const table = element("table");
      const body = element("tbody");
      for (const [key, value] of Object.entries(content)) {
        body.append(element("tr", {}, element("th", { scope: "row" }, key), element("td", {}, values(value))));
      }
      table.append(body);
      return element("div", { class: "test-values" }, table);
    }
    if (Array.isArray(content) && content.length && content.every((row) => row && typeof row === "object" && !Array.isArray(row))) {
      const columns = [...new Set(content.flatMap(Object.keys))];
      const head = element("thead", {}, element("tr", {}, ...columns.map((col) => element("th", { scope: "col" }, col))));
      const body = element("tbody", {}, ...content.map((row) => element("tr", {},
        ...columns.map((col) => element("td", {}, col in row ? cellText(row[col]) : "")))));
      return element("div", { class: "test-values" }, element("table", {}, head, body));
    }
    return element("div", { class: "test-values" }, element("pre", {}, cellText(content)));
  }

  const quote = (value) => "'" + value.replaceAll("'", "'\\''") + "'";
  const option = (value, label) => element("option", { value }, label);
  const caseName = (test) => test.name.split("::").at(-1).replace(/^test_/, "").replaceAll("_", " ");

  function workflowTable(run, activeBranch) {
    const table = element("table", {}, element("thead", {}, element("tr", {},
      ...["Condition", "Input", "Expected", "Observed"].map((label) => element("th", { scope: "col" }, label)))));
    const scenarios = Object.entries(run.workflow_rows);
    if (activeBranch) scenarios.sort(([, left], [, right]) =>
      Number(right.branches.includes(activeBranch)) - Number(left.branches.includes(activeBranch)));
    const rows = scenarios.map(([label, row]) => {
      const observed = run.actual?.[label];
      const passed = run.checks?.[label];
      return element("tr", { "data-branch-match": String(row.branches.includes(activeBranch)) },
        element("th", { scope: "row" }, label,
          ...(typeof passed === "boolean" ? [element("div", {}, badge(passed ? "passed" : "failed"))] : [])),
        element("td", {}, values(row.input)),
        element("td", {}, values(run.expected[label])),
        element("td", {}, observed === undefined ? "No output recorded." : values(observed)));
    });
    table.append(element("tbody", {}, ...rows));
    return element("div", { class: "test-values test-trace" }, table);
  }

  function caseDetail(test, report, detail, branches, activeBranch) {
    if (!test) {
      detail.replaceChildren(element("p", {}, "Select a test to see its details."));
      return;
    }
    const run = test.run;
    const body = [element("div", { class: "test-title-row" },
      element("h2", {}, caseName(test)), badge(test.status)),
      element("p", { class: "gl-diagram-meta" }, test.module)];
    if (test.instance) body.push(element("p", {}, element("code", {}, test.instance)));
    if (test.summary) body.push(element("p", {}, test.summary));
    if (test.tags.length || test.dependencies.length) {
      body.push(element("p", { class: "gl-diagram-meta" }, [...test.tags, ...test.dependencies].join(" · ")));
    }
    if (test.branches.length) {
      const related = activeBranch ? [activeBranch] : test.branches;
      const links = related.map((id) => {
        const { page, label, workflow } = branches[id];
        return element("li", {}, element("a", { href: `../${page}/#${id}` }, `${workflow} · ${label}`));
      });
      body.push(element("h3", {}, "Workflow branches"), element("ul", { class: "test-branches" }, ...links));
    }
    if (run?.workflow_rows) {
      if (Object.keys(run.inputs).length) body.push(element("h3", {}, "Setup"), values(run.inputs));
      body.push(element("h3", {}, "Branch results"), workflowTable(run, activeBranch));
    } else if (run?.inputs) {
      const section = (title, fields, className = "") => element("section", { class: className },
        element("h3", {}, title), fields ? values(fields) : element("p", {}, "No output recorded."));
      body.push(element("div", { class: "test-evidence" },
        section("Input", run.inputs, "test-input"),
        section("Expected", run.expected), section("Observed", run.actual)));
    } else {
      body.push(element("p", {}, test.status === "skipped" ? "Pytest skipped this case before recording inputs." :
        "No input or output recorded for this run."));
    }
    if (run?.checks && !run.workflow_rows) {
      const checks = Object.entries(run.checks).map(([label, passed]) =>
        element("li", {}, label + " ", badge(passed ? "passed" : "failed")));
      body.push(element("h3", {}, "Recorded assertions"), element("ul", {}, ...checks));
    }
    if (run) {
      const phase = run.phase && run.status !== "passed" ? ` · ${run.phase}` : "";
      body.push(element("p", { class: "gl-diagram-meta" }, `Pytest: ${LABELS[test.status]}${phase} · ${run.seconds}s`));
    }
    const command = `python -m pytest -m 'slow or not slow' ${quote(test.nodeid)}`;
    const copy = element("button", { class: "gl-diagram-control", type: "button" }, "Copy");
    const commandLabel = element("p", { class: "gl-diagram-meta", role: "status" });
    copy.addEventListener("click", async () => {
      try {
        await navigator.clipboard.writeText(command);
        commandLabel.textContent = "Command copied.";
      } catch {
        commandLabel.textContent = "Select the command to copy it.";
      }
    });
    const revision = run && !report.working_tree && /^[0-9a-f]{40}$/.test(report.commit) ? report.commit : "main";
    const source = `${REPO}/blob/${revision}/${test.file.split("/").map(encodeURIComponent).join("/")}#L${test.line}`;
    body.push(element("h3", {}, "Reproduce"),
      element("div", { class: "test-command" }, element("code", {}, command), copy), commandLabel,
      element("p", { class: "test-links" }, element("a", { href: source }, "View test source")));
    detail.replaceChildren(...body);
  }

  function casesFor(catalog, report) {
    const instances = new Map();
    for (const [nodeid, run] of Object.entries(report?.cases || {})) {
      const id = nodeid.split("[", 1)[0];
      if (!instances.has(id)) instances.set(id, []);
      instances.get(id).push({ nodeid, run });
    }
    return catalog.tests.flatMap((test) => (instances.get(test.id) || [{ nodeid: test.id }]).map(({ nodeid, run }) => {
      const status = run && Object.hasOwn(LABELS, run.status) ? run.status : "not run";
      return { ...test, nodeid, run, status, instance: nodeid.slice(test.id.length) };
    })).sort((a, b) => a.nodeid.localeCompare(b.nodeid));
  }

  function mount(root, catalog, report) {
    const tests = casesFor(catalog, report);
    const modules = Object.keys(catalog.modules);
    const packages = [...new Set(Object.values(catalog.modules))].sort();
    const control = { class: "gl-diagram-control" };
    const search = element("input", { ...control, type: "search", placeholder: "Module, test or status" });
    const group = element("select", control, option("", "All packages"), ...packages.map((name) => option(name, name)));
    const module = element("select", control);
    const status = element("select", control, option("", "Any status"), ...Object.entries(LABELS).map(([id, text]) => option(id, text)));
    const branches = catalog.branches || {};
    const branch = element("select", control, option("", "All branches"));
    const workflows = new Map();
    for (const [id, {workflow, label}] of Object.entries(branches)) {
      if (!workflows.has(workflow)) workflows.set(workflow, element("optgroup", { label: workflow }));
      workflows.get(workflow).append(option(id, label));
    }
    branch.append(...workflows.values());
    const filters = element("div", { class: "test-filters" }, ...[
      ["Search", search], ["Package", group], ["Module", module], ["Status", status], ["Workflow branch", branch],
    ].map(([name, field]) => {
      field.setAttribute("aria-label", name);
      return element("label", {}, element("span", { class: "gl-diagram-meta" }, name), field);
    }));
    const count = element("div", { class: "gl-diagram-meta", role: "status" });
    const list = element("div", { class: "test-results", "aria-label": "Matching tests" });
    const detail = element("section", { class: "gl-diagram-frame test-detail", "aria-label": "Test case details" });
    let active = "";

    function updateModules(selected = "") {
      module.replaceChildren(option("", "All modules"), ...modules
        .filter((name) => !group.value || catalog.modules[name] === group.value)
        .map((name) => option(name, name)));
      module.value = modules.includes(selected) && (!group.value || catalog.modules[selected] === group.value) ? selected : "";
    }

    function showResults(filtered) {
      const chosen = filtered.find((test) => test.nodeid === active)
        || (branch.value && filtered.find((test) => !test.dependencies.length)) || filtered[0];
      active = chosen?.nodeid || "";
      count.textContent = filtered.length ? `${filtered.length} of ${tests.length} cases` : "No matching tests.";
      list.replaceChildren(...filtered.map((test) => {
        const button = element("button", { class: "gl-diagram-card test-result", type: "button",
          "aria-pressed": String(test.nodeid === active), title: test.nodeid },
          element("strong", { class: "gl-diagram-title" }, caseName(test)),
          element("span", { class: "gl-diagram-meta" }, test.module + (test.instance ? " · " + test.instance : "")),
          badge(test.status));
        button.addEventListener("click", () => {
          active = test.nodeid;
          list.querySelector('[aria-pressed="true"]')?.setAttribute("aria-pressed", "false");
          button.setAttribute("aria-pressed", "true");
          caseDetail(test, report, detail, branches, branch.value);
          writeHash();
        });
        return button;
      }));
      caseDetail(chosen, report, detail, branches, branch.value);
    }

    function writeHash() {
      const params = new URLSearchParams();
      if (module.value) params.set("module", module.value);
      if (branch.value) params.set("branch", branch.value);
      if (active) params.set("case", active);
      const url = new URL(location.href);
      url.searchParams.delete("branch");
      url.hash = params.toString();
      history.replaceState(null, "", url);
    }

    function applyFilters() {
      const queries = search.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
      const filtered = tests.filter((test) => (!group.value || catalog.modules[test.module] === group.value)
        && (!module.value || test.module === module.value) && (!status.value || test.status === status.value)
        && (!branch.value || test.branches.includes(branch.value))
        && queries.every((query) => [test.module, test.nodeid, LABELS[test.status],
          ...test.branches.map((id) => branches[id].label)].join(" ").toLowerCase().includes(query)));
      showResults(filtered);
    }

    function fromHash() {
      const params = new URLSearchParams(location.hash.slice(1));
      const name = params.get("module");
      if (name && Object.hasOwn(catalog.modules, name)) group.value = catalog.modules[name];
      else group.value = "";
      active = params.get("case") || "";
      const selectedBranch = params.get("branch") ?? new URLSearchParams(location.search).get("branch");
      branch.value = Object.hasOwn(branches, selectedBranch) ? selectedBranch : "";
      updateModules(name);
      applyFilters();
    }

    group.addEventListener("change", () => { updateModules(); active = ""; applyFilters(); writeHash(); });
    module.addEventListener("change", () => { active = ""; applyFilters(); writeHash(); });
    branch.addEventListener("change", () => {
      group.value = "";
      updateModules();
      active = "";
      applyFilters();
      writeHash();
    });
    status.addEventListener("change", () => { active = ""; applyFilters(); });
    search.addEventListener("input", () => { active = ""; applyFilters(); });
    window.addEventListener("hashchange", () => { if (root.isConnected) fromHash(); });

    const runText = report ? `Documentation run · ${report.commit || "commit unavailable"} · ${report.run_at}` +
      (report.working_tree ? " · working tree with local changes" : "") +
      (report.exit_code ? ` · pytest exited with code ${report.exit_code}` : "") : "No documentation run is available.";
    root.replaceChildren(filters, element("p", { class: "gl-diagram-meta test-run-info" }, runText),
      element("div", { class: "test-workspace" },
        element("div", {}, count, list),
        detail));
    fromHash();
    if (new URLSearchParams(location.search).has("branch")) writeHash();
  }

  async function getJSON(url) {
    const response = await fetch(url, { cache: "no-cache" });
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    const data = await response.json();
    if (data.schema !== 1) throw new Error("Unsupported test catalog schema");
    return data;
  }

  async function boot() {
    const root = document.getElementById("test-catalog");
    if (!root || root.dataset.loading) return;
    root.dataset.loading = "true";
    try {
      const [catalog, report] = await Promise.all([
        getJSON(root.dataset.index), getJSON(root.dataset.evidence).catch(() => null),
      ]);
      mount(root, catalog, report);
    } catch {
      root.prepend(element("p", {}, "The interactive test index could not be loaded."));
    }
  }

  if (typeof document$ !== "undefined") document$.subscribe(boot);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
