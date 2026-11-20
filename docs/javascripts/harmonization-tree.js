(() => {
  const svgNamespace = "http://www.w3.org/2000/svg";

  function html(tag, className, label = "") {
    const element = document.createElement(tag);
    element.className = className;
    if (label) element.textContent = label;
    return element;
  }

  function svg(tag, attributes = {}) {
    const element = document.createElementNS(svgNamespace, tag);
    for (const [name, value] of Object.entries(attributes)) element.setAttribute(name, value);
    return element;
  }

  function drawTree(tree, index) {
    const list = tree.querySelector(":scope > ul");
    if (!list) return;
    const markerId = `hdt-arrow-${index}`;
    const frame = html("div", "hdt-frame");
    const scrollArea = html("div", "hdt-scroll");
    const canvas = html("div", "hdt-canvas");
    const wires = svg("svg", { class: "hdt-wires", "aria-hidden": "true" });
    const stage = [...tree.parentElement.querySelectorAll("h2, h3")].findLast(
      (heading) => heading.compareDocumentPosition(tree) & Node.DOCUMENT_POSITION_FOLLOWING
    );
    frame.setAttribute("role", "group");
    frame.setAttribute("aria-label", stage?.textContent.trim() || "Decision flowchart");
    const marker = svg("marker", {
      id: markerId, viewBox: "0 0 8 8", refX: 7.5, refY: 4,
      markerWidth: 6, markerHeight: 6, orient: "auto",
    });
    marker.append(svg("path", { d: "M 0 0 L 8 4 L 0 8 Z", class: "hdt-arrow" }));
    const defs = svg("defs");
    defs.append(marker);
    const paths = svg("g");
    wires.append(defs, paths);
    scrollArea.append(canvas);
    canvas.append(wires);
    frame.append(scrollArea);

    let forest = list;
    if (tree.dataset.choice) {
      forest = html("ul", "");
      const root = html("li", "");
      const title = html("strong", "", tree.dataset.choice);
      root.append(title, list);
      forest.append(root);
    }
    forest.classList.add("hdt-forest");

    let levels = 1;
    const edges = [];
    function wrap(item, level) {
      levels = Math.max(levels, level);
      const branches = item.querySelector(":scope > ul");
      const card = html("div", "hdt-node");
      for (const child of [...item.childNodes]) {
        if (child !== branches) card.append(child);
      }
      const title = card.querySelector(":scope > strong, :scope > p:first-child > strong:first-child");
      title?.classList.add("hdt-node-title");
      if (branches?.childElementCount > 1) {
        card.classList.add("hdt-node--decision");
      }
      const result = card.querySelector(".hdt-result");
      if (result) card.dataset.result = result.textContent.trim().toLowerCase();
      item.prepend(card);
      if (branches) {
        for (const branch of branches.children) edges.push([card, wrap(branch, level + 1)]);
      }
      return card;
    }
    const roots = [...forest.children].map((item) => wrap(item, 1));

    const controls = html("div", "hdt-controls");
    const note = html("span", "", "Scroll sideways to follow the branches.");
    const actions = html("div", "hdt-actions");
    const zoom = html("button", "hdt-zoom", "Fit diagram");
    zoom.type = "button";
    const expand = html("button", "hdt-zoom", "Expand");
    expand.type = "button";
    actions.append(zoom, expand);
    controls.append(note, actions);
    frame.prepend(controls);
    canvas.append(forest);
    tree.classList.add("hdt--diagram");
    tree.append(frame);

    let fitted = false;
    function layout() {
      const available = scrollArea.clientWidth;
      if (!available) return;
      const styles = getComputedStyle(canvas);
      const spacing = parseFloat(styles.columnGap);
      const padding = parseFloat(styles.paddingLeft) + parseFloat(styles.paddingRight);
      const nodeWidth = Math.floor((available - padding - (levels - 1) * spacing) / levels);
      canvas.style.setProperty("--hdt-node-width", `${Math.max(180, Math.min(275, nodeWidth))}px`);
      canvas.style.zoom = "1";
      const bounds = canvas.getBoundingClientRect();
      const measure = (card) => {
        const box = card.getBoundingClientRect();
        return {
          left: box.left - bounds.left,
          right: box.right - bounds.left,
          y: box.top - bounds.top + box.height / 2,
        };
      };
      const lines = [];
      function line(d, type = "") {
        lines.push(svg("path", { d, class: type, "marker-end": `url(#${markerId})` }));
      }
      for (const [parent, child] of edges) {
        const source = measure(parent);
        const target = measure(child);
        const rail = (source.right + target.left) / 2;
        line(`M ${source.right} ${source.y} H ${rail} V ${target.y} H ${target.left - 2}`);
      }
      roots.slice(1).forEach((root, offset) => {
        const source = measure(roots[offset]);
        const target = measure(root);
        line(`M ${source.left} ${source.y} H 8 V ${target.y} H ${target.left - 2}`, "hdt-wire--sequence");
      });
      paths.replaceChildren(...lines);
      const overflow = bounds.width > available + 1;
      controls.hidden = !overflow;
      scrollArea.tabIndex = overflow && !fitted ? 0 : -1;
      if (fitted && overflow) {
        canvas.style.zoom = String(available / bounds.width);
        scrollArea.scrollLeft = 0;
      }
      zoom.textContent = fitted ? "Actual size" : "Fit diagram";
      note.textContent = fitted ? "Fit to width" : "Scroll sideways to follow the branches.";
    }

    zoom.addEventListener("click", () => {
      fitted = !fitted;
      layout();
    });
    expand.addEventListener("click", () => {
      const dialog = html("dialog", "hdt-dialog");
      const header = html("div", "hdt-controls");
      const title = html("strong", "", frame.getAttribute("aria-label"));
      const close = html("button", "hdt-zoom", "Close diagram");
      close.type = "button";
      header.append(title, close);
      dialog.setAttribute("aria-label", title.textContent);
      dialog.append(header, scrollArea);
      tree.append(dialog);
      close.addEventListener("click", () => dialog.close());
      dialog.addEventListener("click", (event) => {
        if (event.target.closest?.('a[href^="#"]')) dialog.close();
      });
      dialog.addEventListener("close", () => {
        frame.append(scrollArea);
        dialog.remove();
        expand.focus({ preventScroll: true });
        layout();
      }, { once: true });
      dialog.showModal();
      layout();
    });
    const observer = new ResizeObserver(layout);
    observer.observe(scrollArea, { box: "border-box" });
    document.fonts.ready.then(layout);
    layout();
  }

  function render() {
    document.querySelectorAll(".hdt").forEach((tree, index) => {
      if (!tree.classList.contains("hdt--diagram")) drawTree(tree, index);
    });
  }

  if (typeof document$ !== "undefined") document$.subscribe(render);
  else if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", render);
  else render();
})();
