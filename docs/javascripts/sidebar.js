(() => {
  const sidebar = document.querySelector(".md-sidebar--primary .md-nav--primary");
  if (!sidebar) return;

  const pagePath = (pathname) => pathname.replace(/\/(?:index\.html)?$/, "");
  const currentLink = Array.from(sidebar.querySelectorAll("a.md-nav__link--active[href]"))
    .find((link) => !link.hash && pagePath(link.pathname) === pagePath(location.pathname));
  if (currentLink) {
    currentLink.setAttribute("aria-current", "page");
    // On small screens Zensical swaps the current link for an article-contents label.
    const tocLabel = currentLink.previousElementSibling;
    if (tocLabel?.matches('label[for="__toc"]')) tocLabel.setAttribute("aria-current", "page");
  }

  const desktop = matchMedia("(min-width: 76.25em)");
  const tabHeading = ".md-nav--lifted > .md-nav__list > .md-nav__item > label.md-nav__link";
  for (const label of sidebar.querySelectorAll(".md-nav__item--nested label.md-nav__link[id][for]")) {
    const toggle = label.control;
    const panel = label.closest(".md-nav__item").querySelector(":scope > nav.md-nav");
    if (!toggle || !panel) continue;

    const isTabHeading = label.matches(tabHeading);
    panel.id ||= `${toggle.id}-content`;
    if (!label.textContent.trim()) {
      const name = label.parentElement.querySelector("a")?.textContent.trim();
      if (name) label.setAttribute("aria-label", `Toggle ${name}`);
    }

    function updateControl() {
      if (isTabHeading && desktop.matches) {
        label.tabIndex = -1;
        label.removeAttribute("role");
        label.removeAttribute("aria-controls");
        label.removeAttribute("aria-expanded");
        return;
      }

      label.tabIndex = 0;
      label.setAttribute("role", "button");
      label.setAttribute("aria-controls", panel.id);
      label.setAttribute("aria-expanded", String(toggle.checked));
    }

    updateControl();
    toggle.addEventListener("change", updateControl);
    if (isTabHeading) desktop.addEventListener("change", updateControl);
    label.addEventListener("keydown", (event) => {
      if (event.key !== " " || label.tabIndex !== 0) return;
      event.preventDefault();
      if (!event.repeat) label.click();
    });
  }
})();
