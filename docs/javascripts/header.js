(() => {
  const wordmark = document.querySelector(".md-header__topic:first-child > .md-ellipsis");
  const title = wordmark?.textContent.trim();
  const suffix = " for agents";
  if (!title?.endsWith(suffix)) return;

  const audience = document.createElement("span");
  audience.className = "gl-header-wordmark__suffix";
  audience.textContent = suffix.trim();
  wordmark.classList.add("gl-header-wordmark");
  wordmark.replaceChildren(title.slice(0, -suffix.length) + " ", audience);
})();
