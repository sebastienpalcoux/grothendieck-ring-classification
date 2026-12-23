"use strict";
// The complete catalogue is rendered in HTML. JavaScript only adds filters.
(() => {
  const list = document.querySelector(".construction-list");
  if (!list) return;
  const search = document.querySelector("#construction-search");
  const rank = document.querySelector("#construction-rank");
  const multiplicity = document.querySelector("#construction-m");
  const propertyRoot = document.querySelector("#construction-property-filters");
  const count = document.querySelector("#construction-count");
  const empty = document.querySelector("#construction-empty");
  const reset = document.querySelector("#construction-reset");
  const level = document.querySelector("#construction-level");
  const compact = document.querySelector("#compact");
  const chapters = [...list.querySelectorAll(".level")];
  const jumps = [...document.querySelectorAll(".level-nav a")];
  const articles = [...list.querySelectorAll(".construction-entry")];

  const normalize = value => value.normalize("NFKC").toLowerCase().replace(/[‐‑–−]/g, "-").replace(/\s*\+\s*/g, "+").replace(/\s+/g, " ");

  try {
    if (![level, compact, search, rank, multiplicity, propertyRoot, count, empty, reset].every(Boolean)) {
      throw new Error("Missing construction controls");
    }
    const entries = articles.map(article => ({
      article,
      id: article.dataset.id || article.id,
      rank: Number(article.dataset.rank),
      multiplicity: Number(article.dataset.multiplicity),
      level: article.dataset.level,
      search: normalize([article.id, article.dataset.search,
        article.querySelector("h3")?.textContent,
        article.querySelector(".construction-description")?.textContent,
        article.querySelector(".entry-metrics")?.textContent].join(" ")),
      properties: JSON.parse(article.dataset.properties || "{}"),
    }));
    const additions = [...list.querySelectorAll(".atlas-additions")].map(group => ({
      group, rows: [...group.querySelectorAll(".construction-entry")],
    }));
    let propertyFilter;
    let compactView = false;

    function render({writeUrl = true, clearHash = false} = {}) {
      const query = normalize(search.value.trim());
      const exactM = Number(multiplicity.value);
      const validM = Number.isSafeInteger(exactM) && exactM > 0;
      const totals = new Map(chapters.map(chapter => [chapter.dataset.level, 0]));
      let shown = 0;
      for (const entry of entries) {
        const matches = (!level.value || entry.level === level.value) && (!query || entry.search.includes(query)) &&
          (!rank.value || entry.rank === Number(rank.value)) &&
          (!validM || entry.multiplicity === exactM) && propertyFilter.matches(entry);
        entry.article.hidden = !matches;
        if (matches) {
          shown++;
          totals.set(entry.level, totals.get(entry.level) + 1);
        }
      }
      const filtering = Boolean(query || level.value || rank.value || validM || propertyFilter.size);
      for (const {group, rows} of additions) {
        const n = rows.filter(row => !row.hidden).length;
        group.hidden = !n;
        group.querySelector(".more-count").textContent = n === 1 ? "1 entry" : n + " entries";
        if (filtering || clearHash) group.open = filtering && n > 0;
      }
      for (const chapter of chapters) {
        const n = totals.get(chapter.dataset.level);
        chapter.hidden = !n;
        chapter.querySelector(".chapter-count").textContent = n === 1 ? "1 entry" : n + " entries";
      }
      for (const jump of jumps) {
        const n = totals.get(jump.dataset.jump);
        jump.querySelector(".nav-total").textContent = String(n);
        jump.title = n ? "Jump to section " + jump.dataset.jump : "Clear filters and jump to section " + jump.dataset.jump;
      }
      compact.hidden = false;
      compact.setAttribute("aria-pressed", String(compactView));
      list.classList.toggle("is-compact", compactView);
      count.textContent = `Matching ${shown} of ${entries.length} entries`;
      empty.hidden = shown !== 0;
      reset.disabled = !filtering;
      if (writeUrl) {
        const url = new URL(location.href);
        for (const [key, value] of [["q", search.value.trim()], ["level", level.value],
          ["view", compactView ? "compact" : ""], ["rank", rank.value], ["m", validM ? String(exactM) : ""]]) {
          if (value) url.searchParams.set(key, value); else url.searchParams.delete(key);
        }
        propertyFilter.applyParams(url.searchParams);
        if (clearHash) url.hash = "";
        history.replaceState(null, "", url);
      }
    }

    function mountProperties(params) {
      propertyFilter = RingProperties.mount(propertyRoot, "construction-property", () => render({clearHash: true}), params);
    }

    function clearFilters() {
      search.value = "";
      level.value = "";
      rank.value = "";
      multiplicity.value = "";
      mountProperties(new URLSearchParams());
    }

    function revealHash() {
      let id;
      try { id = decodeURIComponent(location.hash.slice(1)); } catch { return; }
      if (!id) return;
      if (id === "extended-haagerup" || (id === "level-2" && normalize(search.value.trim()) === "extended haagerup")) {
        id = "level-4";
      }
      const target = entries.find(item => item.article.id === id)?.article ||
        chapters.find(chapter => chapter.id === id);
      if (!target) return;
      if (target.hidden) {
        clearFilters();
        render();
      }
      for (const {group, rows} of additions) if (rows.includes(target)) group.open = true;
      requestAnimationFrame(() => target.scrollIntoView({block: "start", behavior: "auto"}));
    }

    function readURL() {
      const params = new URLSearchParams(location.search);
      search.value = (params.get("q") || "").slice(0, 500);
      level.value = /^[1234]$/.test(params.get("level")) ? params.get("level") : "";
      compactView = params.get("view") === "compact";
      const chosenRank = params.get("rank") || "";
      rank.value = [...rank.options].some(option => option.value === chosenRank) ? chosenRank : "";
      const chosenM = Number(params.get("m"));
      multiplicity.value = Number.isSafeInteger(chosenM) && chosenM > 0 ? String(chosenM) : "";
      mountProperties(params);
      render();
      revealHash();
    }

    compact.addEventListener("click", () => {
      compactView = !compactView;
      render();
    });
    for (const control of [level, search, rank, multiplicity]) {
      control.addEventListener("input", () => render({clearHash: true}));
    }
    reset.addEventListener("click", () => {
      clearFilters();
      render({clearHash: true});
      search.focus();
    });
    document.querySelector(".construction-toolbar")?.addEventListener("submit", event => event.preventDefault());
    window.addEventListener("popstate", readURL);
    window.addEventListener("hashchange", revealHash);
    readURL();
  } catch (error) {
    // Failure of an enhancement must never conceal the published catalogue.
    for (const article of articles) article.hidden = false;
    for (const chapter of chapters) chapter.hidden = false;
    for (const group of list.querySelectorAll(".atlas-additions")) group.hidden = false;
    list.classList.remove("is-compact");
    if (compact) compact.hidden = true;
    if (empty) empty.hidden = true;
    for (const control of [level, search, rank, multiplicity, reset]) if (control) control.disabled = true;
    if (propertyRoot) propertyRoot.hidden = true;
    if (count) count.textContent = `${articles.length} entries. Filtering is unavailable.`;
    console.error("Construction catalogue filters:", error);
  }
})();
