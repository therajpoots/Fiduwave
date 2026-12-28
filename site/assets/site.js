// Everything here is a comfort: the pages work without it.
"use strict";

const root = document.documentElement;

function remembered(key) {
  try { return localStorage.getItem(key); } catch { return null; }
}

// before the page is drawn, so that it does not flash
if (remembered("theme") === "light") root.classList.add("light");

document.addEventListener("DOMContentLoaded", () => {
  const $ = (what, from = document) => from.querySelector(what);
  const all = (what, from = document) => [...from.querySelectorAll(what)];
  const calm = matchMedia("(prefers-reduced-motion: reduce)").matches;
  const base = root.dataset.root || "";

  // ---------------------------------------------------------------- dark and light
  $("#theme").addEventListener("click", () => {
    const light = root.classList.toggle("light");
    try { localStorage.setItem("theme", light ? "light" : "dark"); } catch { /* a private window */ }
  });

  // ---------------------------------------------------------------- films
  const loops = all("video.loop");
  if (!calm && "IntersectionObserver" in window) {
    const seen = new IntersectionObserver((entries) => {
      for (const { target, isIntersecting } of entries) {
        if (isIntersecting && !target.dataset.stopped) target.play().catch(() => { target.controls = true; });
        else target.pause();
      }
    }, { threshold: 0.35 });
    for (const film of loops) {
      film.controls = false;
      film.title = "Click to stop or go on";
      film.addEventListener("click", () => {
        if (film.paused) { delete film.dataset.stopped; film.play(); } else { film.dataset.stopped = "yes"; film.pause(); }
      });
      seen.observe(film);
    }
  }

  // a film in a list plays while the pointer rests on its card
  if (!calm && matchMedia("(hover: hover)").matches) {
    for (const card of all(".card.film")) {
      const thumb = $(".thumb[data-film]", card);
      if (!thumb) continue;
      let timer = 0;
      card.addEventListener("pointerenter", () => {
        timer = setTimeout(() => {
          const film = document.createElement("video");
          Object.assign(film, { src: thumb.dataset.film, muted: true, loop: true, playsInline: true });
          thumb.insertBefore(film, $("time", thumb));
          film.play().catch(() => film.remove());
        }, 250);
      });
      card.addEventListener("pointerleave", () => {
        clearTimeout(timer);
        const film = $("video", thumb);
        if (film) film.remove();
      });
    }
  }

  // the film of a tutorial, its chapters and its written steps follow each other
  const film = $("#film");
  if (film) {
    const chapters = all(".chapters button");
    const lines = all(".steps p[data-from]");
    const go = (seconds) => { film.currentTime = seconds; film.play().catch(() => {}); };
    // the speed is kept for the next film
    const speeds = all(".speeds button");
    const setSpeed = (speed) => {
      film.defaultPlaybackRate = speed;
      film.playbackRate = speed;
      for (const button of speeds) button.setAttribute("aria-pressed", String(Number(button.dataset.speed) === speed));
    };
    for (const button of speeds) {
      button.parentElement.hidden = false;
      button.addEventListener("click", () => {
        setSpeed(Number(button.dataset.speed));
        try { localStorage.setItem("speed", button.dataset.speed); } catch { /* a private window */ }
      });
    }
    setSpeed(Number(remembered("speed")) || 1);
    const mark = (list, start, node) => {
      let now = -1;
      list.forEach((item, k) => { if (Number(start(item)) <= film.currentTime + 0.05) now = k; });
      list.forEach((item, k) => node(item).classList.toggle("now", k === now));
    };
    for (const button of chapters) button.addEventListener("click", () => go(Number(button.dataset.at)));
    for (const line of lines) line.addEventListener("click", () => { go(Number(line.dataset.from)); film.scrollIntoView({ block: "center" }); });
    film.addEventListener("timeupdate", () => {
      mark(chapters, (b) => b.dataset.at, (b) => b.parentElement);
      mark(lines, (p) => p.dataset.from, (p) => p);
    });
    const wanted = /^#t=([\d.]+)$/.exec(location.hash);
    if (wanted) film.addEventListener("loadedmetadata", () => { film.currentTime = Number(wanted[1]); }, { once: true });
  }

  // ---------------------------------------------------------------- filter of a list
  const filter = $("[data-filter]");
  if (filter) {
    const items = all("[data-find]");
    const groups = all(".group");
    const count = $("[data-count]");
    const apply = () => {
      const words = filter.value.toLowerCase().split(/\s+/).filter(Boolean);
      let shown = 0;
      for (const item of items) {
        const fits = words.every((w) => item.dataset.find.includes(w));
        item.hidden = !fits;
        if (fits) shown += 1;
      }
      for (const group of groups) group.hidden = !$("[data-find]:not([hidden])", group);
      count.textContent = words.length ? `${shown} of ${items.length} ${count.dataset.what}` : "";
    };
    filter.addEventListener("input", apply);
    if (filter.value) apply();
  }

  // ---------------------------------------------------------------- copy buttons
  if (navigator.clipboard) {
    for (const block of all("pre:not(.answer):not(.plain)")) {
      const button = document.createElement("button");
      Object.assign(button, { className: "copy", type: "button", textContent: "Copy" });
      button.addEventListener("click", async () => {
        await navigator.clipboard.writeText($("code", block).textContent);
        button.textContent = "Copied";
        setTimeout(() => { button.textContent = "Copy"; }, 1400);
      });
      block.append(button);
    }
  }

  // ---------------------------------------------------------------- search
  const box = $("#search-box");
  const found = $("#found");
  let index = null;
  let chosen = -1;

  const loadIndex = () => new Promise((done) => {
    if (index) { done(); return; }
    // a script instead of a request, so that it works from a folder as well
    const script = document.createElement("script");
    script.src = `${base}assets/search-index.js`;
    script.addEventListener("load", () => {
      index = window.fiduwaveIndex.map(([kind, title, url, words]) => ({ kind, title, url, name: title.toLowerCase(), words }));
      done();
    });
    document.head.append(script);
  });

  // the title counts most, its beginning even more
  const score = (entry, words) => {
    let sum = 0;
    for (const word of words) {
      if (entry.name === word) sum += 60;
      else if (entry.name.startsWith(word)) sum += 30;
      else if (new RegExp(`(^|[^a-z0-9])${word.replace(/[^\w]/g, "\\$&")}`).test(entry.name)) sum += 20;
      else if (entry.name.includes(word)) sum += 8;
      else if (entry.words.includes(word)) sum += 3;
      else return 0;
    }
    return sum + (entry.kind === "Tutorial" ? 2 : 0) - entry.name.length / 100;
  };

  const show = () => {
    const words = box.value.toLowerCase().split(/\s+/).filter(Boolean);
    chosen = -1;
    if (!words.length || !index) { found.hidden = true; return; }
    const hits = index.map((e) => [score(e, words), e]).filter(([s]) => s > 0).sort((a, b) => b[0] - a[0]).slice(0, 24);
    found.replaceChildren(...hits.map(([, e]) => {
      const link = document.createElement("a");
      const kind = document.createElement("small");
      kind.textContent = e.kind;
      link.href = base + e.url;
      link.append(kind, e.title);
      return link;
    }));
    if (!hits.length) {
      const nothing = document.createElement("p");
      nothing.textContent = `Nothing found for "${box.value.trim()}".`;
      found.append(nothing);
    }
    found.hidden = false;
  };

  box.addEventListener("focus", () => loadIndex().then(show));
  box.addEventListener("input", () => loadIndex().then(show));
  box.addEventListener("keydown", (event) => {
    const links = all("a", found);
    if (event.key === "ArrowDown" || event.key === "ArrowUp") {
      event.preventDefault();
      if (!links.length) return;
      chosen = (chosen + (event.key === "ArrowDown" ? 1 : -1) + links.length) % links.length;
      links.forEach((link, k) => link.classList.toggle("chosen", k === chosen));
      links[chosen].scrollIntoView({ block: "nearest" });
    } else if (event.key === "Enter") {
      const link = links[Math.max(chosen, 0)];
      if (link) location.href = link.href;
    } else if (event.key === "Escape") {
      found.hidden = true;
      box.blur();
    }
  });
  document.addEventListener("click", (event) => { if (!event.target.closest(".search")) found.hidden = true; });
  document.addEventListener("keydown", (event) => {
    const typing = /^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement.tagName);
    if (event.key === "/" && !typing && !event.ctrlKey && !event.metaKey) {
      event.preventDefault();
      box.focus();
      box.select();
    }
  });
});
