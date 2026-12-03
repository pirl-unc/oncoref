// Progressive enhancement for the online OncoRef antigen whitepapers so they
// mirror the academic preprint PDF without altering markdown test invariants.
(() => {
  const FIG_CAP_RE = /^((?:Appendix\s+figure\s+[A-Z]\d+|Figure\s+[A-Z]?\d+)\.)\s*/;

  const KICKER_BY_HEADING = new Map([
    ["graphical abstract", "Overview"],
    ["goals and high-level conceptual architecture", "Framework"],
    ["goals and species-invariant architecture", "Framework"],
    ["categories", "Definitions"],
    ["why bulk rna alone is insufficient", "Multi-assay safety"],
    ["retrospective clinical concordance in tcr-t and tcr-bispecific trials", "Clinical validation"],
    ["decision tree, attrition, and the 10× enrichment rule", "Results"],
    ["published cta, oncofetal, and placental lists", "Literature benchmark"],
    ["peak tumor expression and edge cases", "Results"],
    ["tissue injury tiers, patient profiles, and sex-restricted ctas", "Host anatomy & profiles"],
    ["comparative multi-species framework: human, dog, and mouse", "Comparative genomics"],
    ["methods: protein grouping, sources, and thresholds", "Methods"],
    ["reproducing the catalog and downloads", "Reproducibility"],
    ["ectopic activation, in vivo purity, and chemosensory gpcr guards", "Methodology"],
    ["comparative anatomy and sex-restricted subsets", "Host anatomy & profiles"],
    ["eight-pillar cross-species parameterization matrix", "Comparative matrix"],
    ["cross-species cta orthology across human, dog, and mouse", "Cross-species orthology"],
    ["programmatic and cli access", "Software interface"],
  ]);

  function openLightbox(img) {
    const overlay = document.createElement("div");
    overlay.className = "wp-lightbox";
    overlay.setAttribute("role", "dialog");
    overlay.setAttribute("aria-label", img.alt || "Enlarged figure");

    const inner = document.createElement("div");
    inner.className = "wp-lightbox-inner";
    const big = document.createElement("img");
    big.src = img.currentSrc || img.src;
    big.alt = img.alt || "";
    inner.appendChild(big);
    overlay.appendChild(inner);

    function close() {
      overlay.remove();
      document.removeEventListener("keydown", onKey);
    }
    function onKey(ev) {
      if (ev.key === "Escape") close();
    }
    overlay.addEventListener("click", close);
    document.addEventListener("keydown", onKey);
    document.body.appendChild(overlay);
  }

  function isSingleEmParagraph(el) {
    if (!el || el.tagName !== "P") return false;
    const meaningful = [...el.childNodes].filter(
      n => n.nodeType !== Node.TEXT_NODE || n.textContent.trim() !== ""
    );
    return meaningful.length === 1 && meaningful[0].tagName === "EM";
  }

  function detectPageKind(main) {
    const path = location.pathname;
    const h1 = main.querySelector("h1");
    const h1Text = h1 ? h1.textContent.trim() : "";
    if (
      path.includes("/species-antigen-whitepaper") ||
      h1Text.startsWith("Multi-species antigen whitepaper")
    ) {
      return "species";
    }
    if (
      path.includes("/antigen-whitepaper") ||
      h1Text.startsWith("Cancer-selective and cancer–testis antigens")
    ) {
      return "main";
    }
    if (path.includes("/preprint")) {
      return "preprint";
    }
    return null;
  }

  function kickerForHeading(h2) {
    const text = h2.textContent.trim();
    const appMatch = text.match(/^Appendix\s+([A-Z])\b/i);
    if (appMatch) return `Appendix ${appMatch[1].toUpperCase()}`;
    const norm = text.toLowerCase();
    if (KICKER_BY_HEADING.has(norm)) return KICKER_BY_HEADING.get(norm);
    if (norm.startsWith("homo sapiens")) return "Species · Human (9606)";
    if (norm.startsWith("canis lupus familiaris")) return "Species · Dog (9615)";
    if (norm.startsWith("mus musculus")) return "Species · Mouse (10090)";
    return null;
  }

  function enhance() {
    const main = document.querySelector('div[role="main"]') || document.querySelector("article");
    if (!main) return;
    const kind = detectPageKind(main);
    if (!kind) {
      main.classList.remove("oncoref-whitepaper");
      return;
    }
    if (main.dataset.wpEnhanced === "true") return;
    main.dataset.wpEnhanced = "true";
    main.classList.add("oncoref-whitepaper");

    // 1. Preprint title block: eyebrow + subtitle + download meta bar
    const h1 = main.querySelector("h1");
    if (h1) {
      const eyebrow = document.createElement("p");
      eyebrow.className = "wp-eyebrow";
      eyebrow.textContent =
        kind === "species"
          ? "PREPRINT  ·  COMPARATIVE MULTI-SPECIES FRAMEWORK"
          : kind === "preprint"
            ? "PREPRINT  ·  MANUSCRIPT & MODALITY AUDIT"
            : "PREPRINT  ·  ANTIGEN DEFINITION & VALIDATION";
      h1.before(eyebrow);

      const p1 = h1.nextElementSibling;
      if (p1 && p1.tagName === "P") {
        if (/Download PDF|PDF|December 2026|November 2026/i.test(p1.textContent)) {
          p1.classList.add("wp-meta-bar");
        } else if (!p1.querySelector("img")) {
          p1.classList.add("wp-subtitle");
          const p2 = p1.nextElementSibling;
          if (p2 && p2.tagName === "P" && /Download PDF|PDF|OncoRef/i.test(p2.textContent)) {
            p2.classList.add("wp-meta-bar");
          }
        }
      }
    }

    // 2. Framed Abstract box (supports both ## Abstract and ### Abstract)
    const absHeading = main.querySelector("h2#abstract, h3#abstract");
    if (absHeading) {
      const box = document.createElement("section");
      box.className = "wp-abstract";
      absHeading.before(box);
      box.appendChild(absHeading);
      let cursor = box.nextElementSibling;
      while (
        cursor &&
        !["H1", "H2", "H3"].includes(cursor.tagName) &&
        !(cursor.tagName === "P" && cursor.children.length === 1 && cursor.children[0].tagName === "A" && cursor.textContent.trim() === "")
      ) {
        const next = cursor.nextElementSibling;
        box.appendChild(cursor);
        cursor = next;
      }
    }

    // 3. Insert quiet uppercase section kickers above major H2 headings
    for (const h2 of [...main.querySelectorAll("h2")]) {
      if (h2.closest(".wp-abstract")) continue;
      if (h2.id === "appendices") continue;
      const kickerText = kickerForHeading(h2);
      if (kickerText) {
        const kicker = document.createElement("p");
        kicker.className = "wp-kicker";
        kicker.textContent = kickerText;
        h2.before(kicker);
      }
    }

    // 4. Pair standalone figure images + captions into semantic <figure> with zoom lightbox
    for (const p of [...main.querySelectorAll("p")]) {
      const imgs = p.querySelectorAll("img");
      if (imgs.length !== 1 || p.textContent.trim() !== "") continue;
      const img = imgs[0];
      const capP = p.nextElementSibling;
      const fig = document.createElement("figure");
      fig.className = "wp-figure";

      const frame = document.createElement("div");
      frame.className = "wp-figure-frame";
      frame.title = "Click to zoom figure";
      frame.appendChild(img);
      frame.addEventListener("click", ev => {
        ev.preventDefault();
        openLightbox(img);
      });
      fig.appendChild(frame);

      const isSplitCaption =
        capP &&
        capP.tagName === "P" &&
        capP.firstElementChild &&
        capP.firstElementChild.tagName === "EM" &&
        FIG_CAP_RE.test(capP.firstElementChild.textContent.trim());
      if (isSplitCaption) {
        const caption = document.createElement("figcaption");
        const firstEm = capP.firstElementChild;
        const label = document.createElement("strong");
        label.className = "wp-fig-label";
        label.textContent = firstEm.textContent.trim();
        firstEm.replaceWith(label);
        caption.innerHTML = capP.innerHTML;
        fig.appendChild(caption);
        capP.remove();
      } else if (isSingleEmParagraph(capP) && FIG_CAP_RE.test(capP.textContent.trim())) {
        const em = capP.querySelector("em");
        const caption = document.createElement("figcaption");
        const rawHtml = em.innerHTML.trim();
        const match = rawHtml.match(FIG_CAP_RE);
        if (match) {
          caption.innerHTML =
            '<strong class="wp-fig-label">' +
            match[1] +
            "</strong> " +
            rawHtml.slice(match[0].length);
        } else {
          caption.innerHTML = rawHtml;
        }
        fig.appendChild(caption);
        capP.remove();
      }

      p.replaceWith(fig);
    }

    // 5. Style single-italic table footnotes directly beneath tables
    for (const tbl of main.querySelectorAll("table")) {
      const nxt = tbl.nextElementSibling;
      if (isSingleEmParagraph(nxt)) {
        nxt.classList.add("wp-table-note");
      }
    }
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", enhance);
  } else {
    enhance();
  }
})();
