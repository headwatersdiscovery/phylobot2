// "Select Ancestors" on the tree (_tree_viewer.html, `analog_views.best_counts`): while it
// is on, a click on an ancestral node (or a folded clade's triangle) selects it or drops
// it instead of opening its popover, and the bar under the toolbar adds the selection to
// a library: as reconstructed on this tree (`library_views.add`), or on each alignment's
// best tree by BIC (`analog_views.add_best_to_library`). The picks are posted through
// tree.html's page-level forms, since the bar sits inside the viewer's GET form; the
// server checks every name it is sent. Redrawing the same tree (display options) keeps
// the picks; another combination's tree has other node names, so it starts again.
(() => {
  let selecting = null;  // {figure, bar, picked: [names in click order], best: {name: n}}
  let carried = null;  // {combination, picked} across an HTMX swap of the viewer

  const figureOf = () => document.querySelector("#tree-viewer figure.tree-figure");
  const pickable = (target) => {
    const el = target.closest && target.closest("a.tree-node[data-node], .tree-clade[data-node]");
    return el && el.closest("figure.tree-figure") ? el : null;
  };
  const marks = (figure, name) =>
    [...figure.querySelectorAll("a.tree-node[data-node], .tree-clade[data-node]")]
      .filter((el) => el.dataset.node === name);

  // The user's name for an ancestor first, as everywhere a node is shown.
  const shown = (figure, name) => {
    const named = marks(figure, name).find((el) => el.dataset.called);
    return named ? `${named.dataset.called} (${name})` : name;
  };

  const update = () => {
    const { figure, bar, picked, best } = selecting;
    const n = picked.length;
    const says = bar.querySelector("[data-select-says]");
    says.textContent = n
      ? `Selected ${n === 1 ? "1 ancestor" : `${n} ancestors`}: ${picked.map((name) => shown(figure, name)).join(", ")}.`
      : "Click ancestors on the tree to select them; click one again to drop it.";
    bar.querySelector("[data-select-clear]").hidden = !n;
    const here = bar.querySelector('[data-select-add="tree"]');
    here.disabled = !n;
    here.textContent = n ? `Add ${n} from this tree` : "Add from this tree";
    const across = bar.querySelector('[data-select-add="best"]');
    if (across) {
      const total = picked.reduce((sum, name) => sum + (best[name] || 0), 0);
      across.disabled = !total;
      across.textContent = n ? `Add best of each alignment (${total})` : "Add best of each alignment";
    }
  };

  const stop = () => {
    if (!selecting) return;
    const { figure, bar } = selecting;
    figure.classList.remove("ancestor-selecting");
    figure.querySelectorAll(".ancestor-picked").forEach((el) => el.classList.remove("ancestor-picked"));
    bar.hidden = true;
    document.querySelectorAll("[data-tree-select]").forEach((b) => b.setAttribute("aria-pressed", "false"));
    selecting = null;
  };

  const start = (picked = []) => {
    const figure = figureOf();
    const bar = figure && figure.querySelector("[data-tree-select-bar]");
    if (!bar) return;
    // One way of clicking the tree at a time: end a path being traced.
    const cancel = document.querySelector("[data-path-pick-cancel]");
    if (cancel) cancel.click();
    const data = document.getElementById("tree-select-best");
    const best = data ? JSON.parse(data.textContent) : {};
    figure.classList.add("ancestor-selecting");
    bar.hidden = false;
    document.querySelectorAll("[data-tree-select]").forEach((b) => b.setAttribute("aria-pressed", "true"));
    selecting = { figure, bar, picked: [], best };
    picked.forEach((name) => {
      const found = marks(figure, name);
      if (!found.length) return;
      found.forEach((el) => el.classList.add("ancestor-picked"));
      selecting.picked.push(name);
    });
    update();
  };

  const toggle = (el) => {
    const name = el.dataset.node;
    const { figure, picked } = selecting;
    const at = picked.indexOf(name);
    if (at >= 0) picked.splice(at, 1);
    else picked.push(name);
    marks(figure, name).forEach((m) => m.classList.toggle("ancestor-picked", at < 0));
    update();
  };

  // Post the picks through one of tree.html's forms, emptied of anything a previous
  // attempt left (all but its CSRF token).
  const add = (how) => {
    const { bar, picked } = selecting;
    const form = document.getElementById(how === "best" ? "library-add-best" : "library-add-selected");
    if (!form || !picked.length) return;
    form.querySelectorAll("input:not([name=csrfmiddlewaretoken])").forEach((el) => el.remove());
    const put = (name, value) => {
      const input = document.createElement("input");
      input.type = "hidden";
      input.name = name;
      input.value = value;
      form.append(input);
    };
    put("combination", bar.dataset.combination);
    put("gaps", bar.dataset.gaps);
    picked.forEach((name) => put("node", name));
    put("library", bar.querySelector("[data-select-library]").value);
    put("next", bar.dataset.next);
    form.requestSubmit();  // not submit(): viewer_busy.js shows its overlay on the submit event
  };

  document.addEventListener("click", (event) => {
    if (event.target.closest("[data-tree-select]")) {
      event.preventDefault();
      if (selecting) stop(); else start();
      return;
    }
    if (!selecting) return;
    if (event.target.closest("[data-path-pick]")) { stop(); return; }  // path_pick.js takes over
    if (event.target.closest("[data-select-done]")) { stop(); return; }
    if (event.target.closest("[data-select-clear]")) {
      selecting.figure.querySelectorAll(".ancestor-picked").forEach((el) => el.classList.remove("ancestor-picked"));
      selecting.picked = [];
      update();
      return;
    }
    const button = event.target.closest("[data-select-add]");
    if (button) { add(button.dataset.selectAdd); return; }
    const hit = pickable(event.target);
    if (!hit) return;
    // A pick, not the node's popover or its link to the ancestor viewer.
    event.preventDefault();
    event.stopPropagation();
    toggle(hit);
  }, true);  // capture: before tree.js opens a popover

  document.addEventListener("htmx:beforeSwap", () => {
    carried = selecting
      ? { combination: selecting.bar.dataset.combination, picked: [...selecting.picked] }
      : null;
    stop();
  });
  document.addEventListener("htmx:afterSettle", () => {
    if (!carried) return;
    const bar = document.querySelector("#tree-viewer [data-tree-select-bar]");
    const same = bar && bar.dataset.combination === carried.combination;
    const { picked } = carried;
    carried = null;
    if (same) start(picked);
  });
})();
