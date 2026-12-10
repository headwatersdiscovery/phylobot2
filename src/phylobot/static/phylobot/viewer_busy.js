// "Loading the tree…" / "Updating the ancestor…": the overlay over a viewer while the
// server draws it (_viewer_busy.html, styled as the library's .busy-overlay). The overlay
// names the viewer's form (data-form), the first load's placeholder (data-first) and what
// to say on an update (data-updating).
//
// A first load arrives with the overlay showing and the viewer asked for by HTMX
// (views.first_load): it goes when the viewer has been swapped in. A change to the
// viewer's form can come back in a blink or take seconds, so then the overlay waits
// before appearing and stays long enough to be read once it has.
(() => {
  const WAIT = 250;    // ms before an update is worth announcing
  const LEAST = 500;   // ms it stays once it has appeared
  const LIMIT = 60000; // a missed event must not strand it over the page
  const box = () => document.getElementById("viewer-busy");
  const first = () => { const b = box(); return b && document.getElementById(b.dataset.first); };
  const label = (b) => b.querySelector(".busy-label");
  const note = (b) => b.querySelector(".busy-note");
  let timer = null, guard = null, shown = Date.now();

  const hide = () => {
    clearTimeout(timer);
    clearTimeout(guard);
    timer = guard = null;
    const b = box();
    if (!b || b.hidden) return;
    const left = LEAST - (Date.now() - shown);
    setTimeout(() => { if (!timer) b.hidden = true; }, Math.max(0, left));
  };
  const show = () => {
    const b = box();
    if (!b) return;
    label(b).textContent = b.dataset.updating;
    note(b).hidden = true;
    if (timer || !b.hidden) return;
    timer = setTimeout(() => {
      timer = null;
      shown = Date.now();
      b.hidden = false;
    }, WAIT);
    clearTimeout(guard);
    guard = setTimeout(hide, LIMIT);
  };
  // The first load failed: say so in the card, with a way to try again.
  const failed = () => {
    const b = box();
    clearTimeout(guard);
    b.querySelector(".busy-tiles").style.display = "none";  // its display: flex beats [hidden]
    label(b).textContent = "This could not be loaded.";
    const n = note(b);
    n.textContent = "";
    const again = document.createElement("a");
    again.href = location.href;
    again.textContent = "Try again";
    n.append(again);
    n.hidden = false;
  };

  document.addEventListener("htmx:beforeRequest", (event) => {
    const b = box();
    if (b && event.detail.elt && event.detail.elt.id === b.dataset.form) show();
  });
  // An outerHTML swap detaches the element that asked, so htmx sends the swap's events
  // to the new form: any settle on this page hides it.
  document.addEventListener("htmx:afterSettle", (event) => {
    hide();
    // A link to a section of the viewer (#...) arrives before the section does.
    const b = box();
    if (b && event.detail.elt && event.detail.elt.id === b.dataset.form && location.hash.length > 1) {
      const target = document.getElementById(decodeURIComponent(location.hash.slice(1)));
      if (target && !target.dataset.scrolled) { target.dataset.scrolled = "1"; target.scrollIntoView(); }
    }
  });
  ["htmx:responseError", "htmx:sendError", "htmx:timeout", "htmx:swapError"].forEach((name) =>
    document.addEventListener(name, () => (first() ? failed() : hide())));
  // Naming, adding to a library, measuring: they post and come back to the page.
  document.addEventListener("submit", (event) => {
    const form = event.target;
    if (!(form instanceof HTMLFormElement)) return;
    // getAttribute: a field named "action" or "method" would shadow the form's properties.
    if ((form.getAttribute("method") || "").toLowerCase() === "post") show();
  });
  // Back to this page from the browser's cache: the viewer is already there.
  window.addEventListener("pageshow", (event) => {
    if (!event.persisted) return;
    clearTimeout(timer);
    clearTimeout(guard);
    timer = guard = null;
    const b = box();
    if (b && !first()) b.hidden = true;
  });
})();
