// The Simulations and ESR pages (form[data-show-when-form]): show each option's settings
// only when it is chosen.
// An element with data-show-when="field=value [field=value ...]" is shown when any of its
// conditions holds; a checkbox's value is "on" when ticked. Re-applied after HTMX swaps
// (the tree and ancestor menus), and on "sim:apply" (simulation_model.js fills fields).
(() => {
  const form = document.querySelector("form[data-show-when-form]");
  if (!form) return;

  function current(name) {
    const fields = form.querySelectorAll(`[name="${name}"]`);
    for (const field of fields) {
      if (field.type === "radio") { if (field.checked) return field.value; }
      else if (field.type === "checkbox") return field.checked ? "on" : "";
      else return field.value;
    }
    return "";
  }

  function apply() {
    for (const el of form.querySelectorAll("[data-show-when]")) {
      const show = el.dataset.showWhen.split(/\s+/).some((rule) => {
        const [name, value] = rule.split("=");
        return current(name) === value;
      });
      el.hidden = !show;
    }
    // data-show-upto="field" data-index="k": the k-th row of a list as long as the field
    // says ("C20": 20; "4": 4), on top of any data-show-when.
    for (const el of form.querySelectorAll("[data-show-upto]")) {
      const count = Number((current(el.dataset.showUpto).match(/\d+/) || ["0"])[0]);
      if (Number(el.dataset.index) > count) el.hidden = true;
      else if (!el.hasAttribute("data-show-when")) el.hidden = false;
    }
    const shape = current("shape");
    for (const help of form.querySelectorAll("#shape-help [data-shape]")) {
      help.hidden = help.dataset.shape !== shape;
    }
  }

  form.addEventListener("change", apply);
  form.addEventListener("input", (event) => {
    if (event.target.name === "free_categories") apply();
  });
  document.body.addEventListener("htmx:afterSwap", apply);
  form.addEventListener("sim:apply", apply);
  apply();
})();
