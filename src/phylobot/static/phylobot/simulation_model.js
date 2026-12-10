// "The Job's Fitted Model Settings" (Simulations, section 4): asks the server for the model
// the job in step 2 fitted on the chosen tree (simulation_views.fitted_settings) and puts
// its values into the form: the menus and the values table. The note says where they
// came from, and which are defaults when the job did not keep them.
(() => {
  const form = document.getElementById("simulation-form");
  const button = form && form.querySelector("[data-fitted-model]");
  if (!button) return;
  const note = form.querySelector("[data-fitted-note]");
  const field = (name) => form.querySelector(`[name="${name}"]`);

  button.addEventListener("click", async () => {
    const job = field("job"), combination = field("combination");
    const source = form.querySelector('[name="tree_source"]:checked');
    if (source && source.value !== "job") {
      note.textContent = "Choose a tree from one of your jobs in step 2 first.";
      return;
    }
    const query = new URLSearchParams({
      job: job ? job.value : "", combination: combination ? combination.value : "",
    });
    note.textContent = "Reading the job's model…";
    button.disabled = true;
    try {
      const response = await fetch(`${button.dataset.url}?${query}`, { headers: { Accept: "application/json" } });
      const answer = await response.json();
      if (answer.error) {
        note.textContent = answer.error;
        return;
      }
      for (const [name, value] of Object.entries(answer.values)) {
        const input = field(name);
        if (input) input.value = value;
      }
      form.dispatchEvent(new Event("sim:apply"));
      // Values the menus do not show are in the table: open it so they can be seen.
      const table = form.querySelector("#sim-values");
      if (table && (answer.values.frequencies || answer.values.profile_weights === "given"
                    || /R/.test(answer.values.rate))) table.open = true;
      note.textContent = `${answer.note} (${answer.model.length > 60 ? answer.model.slice(0, 60) + "…" : answer.model})`;
      note.classList.toggle("warning", !answer.exact);
    } catch {
      note.textContent = "The job's model could not be read.";
    } finally {
      button.disabled = false;
    }
  });
})();
