"use strict";

const studySession = { catalogue: null, loading: false, busy: false, generation: 0, packet: null, files: [] };

function activeStudy() { return studySession.catalogue?.[$("#studyChoice").value]; }
function usingStudyWorkspace() { return $("#studyRoster").value === "workspace"; }
function studyStatus(text) { $("#studyStatus").textContent = text; }
function studyOption(value, label) { const opt = element("option", "", label); opt.value = value; return opt; }
function studyPercent(value) { return value == null ? "—" : signedNumber(value, 3) + "%"; }
function studyMetric(study, key, unit) {
  return key.endsWith("_forks") ? study.endpoints[key].label.replace("branch points", "distinct forks") : study.endpoints[key].label + " (" + unit + ")";
}
function studyButton(label, action, className = "button secondary small") {
  const button = element("button", className, label);
  button.type = "button";
  button.addEventListener("click", () => Promise.resolve().then(action).catch(error => showToast(error.message, true)));
  return button;
}
function studyTable(headers, rows) {
  const table = element("table", "study-table"), head = table.createTHead().insertRow(), body = table.createTBody();
  for (const header of headers) { const th = element("th", "", header); th.scope = "col"; head.append(th); }
  for (const values of rows) {
    const row = body.insertRow();
    for (const value of values) { const cell = row.insertCell(); if (value instanceof Node) cell.append(value); else cell.textContent = value ?? "—"; }
  }
  return table;
}

function invalidateStudy() {
  studySession.generation++;
  studySession.packet = null;
  $("#studyResults").classList.add("hidden");
  $("#studyDetail").replaceChildren();
  $("#studyDetail").classList.add("hidden");
  studyStatus("");
}

function studyControls() {
  const locked = !activeStudy() || studySession.busy;
  for (const id of ["studyChoice", "studyRoster", "studyRecipe", "studyCustom", "studySeed", "studyRadial", "studyCell"]) $("#" + id).disabled = locked;
  $("#studyRun").disabled = $("#studyPreview").disabled = locked || !$("#studyCell").value;
}

function updateStudyRoster() {
  const study = activeStudy(), select = $("#studyCell"), previous = select.value;
  const cells = usingStudyWorkspace() ? studySession.files.map(f => f.name.replace(/\.swc$/i, "")) : Object.keys(study.cells);
  select.replaceChildren(...cells.sort().map(cell => studyOption(cell, cell)));
  if (cells.includes(previous)) select.value = previous;
  if (!cells.length) studyStatus("Import SWCs into the workspace to run this recipe on your cells.");
  studyControls();
}

function stepDescription(step) {
  const randomTargets = { random_all: "dendritic tips", random_apical: "apical tips", random_basal: "basal tips", random_all_arbors: "arbor tips" };
  const selection = Object.hasOwn(randomTargets, step.who) ? step.random_ratio + "% of " + randomTargets[step.who]
    : step.who === "manual" ? "segments " + step.manual_segments : (step.who || "").replaceAll("_", " ");
  const amount = step.amount == null ? "" : step.amount + (step.extent_unit === "units" ? " coordinate units" : "%");
  const actions = { remove: "Remove", shrink: "Shorten", branch: "Branch", extend: "Extend", scale: "Scale", none: "Adjust" };
  let text = (actions[step.action] || step.action) + " " + selection;
  if (amount) text += step.action === "branch" ? ", each daughter " + amount + " of parent length" : " by " + amount;
  if (step.radius_change != null) text += ", radius change " + step.radius_change + (step.radius_unit === "units" ? " coordinate units" : "%");
  return text;
}

function selectedStudySteps() {
  const recipe = $("#studyRecipe").value;
  if (recipe !== "custom") return activeStudy().recipes[recipe].steps;
  const steps = JSON.parse($("#studyCustom").value);
  if (!Array.isArray(steps) || !steps.length || steps.some(step => !step || typeof step.who !== "string" || typeof step.action !== "string")) {
    throw new Error("Enter an ordered JSON array with who and action for every step.");
  }
  return steps;
}

function showStudySteps() {
  const study = activeStudy();
  const custom = $("#studyRecipe").value === "custom";
  $("#studyCustomLabel").classList.toggle("hidden", !custom);
  $("#studyCustom").classList.toggle("hidden", !custom);
  const items = $("#studySteps"); items.replaceChildren();
  try { for (const step of selectedStudySteps()) items.append(element("li", "", stepDescription(step))); }
  catch { items.append(element("li", "", "Complete the custom recipe to preview its steps.")); }
  const bound = $("#studyRecipe").value === "published" && !usingStudyWorkspace() && study.apical_fork_loss_bound;
  $("#studyBound").textContent = bound ? "Removing " + bound.selected_tips + " apical tips across this roster can eliminate at most " +
    formatNumber(bound.max_loss_pct, 2) + "% of its " + bound.forks + " distinct apical forks. Shortening a tip preserves its fork." : "";
}

function showStudyReference() {
  const study = activeStudy();
  $("#studyTitle").textContent = study.title;
  $("#studyDescription").textContent = study.description;
  const note = $("#studyReferenceNote"), n = study.experimental_sample_sizes;
  note.textContent = "Experimental " + study.experimental_statistic + "s use " + n.control + " control and " + n.stress +
    " stress cells. " + study.archived_measurement + " " + (study.id === "ca3"
      ? "Archived CA3 reports contain 797 apical tips before editing and 548 afterward. A surviving batch script for these cells adds a second 19% pruning pass. "
      : "All 26 archived BLA edited SWCs record 77% extension. A disabled historical script block also contains 77%. The paper and thesis specify 70%. ");
  for (const [key, label] of [["paper", "REMOD paper"], ["thesis", "Final thesis"], ["experiment", "Vyas experiment"]]) {
    const link = element("a", "", label); link.href = study.sources[key]; link.target = "_blank"; link.rel = "noreferrer";
    if (key !== "paper") note.append(" · "); note.append(link);
  }
  const rows = study.endpoint_order.map(key => {
    const e = study.endpoints[key], recovered = study.reference_table[key];
    return [e.label, studyPercent(e.experimental_change_pct), studyPercent(e.printed_change_pct), studyPercent(recovered.change_pct), recovered.n];
  });
  $("#studyTable").replaceChildren(studyTable(["Outcome", "Experimental change", "Published REMOD", "Archived reports", "Pairs"], rows));
}

function chooseStudy() {
  const study = activeStudy(); invalidateStudy();
  $("#studyRecipe").replaceChildren(...Object.entries(study.recipes).map(([id, r]) => studyOption(id, r.label)), studyOption("custom", "Custom ordered recipe"));
  $("#studyCustom").value = JSON.stringify(study.recipes.published.steps, null, 2);
  updateStudyRoster(); showStudySteps(); showStudyReference();
}

async function openStudies() {
  if (studySession.loading) return;
  if (!studySession.catalogue) {
    studySession.loading = true; studyControls(); studyStatus("Loading reference studies…");
    try {
      studySession.catalogue = await api("/api/studies");
      $("#studyChoice").replaceChildren(...Object.values(studySession.catalogue).map(s => studyOption(s.id, s.title)));
      chooseStudy();
    } catch (error) { studyStatus(error.message); return; }
    finally { studySession.loading = false; studyControls(); }
  }
  const files = state.files.map(({ name, content }) => ({ name, content }));
  const changed = files.length !== studySession.files.length || files.some((f, i) => f.name !== studySession.files[i].name || f.content !== studySession.files[i].content);
  studySession.files = files;
  if (changed && usingStudyWorkspace()) { invalidateStudy(); updateStudyRoster(); }
}

function distributionLabel(summary) {
  return summary ? formatNumber(summary.median, 2) + " [" + formatNumber(summary.q1, 2) + ", " + formatNumber(summary.q3, 2) + "]" : "—";
}

function showStudyResults(packet) {
  studySession.packet = packet;
  const report = packet.report, study = activeStudy();
  $("#studyCounts").textContent = report.completed + " completed, " + report.failed + " failed, " + report.attempted + " attempted. Each endpoint uses cells measured before and after the full recipe.";
  const rows = study.endpoint_order.map(key => {
    const p = report.paired[key];
    return [studyMetric(study, key, report.unit), p.n, formatNumber(p.before?.mean, 2), formatNumber(p.after?.mean, 2), studyPercent(p.change_pct),
      distributionLabel(p.before), distributionLabel(p.after), distributionLabel(p.delta)];
  });
  $("#studySummary").replaceChildren(studyTable(["Outcome", "Pairs", "Mean before", "Mean after", "Change of mean", "Median before [Q1, Q3]", "Median after [Q1, Q3]", "Paired Δ median [Q1, Q3]"], rows));
  $("#studyRadialResults").classList.toggle("hidden", !report.radial);
  if (report.radial) {
    const shells = [];
    for (const key of study.endpoint_order) {
      for (const [radius, p] of Object.entries(report.radial.shells[key]).sort((a, b) => Number(a[0]) - Number(b[0]))) {
        shells.push([studyMetric(study, key, report.unit), radius, p.n, formatNumber(p.before?.mean, 2), formatNumber(p.after?.mean, 2), formatNumber(p.delta?.mean, 2)]);
      }
    }
    const label = report.radial.eligible_pairs + " paired profiles, shell width " + report.radial.shell_width + " " + report.unit + ".";
    $("#studyShells").replaceChildren(element("p", "", label), studyTable(["Outcome", "Shell outer radius", "Pairs", "Mean before", "Mean after", "Mean paired Δ"], shells));
  }
  const cells = report.cells.map(row => [
    studyButton(row.cell, () => { $("#studyCell").value = row.cell; return executeStudy(row.cell); }, "study-cell-link"),
    row.status, ...study.endpoint_order.map(key => formatNumber(row.delta?.[key], 2)), row.error || "",
  ]);
  $("#studyRows").replaceChildren(studyTable(["Cell", "Status", ...study.endpoint_order.map(key => "Δ " + studyMetric(study, key, report.unit)), "Failure"], cells));
  $("#studyResults").classList.remove("hidden");
}

async function openStudyGeometry(name, content, segment) {
  if (state.busy) throw new Error("Wait for the current workspace operation to finish.");
  let file = state.files.find(f => f.name === name && f.content === content);
  if (!file) {
    if (state.files.length >= 128) throw new Error("The workspace already contains 128 files.");
    file = createFile(uniqueFileName(name), content);
    checkWorkspaceCapacity(new Map(), null, [file]); state.files.push(file);
  }
  discardPreview(false); state.activeId = file.id; state.selectedSegments.clear(); state.hoveredSegment = null;
  resetCamera(); switchView("workspace"); renderAll();
  await analyzeFiles([file]);
  if (activeFile() !== file || !file.analysis) return;
  if (segment != null && file.analysis.morphology.segments.has(segment)) {
    state.selectedSegments.add(segment); renderSelection(); focusSelection();
  }
}

function showStudyCell(report) {
  const study = activeStudy(), row = report.cells[0], detail = $("#studyDetail");
  const source = report.source === "reference" ? study.cells[row.cell] : null;
  detail.replaceChildren(element("h3", "", row.cell));
  if (source) {
    const meta = [source.archive + " archive", source.accession || "standalone accession unresolved", source.species, source.strain, source.source_condition, source.integrity];
    detail.append(element("p", "", meta.filter(Boolean).join(" · ")));
  }
  const endpointRows = study.endpoint_order.map(key => [studyMetric(study, key, report.unit), formatNumber(row.before?.[key], 3),
    formatNumber(row.after?.[key], 3), formatNumber(row.delta?.[key], 3)]);
  detail.append(studyTable(["Outcome", "Before", "After", "Paired Δ"], endpointRows));
  if (row.error) detail.append(element("p", "", (row.failed_step ? "Step " + row.failed_step + " failed. " : "") + row.error));
  const growth = row.steps.at(-1)?.failed_growth;
  if (growth) {
    const xyz = vector => vector.map(n => formatNumber(n, 3)).join(", ");
    const distance = growth.soma_distance == null ? "" : " Soma distance " + formatNumber(growth.soma_distance, 3) + " " + report.unit +
      ". " + growth.inward_attempts + " of " + growth.attempts + " candidate draws moved at least one endpoint inward.";
    detail.append(element("p", "", "At (" + xyz(growth.tip) + "), growth followed unit direction (" + xyz(growth.unit_direction) +
      ") on a " + growth.cone_angle_deg + "° cone. Requested step " + formatNumber(growth.step_length, 3) + " " + report.unit + "." + distance));
  }
  const actions = element("div", "study-actions"), swc = row.swc || {};
  const name = suffix => fitFileName(row.cell, suffix + ".swc");
  if (swc.before) actions.append(studyButton("Open original in 3D", () => openStudyGeometry(name(""), swc.before)));
  if (swc.after) actions.append(studyButton("Open remodeled in 3D", () => openStudyGeometry(name("_remodeled"), swc.after)));
  if (swc.failed_step_input) {
    const id = row.steps.at(-1)?.failed_segment_id;
    actions.append(studyButton(id == null ? "Open failed step in 3D" : "Inspect failed segment " + id + " in 3D",
      () => openStudyGeometry(name("_step_" + row.failed_step), swc.failed_step_input, id)));
  }
  if (source?.archived_file) actions.append(studyButton("Open archived edit in 3D", async () => {
    const archived = await api("/api/studies/source", { method: "POST", body: { study: study.id, cell: row.cell, kind: "archived" } });
    await openStudyGeometry(name("_archived"), archived.content);
  }));
  actions.append(studyButton("Export cell replay", () => download(fitFileName(row.cell, "_replay.json"), JSON.stringify(report, null, 2) + "\n", "application/json")));
  detail.append(actions);
  for (const step of row.steps) {
    const block = element("details"); block.append(element("summary", "", "Step " + step.step + " · " + stepDescription(step.parameters) + " · " + step.status));
    const selected = step.selected_ids;
    if (selected) {
      block.append(element("p", "", selected.length + " selected from " + step.eligible + " eligible segments. Selected IDs on this input are " + (selected.join(", ") || "none") + "."));
      const pool = element("details");
      pool.append(element("summary", "", "All eligible segment IDs"), element("p", "", step.eligible_ids.join(", ") || "None"));
      block.append(pool);
    }
    block.append(element("p", "", "Seed " + step.seed), element("p", "study-hash", "Input SHA-256 " + step.input_sha256));
    if (step.output_sha256) block.append(element("p", "study-hash", "Output SHA-256 " + step.output_sha256));
    if (step.delta) block.append(studyTable(["Outcome", "Step Δ"], study.endpoint_order.map(key => [studyMetric(study, key, report.unit), formatNumber(step.delta[key], 3)])));
    detail.append(block);
  }
  detail.classList.remove("hidden"); detail.scrollIntoView({ block: "start" });
}

async function executeStudy(cell) {
  if (studySession.busy) return;
  const study = activeStudy(), recipe = $("#studyRecipe").value;
  const generation = studySession.generation;
  try {
    const raw = $("#studySeed").value.trim();
    const seed = Number(raw);
    if (!/^[+-]?\d+$/.test(raw) || !Number.isSafeInteger(seed)) throw new Error("Enter an exactly representable integer seed.");
    const body = { study: study.id, recipe, seed, radial: $("#studyRadial").checked };
    if (recipe === "custom") body.steps = selectedStudySteps();
    if (cell) { body.cells = [cell]; body.include_swc = true; }
    let request = { method: "POST", body };
    if (usingStudyWorkspace()) {
      const files = cell ? studySession.files.filter(f => f.name.replace(/\.swc$/i, "") === cell) : studySession.files;
      if (!files.length) throw new Error("Import SWCs into the workspace first.");
      const records = files.map((f, index) => index === 0 ? { ...f, study_options: body } : f);
      request = { method: "POST", records };
    }
    studySession.busy = true; studyControls(); studyStatus(cell ? "Running " + cell + "…" : "Running the cohort…");
    const packet = await api("/api/studies/run", request);
    if (generation !== studySession.generation) return;
    if (cell) showStudyCell(packet.report); else showStudyResults(packet);
    studyStatus(cell ? cell + " · " + packet.report.cells[0].status : packet.report.completed + " of " + packet.report.attempted + " cells completed.");
  } catch (error) { if (generation === studySession.generation) studyStatus(error.message); }
  finally { studySession.busy = false; studyControls(); }
}

$("#studyChoice").addEventListener("change", chooseStudy);
$("#studyRoster").addEventListener("change", () => { invalidateStudy(); updateStudyRoster(); showStudySteps(); });
$("#studyRecipe").addEventListener("change", () => {
  invalidateStudy();
  const preset = activeStudy().recipes[$("#studyRecipe").value];
  if (preset) $("#studyCustom").value = JSON.stringify(preset.steps, null, 2);
  showStudySteps();
});
$("#studyCustom").addEventListener("input", () => { invalidateStudy(); showStudySteps(); });
$("#studySeed").addEventListener("input", invalidateStudy);
$("#studyRadial").addEventListener("change", invalidateStudy);
$("#studyRun").addEventListener("click", () => executeStudy(null));
$("#studyPreview").addEventListener("click", () => executeStudy($("#studyCell").value));
for (const format of ["json", "csv"]) {
  const id = format === "json" ? "#studyJson" : "#studyCsv";
  $(id).addEventListener("click", () => {
    const packet = studySession.packet;
    if (!packet) return;
    const r = packet.report, name = [r.study, r.recipe, "seed", r.seed].join("-") + "." + format;
    download(name, format === "csv" ? packet.csv : JSON.stringify(r, null, 2) + "\n", format === "csv" ? "text/csv" : "application/json");
  });
}

// A shared link can open the studies directly, including in an empty workspace.
if (window.location.hash === "#studies") switchView("studies");
