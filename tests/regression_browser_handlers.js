"use strict";
// Test browser handlers with a minimal DOM; this is not a real-browser test.
// Covers: run-button locking, page progress bars, Run Log live console,
// live progress bar / Current Run fields, Bulk Downloads progress, API-key
// clearing and the 24 h idle close.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");

function node(extra) {
  return Object.assign({value: "", textContent: "", className: "", style: {}, attrs: {},
    children: [], disabled: false,
    setAttribute(name, value) { this.attrs[name] = String(value); },
    appendChild(child) {
      if (child && child.isFragment) child.children.forEach(c => this.children.push(c));
      else this.children.push(child);
      return child;
    },
    removeChild(child) { this.children.splice(this.children.indexOf(child), 1); },
    get childElementCount() { return this.children.length; },
    get firstChild() { return this.children[0] || null; }}, extra || {});
}
const label = node(), percent = node(), fill = node(), track = node(), icon = node();
const stage = node();
const children = {".xs-stage-label": label, ".xs-stage-percent": percent,
  ".xs-stage-fill": fill, ".xs-stage-track": track, i: icon};
stage.querySelector = selector => children[selector];
const key = node(), consoleBox = node({scrollHeight: 88, scrollTop: 0, clientHeight: 0});
const counter = node(), follow = node({checked: true});
const runBar = node({className: "progress-bar progress-bar-info xs-rp-bar"});
const bulkBar = node({className: "progress-bar progress-bar-info"}), bulkStatus = node();
const prepareBulk = node({classList: {toggled: null, toggle(c, on) { this.toggled = on; }}});
const fields = {};
["xs_rl_section", "xs_rl_action", "xs_rl_status", "xs_rl_started", "xs_rl_finished",
 "xs_rl_params", "xs_rl_detail"].forEach(id => { fields[id] = node(); });
const runButton = Object.assign(node(), {id: "run_cluster"});
const cancelButton = Object.assign(node(), {id: "cancel_job"});
const elements = Object.assign({cluster_progress: stage, gpt_api_key: key,
  "xs-live-console": consoleBox, xs_bulk_progress_bar: bulkBar, xs_bulk_status: bulkStatus,
  prepare_bulk: prepareBulk}, fields);
const handlers = {}, events = {}, windowEvents = {}, intervals = [], inputs = [], overlays = [];
let now = 100000;
const context = {
  Date: class extends Date { static now() { return now; } },
  document: {getElementById: id => elements[id] || null,
    querySelector: sel => sel === ".xs-console-count" ? counter : sel === ".xs-console-follow" ? follow : null,
    querySelectorAll: sel => sel === ".xs-rp-bar" ? [runBar] : [runButton, cancelButton],
    createElement: () => node(),
    createDocumentFragment: () => node({isFragment: true}),
    body: {appendChild: element => overlays.push(element)}},
  // Like Shiny: a message handler must take exactly one argument.
  Shiny: {addCustomMessageHandler: (name, handler) => {
      if (typeof handler !== "function" || handler.length !== 1)
        throw new Error("handler must be a function that takes one argument.");
      handlers[name] = handler;
    },
    setInputValue: (name, value) => inputs.push({name, value})}
};
context.window = {
  Shiny: context.Shiny,
  addEventListener: (name, handler) => { windowEvents[name] = handler; },
  setInterval: callback => { intervals.push(callback); return intervals.length; },
  clearInterval: () => {},
  setTimeout: () => 0,
  jQuery: () => ({on: (name, a, b) => { (events[name] = events[name] || []).push(typeof a === "function" ? a : b); },
    first: () => ({length: 0}), each: () => {}})
};
vm.runInNewContext(fs.readFileSync("www/xsdavis.js", "utf8"), context);

for (const name of ["xs-idle-close", "xs-job-busy", "xs-stage-update", "xs-console-append",
                    "xs-run-progress", "xs-run-meta", "xs-log-line", "xs-clear-secret"])
  assert.equal(typeof handlers[name], "function", "missing handler " + name);
assert.equal(key.attrs.autocomplete, "off");
assert.equal(key.attrs.spellcheck, "false");

// run buttons are locked while a background analysis runs; Cancel stays usable
handlers["xs-job-busy"](true);
assert.equal(runButton.disabled, true);
assert.notEqual(cancelButton.disabled, true);
handlers["xs-job-busy"](false);
assert.equal(runButton.disabled, false);

// live progress bar at the top of an analysis page
handlers["xs-stage-update"]({id: "cluster", value: 0.35, state: "running",
  label: "<b>Neighbor graph</b>"});
assert.equal(label.textContent, "<b>Neighbor graph</b>");
assert.equal(percent.textContent, "35%");
assert.equal(fill.style.width, "35%");
assert.match(fill.className, /progress-bar-striped active/);
assert.equal(track.attrs["aria-valuenow"], "35");
handlers["xs-stage-update"]({id: "cluster", value: 2, state: "failed", label: "Failed"});
assert.equal(stage.className, "xs-stage xs-stage-failed");
assert.equal(percent.textContent, "100%");
assert.match(fill.className, /progress-bar-danger/);
assert.equal(icon.className, "fas fa-triangle-exclamation");
handlers["xs-stage-update"]({id: "missing", value: 0.5});

// Bulk Downloads progress follows the "download" stage
handlers["xs-stage-update"]({id: "download", value: 0.5, state: "running", label: "Figures"});
assert.equal(bulkBar.style.width, "50%");
assert.equal(bulkBar.textContent, "50%");
assert.match(bulkStatus.textContent, /^Running\nFigures/);
assert.equal(prepareBulk.classList.toggled, true);
handlers["xs-stage-update"]({id: "download", value: 1, state: "complete", label: "Bulk ZIP ready"});
assert.match(bulkBar.className, /progress-bar-success/);
assert.match(bulkStatus.textContent, /^Completed/);

// Run Log live console: text only (never HTML), typed lines, line counter
handlers["xs-console-append"]({entries: [{t: "cmd", x: "> xs_preprocess(obj)"},
  {t: "error", x: "<script>alert(1)</script>"}]});
assert.equal(consoleBox.children.length, 2);
assert.equal(consoleBox.children[0].className, "cl cl-cmd");
assert.equal(consoleBox.children[1].textContent, "<script>alert(1)</script>");
assert.equal(counter.textContent, "2 lines");
assert.equal(consoleBox.scrollTop, 88);
handlers["xs-log-line"]("Normalization started");
assert.equal(consoleBox.children.at(-1).textContent, "Normalization started");

// Run Log live progress bar and Current Run fields
handlers["xs-run-meta"]({section: "Xenium Analysis > Clustering and UMAP", action: "Clustering",
  status: "Running", started: "2026-10-21 10:00:00", finished: "", params: "cluster_k = 20"});
assert.equal(fields.xs_rl_section.textContent, "Xenium Analysis > Clustering and UMAP");
assert.equal(fields.xs_rl_params.textContent, "cluster_k = 20");
handlers["xs-run-progress"]({state: "running", percent: 42.6, title: "Clustering",
  section: "Xenium Analysis > Clustering and UMAP", step_label: "Run UMAP", activity: "", elapsed_ms: 65000});
assert.equal(runBar.style.width, "42.6%");
assert.equal(runBar.textContent, "42%");
assert.match(runBar.className, /xs-rp-bar/);
assert.match(runBar.className, /progress-bar-striped/);
assert.equal(fields.xs_rl_status.textContent, "Running");
assert.match(fields.xs_rl_detail.textContent, /Run UMAP\nElapsed 1:05/);
handlers["xs-run-progress"]({state: "completed", percent: 100, title: "Clustering", elapsed_ms: 70000});
assert.match(runBar.className, /progress-bar-success/);
assert.equal(fields.xs_rl_status.textContent, "Completed");

// API key is cleared after use and when the session disconnects
key.value = "fake-test-key";
handlers["xs-clear-secret"]({id: "gpt_api_key"});
assert.equal(key.value, "");
assert.equal(inputs.at(-1).name, "gpt_api_key");
assert.equal(inputs.at(-1).value, "");
key.value = "unsubmitted-test-key";
events["shiny:disconnected"].forEach(f => f());
assert.equal(key.value, "");
events["shiny:connected"].forEach(f => f());

// 24 h idle close
intervals[0]();
now += 60001;
windowEvents.click();
assert.equal(inputs.at(-1).name, "xs_activity");
now += 24 * 60 * 60 * 1000;
intervals[0]();
assert.equal(overlays.length, 1);
assert.equal(overlays[0].id, "xs-idle-overlay");
assert.equal(inputs.at(-1).name, "xs_idle_timeout");
handlers["xs-idle-close"]({});
assert.equal(overlays.length, 1);
process.stdout.write("XeniumFlow browser-handler regression test passed\n");
