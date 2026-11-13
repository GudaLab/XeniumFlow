/* =============================================================================
   XeniumFlow browser code
     * 24 h idle timer (closes the R session after inactivity)
     * run buttons disabled while a background analysis runs
     * live progress bar of each analysis page ("xs-stage-update")
     * Run Log page: live console ("xs-console-append"), live progress bar,
       Current Run fields ("xs-run-progress" / "xs-run-meta") and the
       percentage badge of the Run Log item in the sidebar
     * Bulk Downloads progress bar and status
     * show / hide buttons of the figure and table boxes
     * page and button logging for the Run Log ("xs_click_event")
   ============================================================================= */
(function () {
  "use strict";

  var IDLE_LIMIT = 24 * 60 * 60 * 1000;
  var MAX_LINES = 20000;
  var lastActivity = Date.now();
  var lastSentActivity = 0;
  var lastHeartbeat = 0;
  var closed = false;
  var jq = window.jQuery || null;

  function byId(id) { return document.getElementById(id); }
  function query(selector) {
    return document.querySelector ? document.querySelector(selector) : null;
  }

  // ---------------- 24 h idle timer ----------------
  function sendActivity() {
    if (closed || !window.Shiny || !Shiny.setInputValue) return;
    if (lastActivity <= lastSentActivity || Date.now() - lastHeartbeat < 60000) return;
    lastSentActivity = lastActivity;
    lastHeartbeat = Date.now();
    Shiny.setInputValue("xs_activity", lastActivity, {priority: "event"});
  }

  function touch() {
    if (closed) return;
    lastActivity = Date.now();
    sendActivity();
  }
  ["mousemove", "mousedown", "keydown", "scroll", "touchstart", "click", "wheel"]
    .forEach(function (eventName) {
      window.addEventListener(eventName, touch, {capture: true, passive: true});
    });

  function closeForIdle() {
    if (closed) return;
    closed = true;
    var overlay = document.createElement("div");
    overlay.id = "xs-idle-overlay";
    overlay.style.cssText = [
      "position:fixed", "inset:0", "z-index:200000", "background:rgba(31,59,87,.97)",
      "color:white", "display:flex", "align-items:center", "justify-content:center",
      "font-family:'Source Sans Pro',system-ui,sans-serif", "text-align:center", "padding:30px"
    ].join(";");
    overlay.innerHTML = '<div><div style="font-size:52px;margin-bottom:18px">&#9201;</div>' +
      '<h2 style="color:white">XeniumFlow session closed</h2>' +
      '<p style="font-size:17px;color:#eaf2f8">This application was inactive for 24 hours, so its R session was closed to release server resources.</p>' +
      '<button onclick="window.location.reload()" style="margin-top:18px;padding:12px 22px;border:0;border-radius:4px;background:#3c8dbc;color:white;font-weight:700">Start a new session</button></div>';
    document.body.appendChild(overlay);
    if (window.Shiny && Shiny.setInputValue) {
      Shiny.setInputValue("xs_idle_timeout", Date.now(), {priority: "event"});
    }
  }

  window.setInterval(function () {
    sendActivity();
    if (!closed && Date.now() - lastActivity >= IDLE_LIMIT) closeForIdle();
  }, 60000);

  // ---------------- live console (Run Log page) ----------------
  function consoleBox() { return byId("xs-live-console"); }
  function followOn() {
    var el = query(".xs-console-follow");
    return !el || el.checked;
  }
  function nearBottom(el) {
    return !el.clientHeight || el.scrollHeight - el.scrollTop - el.clientHeight < 40;
  }
  function scrollToEnd() {
    var el = consoleBox();
    if (el && followOn()) el.scrollTop = el.scrollHeight;
  }
  function updateCount() {
    var el = consoleBox();
    var counter = query(".xs-console-count");
    if (el && counter) counter.textContent = Number(el.childElementCount || 0).toLocaleString() + " lines";
  }
  function appendEntries(message) {
    var el = consoleBox();
    if (!el || !message || !message.entries) return;
    var follow = nearBottom(el);
    var frag = document.createDocumentFragment ? document.createDocumentFragment() : el;
    for (var i = 0; i < message.entries.length; i++) {
      var entry = message.entries[i];
      var line = document.createElement("div");
      line.className = "cl cl-" + (entry.t || "out");
      line.textContent = String(entry.x === undefined || entry.x === null ? "" : entry.x);
      frag.appendChild(line);
    }
    if (frag !== el) el.appendChild(frag);
    var extra = (el.childElementCount || 0) - MAX_LINES;
    while (extra-- > 0 && el.firstChild) el.removeChild(el.firstChild);
    updateCount();
    if (follow || followOn()) scrollToEnd();
  }

  // ---------------- live progress (Run Log page, sidebar badge) ----------------
  var progressTimer = null;
  var progressStart = null;
  var detailStep = "", detailActivity = "", detailElapsed = "";

  function formatElapsed(ms) {
    var s = Math.max(0, Math.floor(ms / 1000));
    var h = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60), sec = s % 60;
    var pad = function (n) { return (n < 10 ? "0" : "") + n; };
    return (h > 0 ? h + ":" + pad(m) : m) + ":" + pad(sec);
  }
  function setField(id, value) {
    if (value === undefined || value === null) return;
    var el = byId(id);
    if (el) el.textContent = String(value);
  }
  function renderDetail() {
    var parts = [];
    if (detailStep) parts.push(detailStep);
    if (detailActivity) parts.push(detailActivity);
    if (detailElapsed) parts.push(detailElapsed);
    setField("xs_rl_detail", parts.length ? parts.join("\n") : "No analysis is currently running.");
  }
  function setElapsed(ms) {
    detailElapsed = "Elapsed " + formatElapsed(ms);
    renderDetail();
  }
  function paintBar(bar, state, percent) {
    if (!bar) return;
    var cls = "progress-bar " + (state === "running" ? "progress-bar-striped active" :
      state === "completed" ? "progress-bar-success" :
      (state === "failed" || state === "cancelled") ? "progress-bar-danger" : "progress-bar-info");
    var keep = (bar.className || "").split(/\s+/).filter(function (c) {
      return c && c.indexOf("progress-bar") !== 0 && c !== "active";
    });
    bar.className = keep.concat(cls.split(" ")).join(" ");
    bar.style.width = percent + "%";
    if (bar.setAttribute) bar.setAttribute("aria-valuenow", Math.floor(percent));
    bar.textContent = Math.floor(percent) + "%";
  }
  function runLogBadge(state, percent) {
    if (!jq) return;
    var link = jq('.sidebar-menu a[data-value="console"]').first();
    if (!link || !link.length) return;
    var badge = link.find(".xs-runlog-badge");
    if (!badge.length) {
      badge = jq('<span class="xs-runlog-badge" aria-hidden="true"></span>');
      var holder = link.children("span").first();
      (holder.length ? holder : link).append(badge);
    }
    badge.removeClass("done failed");
    if (state === "running") badge.text(Math.floor(percent) + "%");
    else if (state === "completed") badge.addClass("done").text("done");
    else badge.addClass("failed").text(state === "cancelled" ? "stopped" : "failed");
    badge.show();
  }
  function updateRunProgress(message) {
    if (!message) return;
    var state = message.state || "running";
    var percent = Math.max(0, Math.min(100, Number(message.percent) || 0));
    var bars = document.querySelectorAll ? document.querySelectorAll(".xs-rp-bar") : [];
    for (var i = 0; i < bars.length; i++) paintBar(bars[i], state, percent);
    setField("xs_rl_status", state === "running" ? "Running" : state === "completed" ? "Completed" :
      state === "cancelled" ? "Cancelled" : state === "failed" ? "Failed" : "Idle");
    if (message.title) setField("xs_rl_action", message.title);
    if (message.section) setField("xs_rl_section", message.section);
    detailStep = message.step_label || "";
    detailActivity = message.activity || "";
    runLogBadge(state, percent);
    if (state === "running") {
      progressStart = Date.now() - (Number(message.elapsed_ms) || 0);
      setElapsed(Number(message.elapsed_ms) || 0);
      if (progressTimer === null) {
        progressTimer = window.setInterval(function () {
          if (progressStart !== null) setElapsed(Date.now() - progressStart);
        }, 1000);
      }
    } else {
      if (progressTimer !== null) { window.clearInterval(progressTimer); progressTimer = null; }
      progressStart = null;
      setElapsed(Number(message.elapsed_ms) || 0);
    }
  }
  function updateRunMeta(message) {
    if (!message) return;
    setField("xs_rl_section", message.section);
    setField("xs_rl_action", message.action);
    setField("xs_rl_status", message.status);
    setField("xs_rl_started", message.started);
    setField("xs_rl_finished", message.finished);
    setField("xs_rl_params", message.params);
  }

  // ---------------- Bulk Downloads progress ----------------
  var bulkStarted = null;
  function updateBulkProgress(message) {
    var bar = byId("xs_bulk_progress_bar");
    var status = byId("xs_bulk_status");
    var value = Math.max(0, Math.min(1, Number(message.value) || 0));
    var state = message.state === "complete" ? "completed" : message.state === "failed" ? "failed" :
      message.state === "running" ? "running" : "idle";
    if (state === "running" && bulkStarted === null) bulkStarted = new Date();
    paintBar(bar, state, Math.round(100 * value));
    var button = byId("prepare_bulk");
    if (button && button.classList) button.classList.toggle("xs-download-busy", state === "running");
    if (status) {
      var text = (state === "running" ? "Running" : state === "completed" ? "Completed" :
        state === "failed" ? "Failed" : "Idle") + "\n" + String(message.label || "");
      if (state === "completed" || state === "failed") {
        text += "\nFinished at: " + new Date().toLocaleString();
        bulkStarted = null;
      }
      status.textContent = text;
    }
  }

  // ---------------- page progress bars ----------------
  function updateStage(message) {
    if (!message || !message.id) return;
    if (message.id === "download") updateBulkProgress(message);
    var stage = byId(message.id + "_progress");
    if (!stage) return;
    var value = Math.max(0, Math.min(1, Number(message.value) || 0));
    var state = ["idle", "running", "complete", "failed"].indexOf(message.state) >= 0 ?
      message.state : "running";
    stage.className = "xs-stage xs-stage-" + state;
    var label = stage.querySelector(".xs-stage-label");
    var percent = stage.querySelector(".xs-stage-percent");
    var fill = stage.querySelector(".xs-stage-fill");
    var track = stage.querySelector(".xs-stage-track");
    var icon = stage.querySelector("i");
    if (label) label.textContent = String(message.label || "");
    if (percent) percent.textContent = Math.round(100 * value) + "%";
    if (fill) {
      fill.style.width = (100 * value) + "%";
      fill.className = "xs-stage-fill progress-bar " + (state === "running" ? "progress-bar-striped active" :
        state === "complete" ? "progress-bar-success" : state === "failed" ? "progress-bar-danger" : "progress-bar-info");
    }
    if (track) {
      track.setAttribute("aria-valuenow", Math.round(100 * value));
      track.setAttribute("aria-valuetext", String(message.label || ""));
    }
    if (icon) icon.className = "fas fa-" + (state === "complete" ? "circle-check" :
      state === "failed" ? "triangle-exclamation" : "spinner");
  }

  // ---------------- Shiny message handlers ----------------
  function registerHandlers() {
    if (!window.Shiny || !Shiny.addCustomMessageHandler) return false;
    // Shiny requires message handlers that take exactly one argument.
    Shiny.addCustomMessageHandler("xs-idle-close", function (message) { closeForIdle(); });
    Shiny.addCustomMessageHandler("xs-job-busy", function (busy) {
      document.querySelectorAll("button.action-button").forEach(function (button) {
        if (/^(run_|load_data$|prepare_|apply_|remove_|learn_|order_)/.test(button.id)) button.disabled = !!busy;
      });
    });
    // Cancel for runs in the app's own R process (Bulk ZIP, .rds export):
    // Shiny reads no input while they run, so the button also calls this URL.
    Shiny.addCustomMessageHandler("xs-cancel-url", function (message) {
      window.xsCancelUrl = message && message.url ? message.url : null;
    });
    Shiny.addCustomMessageHandler("xs-stage-update", updateStage);
    Shiny.addCustomMessageHandler("xs-console-append", appendEntries);
    Shiny.addCustomMessageHandler("xs-run-progress", updateRunProgress);
    Shiny.addCustomMessageHandler("xs-run-meta", updateRunMeta);
    // Older plain-text log line message: shown in the live console.
    Shiny.addCustomMessageHandler("xs-log-line", function (line) {
      appendEntries({entries: [{t: "out", x: line}]});
    });
    Shiny.addCustomMessageHandler("xs-clear-secret", function (message) {
      var id = message && message.id ? message.id : "gpt_api_key";
      var input = byId(id);
      if (input) {
        input.value = "";
        input.setAttribute("autocomplete", "off");
        Shiny.setInputValue(id, "", {priority: "event"});
      }
    });
    return true;
  }
  if (!registerHandlers()) {
    var registrationTimer = window.setInterval(function () {
      if (registerHandlers()) window.clearInterval(registrationTimer);
    }, 250);
  }

  function protectKeyField() {
    var key = byId("gpt_api_key");
    if (key) {
      key.setAttribute("autocomplete", "off");
      key.setAttribute("autocapitalize", "none");
      key.setAttribute("spellcheck", "false");
    }
  }
  protectKeyField();

  if (jq) {
    // Shiny's connection lifecycle events are jQuery events, not native DOM
    // events. Also erase an unsubmitted key when its session disconnects.
    jq(document).on("shiny:connected", protectKeyField);
    jq(document).on("shiny:disconnected", function () {
      var key = byId("gpt_api_key");
      if (key) key.value = "";
    });

    // ---- console toolbar ----
    jq(document).on("change", ".xs-console-follow", scrollToEnd);
    jq(document).on("change", ".xs-console-wrap", function () {
      jq("#xs-live-console").toggleClass("nowrap", !this.checked);
    });
    jq(document).on("change", ".xs-console-filter", function () {
      var el = jq("#xs-live-console");
      el.removeClass("filter-actions filter-commands filter-issues");
      if (this.value !== "all") el.addClass("filter-" + this.value);
      scrollToEnd();
    });
    jq(document).on("click", ".xs-console-clear", function () {
      var el = consoleBox();
      if (el) { el.innerHTML = ""; updateCount(); }
    });
    jq(document).on("shown.bs.tab", "a", function (e) {
      if (jq(e.target).attr("data-value") === "console") window.setTimeout(scrollToEnd, 50);
    });

    // ---- show / hide buttons of the boxes ----
    var labelBoxToggles = function () {
      jq('.box .btn-box-tool[data-widget="collapse"]').each(function () {
        var hidden = jq(this).closest(".box").hasClass("collapsed-box");
        jq(this).attr("title", hidden ? "Show" : "Hide").attr("aria-label", hidden ? "Show" : "Hide");
      });
    };
    jq(document).on("click", '.box .btn-box-tool[data-widget="collapse"]', function () {
      var box = jq(this).closest(".box");
      window.setTimeout(function () {
        labelBoxToggles();
        // plots and tables in a box that was just shown are drawn again
        box.trigger("shown");
        jq(window).trigger("resize");
      }, 600);
    });
    jq(document).on("shiny:connected", labelBoxToggles);

    // ---- editable tables (sample / condition grids): Enter saves the cell ----
    // DT saves an edited cell when its input loses focus; Enter does the same.
    jq(document).on("keydown", "table.dataTable tbody td input[type='text']", function (e) {
      if (e.key === "Enter" || e.keyCode === 13) { e.preventDefault(); this.blur(); }
    });

    // ---- button clicks for the Run Log ----
    var pageOf = function (el) {
      var pane = jq(el).closest(".tab-pane[id^='shiny-tab-']");
      return pane.length ? String(pane.attr("id")).replace("shiny-tab-", "") : "";
    };
    jq(document).on("click", ".action-button, .shiny-download-link", function (e) {
      if (!(window.Shiny && Shiny.setInputValue)) return;
      var el = jq(e.currentTarget);
      // a download button wraps its download link; the link's click is logged
      if (el.is("button") && el.find("a.shiny-download-link").length) return;
      var id = el.attr("id") || "";
      if (!id || /api_key|password|secret|token/i.test(id)) return;
      var label = el.is("a") && el.parent().is("button") ? el.parent().text() : el.text();
      Shiny.setInputValue("xs_click_event", {
        id: id, label: jq.trim(label || "").slice(0, 120), page: pageOf(el), nonce: Date.now()
      }, {priority: "event"});
    });
  }
  document.addEventListener("click", function (event) {
    var button = event.target && event.target.closest ? event.target.closest("#cancel_job") : null;
    if (!button || !window.xsCancelUrl || !window.fetch) return;
    var url = window.xsCancelUrl + (window.xsCancelUrl.indexOf("?") === -1 ? "?" : "&") + "t=" + Date.now();
    window.fetch(url, {cache: "no-store", credentials: "same-origin"}).catch(function () {});
  }, true);
})();

/* ---------------------------------------------------------------
   Editable sample tables (.davis-sheet; as on the TetonFlow sample
   sheet). DT opens a cell editor on a double-click and saves it only when
   it loses focus. Here a single click opens a cell with its text selected,
   so typing replaces it; Enter saves and opens the cell below (Shift+Enter
   the one above), Tab the next editable cell to the right (Shift+Tab
   left), Esc cancels. A block pasted from a spreadsheet fills the cells
   below the one it lands on. Locked columns (td.davis-locked) never open.
   --------------------------------------------------------------- */
(function () {
  if (window.davisSheetReady) return;
  window.davisSheetReady = true;
  function editorCell(el) {
    return el && el.tagName === "INPUT" && el.closest ? el.closest(".davis-sheet td") : null;
  }
  // DT's own cell editor (opened by a double-click), or -- when that does
  // not open, e.g. with another DT version or in the RStudio viewer -- a
  // small editor of our own that saves through the DataTables API and sends
  // the same <table id>_cell_edit (row, col, value) event to the server.
  function ownEditor(td) {
    var tbl = td.closest ? td.closest("table") : null;
    if (!tbl || !$.fn.dataTable || !$.fn.dataTable.isDataTable(tbl)) return null;
    var api = $(tbl).DataTable(), cell = api.cell(td), idx = cell.index();
    if (!idx) return null;
    var old = cell.data();
    var inp = document.createElement("input");
    inp.type = "text"; inp.className = "davis-own-editor";
    inp.value = old === null || old === undefined ? "" : String(old);
    td.textContent = ""; td.appendChild(inp);
    var saved = false;
    inp.addEventListener("blur", function () {
      if (saved) return; saved = true;
      var v = inp.value;
      cell.data(v);                                // shows the value, removes the input
      var box = tbl.closest ? tbl.closest(".datatables") : null;
      if (box && box.id && window.Shiny && Shiny.setInputValue)
        Shiny.setInputValue(box.id + "_cell_edit", {row: idx.row + 1, col: idx.column, value: v},
                            {priority: "event"});
    });
    return inp;
  }
  function openCell(td) {
    if (!td || td.classList.contains("davis-locked")) return null;
    var inp = td.querySelector("input");
    if (!inp) { $(td).trigger("dblclick"); inp = td.querySelector("input"); }
    if (!inp && window.MouseEvent) {
      td.dispatchEvent(new MouseEvent("dblclick", {bubbles: true, cancelable: true, view: window}));
      inp = td.querySelector("input");
    }
    if (!inp) inp = ownEditor(td);
    if (inp) {
      if (inp.dataset.davisOrig === undefined) inp.dataset.davisOrig = inp.value;
      inp.focus(); inp.select();
    }
    return inp;
  }
  function nextCell(tr, col, dir) {
    var c = col + dir;
    while (tr) {
      while (c >= 0 && c < tr.children.length) {
        if (!tr.children[c].classList.contains("davis-locked")) return tr.children[c];
        c += dir;
      }
      tr = dir > 0 ? tr.nextElementSibling : tr.previousElementSibling;
      c = dir > 0 ? 0 : (tr ? tr.children.length - 1 : -1);
    }
    return null;
  }
  // a click anywhere in a cell (also on text wrapped in an element) opens it
  $(document).on("click", ".davis-sheet table.dataTable tbody td", function (e) {
    if (e.target && e.target.tagName === "INPUT") return;
    openCell(this);
  });
  document.addEventListener("keydown", function (e) {
    var td = editorCell(e.target);
    if (!td) return;
    var inp = e.target, tr = td.parentElement;
    var col = Array.prototype.indexOf.call(tr.children, td);
    var next = null;
    if (e.key === "Enter") {
      var tr2 = e.shiftKey ? tr.previousElementSibling : tr.nextElementSibling;
      next = tr2 ? tr2.children[col] : null;
    } else if (e.key === "Tab") {
      next = nextCell(tr, col, e.shiftKey ? -1 : 1);
    } else if (e.key === "Escape") {
      if (inp.dataset.davisOrig !== undefined) inp.value = inp.dataset.davisOrig;
      e.preventDefault(); inp.blur(); return;
    } else {
      return;
    }
    e.preventDefault(); e.stopPropagation();
    inp.blur();                                   // DT saves on blur
    if (next) openCell(next);
  }, true);
  document.addEventListener("paste", function (e) {
    var td = editorCell(e.target);
    if (!td) return;
    var cd = e.clipboardData || window.clipboardData;
    var txt = cd ? cd.getData("text") : "";
    if (!txt || !/[\t\n\r]/.test(txt.replace(/[\r\n]+$/, ""))) return;
    e.preventDefault();
    var rows = txt.replace(/[\r\n]+$/, "").split(/\r?\n/);
    var inp = e.target, tr = td.parentElement;
    var col = Array.prototype.indexOf.call(tr.children, td);
    inp.value = rows[0].split("\t")[0];
    inp.blur();
    var r = tr;
    rows.forEach(function (line, i) {
      if (!r) return;
      var cells = line.split("\t"), c = col;
      cells.forEach(function (v) {
        var cell = r.children[c];
        if (cell && !(i === 0 && c === col) && !cell.classList.contains("davis-locked")) {
          var box = openCell(cell);
          if (box) { box.value = v; box.blur(); }
        }
        c += 1;
      });
      r = r.nextElementSibling;
    });
  }, true);
})();
