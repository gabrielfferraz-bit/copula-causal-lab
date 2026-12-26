// Compatibility shim: the typed-array polyfill bundled with plotly/htmlwidgets calls GLOBAL.WebModule.exports(...) and throws
// "GLOBAL is not defined" when no WebModule loader exists. Modern browsers have native typed arrays, so a no-op loader is enough.
(function () { if (typeof window.GLOBAL === "undefined") window.GLOBAL = window; if (!window.WebModule) window.WebModule = { exports: function () { return undefined; } }; })();
// Copula Causal Lab -- client-side helpers: animated SVG DAG states, progressive steppers, tooltips, MathJax on tab show
(function () {
  var STATES = ["selected", "parent", "child", "ancestor", "descendant", "dim", "highlight", "conditioned", "open", "blocked", "cut", "causal", "backdoor", "invariant", "replaced", "cycle", "hidden"];
  function applyStates(el, list) {
    STATES.forEach(function (s) { el.classList.remove("st-" + s); });
    if (typeof list === "string") list = [list];
    (list || []).forEach(function (s) { el.classList.add("st-" + s); });
  }
  function init() {
    if (!window.Shiny || !Shiny.addCustomMessageHandler) { return setTimeout(init, 60); }
    Shiny.addCustomMessageHandler("dag-state", function (msg) {
      var svg = document.getElementById(msg.svg); if (!svg) return;
      svg.querySelectorAll("[data-node]").forEach(function (n) { applyStates(n, (msg.nodes || {})[n.dataset.node]); });
      svg.querySelectorAll("[data-edge]").forEach(function (e) { applyStates(e, (msg.edges || {})[e.dataset.edge]); });
      svg.querySelectorAll("[data-mech]").forEach(function (m) { applyStates(m, (msg.mechs || {})[m.dataset.mech]); });
      if (msg.labels) Object.keys(msg.labels).forEach(function (k) {
        var t = svg.querySelector('[data-node="' + k + '"] .nlabel, [data-mech="' + k + '"] .mlabel'); if (t) t.textContent = msg.labels[k]; });
    });
    Shiny.addCustomMessageHandler("scroll-top", function (msg) { window.scrollTo({ top: 0, behavior: "smooth" }); });
  }
  init();

  document.addEventListener("click", function (ev) {
    var svg = ev.target.closest && ev.target.closest(".dag-svg");
    if (svg && svg.dataset.input && window.Shiny) {
      var n = ev.target.closest(".node.clickable"), e = ev.target.closest(".edge.clickable");
      if (n) Shiny.setInputValue(svg.dataset.input, { type: "node", id: n.dataset.node, nonce: Math.random() }, { priority: "event" });
      else if (e) Shiny.setInputValue(svg.dataset.input, { type: "edge", id: e.dataset.edge, nonce: Math.random() }, { priority: "event" });
    }
    var t = ev.target.closest && ev.target.closest(".term");
    document.querySelectorAll(".term.open").forEach(function (x) { if (x !== t) x.classList.remove("open"); });
    if (t) t.classList.toggle("open");
    var b = ev.target.closest && ev.target.closest("[data-stepper-act]");
    if (b) {
      var box = document.getElementById(b.dataset.stepper); if (!box) return;
      var cur = parseInt(box.dataset.current || "0", 10), a = b.dataset.stepperAct;
      renderStepper(box, a === "next" ? cur + 1 : a === "prev" ? cur - 1 : a === "all" ? 9999 : 0);
    }
  });

  function renderStepper(box, k) {
    var steps = box.querySelectorAll(".step"), max = steps.length;
    k = Math.max(0, Math.min(max, k)); box.dataset.current = k;
    steps.forEach(function (s) { var i = parseInt(s.dataset.step, 10); s.classList.toggle("revealed", i <= k); s.classList.toggle("active", i === k); });
    var lab = box.querySelector(".stepper-count"); if (lab) lab.textContent = k + " / " + max;
    if (window.Shiny && Shiny.setInputValue && box.dataset.input) Shiny.setInputValue(box.dataset.input, k, { priority: "event" });
  }
  document.addEventListener("DOMContentLoaded", function () {
    document.querySelectorAll(".stepper").forEach(function (b) { renderStepper(b, parseInt(b.dataset.start || "1", 10)); });
  });

  // MathJax 2 is loaded by withMathJax() in app.R. Queue typesetting rather
  // than calling it immediately, because the dependency can finish loading
  // after Shiny has rendered the first tab.
  function queueMathJax(target, attempt) {
    if (!target || !document.documentElement.contains(target)) return;
    if (window.MathJax && MathJax.Hub && MathJax.Hub.Queue) {
      MathJax.Hub.Queue(["Typeset", MathJax.Hub, target]);
    } else if (attempt < 40) {
      window.setTimeout(function () { queueMathJax(target, attempt + 1); }, 100);
    }
  }

  function isVisible(el) {
    return !!(el && (el.offsetWidth || el.offsetHeight || el.getClientRects().length));
  }

  function typesetVisible() {
    document.querySelectorAll(".learn-wrap .lazy-math").forEach(function (pane) {
      if (isVisible(pane)) {
        pane.classList.remove("tex2jax_ignore", "lazy-math");
        queueMathJax(pane, 0);
      }
    });
  }

  function typesetUpdatedOutput(el) {
    if (!el) return;
    var lazy = el.closest && el.closest(".learn-wrap .lazy-math");
    if (lazy) {
      if (isVisible(lazy)) {
        lazy.classList.remove("tex2jax_ignore", "lazy-math");
        queueMathJax(lazy, 0);
      }
      return;
    }
    var pane = el.closest && el.closest(".learn-wrap .tab-pane");
    if (!pane || isVisible(pane)) queueMathJax(el, 0);
  }

  function installMathObserver() {
    var root = document.querySelector(".learn-wrap");
    if (!root) {
      window.setTimeout(installMathObserver, 100);
      return;
    }
    var observer = new MutationObserver(function (records) {
      var tabChanged = records.some(function (record) {
        return record.target.matches && record.target.matches(".tab-pane");
      });
      if (tabChanged) window.setTimeout(typesetVisible, 50);
    });
    observer.observe(root, {
      subtree: true,
      attributes: true,
      attributeFilter: ["class"]
    });
    window.setTimeout(typesetVisible, 50);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", installMathObserver);
  } else {
    installMathObserver();
  }

  // Bootstrap tab events cover lesson navigation; the MutationObserver above
  // is a fallback for Shiny/Bootstrap event differences.
  document.addEventListener("shown.bs.tab", function () {
    window.setTimeout(typesetVisible, 50);
  });

  if (window.jQuery) {
    jQuery(document).on("shown.bs.tab shown", function () {
      window.setTimeout(typesetVisible, 50);
    });
    // Re-typeset outputs whenever Shiny replaces their HTML (for example when
    // the Lesson 1 sliders change the displayed formula).
    jQuery(document).on("shiny:value", ".shiny-bound-output", function () {
      var el = this;
      window.setTimeout(function () { typesetUpdatedOutput(el); }, 0);
    });
  }
})();
