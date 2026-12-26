// tests/browser/labs_targeted.js -- real-widget checks of the controls that depend on model-derived ranges and on the support inputs:
// Means x1 / x2 (ATE(x1,x2) and its plot), Regimes x (z_given_x, cd_pdf, cd_cdf) and Sensitivity y_min / y_max (support_box).
// Sliders are driven with real mouse clicks on the ionRangeSlider track, numeric fields with real typing; Shiny.setInputValue is never used.
// Usage (app running):  APP_URL=http://127.0.0.1:7471/ NODE_PATH=<dir with playwright> node tests/browser/labs_targeted.js
const { chromium } = require('playwright'); const fs = require('fs');
const BASE = process.env.APP_URL || 'http://127.0.0.1:7471/'; const MJ = '/usr/share/javascript/mathjax'; const results = [];
const chk = (name, ok, detail = '') => { results.push({ name, ok: !!ok }); console.log(`${ok ? 'PASS' : 'FAIL'}  ${name}${ok ? '' : '  -> ' + String(detail).slice(0, 500)}`); };
const sleep = ms => new Promise(r => setTimeout(r, ms)); const num = s => (String(s).replace(/\u2212/g, '-').match(/-?\d+(?:\.\d+)?(?:e-?\d+)?/gi) || []).map(Number); const g3 = v => String(Number(Number(v).toPrecision(3)));
(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox'] }); const ctx = await browser.newContext({ viewport: { width: 1365, height: 900 } }); const external = new Set();
  await ctx.route(u => !/^https?:\/\/(127\.0\.0\.1|localhost)/.test(u.href), route => { const u = new URL(route.request().url()); if (u.hostname === 'mathjax.rstudio.com' && fs.existsSync(MJ + '/MathJax.js')) { const f = MJ + '/' + u.pathname.replace(/^\/[^/]+\//, ''); if (fs.existsSync(f) && fs.statSync(f).isFile()) return route.fulfill({ path: f, headers: { 'access-control-allow-origin': '*' } }); } external.add(u.origin); return route.abort(); });
  const page = await ctx.newPage(); const pageErrors = [], bad = []; page.on('pageerror', e => pageErrors.push(String(e.message || e))); page.on('response', r => { if (r.status() >= 400) bad.push(`${r.status()} ${r.url()}`); });
  await page.goto(BASE, { waitUntil: 'load' }); await page.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 }); await sleep(2500);
  const idle = async (extra = 500) => { await sleep(150); await page.waitForFunction(() => !document.documentElement.classList.contains('shiny-busy'), null, { timeout: 40000 }).catch(() => {}); await sleep(extra); };
  const goTab = async v => { await page.click(`a.nav-link[data-value="${v}"]`); await page.waitForSelector(`.tab-pane.active[data-value="${v}"]`, { timeout: 10000 }); await idle(900); };
  const inputVal = id => page.evaluate(id => Shiny.shinyapp.$inputValues[id], id);
  const plugin = id => page.evaluate(id => { const d = window.jQuery && jQuery(document.getElementById(id)).data('ionRangeSlider'); return d ? { from: d.result.from, fromType: typeof d.result.from, min: d.options.min, max: d.options.max } : null; }, id);
  const txt = id => page.evaluate(id => document.getElementById(id).innerText.replace(/\u2212/g, '-').replace(/\s+/g, ' ').trim(), id);
  const hashPlot = id => page.evaluate(id => { const gd = document.getElementById(id); let x = 5381; const s = JSON.stringify([gd.data.map(t => [t.type, t.name, t.x, t.y, t.z, t.text]), gd.layout && [gd.layout.shapes, gd.layout.annotations, gd.layout.title]]); for (let i = 0; i < s.length; i++) x = ((x << 5) + x + s.charCodeAt(i)) | 0; return x; }, id);
  const rErrors = () => page.evaluate(() => Array.from(document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)')).map(e => (e.id || (e.parentElement && e.parentElement.id) || '?') + ': ' + e.textContent.slice(0, 100)));
  const slideTo = async (id, frac) => { await page.evaluate(id => document.getElementById(id).previousElementSibling.scrollIntoView({ block: 'center' }), id); await sleep(300);
    const box = await page.evaluate(id => { const l = document.getElementById(id).previousElementSibling.querySelector('.irs-line').getBoundingClientRect(); return { x: l.left, y: l.top + l.height / 2, w: l.width }; }, id); await page.mouse.click(box.x + box.w * frac, box.y); await sleep(1000); await idle(); };
  const typeInto = async (id, value) => { const L = page.locator('#' + id); await L.scrollIntoViewIfNeeded(); await L.fill(String(value)); await L.press('Tab'); await sleep(700); await idle(); };
  const isNum = v => typeof v === 'number' && isFinite(v);

  // ---- 0. a pristine session: every slider that depends on the model range reaches the server as a plain number ----
  for (const t of ['Regimes', 'Means', 'Sensitivity']) await goTab(t);
  const ids = ['means-x', 'means-x1', 'means-x2', 'reg-x', 'sens-x', 'sens-dassumed']; const sv = {}, pl = {}; for (const i of ids) { sv[i] = await inputVal(i); pl[i] = await plugin(i); }
  chk('x, x1, x2 (Means), x (Regimes) and x (Sensitivity) arrive at the server as finite numbers (none NULL)', ids.every(i => isNum(sv[i])), JSON.stringify(sv));
  chk('the slider widgets hold numeric values and numeric bounds (no JSON-object value such as {"0.5%": ...})', ids.every(i => pl[i] && pl[i].fromType === 'number' && isNum(pl[i].min) && isNum(pl[i].max) && pl[i].min < pl[i].max), JSON.stringify(pl));

  // ---- 1. Means: ATE(x1, x2) and its plot ----
  await goTab('Means'); const c0 = await txt('means-contrast'); const p0 = await hashPlot('means-contrast_plot'); const a1 = await inputVal('means-x1'), a2 = await inputVal('means-x2');
  chk('first visit to Means: the contrast card shows ATE(x1, x2) with numbers (no "undefined")', /ATE/.test(c0) && !/undefined/i.test(c0) && c0.includes(g3(a1)) && c0.includes(g3(a2)), c0.slice(0, 160));
  await slideTo('means-x1', 0.15); const b1 = await inputVal('means-x1'), c1 = await txt('means-contrast'), p1 = await hashPlot('means-contrast_plot');
  chk(`real slider drag of x1 (${g3(a1)} -> ${g3(b1)}): the server value changes and stays numeric`, isNum(b1) && b1 !== a1, `${a1} -> ${b1}`);
  chk('changing x1 updates ATE(x1, x2): the text now shows the new x1 and differs from before', c1 !== c0 && c1.includes(g3(b1)) && c1.includes(g3(a2)), c1.slice(0, 160));
  chk('changing x1 updates the contrast plot', p1 !== p0);
  await slideTo('means-x2', 0.85); const b2 = await inputVal('means-x2'), c2 = await txt('means-contrast'), p2 = await hashPlot('means-contrast_plot');
  chk(`real slider drag of x2 (${g3(a2)} -> ${g3(b2)}): the server value changes and stays numeric`, isNum(b2) && b2 !== a2, `${a2} -> ${b2}`);
  chk('changing x2 updates ATE(x1, x2): the text now shows both new values and differs from before', c2 !== c1 && c2.includes(g3(b1)) && c2.includes(g3(b2)), c2.slice(0, 160));
  chk('changing x2 updates the contrast plot', p2 !== p1);
  chk('the Means pane shows no R output error', (await rErrors()).length === 0, (await rErrors()).join(' | '));

  // ---- 2. Regimes: the conditional-distribution outputs depend on x ----
  await goTab('Regimes'); const R = ['reg-z_given_x', 'reg-cd_pdf', 'reg-cd_cdf']; const h0 = {}; for (const i of R) h0[i] = await hashPlot(i); const x0 = await inputVal('reg-x');
  await slideTo('reg-x', 0.15); const x1v = await inputVal('reg-x'); const h1 = {}; for (const i of R) h1[i] = await hashPlot(i);
  chk(`real slider drag of Regimes x (${g3(x0)} -> ${g3(x1v)}): numeric server value`, isNum(x1v) && x1v !== x0, `${x0} -> ${x1v}`);
  for (const i of R) chk(`Regimes x updates ${i.replace('reg-', '')}`, h1[i] !== h0[i]);
  await slideTo('reg-x', 0.85); const h2 = {}; for (const i of R) h2[i] = await hashPlot(i); for (const i of R) chk(`a second Regimes x setting changes ${i.replace('reg-', '')} again`, h2[i] !== h1[i]);
  chk('the Regimes pane shows no R output error', (await rErrors()).length === 0, (await rErrors()).join(' | '));

  // ---- 3. Sensitivity: y_min and y_max drive the support card ----
  await goTab('Sensitivity'); await slideTo('sens-x', 0.8); const sx = await inputVal('sens-x'); chk(`Sensitivity x moved with a real drag to ${g3(sx)} (so that mu_obs(x) is not 0)`, isNum(sx));
  const box = () => page.evaluate(() => { const el = document.getElementById('sens-support_box'); const t = el ? el.innerText.replace(/\u2212/g, '-').replace(/\s+/g, ' ').trim() : ''; const rows = el ? Array.from(el.querySelectorAll('table tr')).slice(1).map(r => Array.from(r.querySelectorAll('td')).map(c => c.innerText.replace(/\u2212/g, '-').trim())) : []; return { t, rows }; });
  const parse = b => { if (b.rows.length < 4) return null; const iv = num(b.rows[1][1]); return { Mb: num(b.rows[0][1])[0], lo: iv[0], hi: iv[1], thr: num(b.rows[2][1])[0], delta: num(b.rows[3][1])[0] }; };
  let b = await box(); chk('before any boundary is entered the support card is not shown', !/Bounded support/.test(b.t), b.t.slice(0, 80));
  await typeInto('sens-ymin', -1); b = await box(); chk('entering only y_min does not show the card (it needs both boundaries)', !/Bounded support/.test(b.t), b.t.slice(0, 80));
  await typeInto('sens-ymax', 1); b = await box(); let s1 = parse(b); chk('entering BOTH y_min = -1 and y_max = 1 shows the support card', /Bounded support/.test(b.t) && s1 !== null, b.t.slice(0, 120));
  const mu = s1 ? (s1.lo + s1.hi) / 2 : NaN; const close = (a, c, t = 3e-3) => Math.abs(a - c) <= t;
  chk(`card values are consistent with the definitions: max(|y|) = 1, interval = mu_obs -/+ 2 (mu_obs = ${mu.toFixed(4)}), threshold = |mu_obs| / 1`, s1 && close(s1.Mb, 1) && close(s1.hi - s1.lo, 4) && close(s1.thr, Math.abs(mu)) && Math.abs(mu) > 0.02, JSON.stringify(s1));
  await typeInto('sens-ymax', 3); b = await box(); const s2 = parse(b); chk('changing y_max alone (to 3, y_min stays -1): the interval and the threshold update (max|y| = 3: width 12, threshold = |mu_obs| / 3)', s2 && close(s2.Mb, 3) && close(s2.hi - s2.lo, 12) && close(s2.thr, Math.abs(mu) / 3) && (s2.lo !== s1.lo || s2.hi !== s1.hi) && s2.thr !== s1.thr, JSON.stringify([s1, s2]));
  await typeInto('sens-ymin', -5); b = await box(); const s3 = parse(b); chk('changing y_min alone (to -5, y_max stays 3): the interval and the threshold update (max|y| = 5: width 20, threshold = |mu_obs| / 5)', s3 && close(s3.Mb, 5) && close(s3.hi - s3.lo, 20) && close(s3.thr, Math.abs(mu) / 5) && s3.thr !== s2.thr, JSON.stringify([s2, s3]));
  chk('the interval stays centred on mu_obs while the boundaries change', s2 && s3 && close((s2.lo + s2.hi) / 2, mu) && close((s3.lo + s3.hi) / 2, mu), JSON.stringify([s2, s3]));
  await typeInto('sens-ymin', 4); b = await box(); chk('y_min >= y_max is reported instead of computed', /The outcome support needs y_min/.test(b.t), b.t.slice(0, 100));
  await typeInto('sens-ymin', -5); b = await box(); chk('restoring a valid pair shows the card again', /Bounded support/.test(b.t));
  chk('the Sensitivity pane shows no R output error', (await rErrors()).length === 0, (await rErrors()).join(' | '));
  const uniq = a => [...new Set(a)]; console.log('\n  page errors:', JSON.stringify(uniq(pageErrors)), '| HTTP >= 400:', JSON.stringify(uniq(bad)), '| blocked external origins:', JSON.stringify([...external]));
  chk('no JavaScript page errors and no failed local requests', pageErrors.length === 0 && bad.length === 0, JSON.stringify([pageErrors, bad]));
  const failed = results.filter(r => !r.ok); console.log(`\nTOTAL: ${results.length} checks, ${results.length - failed.length} passed, ${failed.length} failed`); await browser.close(); process.exit(failed.length ? 1 : 0);
})().catch(e => { console.error('SCRIPT ERROR', e); process.exit(2); });
