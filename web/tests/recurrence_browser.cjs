// Actual Chromium/Worker/WASM regressions for the Recurrence and Transform tabs.
// See doc/cli-recurrence.md (browser verification) for optional prerequisites.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const http = require('node:http');
const path = require('node:path');
const {chromium} = require(process.env.POLYTOOL_PLAYWRIGHT || 'playwright');

// POLYTOOL_SITE_DIR serves a site staged by web/stage-site.sh (pkg/ inside it);
// otherwise the page assets come from web/ and pkg/ from POLYTOOL_WASM_DIR.
const siteDir = process.env.POLYTOOL_SITE_DIR;
const wasmDir = siteDir ? path.join(siteDir, 'pkg') : process.env.POLYTOOL_WASM_DIR;
assert.ok(wasmDir, 'Set POLYTOOL_SITE_DIR to a staged site or POLYTOOL_WASM_DIR to a built no-modules WASM bundle');
const webDir = siteDir ? path.resolve(siteDir) : path.resolve(__dirname, '..');
const types = {'.html': 'text/html', '.css': 'text/css', '.js': 'text/javascript', '.svg': 'image/svg+xml',
  '.woff2': 'font/woff2'};
// Static page assets: index.html, app.css, js/*.js, favicon.svg, vendor/katex-*/ (script,
// stylesheet, woff2 fonts); pkg/ is the WASM bundle.
function resolveAsset(name) {
  if (name === '/pkg/polytool_web.js') return [path.join(wasmDir, 'polytool_web.js'), 'text/javascript'];
  if (name === '/pkg/polytool_web_bg.wasm') return [path.join(wasmDir, 'polytool_web_bg.wasm'), 'application/wasm'];
  const relative = name === '/' ? 'index.html' : name.slice(1);
  if (relative.startsWith('pkg/') || !/^(?:index\.html|app\.css|favicon\.svg|js\/[\w.-]+\.js|vendor\/katex-[\d.]+\/(?:katex\.min\.(?:js|css)|fonts\/[\w-]+\.woff2))$/.test(relative)) return null;
  return [path.join(webDir, relative), types[path.extname(relative)]];
}
let workerDelay = 0;
const server = http.createServer((req, res) => {
  const name = new URL(req.url, 'http://localhost').pathname;
  const file = resolveAsset(name);
  if (!file) { res.writeHead(404); res.end(); return; }
  const send = () => { res.writeHead(200, {'Content-Type': file[1]}); res.end(fs.readFileSync(file[0])); };
  if (workerDelay && name.endsWith('.wasm')) setTimeout(send, workerDelay);
  else send();
});

async function run(page) {
  await page.click('#btnRec');
  await page.waitForFunction(() => !recurrenceRunning);
  return page.locator('#results-recurrence').innerText();
}
async function request(page, value) {
  await page.locator('#spaceAdvanced').evaluate(el => {el.open = true;});
  await page.fill('#spaceRequest', typeof value === 'string' ? value : JSON.stringify(value));
  return run(page);
}
const source = {coefficients: [['0', '1']], seeds: [['1']]};
const shape = {kind: 'box', length: 1, variable_degree: 1};

// Report sections are disclosures; text inside a closed one is not part of innerText.
async function openReportSections(page) {
  await page.evaluate(() => document.querySelectorAll('#results-transform details').forEach(d => { d.open = true; }));
}
async function transform(page) {
  await page.click('#btnTransform');
  await page.waitForFunction(() => !transformRunning);
  await openReportSections(page);
  return page.locator('#results-transform').innerText();
}
// Reports are pasted into the import box by assigning its value: Playwright's
// fill goes through the editing pipeline, which takes over 15 s for a 95 kB
// report on a two-core CI runner.
async function pasteReport(page, text) {
  await page.locator('#transformImportText').evaluate((element, value) => {
    element.value = value;
    element.dispatchEvent(new Event('input', {bubbles: true}));
  }, text);
}
async function clickAndWait(page, locator) {
  await locator.click();
  await page.waitForFunction(() => !transformRunning);
}
async function screenshot(page, name) {
  if (!process.env.POLYTOOL_BROWSER_ARTIFACTS) return;
  fs.mkdirSync(process.env.POLYTOOL_BROWSER_ARTIFACTS, {recursive: true});
  await page.screenshot({path: path.join(process.env.POLYTOOL_BROWSER_ARTIFACTS, name + '.png'), fullPage: true});
}
const fitsViewport = page => page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1);

// Transform tab: guided requests, evidence labels, sub-reports, export, import and replay.
async function transformChecks(page, width, setDelay) {
  await page.click('.tab[data-tab="transform"]');
  assert.ok(await page.locator('#transformOeisList option').count() > 100, 'bundled catalog is listed');
  assert.equal(await page.locator('#transformRecurrenceField').isVisible(), false);
  await page.selectOption('#transformExample', 'eulerian-f');
  assert.match(await page.locator('#transformOeisName').innerText(), /Eulerian/);
  let text = await transform(page);
  for (const label of ['Transported identity', 'Finite fit', 'Certified for all indices',
    'Proved by induction', 'Certified for the family', 'Exact on listed rows', 'Proposed window']) {
    assert.ok(text.includes(label), label);
  }
  const results = page.locator('#results-transform');
  assert.ok(await results.locator('.katex').count() > 0, 'formulas render as mathematics');
  const styles = await page.evaluate(() => ['certified', 'transported', 'checked', 'fit', 'assumption'].map(tone => {
    const badge = document.querySelector('#results-transform .evidence-' + tone);
    const style = getComputedStyle(badge);
    return [style.backgroundColor, style.borderStyle, style.color].join('|');
  }));
  assert.equal(new Set(styles).size, styles.length, 'evidence classes look different: ' + styles.join(', '));
  assert.ok(await fitsViewport(page), 'Transform results fit the viewport');
  await screenshot(page, width + '-transform-eulerian');

  // Export: clipboard and download carry exactly the computed report.
  await results.locator('button', {hasText: 'Copy report JSON'}).first().click();
  const copied = await page.evaluate(async () => (await navigator.clipboard.readText()) === JSON.stringify(transformEntries[0].report, null, 2));
  assert.equal(copied, true);
  const [download] = await Promise.all([page.waitForEvent('download'),
    results.locator('button', {hasText: 'Download JSON'}).first().click()]);
  assert.equal(download.suggestedFilename(), 'recurrence-transform.v1.json');
  const downloaded = fs.readFileSync(await download.path(), 'utf8');
  assert.deepEqual(JSON.parse(downloaded), await page.evaluate(() => transformEntries[0].report));
  await clickAndWait(page, results.locator('button', {hasText: 'Replay (verify)'}).first());
  assert.match(await results.innerText(), /Replay passed/);

  // Sub-reports: theorem check for the transported rule and exact roots of Q_n.
  await clickAndWait(page, results.locator('button', {hasText: 'Check interlacing theorems for this recurrence'}));
  assert.match(await results.innerText(), /Interlacing theorems: transported recurrence/);
  await clickAndWait(page, results.locator('button', {hasText: /Exact roots of Q/}));
  text = await results.innerText();
  assert.match(text, /Exact roots of the transformed rows/);
  assert.match(text, /Exact for these polynomials only/);
  assert.equal(await page.evaluate(() => transformEntries.length), 3);

  // Import: a tampered report is rejected, the original replays.
  const tampered = JSON.parse(downloaded);
  tampered.transformed_states[4][0][1] = '12345';
  await page.locator('#transformImport').evaluate(el => { el.open = true; });
  await pasteReport(page, JSON.stringify(tampered));
  await clickAndWait(page, page.locator('#btnTransformImport'));
  text = await results.innerText();
  assert.match(text, /Replay failed/);
  assert.match(text, /Show the unverified content/);
  await pasteReport(page, downloaded);
  await clickAndWait(page, page.locator('#btnTransformImport'));
  assert.match(await results.innerText(), /Replay passed/);
  await page.fill('#transformImportText', '{"schema": "polytool.not-a-report.v1"}');
  await clickAndWait(page, page.locator('#btnTransformImport'));
  assert.match(await results.innerText(), /Replay failed: no replay for schema/);

  // Implicit relations: the fitted rule is upgraded only by the reconstruction certificate.
  await page.selectOption('#transformExample', 'weighted-eulerian');
  assert.equal(await page.locator('#transformRootDomain').isDisabled(), false);
  assert.equal(await page.locator('#transformRootDomain').isChecked(), false);
  assert.equal(await page.locator('#transformIntervalFields').isVisible(), false);
  assert.equal(await page.locator('#transformRootDomainLabel').isVisible(), true);
  text = await transform(page);
  assert.match(text, /Implicit relations/);
  assert.match(text, /Proved by reconstruction/);
  assert.match(text, /Equivalent description/);
  await screenshot(page, width + '-transform-implicit');
  await page.selectOption('#transformExample', 'eulerian-symmetric');
  text = await transform(page);
  assert.match(text, /Transported identity/);
  assert.ok(await results.locator('.recurrence-display').count() >= 2, 'both vector components are shown');

  // Root location now applies to implicit transforms: the multiplier-sequence adapter and the fixed-cap Jensen test.
  await page.selectOption('#transformExample', 'binomial-factorial-roots');
  assert.equal(await page.locator('#transformRootDomain').isChecked(), true);
  assert.equal(await page.locator('#transformIntervalFields').isVisible(), true);
  assert.deepEqual(await page.evaluate(() => Object.keys(JSON.parse(document.getElementById('transformRequest').value))
    .includes('root_domain')), true);
  text = await transform(page);
  assert.match(text, /Implicit relations/);
  assert.match(text, /Root location/);
  for (const label of ['Certified for the family', 'Proved by induction', 'Fixed degree cap only', 'Exact on listed rows']) {
    assert.ok(text.includes(label), label);
  }
  assert.match(text, /Finite check only: not a proof for degree 8 or more/);
  const capStyles = await page.evaluate(() => ['fixed_cap', 'certified_family_invariant'].map(code => {
    const badge = document.querySelector('#results-transform [data-evidence="' + code + '"]');
    const style = getComputedStyle(badge);
    return [style.backgroundColor, style.borderStyle, style.color].join('|');
  }));
  assert.notEqual(capStyles[0], capStyles[1], 'fixed-cap evidence looks different from certified: ' + capStyles.join(' vs '));
  assert.ok(await results.locator('.cap-note').isVisible(), 'the Jensen test has its own block');
  assert.ok(await fitsViewport(page), 'implicit root location fits the viewport');
  await screenshot(page, width + '-transform-implicit-roots');
  await clickAndWait(page, results.locator('button', {hasText: 'Replay (verify)'}).first());
  assert.match(await results.innerText(), /Replay passed/);
  const implicitJson = await page.evaluate(() => JSON.stringify(transformEntries[0].report));
  const tamperedImplicit = JSON.parse(implicitJson);
  tamperedImplicit.root_domain.jensen_fixed_cap.evidence = 'certified_all_indices';
  await page.locator('#transformImport').evaluate(el => { el.open = true; });
  await pasteReport(page, JSON.stringify(tamperedImplicit));
  await clickAndWait(page, page.locator('#btnTransformImport'));
  text = await results.innerText();
  assert.match(text, /Replay failed/);
  assert.match(text, /Show the unverified content/);
  await pasteReport(page, implicitJson);
  await clickAndWait(page, page.locator('#btnTransformImport'));
  assert.match(await results.innerText(), /Replay passed/);

  // An index-dependent candidate interval, typed as a formula in n, is shown readably.
  await page.selectOption('#transformExample', 'eulerian-growing');
  assert.equal(await page.locator('#transformIntervalLower').inputValue(), '-1-n');
  text = await transform(page);
  assert.match(text, /\[-1-n, 0\]/);
  assert.ok(await fitsViewport(page), 'index-dependent intervals fit the viewport');
  await page.fill('#transformIntervalLower', '-1-x');
  assert.match(await transform(page), /linear function of n/);
  await page.fill('#transformIntervalLower', '');

  // Gamma coordinates are transported (Eulerian), with the polynomial and the rule in z.
  await page.selectOption('#transformExample', 'eulerian-gamma');
  assert.doesNotMatch(await page.locator('#transformKindHelp').innerText(), /not transported/i);
  text = await transform(page);
  assert.match(text, /Transported identity/);
  assert.match(text, /gamma polynomial in z/);
  assert.match(text, /Map theorems \(1\)/);
  assert.doesNotMatch(text, /Not transported/);
  assert.ok(await results.locator('.katex').count() > 0, 'the gamma rule renders as mathematics');
  assert.ok(await fitsViewport(page), 'the gamma report fits the viewport');
  await screenshot(page, width + '-transform-gamma');
  await clickAndWait(page, results.locator('button', {hasText: 'Replay (verify)'}).first());
  assert.match(await results.innerText(), /Replay passed/);

  // Changing a setting clears the stale report; bad input is explained.
  await page.fill('#transformRowCount', '7');
  assert.equal(await page.evaluate(() => transformEntries.length), 0);
  assert.match(await results.innerText(), /Settings changed/);
  await page.fill('#transformRowCount', '700');
  assert.match(await transform(page), /whole number from 1 to 64/);
  await page.fill('#transformRowCount', '8');
  await page.selectOption('#transformKind', 'affine');
  await page.fill('#transformA', '0');
  assert.match(await transform(page), /Request rejected/);
  await page.fill('#transformA', '1');

  // Cancellation of a slow worker start; the next run succeeds.
  await page.evaluate(() => { if (transformWorker) transformWorker.terminate(); transformWorker = null; });
  setDelay(700);
  await page.click('#btnTransform');
  await page.click('#btnTransformCancel');
  assert.match(await results.innerText(), /cancelled/i);
  assert.equal(await page.evaluate(() => transformRunning), false);
  setDelay(0);
  assert.match(await transform(page), /Coordinate transformation/);

  // A recurrence found in the Recurrence tab can be transformed and checked.
  await page.click('.tab[data-tab="recurrence"]');
  await page.check('input[name="searchMode"][value="adaptive"]');
  await page.fill('#input', '1\n1, 1\n1, 4, 1\n1, 11, 11, 1\n1, 26, 66, 26, 1\n1, 57, 302, 302, 57, 1\n' +
    '1, 120, 1191, 2416, 1191, 120, 1\n1, 247, 4293, 15619, 15619, 4293, 247, 1');
  await run(page);
  await page.click('button:has-text("Transform or check theorems")');
  assert.equal(await page.locator('#transformSource').inputValue(), 'recurrence');
  await clickAndWait(page, page.locator('button', {hasText: 'Check interlacing theorems for this recurrence'}).first());
  assert.match(await results.innerText(), /Interlacing theorems: supplied recurrence/);
  assert.match(await results.innerText(), /Finite evidence only/);
  await page.selectOption('#transformKind', 'f_polynomial');
  await page.fill('#transformScheduleIndex', '1');
  text = await transform(page);
  assert.match(text, /Transported identity/);
  assert.ok(await fitsViewport(page), 'Transform page fits the viewport');
}


// Transform tab, "Search representations": checklist, tree, budget, replay, tamper and phone layout.
async function representationChecks(page, width) {
  const results = page.locator('#results-transform');
  await page.click('.tab[data-tab="transform"]');
  await page.selectOption('#transformExample', 'search-pascal');
  assert.equal(await page.locator('#transformMode').inputValue(), 'search');
  assert.equal(await page.locator('#transformSearchFields').isVisible(), true);
  assert.equal(await page.locator('#transformKind').isVisible(), false);
  assert.equal(await page.locator('#btnTransform').innerText(), 'Search representations');
  assert.equal(await page.locator('#repMapList input[type=checkbox]').count(), 12);
  assert.equal(await page.locator('#repMap_diag_fact').isChecked(), true);
  assert.equal(await page.locator('#repMap_gamma').isChecked(), false);
  assert.equal(await page.locator('#transformEndpoint').inputValue(), 'representations');
  assert.equal(JSON.parse(await page.locator('#transformRequest').inputValue()).limits.max_depth, 1);
  assert.ok(await fitsViewport(page), 'the search form fits the viewport');
  await screenshot(page, width + '-representation-form');

  let text = await transform(page);
  assert.match(text, /Representation search/);
  assert.match(text, /Complete within the requested limits/);
  for (const label of ['Equivalent generating description', 'Certified complete space', 'Transported identity']) {
    assert.ok(text.includes(label), label);
  }
  assert.ok(await results.locator('.rep-tree').isVisible(), 'the map tree is shown');
  assert.ok(await results.locator('.katex').count() > 0, 'formulas render as mathematics');
  const styles = await page.evaluate(() => ['certified', 'transported', 'fit'].map(tone => {
    const badge = document.querySelector('#results-transform .evidence-' + tone);
    if (!badge) return 'missing';
    const style = getComputedStyle(badge);
    return [style.backgroundColor, style.borderStyle, style.color].join('|');
  }));
  assert.ok(!styles.includes('missing'), 'certified, transported and finite-fit badges are shown: ' + styles.join(', '));
  assert.equal(new Set(styles).size, styles.length, 'evidence classes look different');
  assert.ok(await fitsViewport(page), 'the representation tree and descriptions fit the viewport');
  // The tree links open the representation's section.
  assert.equal(await page.evaluate(() => document.getElementById('rep-0-1').open), true, 'small searches open every representation');
  await page.evaluate(() => { document.getElementById('rep-0-1').open = false; });
  await results.locator('.rep-tree .rep-link', {hasText: '#1'}).first().click();
  assert.equal(await page.evaluate(() => document.getElementById('rep-0-1').open), true);
  assert.ok(await fitsViewport(page), 'an opened representation fits the viewport');
  await screenshot(page, width + '-representation-pascal');

  // Replay, export, and a tampered import.
  await clickAndWait(page, results.locator('button', {hasText: 'Replay (verify)'}).first());
  assert.match(await results.innerText(), /Replay passed/);
  const [download] = await Promise.all([page.waitForEvent('download'),
    results.locator('button', {hasText: 'Download JSON'}).first().click()]);
  assert.equal(download.suggestedFilename(), 'recurrence-representation-search.v1.json');
  const downloaded = fs.readFileSync(await download.path(), 'utf8');
  const tampered = JSON.parse(downloaded);
  tampered.representations[1].states[2][0][1] = '3';
  await page.locator('#transformImport').evaluate(el => { el.open = true; });
  await pasteReport(page, JSON.stringify(tampered));
  await clickAndWait(page, page.locator('#btnTransformImport'));
  text = await results.innerText();
  assert.match(text, /Replay failed/);
  assert.match(text, /Show the unverified content/);
  const relabelled = JSON.parse(downloaded);
  relabelled.representations[0].descriptions[0].label = 'finite_fit';
  await pasteReport(page, JSON.stringify(relabelled));
  await clickAndWait(page, page.locator('#btnTransformImport'));
  assert.match(await results.innerText(), /Replay failed/);
  await pasteReport(page, downloaded);
  await clickAndWait(page, page.locator('#btnTransformImport'));
  assert.match(await results.innerText(), /Replay passed/);
  assert.ok(await results.locator('.rep-tree').isVisible(), 'an imported report uses the dedicated view');

  // Budget events and equal sequences are visible.
  await page.selectOption('#transformExample', 'search-budget');
  text = await transform(page);
  assert.match(text, /Budget exhausted: incomplete/);
  assert.match(text, /Budget exhausted: this search is incomplete/);
  assert.match(text, /Max representations/);
  assert.match(text, /same sequence as #0/);
  assert.match(text, /Skipped: budget/);
  assert.ok(await results.locator('.rep-budget').first().isVisible());
  assert.ok(await fitsViewport(page), 'the budget notice fits the viewport');
  await screenshot(page, width + '-representation-budget');

  // Duplicate and rejected maps from the checklist; bounds are enforced in the form.
  await page.selectOption('#transformExample', 'search-pascal');
  await page.uncheck('#repMap_diag_fact');
  await page.check('#repMap_negate');
  await page.check('#repMap_gamma');
  await page.check('#repMap_divide_x');
  await page.check('#repMap_multiply_x');
  await page.fill('#repMaxDepth', '2');
  text = await transform(page);
  assert.ok(await results.locator('.rep-edge-duplicate').count() >= 1, 'a duplicate map is marked');
  assert.ok(await results.locator('.rep-edge-rejected').count() >= 1, 'a rejected map is marked');
  assert.match(text, /Depth limit \(2\) reached/);
  assert.ok(await fitsViewport(page), 'duplicate and rejected edges fit the viewport');
  await page.fill('#repMaxDepth', '4');
  assert.equal(await page.evaluate(() => transformEntries.length), 0);
  assert.match(await results.innerText(), /Settings changed/);
  assert.match(await transform(page), /whole number from 1 to 3/);
  await page.fill('#repMaxDepth', '1');
  await page.fill('#repMaxRepresentations', '25');
  assert.match(await transform(page), /whole number from 2 to 24/);
  await page.fill('#repMaxRepresentations', '8');
  await page.locator('#repMapList input[type=checkbox]:checked').evaluateAll(boxes => boxes.forEach(box => box.click()));
  assert.match(await transform(page), /Select at least one transformation/);
  // A custom request above the service ceiling is rejected by the export, not run.
  await page.locator('#transformAdvanced').evaluate(el => { el.open = true; });
  await page.fill('#transformRequest', JSON.stringify({oeis_id: 'A007318', limits: {max_depth: 9},
    transformations: [{kind: 'divide_power', power: 1}]}));
  assert.match(await transform(page), /Request rejected: max_depth = 9 exceeds the service ceiling/);

  // Back to a single transformation: the form and the button follow.
  await page.selectOption('#transformExample', 'eulerian-f');
  assert.equal(await page.locator('#transformMode').inputValue(), 'single');
  assert.equal(await page.locator('#btnTransform').innerText(), 'Transform');
  assert.equal(await page.locator('#transformSearchFields').isVisible(), false);
  assert.equal(await page.locator('#transformKind').isVisible(), true);
  assert.match(await transform(page), /Coordinate transformation/);
}

// Shell: routes, tab roles, help tips, accessible names, example auto-run, status tones, stale results.
async function shellChecks(context, origin, width) {
  const page = await context.newPage();
  page.setDefaultTimeout(15000);
  const errors = [];
  page.on('pageerror', e => errors.push(String(e)));
  const open = async hash => {
    await page.goto(origin + '/' + hash);
    await page.reload();
    await page.waitForFunction(() => wasmReady);
  };
  const state = () => page.evaluate(() => ({workflow: activeWorkflow, tab: activeTab, hash: location.hash}));

  // Routes: the old forms keep working, the new form opens a tab, the hash follows clicks.
  await open('');
  assert.deepEqual(await state(), {workflow: 'polynomial-sequence', tab: 'properties', hash: ''});
  for (const [hash, workflow, tab] of [['#polynomial', 'polynomial', 'properties'],
    ['#polynomial-sequence', 'polynomial-sequence', 'properties'],
    ['#integer-sequence', 'integer-sequence', 'recurrence'],
    ['#polynomial-sequence/transform', 'polynomial-sequence', 'transform'],
    ['#polynomial/recurrence', 'polynomial', 'properties'],
    ['#nonsense/oeis', 'polynomial-sequence', 'oeis']]) {
    await open(hash);
    const now = await state();
    assert.deepEqual([now.workflow, now.tab], [workflow, tab], hash);
    assert.equal(await page.locator('#panel-' + tab).isVisible(), true, hash);
  }
  await open('#polynomial-sequence/transform');
  assert.equal(await page.locator('#tab-transform').getAttribute('aria-selected'), 'true');
  await page.click('.tab[data-tab="oeis"]');
  assert.equal(await page.evaluate(() => location.hash), '#polynomial-sequence/oeis');
  await page.click('.tab[data-tab="properties"]');
  assert.equal(await page.evaluate(() => location.hash), '#polynomial-sequence');
  await page.evaluate(() => { location.hash = '#integer-sequence/oeis'; });
  await page.waitForFunction(() => activeWorkflow === 'integer-sequence' && activeTab === 'oeis');
  await page.evaluate(() => { location.hash = '#polynomial-sequence/decomposition'; });
  await page.waitForFunction(() => activeWorkflow === 'polynomial-sequence' && activeTab === 'decomposition');
  assert.equal(await page.locator('#panel-decomposition').isVisible(), true);

  // Tabs: roles, one selected tab, one tab stop, arrow keys, the status follows the tab.
  assert.equal(await page.locator('.tabs').getAttribute('role'), 'tablist');
  assert.equal(await page.locator('.tab:visible[role="tab"]').count(), 5);
  assert.equal(await page.locator('.tab:visible[aria-selected="true"]').count(), 1);
  assert.equal(await page.locator('.tab:visible[tabindex="0"]').count(), 1);
  await page.click('.tab[data-tab="properties"]');
  await page.focus('.tab[data-tab="properties"]');
  await page.keyboard.press('ArrowRight');
  assert.equal(await page.evaluate(() => activeTab), 'decomposition');
  assert.equal(await page.evaluate(() => document.activeElement.dataset.tab), 'decomposition');
  await page.keyboard.press('End');
  assert.equal(await page.evaluate(() => activeTab), 'oeis');
  await page.keyboard.press('ArrowRight');
  assert.equal(await page.evaluate(() => activeTab), 'properties');
  await page.keyboard.press('Home');
  assert.equal(await page.locator('#panel-recurrence').getAttribute('aria-labelledby'), 'tab-recurrence');
  await page.click('.tab[data-tab="recurrence"]');
  assert.equal(await page.evaluate(() => document.getElementById('status').closest('.tab-panel').id), 'panel-recurrence');

  // The input has an accessible name; an empty run reports it in the action bar.
  assert.equal(await page.getByLabel(/Polynomial sequence/).evaluate(el => el.id), 'input');
  await page.click('.tab[data-tab="properties"]');
  await page.click('#btnProperties');
  assert.equal(await page.locator('#status').innerText(), 'Enter a polynomial sequence first.');
  assert.equal(await page.locator('#status').getAttribute('data-tone'), 'error');
  assert.equal(await page.locator('#input').getAttribute('aria-invalid'), 'true');
  assert.equal(await page.evaluate(() => document.activeElement.id), 'input');

  // Choosing an example runs Properties; the parsed-input summary says what was read.
  await page.selectOption('#sequencePicker', 'A008292');
  assert.ok((await page.locator('#results-properties').innerText()).trim().length > 0, 'Properties ran');
  assert.equal(await page.locator('#results-properties .empty-state').count(), 0);
  await page.waitForFunction(() => /^14 polynomials, degrees 0 to 13$/.test(document.getElementById('inputSummary').textContent));
  assert.equal(await page.locator('#input').getAttribute('aria-invalid'), null);
  await page.fill('#input', '1\ninvalid row\n3');
  await page.waitForFunction(() => /^Polynomial 2 could not be read/.test(document.getElementById('inputSummary').textContent));
  assert.equal(await page.locator('#input').getAttribute('aria-invalid'), 'true');
  await page.fill('#input', '1, 11, 11, 1');
  await page.waitForFunction(() => document.getElementById('inputSummary').textContent === '1 polynomial of degree 3');

  // Editing after a result marks it stale outside the result text; running again clears it.
  await page.fill('#input', '1\n1, 1\n1, 4, 1');
  await page.click('#btnProperties');
  assert.equal(await page.locator('#stale-properties').isVisible(), false);
  await page.fill('#input', '1\n1, 1\n1, 5, 1');
  assert.equal(await page.locator('#stale-properties').isVisible(), true);
  assert.match(await page.locator('#stale-properties').innerText(), /The input changed since this result was computed/);
  assert.equal(await page.locator('#results-properties').evaluate(el => el.classList.contains('is-stale')), true);
  await page.click('#stale-properties button');
  assert.equal(await page.locator('#stale-properties').isVisible(), false);
  assert.equal(await page.locator('#results-properties').evaluate(el => el.classList.contains('is-stale')), false);
  // Ctrl+Enter in the input runs the instantaneous tools.
  await page.fill('#input', '1\n1, 2, 1');
  await page.locator('#input').press('Control+Enter');
  assert.match(await page.locator('#status').innerText(), /checked/);

  // Switching the search mode clears the previous recurrence result and hides the manual bounds.
  await page.fill('#input', '1\n2\n4\n8\n16\n32\n64\n128');
  await page.click('.tab[data-tab="recurrence"]');
  assert.equal(await page.locator('#manualOpts').isVisible(), false);
  assert.ok((await run(page)).length > 0);
  await page.check('input[name="searchMode"][value="manual"]');
  assert.equal(await page.locator('#results-recurrence').innerText(), '');
  assert.equal(await page.locator('#manualOpts').isVisible(), true);
  await page.check('input[name="searchMode"][value="adaptive"]');
  assert.equal(await page.locator('#manualOpts').isVisible(), false);

  // The input card says when the active tool is not reading the input, and offers the switch.
  assert.equal(await page.locator('#inputUseNotice').isVisible(), false);
  await page.click('.tab[data-tab="transform"]');
  assert.match(await page.locator('#inputUseNotice').innerText(), /Transform is using the bundled family A008292, not this input/);
  assert.equal(await page.locator('#input').evaluate(el => el.classList.contains('input-unused')), true);
  await page.click('#inputUseNotice button');
  assert.equal(await page.locator('#transformSource').inputValue(), 'rows');
  assert.equal(await page.locator('#inputUseNotice').isVisible(), false);
  await page.fill('#firstIndex', '7');
  assert.equal(await page.evaluate(() => JSON.parse(document.getElementById('transformRequest').value).row_origin), 7);
  await page.selectOption('#transformKind', 'affine');
  await page.check('#transformRootDomain');
  assert.match(await transform(page), /for n = 7…14/);
  assert.equal(await page.evaluate(() => transformEntries[0].report.row_origin), 7);
  assert.equal(await page.getByRole('region', {name: 'Rows table'}).locator('tbody td').first().textContent(), '7');
  await page.selectOption('#transformSource', 'oeis');
  assert.equal(await page.locator('#firstIndexField').isVisible(), false);
  assert.equal(await page.locator('#inputUseNotice').isVisible(), true);
  await page.click('.tab[data-tab="recurrence"]');
  assert.equal(await page.locator('#inputUseNotice').isVisible(), false);
  await page.check('input[name="searchMode"][value="spaces"]');
  await page.selectOption('#spaceSource', 'hermite');
  assert.match(await page.locator('#inputUseNotice').innerText(), /The search for all recurrences is using the example \u201cHermite polynomials\u201d/);
  await page.selectOption('#spaceSource', 'rows');
  assert.equal(await page.locator('#inputUseNotice').isVisible(), false);
  await page.check('input[name="searchMode"][value="adaptive"]');

  // Help tips open on focus, close on Escape and are never a native title.
  const tip = page.locator('.help-tip').first();
  await tip.focus();
  assert.equal(await page.locator('.floating-info-tip').isVisible(), true);
  assert.equal(await page.locator('.floating-info-tip').getAttribute('role'), 'tooltip');
  assert.ok(await fitsViewport(page), 'the tip layer fits the viewport');
  await page.keyboard.press('Escape');
  assert.equal(await page.locator('.floating-info-tip').isVisible(), false);
  const panelTip = page.locator('#panel-recurrence .help-tip');
  if (await panelTip.count()) {
    await panelTip.first().focus();
    assert.equal(await page.locator('.floating-info-tip').isVisible(), true);
    await page.keyboard.press('Escape');
    assert.equal(await page.locator('.floating-info-tip').isVisible(), false);
  }

  // Decomposition results fit the viewport.
  await page.click('.tab[data-tab="decomposition"]');
  await page.fill('#input', '1\n1, 1\n1, 4, 1\n1, 11, 11, 1');
  await page.click('#btnDecomposition');
  assert.ok((await page.locator('#results-decomposition').innerText()).trim().length > 0);
  // The phone layout of the decomposition sheet is a stylesheet matter (audit 40): WP7 enables the narrow check.
  if (width > 720) assert.ok(await fitsViewport(page), 'Decomposition results fit the viewport');
  await screenshot(page, width + '-shell-decomposition');
  assert.deepEqual(errors, []);
  await page.close();
}

// Phones: a tap opens a help tip, a tap elsewhere closes it.
async function touchChecks(browser, origin) {
  const context = await browser.newContext({viewport: {width: 375, height: 800}, hasTouch: true, isMobile: true});
  try {
    const page = await context.newPage();
    page.setDefaultTimeout(15000);
    await page.goto(origin + '/#polynomial-sequence');
    await page.waitForFunction(() => wasmReady);
    const layer = page.locator('.floating-info-tip');
    await page.locator('.help-tip').first().tap();
    assert.equal(await layer.isVisible(), true);
    assert.ok(await fitsViewport(page), 'the tip fits the phone viewport');
    await page.locator('h2.card-title').first().tap();
    assert.equal(await layer.isVisible(), false);
    await page.locator('.help-tip').nth(1).tap();
    assert.equal(await layer.isVisible(), true);
    await page.locator('.help-tip').nth(1).tap();
    assert.equal(await layer.isVisible(), false);
  } finally { await context.close(); }
}

(async () => {
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  const origin = 'http://127.0.0.1:' + server.address().port;
  let browser;
  try {
    browser = await chromium.launch({headless: true,
      ...(process.env.POLYTOOL_CHROMIUM ? {executablePath: process.env.POLYTOOL_CHROMIUM} : {}),
      args: ['--no-sandbox', '--disable-dev-shm-usage']});
    for (const width of [1366, 375]) {
      const context = await browser.newContext({viewport: {width, height: 900}});
      try {
        await context.grantPermissions(['clipboard-read', 'clipboard-write'], {origin});
        const page = await context.newPage();
        page.setDefaultTimeout(15000);
        const errors = [];
        page.on('pageerror', e => errors.push(String(e)));
        const loadRequests = [];
        const recordRequest = request => loadRequests.push(request.url());
        page.on('request', recordRequest);
        await page.goto(origin + '/#polynomial-sequence');
        await page.waitForFunction(() => wasmReady);
        await page.evaluate(() => document.fonts.ready);
        await page.waitForFunction(() => window.katex && typeof window.katex.render === 'function');
        page.off('request', recordRequest);
        assert.deepEqual(loadRequests.filter(url => !url.startsWith(origin + '/') && !/^(?:blob|data):/.test(url)), [],
          'loading the page makes no third-party request');
        await page.click('.tab[data-tab="recurrence"]');
        await page.check('input[name="searchMode"][value="spaces"]');
        assert.equal(await page.locator('#tryDenominator').isDisabled(), true);
        assert.equal(await page.locator('#status').getAttribute('aria-live'), 'polite');

        assert.equal(await page.locator('#spaceSource').inputValue(), 'rows');
        assert.equal(await page.locator('#spaceRequest').isVisible(), false);
        assert.equal(await page.locator('#manualOpts').isVisible(), false);
        assert.equal(await page.locator('#legacyRecurrenceOptions').isVisible(), false);
        // Use the main input, including expanded polynomials and exact large integers.
        await page.fill('#input', '1\nx\nx^2\nx^3\nx^4\nx^5\nx^6\nx^7');
        await page.selectOption('#spaceLength', '1');
        await page.selectOption('#spaceDerivative', '0');
        await page.fill('#firstIndex', '0');
        const permalink = await page.evaluate(() => location.href);
        assert.equal(new URL(permalink).searchParams.get('firstIndex'), '0');
        const shared = await context.newPage();
        await shared.goto(permalink);
        assert.equal(await shared.locator('#firstIndex').inputValue(), '0');
        assert.equal(await shared.locator('#tab-recurrence').getAttribute('aria-selected'), 'true');
        await shared.close();
        let text = await run(page);
        assert.match(text, /fit the supplied rows exactly/);
        assert.match(text, /Recurrence found/);
        assert.equal(await page.evaluate(() => window._recurrenceSpaces.request.row_origin), 0);
        assert.equal(await page.evaluate(() => window._recurrenceSpaces.request.shapes.length), 1);
        await page.fill('#input', '1\ninvalid row');
        assert.equal(await page.evaluate(() => window._recurrenceSpaces), null);
        assert.match(await run(page), /Error:/);
        assert.equal(await page.evaluate(() => recurrenceRunning), false);
        await page.fill('#input', '9007199254740993\n18014398509481986\n36028797018963972\n72057594037927944\n144115188075855888');
        await run(page);
        assert.equal(await page.evaluate(() => window._recurrenceSpaces.request.rows[0][0]), '9007199254740993');
        await page.fill('#firstIndex', '-1');
        assert.match(await run(page), /whole number/);
        await page.fill('#firstIndex', '1');
        assert.equal(await page.evaluate(() => new URL(location.href).searchParams.has('firstIndex')), false);

        for (const example of ['default', 'hermite', 'automatic', 'binomial']) {
          await page.selectOption('#spaceSource', example);
          assert.equal(await page.locator('button[onclick^="copySpaceFormula"]').count(), 0);
          assert.equal(await page.locator('#firstIndexField').isVisible(), false);
          const text = await run(page);
          assert.match(text, /Recurrence search results/);
          assert.match(text, /follow from the defining recurrence/);
          assert.doesNotMatch(text, /\bunfinished\b|kernel|projection|certificate|verify-space|frontier/i);
          assert.ok(await page.locator('#results-recurrence .katex').count() > 0, 'Formulas render as mathematics');
          await page.locator('button[onclick^="copySpaceFormula"]').first().click();
          const exportCheck = await page.evaluate(async () => {
            const copied = await navigator.clipboard.readText();
            return {same: copied === window._recurrenceSpaces.results.find(r => r.representatives.length).representatives[0].formula,
              replay: JSON.parse(wasm_bindgen.verify_report(JSON.stringify(window._recurrenceSpaces)))};
          });
          assert.equal(exportCheck.same, true);
          assert.equal(exportCheck.replay.verified_completed_claims, true);
          assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1),
            'Page must fit the viewport, including mode controls and results');
          if (process.env.POLYTOOL_BROWSER_ARTIFACTS) {
            fs.mkdirSync(process.env.POLYTOOL_BROWSER_ARTIFACTS, {recursive: true});
            await page.screenshot({path: path.join(process.env.POLYTOOL_BROWSER_ARTIFACTS,
              `${width}-${example}.png`), fullPage: true});
            if (example === 'hermite') {
              await page.emulateMedia({colorScheme: 'dark'});
              await page.screenshot({path: path.join(process.env.POLYTOOL_BROWSER_ARTIFACTS,
                `${width}-hermite-dark.png`), fullPage: true});
              await page.emulateMedia({colorScheme: 'light'});
            }
          }
        }

        // Editing invalidates the old result and export, including while a job runs.
        await page.locator('#spaceAdvanced').evaluate(el => {el.open = true;});
        await page.fill('#spaceRequest', '{');
        assert.equal(await page.locator('button[onclick^="copySpaceFormula"]').count(), 0);
        assert.equal(await page.evaluate(() => window._recurrenceSpaces), null);
        assert.match(await run(page), /JSON|expected|EOF/i);
        assert.match(await page.locator('#status').innerText(), /Request rejected/);
        assert.match(await request(page, {rows: [['1'], ['0', '1'], ['0', '0', '1']], shapes: [shape]}),
          /fit the supplied rows exactly/);
        assert.match(await request(page, {source, shapes: [{kind: 'box', length: 1}]}),
          /No recurrence within these bounds/);
        const partial = await request(page, {source, limits: {max_matrix_entries: 2},
          shapes: [{kind: 'automatic_variable_degree', length: 1}]});
        assert.match(partial, /0 of 1 searches finished; 1 unfinished/);
        assert.match(partial, /does not tell us whether a recurrence exists/);
        assert.doesNotMatch(partial, /cover all possible x-degrees/);

        // Delay only the next worker's WASM fetch, making navigation/cancel deterministic.
        workerDelay = 700;
        await page.fill('#spaceRequest', JSON.stringify({source, shapes: [shape]}));
        await page.evaluate(() => { document.getElementById('results-oeis').textContent = 'Previous OEIS result'; });
        await page.click('#btnRec');
        await page.click('.tab[data-tab="oeis"]');
        await page.waitForFunction(() => !recurrenceRunning);
        assert.equal(await page.locator('#results-oeis').innerText(), 'Previous OEIS result');
        assert.match(await page.locator('#results-recurrence').innerText(), /Recurrence search results/);
        await page.click('.tab[data-tab="recurrence"]');
        await page.click('#btnRec');
        await page.click('#btnCancel');
        assert.match(await page.locator('#results-recurrence').innerText(), /cancelled/);
        assert.equal(await page.evaluate(() => recurrenceRunning), false);
        workerDelay = 0;
        assert.match(await run(page), /1 of 1 searches finished/);

        // A future render exception must be visible, with controls usable for retry.
        await page.evaluate(() => {
          window.savedSpaceRenderer = renderRecurrenceSpaces;
          renderRecurrenceSpaces = () => { throw new Error('injected renderer failure'); };
        });
        assert.match(await run(page), /Could not display recurrence result:.*injected renderer failure/);
        assert.equal(await page.locator('#btnRec').isDisabled(), false);
        await page.evaluate(() => { renderRecurrenceSpaces = window.savedSpaceRenderer; });
        assert.match(await run(page), /1 of 1 searches finished/);

        // Existing modes still work after spaces; no numeric data is mocked.
        await page.fill('#input', '1\n2\n4\n8\n16\n32\n64\n128');
        for (const mode of ['representations', 'adaptive', 'manual']) {
          await page.check(`input[name="searchMode"][value="${mode}"]`);
          await page.fill('#firstIndex', '5');
          const text = await run(page);
          assert.equal(await page.evaluate(() => JSON.parse(window._lastRecJson).first_index), 5);
          assert.ok(text.length > 0);
          assert.doesNotMatch(text, /Could not display|Worker error|Searching for recurrence/);
          assert.match(await page.locator('#status').innerText(), mode === 'representations' ? /Comparison completed/ : /Found in/);
        }
        await page.getByRole('button', {name: 'Extend this sequence'}).click();
        await page.fill('#extensionCount', '2');
        await page.getByRole('button', {name: 'Generate preview'}).click();
        assert.match(await page.locator('#extensionResult').innerText(), /for n = 13…14/);
        await page.fill('#firstIndex', '1');
        await page.getByRole('button', {name: 'Use extended sequence'}).click();
        assert.equal(await page.locator('#firstIndex').inputValue(), '5');
        assert.equal((await page.locator('#input').inputValue()).split('\n').at(-1), '512');
        assert.equal(await page.locator('#tryDenominator').isDisabled(), false);
        await transformChecks(page, width, ms => { workerDelay = ms; });
        await representationChecks(page, width);
        assert.deepEqual(errors, []);
        await shellChecks(context, origin, width);
        console.log(`${width}px: guided controls, exact rows/origins, examples, copy, backend replay, partial search, errors, stale input, tab routing, cancellation, legacy modes, the Transform tab, representation search and the page shell passed`);
      } finally { await context.close(); }
    }
    await touchChecks(browser, origin);
  } finally {
    if (browser) await browser.close();
    await new Promise(resolve => server.close(resolve));
  }
})().catch(error => { console.error(error); process.exitCode = 1; });
