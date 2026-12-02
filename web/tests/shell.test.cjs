// Run: node --test web/tests/shell.test.cjs
// The page shell: routes, the status tone rule, the input summary and the static markup that
// the shell scripts rely on. ui.js has no top-level side effects, so it runs in a bare sandbox.
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const {test} = require('node:test');
const {loadPage} = require('./page_source.cjs');

const page = loadPage();
const scriptNamed = name => page.scripts.find(item => item.url && item.url.split('?')[0] === 'js/' + name);

const context = vm.createContext({});
vm.runInContext(scriptNamed('config.js').text, context);
vm.runInContext(scriptNamed('ui.js').text, context);
const evaluate = source => vm.runInContext(source, context);
const plain = value => JSON.parse(JSON.stringify(value));

test('parseRoute keeps the old workflow routes and reads the tab part', () => {
  const route = hash => plain(evaluate('parseRoute(' + JSON.stringify(hash) + ')'));
  assert.deepEqual(route(''), {workflow: 'polynomial-sequence', tab: 'properties', recognized: false});
  assert.deepEqual(route('#polynomial'), {workflow: 'polynomial', tab: 'properties', recognized: true});
  assert.deepEqual(route('#polynomial-sequence'), {workflow: 'polynomial-sequence', tab: 'properties', recognized: true});
  assert.deepEqual(route('#integer-sequence'), {workflow: 'integer-sequence', tab: 'recurrence', recognized: true});
  assert.deepEqual(route('#polynomial-sequence/transform'), {workflow: 'polynomial-sequence', tab: 'transform', recognized: true});
  assert.deepEqual(route('#integer-sequence/oeis'), {workflow: 'integer-sequence', tab: 'oeis', recognized: true});
  assert.deepEqual(route('polynomial/decomposition'), {workflow: 'polynomial', tab: 'decomposition', recognized: true});
});

test('parseRoute falls back to the default tab or workflow', () => {
  const route = hash => plain(evaluate('parseRoute(' + JSON.stringify(hash) + ')'));
  // A tab the workflow does not have, and an unknown tab, give the workflow's default tab.
  assert.equal(route('#polynomial/transform').tab, 'properties');
  assert.equal(route('#integer-sequence/properties').tab, 'recurrence');
  assert.equal(route('#polynomial-sequence/nonsense').tab, 'properties');
  // An unknown workflow goes to the polynomial sequence, which holds every tab.
  assert.deepEqual(route('#nonsense/transform'), {workflow: 'polynomial-sequence', tab: 'transform', recognized: false});
  assert.equal(route('#nonsense').workflow, 'polynomial-sequence');
  assert.equal(route('#constructor').workflow, 'polynomial-sequence');
  assert.equal(route('#__proto__/oeis').tab, 'oeis');
});

test('routeHash writes the workflow alone for its default tab', () => {
  assert.equal(evaluate("routeHash('polynomial-sequence', 'properties')"), '#polynomial-sequence');
  assert.equal(evaluate("routeHash('polynomial-sequence', 'transform')"), '#polynomial-sequence/transform');
  assert.equal(evaluate("routeHash('integer-sequence', 'recurrence')"), '#integer-sequence');
  assert.equal(evaluate("routeHash('integer-sequence', 'oeis')"), '#integer-sequence/oeis');
});

test('workflow configuration is complete and routes agree with the page tabs', () => {
  const config = plain(evaluate('WORKFLOW_CONFIG'));
  assert.equal(evaluate('DEFAULT_WORKFLOW'), 'polynomial-sequence');
  const tabsInPage = [...page.markup.matchAll(/<button[^>]*\bclass="tab\b[^>]*\bdata-tab="(\w+)"/g)].map(m => m[1]);
  for (const [name, entry] of Object.entries(config)) {
    assert.ok(entry.tabs.includes(entry.defaultTab), name);
    assert.ok(entry.tabs.every(tab => tabsInPage.includes(tab)), name);
    assert.ok(entry.description && entry.formats && entry.emptyMessage && entry.emptyExamples.length === 3, name);
    assert.ok(page.markup.includes('data-workflow="' + name + '"'), name);
  }
});

test('the status tone rule', () => {
  const tone = message => evaluate('defaultStatusTone(' + JSON.stringify(message) + ')');
  assert.equal(tone('Error.'), 'error');
  assert.equal(tone('Error displaying the report.'), 'error');
  assert.equal(tone('Request rejected in 3.1 ms.'), 'error');
  assert.equal(tone('Representation search failed: boom'), 'error');
  assert.equal(tone('Computing (this may take a while for large search spaces)…'), 'busy');
  assert.equal(tone('Looking up OEIS matches for 3 sequences...'), 'busy');
  assert.equal(tone('Found in 54.0 ms.'), 'idle');
  assert.equal(tone('Cancelled.'), 'idle');
  assert.equal(tone(''), 'idle');
  assert.equal(tone(undefined), 'idle');
});

test('the input summary names counts and degrees, or the first error', () => {
  const rows = (...lists) => lists.map(list => typeof list === 'string' ? {error: list} : {coefficients: list});
  const summary = list => plain(evaluate('summarizeParsedRows(' + JSON.stringify(list) + ')'));
  assert.deepEqual(summary(rows(['1'], ['1', '1'], ['1', '4', '1'])), {error: false, text: '3 polynomials, degrees 0 to 2'});
  assert.deepEqual(summary(rows(['1', '11', '11', '1'])), {error: false, text: '1 polynomial of degree 3'});
  assert.deepEqual(summary(rows(['1', '2'], ['3', '4'])), {error: false, text: '2 polynomials, each of degree 1'});
  assert.deepEqual(summary(rows(['1', '0', '0'])), {error: false, text: '1 polynomial of degree 0'});
  assert.deepEqual(summary(rows(['0', '0'])), {error: false, text: '1 polynomial, all zero'});
  assert.deepEqual(summary([]), {error: false, text: ''});
  assert.deepEqual(summary(rows(['1'], 'bad row', 'worse')), {error: true, text: 'Polynomial 2 could not be read: bad row'});
  const integers = terms => plain(evaluate('summarizeIntegerTerms(' + JSON.stringify(terms) + ')'));
  assert.deepEqual(integers(['0', '1', '1']), {error: false, text: '3 integers'});
  assert.deepEqual(integers(['7']), {error: false, text: '1 integer'});
  assert.equal(integers(null).error, true);
});

test('the input grows from seven to ten rows', () => {
  const rows = text => evaluate('inputRowCount(' + JSON.stringify(text) + ')');
  assert.equal(rows(''), 7);
  assert.equal(rows('1\n'.repeat(8)), 9);
  assert.equal(rows('1\n'.repeat(100)), 10);
});

test('help tips and the empty state are built from escaped text', () => {
  assert.match(evaluate("escAttr = s => String(s).replace(/\"/g, '&quot;'), esc = s => String(s), helpTipHtml('A \"B\"', '<b>x</b>')"),
    /^<button type="button" class="help-tip" aria-label="Help: A &quot;B&quot;"><span class="tip" hidden><b>x<\/b><\/span><\/button>$/);
  const html = evaluate("emptyStateHtml('polynomial-sequence')");
  assert.match(html, /class="empty-state"/);
  assert.equal((html.match(/useEmptyStateExample\(/g) || []).length, 3);
  assert.equal(evaluate("emptyStateHtml('nonsense')"), '');
});

test('the shell markup: roles, ids and the places the scripts move things to', () => {
  const markup = page.markup;
  for (const tab of ['properties', 'decomposition', 'recurrence', 'transform', 'oeis']) {
    assert.match(markup, new RegExp('id="tab-' + tab + '"[^>]*role="tab"|role="tab"[^>]*id="tab-' + tab + '"'), tab);
    assert.match(markup, new RegExp('<div id="panel-' + tab + '"[^>]*role="tabpanel"[^>]*aria-labelledby="tab-' + tab + '"'), tab);
    assert.match(markup, new RegExp('aria-controls="panel-' + tab + '"'), tab);
    const panel = markup.slice(markup.indexOf('id="panel-' + tab + '"'));
    assert.ok(panel.slice(0, panel.indexOf('class="tab-results"')).includes('class="action-bar"'), tab + ' has an action bar');
  }
  assert.match(markup, />Properties<\/button>/);
  assert.doesNotMatch(markup, />Overview</);
  for (const id of ['input', 'inputLabel', 'inputSummary', 'inputUseNotice', 'inputUseText', 'btnProperties',
    'btnDecomposition', 'btnOeis', 'status', 'workflowHelpText', 'inputFormatsText']) {
    assert.equal((markup.match(new RegExp('\\sid="' + id + '"', 'g')) || []).length, 1, id);
  }
  assert.match(markup, /<label for="input" id="inputLabel">/);
  assert.match(markup, /<div id="status" class="status" role="status" aria-live="polite" aria-atomic="true"/);
  assert.equal((markup.match(/data-workflow="/g) || []).length, 3);
  assert.equal((markup.match(/\saria-pressed="/g) || []).length, 3);
  assert.doesNotMatch(markup.slice(0, markup.indexOf('id="panel-recurrence"')), /class="info"/, 'static tips are help-tip buttons');
  const order = page.scripts.map(item => item.url.split('?')[0]);
  assert.equal(order.indexOf('js/ui.js'), order.indexOf('js/common.js') + 1, 'ui.js loads right after common.js');
});

test('every function ui.js defines stays free of top-level side effects', () => {
  const source = fs.readFileSync(path.join(page.dir, 'js', 'ui.js'), 'utf8');
  const topLevel = source.split('\n').filter(line => /^\S/.test(line) && !/^(?:\/\/|function |const |let |\}|$)/.test(line));
  assert.deepEqual(topLevel, []);
});
