// Run: node --test web/tests/properties-render.test.cjs
// Properties and Decomposition results: verdict wording, spelled-out badges, exact integers.
// The page scripts run in a sandbox with a fake document and fake WASM results.
const assert = require('node:assert/strict');
const vm = require('node:vm');
const {test} = require('node:test');
const {loadPage} = require('./page_source.cjs');

const page = loadPage();
const scriptNamed = name => page.scripts.find(item => item.url && item.url.split('?')[0] === 'js/' + name).text;

const HUGE = '9007199254740993';
const BIG = '100000000000000000000';

function row(polynomial, coefficients, fields) {
  return {
    polynomial, coefficients, degree: coefficients.length - 1,
    real_rooted: true, ultra_log_concave: true, log_concave: true, palindromic: true,
    gamma_positive: true, gamma_coefficients: ['1'], ...fields,
  };
}

// Loads the page scripts that render Properties and Decomposition. `propertiesOutput` is what
// the fake check_properties returns; pairs listed in `nonInterlacing` (by the JSON of the later
// polynomial) do not interlace.
function build(propertiesOutput, options = {}) {
  const results = [];
  const statuses = [];
  const nonInterlacing = options.nonInterlacing || [];
  const context = vm.createContext({
    BigInt, window: {},
    document: {getElementById: id => id === 'firstIndex' ? {validity: {valid: true}, valueAsNumber: options.firstIndex ?? 1} : null, querySelectorAll: () => []},
    performance: {now: () => 0},
    check_properties: () => JSON.stringify(propertiesOutput),
    check_interlacing_pair: (earlier, later) => JSON.stringify({strict: !nonInterlacing.includes(later), weak: false}),
    analyze_decompositions: () => JSON.stringify(options.decompositions || []),
    setResult: html => results.push(html),
    setStatus: (text, tone) => statuses.push({text, tone}),
  });
  const common = scriptNamed('common.js');
  vm.runInContext(common.slice(common.indexOf('function esc('), common.indexOf('async function run(')), context);
  for (const name of ['config.js', 'ui.js', 'properties.js', 'reports.js', 'oeis.js']) {
    vm.runInContext(scriptNamed(name), context);
  }
  // State that common.js declares outside the slice above, and the workflow (config.js sets it).
  vm.runInContext('var oeisInlineSlotSerial = 0, oeisInlineRequestToken = 0, oeisLookupToken = 0;', context);
  vm.runInContext("activeWorkflow = '" + (options.workflow || 'polynomial-sequence') + "';", context);
  return {context, results, statuses};
}

const visibleText = html => html.replace(/<[^>]*>/g, ' ').replace(/&[a-z]+;/g, ' ').replace(/\s+/g, ' ');
const SHORT_CODES = /\b(RR|ULC|LC|aRR|bRR|ga\+|gb\+|AI)\b/;

const eulerian = [
  row('1', ['1']),
  row('1 + t', ['1', '1']),
  row('1 + 4t + t^2', ['1', '4', '1']),
];

test('all rows real-rooted: the verdict names zeros, gamma-positivity and interlacing', () => {
  const {context, results, statuses} = build(eulerian);
  context.renderProperties('input');
  const html = results[0];
  assert.match(html, /^<div class="verdict verdict-yes">/);
  const text = visibleText(html);
  assert.match(text, /All 3 polynomials are real-rooted\./);
  assert.match(text, /All 3 are gamma-positive \(hence palindromic\)\./);
  assert.match(text, /Each interlaces its predecessor\./);
  assert.match(html, /data-evidence="finite_exact_observation"/);
  assert.match(statuses[0].text, /^3 polynomials checked in [\d.]+ ms: all real-rooted, all gamma-positive, consecutive ones interlace\.$/);
  assert.equal(statuses[0].tone, 'ok');
});

test('one exception: the verdict gives the counts and the first exception row', () => {
  const rows = [
    row('1', ['1']),
    row('1 + t', ['1', '1']),
    row('1 + t^2', ['1', '0', '1'], {real_rooted: false, ultra_log_concave: false, log_concave: false}),
    row('1 + 2t', ['1', '2'], {palindromic: false, gamma_positive: false, gamma_coefficients: null}),
  ];
  const {context, results, statuses} = build(rows, {nonInterlacing: [JSON.stringify(['1', '2'])]});
  context.renderProperties('input');
  assert.match(results[0], /verdict verdict-warn/);
  const text = visibleText(results[0]);
  assert.match(text, /3 of 4 polynomials are real-rooted; first exception at row 3\./);
  assert.match(text, /3 of 4 are gamma-positive; first exception at row 4\./);
  assert.match(text, /2 of 3 interlace their predecessor; first exception at row 4\./);
  assert.match(results[0], /property property-no[^>]*><span aria-hidden="true">not log-concave<\/span><span class="visually-hidden">log-concave: no</);
  assert.match(results[0], /<span class="visually-hidden">palindromic: no</);
  assert.match(results[0], /<span class="visually-hidden">interlaces the previous polynomial: no</);
  assert.match(statuses[0].text, /3 of 4 real-rooted, 3 of 4 gamma-positive, 2 of 3 consecutive pairs interlace\.$/);
});

test('a row that cannot be parsed gives an error verdict and an error status', () => {
  const rows = [row('1', ['1']), {error: 'bad row'}, row('1 + t', ['1', '1'])];
  const {context, results, statuses} = build(rows);
  context.renderProperties('input');
  assert.match(results[0], /verdict verdict-error/);
  assert.match(visibleText(results[0]), /1 of 3 rows could not be parsed \(first at row 2\)\./);
  assert.match(results[0], /<td colspan="4" class="err">bad row<\/td>/);
  assert.equal(statuses[0].tone, 'error');
  assert.match(statuses[0].text, /^1 of 3 rows could not be parsed/);
});

test('the chosen index labels rows, parse errors and exceptions without shifting predecessor checks', () => {
  const rows = [...eulerian, {error: 'bad'}];
  rows[2] = {...rows[2], real_rooted: false};
  const {context, results} = build(rows, {firstIndex: 0, nonInterlacing: [JSON.stringify(rows[2].coefficients)]});
  context.renderProperties('input');
  assert.deepEqual([...results[0].matchAll(/<td class="idx">(\d+)</g)].map(m => Number(m[1])), [0, 1, 2, 3]);
  const text = visibleText(results[0]);
  assert.match(text, /first at row 3/);
  assert.match(text, /real-rooted; first exception at row 2/);
  assert.match(text, /interlace their predecessor; first exception at row 2/);
  assert.match(text, /no predecessor/);
});

test('a sequence with no real-rooted row says so', () => {
  const bad = {real_rooted: false, ultra_log_concave: false, log_concave: false};
  const {context, results} = build([row('1 + t^2', ['1', '0', '1'], bad), row('1 + 2t^2', ['1', '0', '2'], bad)]);
  context.renderProperties('input');
  assert.match(visibleText(results[0]), /None of the 2 polynomials is real-rooted\./);
});

test('no two- or three-letter code is visible in Properties or Decomposition results', () => {
  const {context, results} = build(eulerian);
  context.renderProperties('input');
  assert.doesNotMatch(visibleText(results[0]), SHORT_CODES);
  const part = {coefficients: ['1', '2'], gamma_coefficients: ['1']};
  const decomposed = {
    degree: 3, coefficients: ['1', '4', '4', '1'], a: part, b: part,
    gamma_a_coefficients: ['1'], gamma_b_coefficients: null,
    f_polynomial: part, r_transform_of_f: part, r_a: part, r_b: part,
    magic: {coordinates: ['1', '2'], all_nonnegative: true, left_leq_right: false,
      partial_sum_checks: [true, false], left_partial_sums: ['1', '5'], right_partial_sums: ['2', '3']},
    a_real_rooted: true, b_real_rooted: false, b_interlaces_a: true, alternatingly_increasing: false,
    r_interlaces_f: true,
  };
  const decomp = build([row('1', ['1'])], {firstIndex: 7, decompositions: [decomposed, {...decomposed, a_real_rooted: false}, {error: 'bad'}]});
  decomp.context.renderDecompositions('input');
  for (const view of ['core', 'companion', 'magic']) {
    decomp.context.setDecompView(view);
  }
  assert.equal(decomp.results.length, 4);
  for (const html of decomp.results) {
    assert.doesNotMatch(visibleText(html), SHORT_CODES);
    assert.deepEqual([...html.matchAll(/<td class="idx">(\d+)</g)].map(m => Number(m[1])), [7, 8, 9]);
    assert.match(html, /<th>Degree/);
  }
  const core = decomp.results[0];
  assert.match(core, /aria-pressed="true" onclick="setDecompView\('core'\)">Symmetric decomposition</);
  assert.match(core, /property-yes[^>]*><span aria-hidden="true">a real-rooted<\/span><span class="visually-hidden">a real-rooted: yes</);
  assert.match(core, /property-no[^>]*><span aria-hidden="true">a not real-rooted<\/span><span class="visually-hidden">a real-rooted: no</);
  assert.match(core, /<span class="visually-hidden">b real-rooted: no</);
  // What holds in every row is stated once in the verdict, not repeated per row.
  assert.doesNotMatch(core, /data-property="b-interlaces-a"/);
  assert.match(visibleText(core), /In every row: b interlaces a/);
  assert.match(visibleText(core), /1 of 3 rows could not be analyzed\./);
  assert.match(core, /<details class="disclosure"><summary>Look up these columns on OEIS \(\d sequences?\)/);
  assert.match(decomp.results[1], /R_d decomposition/);
});

test('polynomialHtml keeps large integers verbatim and raises exponents', () => {
  const {context} = build([]);
  const html = context.polynomialHtml(HUGE + ' - ' + BIG + 't + t^2');
  assert.ok(html.includes(HUGE), html);
  assert.ok(html.includes(BIG), html);
  assert.ok(html.includes('t<sup>2</sup>'), html);
  assert.equal(context.polynomialHtml('1 <t'), '1 &lt;t');
});

test('large coefficients survive in the table and in the full-polynomial tip', () => {
  const big = row(`1 + ${HUGE}t + ${BIG}t^2 + 5t^3 + 6t^4 + 7t^5 + t^6`,
    ['1', HUGE, BIG, '5', '6', '7', '1']);
  const {context, results} = build([big, big]);
  context.renderProperties('input');
  assert.ok(results[0].includes(HUGE) && results[0].includes(BIG));
  assert.match(results[0], /class="help-tip" aria-label="Help: the full polynomial"/);
  assert.match(results[0], /data-copy="[^"]*9007199254740993[^"]*"/);
});

test('mini keeps its signature and emits a spelled-out property badge', () => {
  const {context} = build([]);
  const yes = context.mini('b real-rooted', true, 'yes tip', 'no tip', 'n/a tip');
  assert.match(yes, /class="property property-yes"[^>]*><span aria-hidden="true">b real-rooted<\/span><span class="visually-hidden">b real-rooted: yes<\/span><span class="tip" hidden>yes tip<\/span>/);
  assert.match(context.mini('x', false, 'y', 'no tip'), /property-no[^>]*>.*x: no<\/span><span class="tip" hidden>no tip</);
  assert.match(context.mini('x', null, 'y', 'n', 'unavailable tip'), /property-neutral[^>]*>.*x: not available<\/span><span class="tip" hidden>unavailable tip</);
});

test('one polynomial: verdict first, the three cards and the toolbar', () => {
  const single = row(`${HUGE} + ${BIG}t + t^2`, [HUGE, BIG, '1'], {
    real_rooted: false, ultra_log_concave: false, log_concave: false, palindromic: false, gamma_positive: false,
    gamma_coefficients: null, squarefree_degree: 2, distinct_real_roots: 0, negative_real_roots: 0,
    positive_real_roots: 0, zero_is_root: false,
  });
  const {context, results, statuses} = build([single], {workflow: 'polynomial'});
  context.renderProperties('input');
  const html = results[0];
  assert.match(html, /^<section class="result-card single-result"><div class="verdict verdict-warn">/);
  assert.match(visibleText(html), /The polynomial is not real-rooted/);
  assert.ok(html.includes(HUGE) && html.includes(BIG));
  assert.match(html, /Look up these coefficients on OEIS/);
  assert.match(html, /openDecompositionTab\(\)/);
  assert.equal(statuses[0].text, 'Polynomial checked exactly in 0.0 ms: not real-rooted, not palindromic.');
});

test('the old tooltip layer is gone from properties.js', () => {
  const source = scriptNamed('properties.js');
  assert.doesNotMatch(source, /installInfoTooltipLayer|ensureFloatingInfoTip|showFloatingInfoTip|class="info"/);
});

test('spokenPolynomial spells out symbols and keeps every digit', () => {
  const {context} = build([]);
  assert.equal(context.spokenPolynomial('t + 7t^2 + t^3'), 't plus 7 t to the power 2 plus t to the power 3');
  assert.equal(context.spokenPolynomial(HUGE + ' - ' + BIG + 't + t^2'),
    HUGE + ' minus ' + BIG + ' t plus t to the power 2');
  assert.equal(context.spokenPolynomial('-3 + 2t'), 'minus 3 plus 2 t');
  assert.match(context.spokenPolynomial('1 + 502t + \u2026 + t^8'), /and further terms plus t to the power 8$/);
});

test('table polynomials hide the symbols and offer a spoken form; headers and badges have names', () => {
  const {context, results} = build(eulerian);
  context.renderProperties('input');
  const html = results[0];
  assert.match(html, /<span aria-hidden="true">1 \+ 4t \+ t<sup>2<\/sup><\/span><span class="visually-hidden">1 plus 4 t plus t to the power 2<\/span>/);
  assert.match(html, /<th scope="col">n<span class="visually-hidden"> \(index\)<\/span><\/th>/);
  assert.match(html, /<th scope="col">Interlacing <button type="button" class="help-tip" aria-label="Help: Interlacing">/);
  assert.match(html, /visually-hidden">interlaces the previous polynomial \(1 before it\): yes</);
  assert.match(html, /visually-hidden">real-rooted: yes</);
  assert.match(html, /visually-hidden">gamma-positive: yes</);
});
