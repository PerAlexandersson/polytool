// Run: node --test web/tests/page-ids.test.cjs
// Static markup contract of the page: every id that scripts and tests rely on exists, every
// `for` target exists, every form control has a name, and the Recurrence and Transform forms
// hold no static help paragraphs (those are help tips).
const assert = require('node:assert/strict');
const {test} = require('node:test');
const {loadPage} = require('./page_source.cjs');

const page = loadPage();
const markup = page.markup;

// Frozen from the page before the form redesign; the page may add ids but never drop these.
const REQUIRED_IDS = [
  'btnCancel',
  'btnDecomposition',
  'btnOeis',
  'btnProperties',
  'btnRec',
  'btnTransform',
  'btnTransformCancel',
  'btnTransformImport',
  'comparisonOptions',
  'input',
  'inputCardTitle',
  'inputFormatsText',
  'inputLabel',
  'inputSummary',
  'inputUseNotice',
  'inputUseText',
  'integerSequenceExamples',
  'integerSequencePicker',
  'legacyRecurrenceOptions',
  'manualOpts',
  'maxDiffDeg',
  'maxIdxDeg',
  'maxRecLen',
  'maxVarDeg',
  'panel-decomposition',
  'panel-oeis',
  'panel-properties',
  'panel-recurrence',
  'panel-transform',
  'polynomialSequenceExamples',
  'repFits',
  'repMapList',
  'repMaxDepth',
  'repMaxRepresentations',
  'repScheduleDegree',
  'repScheduleIndex',
  'repScheduleStep',
  'repSpaces',
  'repWeightOrder',
  'representationBudget',
  'representationDenomIdx',
  'representationDenomVar',
  'results-decomposition',
  'results-oeis',
  'results-properties',
  'results-recurrence',
  'results-transform',
  'sequencePicker',
  'singlePolynomialExamples',
  'singlePolynomialPicker',
  'spaceAdvanced',
  'spaceAutomatic',
  'spaceAutomaticLabel',
  'spaceCoefficientOptions',
  'spaceDerivative',
  'spaceGuided',
  'spaceIndexDegree',
  'spaceLeaderDegree',
  'spaceLength',
  'spaceOptions',
  'spaceOrigin',
  'spaceOriginField',
  'spaceRequest',
  'spaceRescaling',
  'spaceRescalingField',
  'spaceSearchSummary',
  'spaceSource',
  'spaceSourceHelp',
  'spaceVariableDegree',
  'status',
  'tab-decomposition',
  'tab-oeis',
  'tab-properties',
  'tab-recurrence',
  'tab-transform',
  'transformA',
  'transformAdvanced',
  'transformB',
  'transformC',
  'transformE',
  'transformEndpoint',
  'transformExample',
  'transformForm',
  'transformG',
  'transformImport',
  'transformImportFile',
  'transformImportText',
  'transformIntervalFields',
  'transformIntervalLower',
  'transformIntervalUpper',
  'transformKind',
  'transformKindHelp',
  'transformMode',
  'transformOeis',
  'transformOeisField',
  'transformOeisList',
  'transformOeisName',
  'transformOrigin',
  'transformOriginField',
  'transformPower',
  'transformRecurrence',
  'transformRecurrenceField',
  'transformRequest',
  'transformRootDomain',
  'transformRootDomainLabel',
  'transformRowCount',
  'transformRowCountField',
  'transformScheduleDegree',
  'transformScheduleIndex',
  'transformScheduleStep',
  'transformSearch',
  'transformSearchFields',
  'transformSingleFields',
  'transformSource',
  'transformSummary',
  'transformWeight',
  'transformWeightOrder',
  'tryAlternatingSign',
  'tryDenominator',
  'tryInhomogeneous',
  'workflowHelpText'
];

const idsOf = html => [...html.matchAll(/\sid="([^"]*)"/g)].map(match => match[1]);
const allIds = idsOf(markup);

function panel(name) {
  const start = markup.indexOf('<div id="panel-' + name + '"');
  assert.ok(start >= 0, 'panel-' + name);
  const next = markup.indexOf('</section>', start);
  const following = markup.indexOf('<div id="panel-', start + 10);
  return markup.slice(start, following >= 0 && following < next ? following : next);
}

test('every required id is still present, and ids are unique', () => {
  const present = new Set(allIds);
  assert.deepEqual(REQUIRED_IDS.filter(id => !present.has(id)), []);
  assert.deepEqual(allIds.filter((id, index) => allIds.indexOf(id) !== index), []);
});

test('every label for= and aria-describedby points at an existing id', () => {
  const present = new Set(allIds);
  for (const match of markup.matchAll(/<label\b[^>]*\sfor="([^"]*)"/g)) {
    assert.ok(present.has(match[1]), 'label for=' + match[1]);
  }
  for (const match of markup.matchAll(/\saria-(?:describedby|controls|labelledby)="([^"]*)"/g)) {
    for (const id of match[1].split(/\s+/)) assert.ok(present.has(id), 'aria reference ' + id);
  }
});

test('every form control has a label or an aria-label', () => {
  const labelled = new Set([...markup.matchAll(/<label\b[^>]*\sfor="([^"]*)"/g)].map(match => match[1]));
  for (const match of markup.matchAll(/<(input|select|textarea)\b([^>]*)>/g)) {
    const attributes = match[2];
    if (/type="(?:hidden)"/.test(attributes)) continue;
    const id = /\sid="([^"]*)"/.exec(' ' + attributes);
    const wrapped = /type="(?:checkbox|radio)"/.test(attributes);  // inside its own <label class="check">
    assert.ok(wrapped || /aria-label=/.test(attributes) || (id && labelled.has(id[1])),
      'unlabelled ' + match[1] + (id ? ' #' + id[1] : ''));
  }
});

test('the search-mode radios keep their names and values', () => {
  const radios = [...markup.matchAll(/<input type="radio" name="searchMode" value="(\w+)"/g)].map(match => match[1]);
  assert.deepEqual(radios, ['adaptive', 'manual', 'representations', 'spaces']);
});

test('the Recurrence and Transform forms have no static help paragraphs or <small> notes', () => {
  const dynamic = new Set(['spaceSourceHelp', 'spaceSearchSummary', 'transformOeisName', 'transformKindHelp',
    'transformSummary']);
  for (const name of ['recurrence', 'transform']) {
    const html = panel(name);
    for (const match of html.matchAll(/<p\b[^>]*class="[^"]*\bspace-help\b[^"]*"[^>]*>/g)) {
      assert.fail('static space-help paragraph in ' + name + ': ' + match[0]);
    }
    for (const match of html.matchAll(/<small\b([^>]*)>/g)) {
      const id = /\sid="([^"]*)"/.exec(' ' + match[1]);
      assert.ok(id && dynamic.has(id[1]), 'static <small> in ' + name + ': ' + match[0]);
    }
  }
});

test('the schedule labels stay descriptive in plain text', () => {
  const text = id => {
    const match = new RegExp('<label for="' + id + '">([\\s\\S]*?)</label>').exec(markup);
    assert.ok(match, id);
    return match[1].replace(/<[^>]+>/g, '').trim();
  };
  for (const id of ['transformScheduleIndex', 'repScheduleIndex']) assert.equal(text(id), 'Degree bound: first index n0');
  for (const id of ['transformScheduleDegree', 'repScheduleDegree']) assert.equal(text(id), 'Degree bound: degree at the first index d0');
  for (const id of ['transformScheduleStep', 'repScheduleStep']) assert.equal(text(id), 'Degree bound: step h');
});

test('the data-transform-param wrappers and inline handlers of the Transform form are kept', () => {
  const html = panel('transform');
  const params = [...html.matchAll(/data-transform-param="(\w+)"/g)].map(match => match[1]);
  for (const name of ['schedule', 'ab', 'ce', 'power', 'weight', 'antecedent']) assert.ok(params.includes(name), name);
  assert.equal(params.filter(name => name === 'schedule').length >= 3, true);
  for (const handler of ['transformControlsChanged()', 'runTransform()', 'cancelTransformJob()',
    'loadTransformExample(this.value)', 'editTransformRequest()', 'replayImportedReport()']) {
    assert.ok(html.includes(handler), handler);
  }
});

test('the import card and the results region keep their order in the Transform panel', () => {
  const html = panel('transform');
  assert.ok(html.indexOf('id="results-transform"') < html.indexOf('id="transformImport"'));
  assert.match(html, /<details[^>]*id="transformImport"/);
  assert.match(html, /<details[^>]*id="transformAdvanced"/);
  assert.match(panel('recurrence'), /<details[^>]*id="spaceAdvanced"/);
});
