// Interface helpers shared by every tab: routes, help tips, tab keyboard, status placement,
// stale results, the empty state and the live summary of the input. Only declarations at the
// top level; main.js installs the listeners.

// ---- Routes: #<workflow> and #<workflow>/<tab> ----

function parseRoute(hash, config = WORKFLOW_CONFIG, defaultWorkflow = DEFAULT_WORKFLOW) {
  const text = String(hash || '').replace(/^#/, '');
  const slash = text.indexOf('/');
  const workflowPart = slash < 0 ? text : text.slice(0, slash);
  const tabPart = slash < 0 ? '' : text.slice(slash + 1);
  const known = Object.prototype.hasOwnProperty.call(config, workflowPart);
  let workflow = known ? workflowPart : defaultWorkflow;
  if (!known && !config[workflow].tabs.includes(tabPart) &&
      config['polynomial-sequence'] && config['polynomial-sequence'].tabs.includes(tabPart)) {
    workflow = 'polynomial-sequence';
  }
  const tab = config[workflow].tabs.includes(tabPart) ? tabPart : config[workflow].defaultTab;
  return { workflow, tab, recognized: known };
}

function routeHash(workflow, tab, config = WORKFLOW_CONFIG) {
  return '#' + workflow + (config[workflow] && tab && tab !== config[workflow].defaultTab ? '/' + tab : '');
}

// ---- Status ----

// Tone of a status message when the caller gives none.
function defaultStatusTone(message) {
  const text = String(message || '');
  if (/^Error/.test(text) || /rejected|failed/.test(text)) return 'error';
  if (/(?:…|\.\.\.)\s*$/.test(text)) return 'busy';
  return 'idle';
}

function moveStatusTo(panel) {
  const status = document.getElementById('status');
  const bar = panel && panel.querySelector('.action-bar');
  if (status && bar && status.parentNode !== bar) bar.appendChild(status);
}

// ---- Help tips: one floating layer for .help-tip, .info, .mini, .property and .evidence ----

const HELP_TIP_SELECTOR = '.help-tip, .info, .mini, .property, .evidence';
let helpTipLayerEl = null;
let helpTipAnchor = null;
let helpTipPinned = false;

function helpTipHtml(label, html) {
  return '<button type="button" class="help-tip" aria-label="Help: ' + escAttr(label) + '">' +
    '<span class="tip" hidden>' + html + '</span></button>';
}

function helpTipContent(anchor) {
  if (anchor.classList.contains('evidence')) {
    if (typeof evidenceInfo !== 'function') return '';
    const code = anchor.getAttribute('data-evidence');
    return code === null ? '' : esc(evidenceInfo(code).help);
  }
  const tip = anchor.querySelector('.tip');
  return tip ? tip.innerHTML : '';
}

function ensureHelpTipLayer() {
  if (helpTipLayerEl) return helpTipLayerEl;
  helpTipLayerEl = document.createElement('div');
  helpTipLayerEl.className = 'floating-info-tip';
  helpTipLayerEl.id = 'helpTipLayer';
  helpTipLayerEl.setAttribute('role', 'tooltip');
  helpTipLayerEl.style.maxWidth = 'calc(100vw - 16px)';
  document.body.appendChild(helpTipLayerEl);
  return helpTipLayerEl;
}

function positionHelpTip() {
  const layer = helpTipLayerEl;
  if (!helpTipAnchor || !layer) return;
  const rect = helpTipAnchor.getBoundingClientRect();
  const margin = 8;
  layer.style.visibility = 'hidden';
  layer.style.display = 'block';
  layer.style.left = '0px';
  layer.style.top = '0px';
  const box = layer.getBoundingClientRect();
  let left = rect.left + rect.width / 2 - box.width / 2;
  left = Math.max(margin, Math.min(left, window.innerWidth - box.width - margin));
  let top = rect.top - box.height - 10;
  let placement = 'top';
  if (top < margin) { top = rect.bottom + 10; placement = 'bottom'; }
  layer.dataset.placement = placement;
  layer.style.left = left + 'px';
  layer.style.top = top + 'px';
  layer.style.visibility = 'visible';
}

function showHelpTip(anchor, pinned) {
  const html = helpTipContent(anchor);
  if (!html) return;
  const same = anchor === helpTipAnchor;
  if (helpTipAnchor && !same) helpTipAnchor.removeAttribute('aria-describedby');
  const layer = ensureHelpTipLayer();
  layer.innerHTML = html;
  if (typeof renderInlineMath === 'function') renderInlineMath(layer);
  helpTipPinned = Boolean(pinned) || (same && helpTipPinned);
  helpTipAnchor = anchor;
  anchor.setAttribute('aria-describedby', layer.id);
  positionHelpTip();
}

function hideHelpTip() {
  if (helpTipAnchor) helpTipAnchor.removeAttribute('aria-describedby');
  helpTipAnchor = null;
  helpTipPinned = false;
  if (!helpTipLayerEl) return;
  helpTipLayerEl.style.display = 'none';
  helpTipLayerEl.innerHTML = '';
}

function installHelpTipLayer() {
  ensureHelpTipLayer();
  hideHelpTip();
  const anchorOf = node => (node && node.closest ? node.closest(HELP_TIP_SELECTOR) : null);

  document.addEventListener('mouseover', event => {
    const anchor = anchorOf(event.target);
    if (!anchor || anchor.contains(event.relatedTarget)) return;
    showHelpTip(anchor, false);
  }, true);
  document.addEventListener('mouseout', event => {
    const anchor = anchorOf(event.target);
    if (!anchor || anchor.contains(event.relatedTarget)) return;
    if (anchor === helpTipAnchor && !helpTipPinned) hideHelpTip();
  }, true);
  document.addEventListener('focusin', event => {
    const anchor = anchorOf(event.target);
    if (anchor && anchor === event.target) showHelpTip(anchor, false);
  });
  document.addEventListener('focusout', event => {
    if (helpTipAnchor && event.target === helpTipAnchor) hideHelpTip();
  });
  document.addEventListener('click', event => {
    const anchor = anchorOf(event.target);
    if (!anchor) { if (helpTipAnchor) hideHelpTip(); return; }
    // A tip inside a summary or label must not toggle or activate its parent.
    if (anchor.classList.contains('help-tip')) event.preventDefault();
    if (anchor === helpTipAnchor && helpTipPinned) hideHelpTip();
    else showHelpTip(anchor, true);
  }, true);
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape' && helpTipAnchor) hideHelpTip();
  });
  window.addEventListener('scroll', positionHelpTip, true);
  window.addEventListener('resize', positionHelpTip);
  document.addEventListener('DOMContentLoaded', () => {
    if (typeof renderInlineMath === 'function') renderInlineMath(document);
  });
}

// ---- Tabs ----

function installTabKeyboard() {
  const list = document.querySelector('.tabs');
  if (!list) return;
  list.addEventListener('keydown', event => {
    if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(event.key)) return;
    const tabs = Array.from(list.querySelectorAll('.tab')).filter(tab => !tab.hidden);
    const index = tabs.indexOf(document.activeElement);
    if (index < 0) return;
    let next = index;
    if (event.key === 'ArrowRight') next = (index + 1) % tabs.length;
    else if (event.key === 'ArrowLeft') next = (index + tabs.length - 1) % tabs.length;
    else if (event.key === 'Home') next = 0;
    else next = tabs.length - 1;
    event.preventDefault();
    tabs[next].focus();
    switchTab(tabs[next].dataset.tab, tabs[next]);
  });
}

// ---- Stale results ----

// Tabs whose results are computed from the main input. Transform and the Full search with
// rows from the input already clear their own results when the input changes.
const INPUT_RESULT_TABS = ['properties', 'decomposition', 'recurrence', 'oeis'];

function staleBanner(tab) {
  const id = 'stale-' + tab;
  let banner = document.getElementById(id);
  const results = document.getElementById('results-' + tab);
  if (banner || !results) return banner;
  banner = document.createElement('p');
  banner.id = id;
  banner.className = 'notice notice-warn stale-banner';
  banner.hidden = true;
  banner.appendChild(document.createTextNode('The input changed since this result was computed. '));
  const button = document.createElement('button');
  button.type = 'button';
  button.className = 'button button-small';
  button.textContent = 'Run again';
  button.addEventListener('click', () => run(tab));
  banner.appendChild(button);
  results.parentNode.insertBefore(banner, results);
  return banner;
}

function hasComputedResult(results) {
  return Boolean(results && results.textContent.trim()) && !results.querySelector('.empty-state');
}

function markResultsStale(tabs) {
  for (const tab of tabs) {
    const results = document.getElementById('results-' + tab);
    if (!hasComputedResult(results)) continue;
    if (tab === 'recurrence' && recurrenceInputIsInvalidated()) continue;
    results.classList.add('is-stale');
    const banner = staleBanner(tab);
    if (banner) banner.hidden = false;
  }
}

function recurrenceInputIsInvalidated() {
  const spaces = document.querySelector('input[name="searchMode"][value="spaces"]');
  const source = document.getElementById('spaceSource');
  return Boolean(spaces && spaces.checked && source && source.value === 'rows');
}

function clearStale(tab) {
  const results = document.getElementById('results-' + tab);
  if (results) results.classList.remove('is-stale');
  const banner = document.getElementById('stale-' + tab);
  if (banner) banner.hidden = true;
}

// New content in a result region is by definition not stale.
function installStaleObservers() {
  if (typeof MutationObserver !== 'function') return;
  document.querySelectorAll('.tab-results').forEach(results => {
    new MutationObserver(() => clearStale(results.id.replace('results-', '')))
      .observe(results, { childList: true });
  });
}

// ---- Empty state ----

function emptyStateHtml(workflow) {
  const config = WORKFLOW_CONFIG[workflow];
  if (!config) return '';
  const chips = config.emptyExamples.map(item =>
    '<button type="button" class="button button-small" onclick="useEmptyStateExample(\'' +
    escAttr(workflow) + '\', \'' + escAttr(item.example) + '\')">' + esc(item.label) + '</button>').join(' ');
  return '<div class="empty-state"><p>' + esc(config.emptyPrompt) + '</p>' +
    '<div class="empty-state-examples">' + chips + '</div></div>';
}

function clearEmptyStates() {
  document.querySelectorAll('.tab-results .empty-state').forEach(node => {
    const results = node.closest('.tab-results');
    if (results) results.innerHTML = '';
  });
}

// ---- Clipboard ----

function copyWithFeedback(button, text, doneLabel) {
  const label = button.textContent;
  return navigator.clipboard.writeText(text).then(() => {
    button.textContent = doneLabel || 'Copied!';
    setTimeout(() => { button.textContent = label; }, 1500);
  }, () => {
    setStatus('Could not copy. Check clipboard permission and try again.');
  });
}

// ---- Input: rows, summary, use notice ----

function readFirstInputIndex() {
  const field = document.getElementById('firstIndex');
  if (!field.validity.valid) {
    throw new Error('Choose a whole number from ' + field.min + ' to ' + field.max + ' for the index of the first input row.');
  }
  return field.valueAsNumber;
}

function firstInputIndexChanged() {
  const field = document.getElementById('firstIndex');
  if (field.validity.valid) {
    const url = new URL(location.href);
    if (field.valueAsNumber === 1) url.searchParams.delete('firstIndex');
    else url.searchParams.set('firstIndex', String(field.valueAsNumber));
    history.replaceState(null, '', url);
  }
  const spaces = document.querySelector('input[name="searchMode"][value="spaces"]').checked;
  if (!spaces && recurrenceRunning) cancelRecurrence();
  spaceMainInputChanged();
  if (!transformCustom) transformMainInputChanged();
  markResultsStale(spaces ? ['properties', 'decomposition'] : ['properties', 'decomposition', 'recurrence']);
  refreshInputSummary();
}

function inputRowCount(text, minimum = 7, maximum = 10) {
  const lines = String(text || '').split('\n').length;
  return Math.max(minimum, Math.min(maximum, lines));
}

function fitInputRows() {
  const input = document.getElementById('input');
  if (input) input.rows = inputRowCount(input.value);
}

function polynomialDegree(coefficients) {
  for (let i = coefficients.length - 1; i >= 0; i--) {
    if (!/^[+-]?0+$/.test(String(coefficients[i]))) return i;
  }
  return -1;
}

// Summary of the output of parse_and_format: {text, error}.
function summarizeParsedRows(parsed, firstIndex = 1) {
  const failed = parsed.findIndex(row => row.error);
  if (failed >= 0) {
    const label = Number.isInteger(firstIndex) ? 'Polynomial ' + (firstIndex + failed) : 'Polynomial';
    return { error: true, text: label + ' could not be read: ' + parsed[failed].error };
  }
  if (!parsed.length) return { error: false, text: '' };
  const degrees = parsed.map(row => polynomialDegree(row.coefficients || [])).filter(d => d >= 0);
  const noun = parsed.length === 1 ? '1 polynomial' : parsed.length + ' polynomials';
  if (!degrees.length) return { error: false, text: noun + ', all zero' };
  const low = Math.min(...degrees);
  const high = Math.max(...degrees);
  if (low === high) return { error: false, text: noun + (parsed.length === 1 ? ' of degree ' : ', each of degree ') + low };
  return { error: false, text: noun + ', degrees ' + low + ' to ' + high };
}

function summarizeIntegerTerms(terms) {
  if (terms === null) {
    return { error: true, text: 'Integer sequences may contain only whole numbers and ordinary separators.' };
  }
  if (!terms.length) return { error: false, text: '' };
  return { error: false, text: terms.length === 1 ? '1 integer' : terms.length + ' integers' };
}

const INPUT_SUMMARY_LIMIT = 200000;
let inputSummaryState = { error: false, text: '' };
let inputSummaryTimer = null;

function computeInputSummary(raw) {
  if (!raw.trim()) return { error: false, text: '' };
  if (raw.length > INPUT_SUMMARY_LIMIT) {
    return { error: false, text: 'Input too large for a live summary (' + Math.round(raw.length / 1000) + ' kB).' };
  }
  if (activeWorkflow === 'integer-sequence') return summarizeIntegerTerms(parseIntegerSequenceInput(raw));
  if (!wasmReady) return { error: false, text: '' };
  try {
    const parsed = JSON.parse(wasm_bindgen.parse_and_format(normalizePolynomialInput(raw)));
    const indexField = document.getElementById('firstIndex');
    return summarizeParsedRows(parsed, indexField.validity.valid ? indexField.valueAsNumber : null);
  } catch (e) {
    return { error: true, text: 'The input could not be read: ' + e };
  }
}

function refreshInputSummary() {
  clearTimeout(inputSummaryTimer);
  const input = document.getElementById('input');
  const out = document.getElementById('inputSummary');
  if (!input) return inputSummaryState;
  inputSummaryState = computeInputSummary(input.value);
  if (out) {
    out.textContent = inputSummaryState.text;
    out.dataset.tone = inputSummaryState.error ? 'error' : 'idle';
  }
  if (inputSummaryState.error) input.setAttribute('aria-invalid', 'true');
  else input.removeAttribute('aria-invalid');
  return inputSummaryState;
}

function scheduleInputSummary() {
  clearTimeout(inputSummaryTimer);
  inputSummaryTimer = setTimeout(refreshInputSummary, 300);
}

function handleInputEdited() {
  clearEmptyStates();
  fitInputRows();
  markResultsStale(INPUT_RESULT_TABS);
  scheduleInputSummary();
}

function describeInputUse() {
  const value = id => { const el = document.getElementById(id); return el ? el.value : ''; };
  if (activeTab === 'transform') {
    if (transformCustom) return 'Transform is using the custom request JSON below, not this input.';
    const source = value('transformSource');
    if (source === 'oeis') {
      return 'Transform is using the bundled family ' + (value('transformOeis').trim() || 'chosen below') + ', not this input.';
    }
    if (source === 'recurrence') return 'Transform is using the recurrence JSON entered below, not this input.';
    return null;
  }
  const spaces = document.querySelector('input[name="searchMode"][value="spaces"]');
  if (activeTab === 'recurrence' && spaces && spaces.checked) {
    const select = document.getElementById('spaceSource');
    if (!select || select.value === 'rows') return null;
    if (select.value === 'custom') return 'The search for all recurrences is using the custom request JSON below, not this input.';
    const option = select.options[select.selectedIndex];
    return 'The search for all recurrences is using the example “' + option.text.replace(/^Example:\s*/, '') + '”, not this input.';
  }
  return null;
}

function updateInputUseNotice() {
  const notice = document.getElementById('inputUseNotice');
  const text = document.getElementById('inputUseText');
  const input = document.getElementById('input');
  const message = describeInputUse();
  document.getElementById('firstIndexField').hidden = message !== null || activeTab === 'oeis' ||
    (activeWorkflow === 'polynomial' && activeTab === 'properties');
  if (notice) notice.hidden = message === null;
  if (text) text.textContent = message || '';
  if (input) input.classList.toggle('input-unused', message !== null);
}
