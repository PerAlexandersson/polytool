function abbreviatePoly(full) {
  // Parse terms from formatted polynomial like "1 + 11t + 11t^2 + t^3"
  // Show first 3 terms + last term with dots if more than 5 terms
  const terms = full.match(/[+-]?[^+-]+/g);
  if (!terms) return full;
  const clean = terms.map(t => t.trim()).filter(t => t);
  if (clean.length <= 5) return full;

  const joinSignedTerms = items => items.map((raw, idx) => {
    let term = raw.trim();
    let sign = '+';
    if (term.startsWith('+') || term.startsWith('-')) {
      sign = term[0];
      term = term.slice(1).trim();
    }
    if (idx === 0) return sign === '-' ? '- ' + term : term;
    return (sign === '-' ? ' - ' : ' + ') + term;
  }).join('');

  return joinSignedTerms([...clean.slice(0, 3), '\u2026', clean[clean.length - 1]]);
}

// A polynomial written by polytool ("1 + 11t + 11t^2") with exponents raised. The coefficients are
// escaped text, never converted to numbers, so large integers stay verbatim.
function polynomialHtml(text) {
  return esc(text).replace(/\^(\d+)/g, '<sup>$1</sup>');
}

// How a screen reader should say a polynomial: "1 + 7t^2" becomes "1 plus 7 t to the power 2".
// Pure text rewriting; every digit is kept as written.
function spokenPolynomial(text) {
  return String(text)
    .replace(/\^(\d+)/g, ' to the power $1')
    .replace(/\s*\+\s*/g, ' plus ')
    .replace(/(^|\s)-\s*/g, '$1minus ')
    .replace(/(\d)([A-Za-z])/g, '$1 $2')
    .replace(/\u2026/g, ' and further terms ')
    .replace(/\s+/g, ' ')
    .trim();
}

// The visible polynomial is hidden from assistive technology; the spoken form follows it.
function polynomialWithSpokenForm(visibleHtml, fullText) {
  return '<span aria-hidden="true">' + visibleHtml + '</span><span class="visually-hidden">' +
    esc(spokenPolynomial(fullText)) + '</span>';
}

// The shortened polynomial for a table cell; the full polynomial is in a help tip.
function polynomialCellHtml(full) {
  const abbrev = abbreviatePoly(full);
  if (abbrev === full) return polynomialWithSpokenForm(polynomialHtml(full), full);
  return polynomialWithSpokenForm(polynomialHtml(abbrev), full) + ' ' +
    helpTipHtml('the full polynomial', '<span class="poly-full">' + polynomialHtml(full) + '</span>');
}

// A property badge: symbol from the stylesheet, then a spelled-out word. `state` is true, false
// or null (not available); `kind` names the property for scripts and tests. `spoken` is the
// property's own name, read with the verdict ("real-rooted: yes"); the visible word is hidden
// from assistive technology so the badge is not read twice.
function propertyBadge(kind, state, word, tip, spoken) {
  const tone = state === true ? 'yes' : (state === false ? 'no' : 'neutral');
  const verdict = state === true ? 'yes' : (state === false ? 'no' : 'not available');
  return '<span class="property property-' + tone + '" data-property="' + escAttr(kind) +
    '" tabindex="0"><span aria-hidden="true">' + esc(word) + '</span><span class="visually-hidden">' +
    esc((spoken || word) + ': ' + verdict) + '</span><span class="tip" hidden>' + esc(tip || word) + '</span></span>';
}

function concavityLabel(item) {
  if (item.real_rooted) {
    return propertyBadge('zeros', true, 'real-rooted',
      'Real-rooted implies ultra-log-concave, which implies log-concave, which implies unimodal.', 'real-rooted');
  }
  if (item.ultra_log_concave) {
    return propertyBadge('zeros', true, 'ultra-log-concave',
      'Ultra-log-concave implies log-concave and unimodal. Not all zeros are real.', 'ultra-log-concave');
  }
  if (item.log_concave) {
    return propertyBadge('zeros', true, 'log-concave',
      'Log-concave implies unimodal. Not ultra-log-concave, and not all zeros are real.', 'log-concave');
  }
  return propertyBadge('zeros', false, 'not log-concave', 'The coefficients are not log-concave.', 'log-concave');
}

function symmetryLabel(item) {
  if (item.gamma_positive && item.gamma_coefficients) {
    return propertyBadge('symmetry', true, 'gamma-positive',
      'Gamma-positive implies palindromic. The gamma vector is [' + item.gamma_coefficients.join(', ') + '].', 'gamma-positive');
  }
  if (item.palindromic) {
    return propertyBadge('symmetry', true, 'palindromic', 'Palindromic, but not gamma-positive.', 'palindromic');
  }
  return propertyBadge('symmetry', false, 'not palindromic', 'The coefficients are not palindromic.', 'palindromic');
}

let lastPropsData = null;  // stored for interlacing check
let lastDecompData = null;
let lastDecompFirstIndex = 1;
let activeDecompView = 'core';

function gammaBasisLatex(item) {
  if (!item.gamma_coefficients) return null;
  let initialZeros = 0;
  while (initialZeros < item.coefficients.length && isZeroValue(item.coefficients[initialZeros])) {
    initialZeros++;
  }
  const effectiveDegree = Math.max(0, item.degree - initialZeros);
  const terms = [];
  for (let i = 0; i < item.gamma_coefficients.length; i++) {
    const coefficient = normalizeIntegerString(item.gamma_coefficients[i]);
    if (coefficient === null || coefficient === '0') continue;
    const negative = coefficient.startsWith('-');
    const abs = negative ? coefficient.slice(1) : coefficient;
    const exponent = effectiveDegree - 2 * i;
    const tExponent = initialZeros + i;
    const basis = (tExponent ? (tExponent === 1 ? 't' : 't^{' + tExponent + '}') : '') +
      (exponent ? '(1+t)^{' + exponent + '}' : '');
    const magnitude = basis && abs === '1' ? basis : abs + basis;
    terms.push({ negative, magnitude });
  }
  if (!terms.length) return '0';
  return terms.map((term, index) => {
    if (index === 0) return (term.negative ? '-' : '') + term.magnitude;
    return (term.negative ? ' - ' : ' + ') + term.magnitude;
  }).join('');
}

function resultNoticeHtml(tone, text) {
  return '<p class="notice notice-' + tone + '">' + esc(text) + '</p>';
}

function resultButton(label, onclick) {
  return '<button type="button" class="button button-small" onclick="' + onclick + '">' + esc(label) + '</button>';
}

function copyRowsButton(label, rows) {
  const usable = rows.filter(row => row != null);
  if (!usable.length) return '';
  return '<button type="button" class="button button-small" data-copy="' +
    escAttr(usable.map(serializeCoeffRow).join('\n')) + '" onclick="copyData(this)">' + esc(label) + '</button>';
}

function verdictHtml(tone, lines) {
  return '<div class="verdict verdict-' + tone + '"><p class="verdict-line">' + esc(lines[0]) + '</p>' +
    lines.slice(1).map(line => '<p>' + esc(line) + '</p>').join('') + '</div>';
}

function renderSinglePolynomial(data) {
  if (data.length !== 1) {
    setResult(resultNoticeHtml('error', 'This view expects exactly one polynomial. Choose “Polynomial sequence” to analyze several rows.'));
    return;
  }
  const item = data[0];
  if (item.error) {
    setResult(resultNoticeHtml('error', item.error));
    return;
  }
  const rootClass = item.real_rooted ? 'yes' : 'no';
  const repeated = item.squarefree_degree < item.degree;
  const rootDetail = item.degree === 0
    ? 'A nonzero constant has no zeros.'
    : item.distinct_real_roots + ' distinct real zero' + (item.distinct_real_roots === 1 ? '' : 's') +
      ': ' + item.negative_real_roots + ' negative, ' + (item.zero_is_root ? 'one at 0' : 'none at 0') +
      ', and ' + item.positive_real_roots + ' positive.' + (repeated ? ' Repeated zeros are present.' : '');
  let gammaValue = 'Not available';
  let gammaDetail = 'A gamma expansion requires palindromic coefficients.';
  if (item.gamma_coefficients) {
    gammaValue = item.gamma_positive ? 'Gamma-positive' : 'Gamma expansion found';
    gammaDetail = 'γ = [' + esc(item.gamma_coefficients.join(', ')) + ']';
    const expansion = gammaBasisLatex(item);
    if (expansion !== null) gammaDetail += '<div class="recurrence-display">' + katexInline('p(t)=' + expansion) + '</div>';
  }
  const shape = [
    item.log_concave ? 'log-concave' : 'not log-concave',
    item.ultra_log_concave ? 'ultra-log-concave' : 'not ultra-log-concave',
    item.palindromic ? 'palindromic' : 'not palindromic',
  ].join('; ');
  const verdict = item.real_rooted
    ? verdictHtml('yes', ['The polynomial is real-rooted: all its zeros are real.'])
    : verdictHtml('warn', ['The polynomial is not real-rooted: some zeros are not real.']);
  const html = '<section class="result-card single-result">' + verdict + '<div class="single-summary">' +
    '<div class="single-poly"><div class="single-poly-expression">' + katexInline('p(t)=' + item.polynomial.replace(/\^([0-9]+)/g, '^{$1}')) + '</div>' +
    '<div class="summary-detail">Degree ' + item.degree + '; coefficients [' + esc(item.coefficients.join(', ')) + ']</div></div>' +
    '<div class="summary-grid">' +
      '<div class="summary-card"><h3>Real zeros</h3><div class="summary-value ' + rootClass + '">' +
        (item.real_rooted ? 'All zeros are real' : 'Not all zeros are real') + '</div><div class="summary-detail">' + esc(rootDetail) + '</div></div>' +
      '<div class="summary-card"><h3>Gamma expansion</h3><div class="summary-value ' + (item.gamma_positive ? 'yes' : '') + '">' +
        esc(gammaValue) + '</div><div class="summary-detail">' + gammaDetail + '</div></div>' +
      '<div class="summary-card"><h3>Coefficient shape</h3><div class="summary-value">' +
        (item.palindromic ? 'Symmetric' : 'Asymmetric') + '</div><div class="summary-detail">' + esc(shape) +
        '</div></div>' +
    '</div>' +
    '<div class="result-actions">' +
      resultButton('Look up these coefficients on OEIS', 'openOeisTab()') +
      resultButton('Decomposition', 'openDecompositionTab()') +
      copyRowsButton('Copy coefficients', [item.coefficients]) +
    '</div></div></section>';
  setResult(html);
}

function openOeisTab() {
  switchTab('oeis');
  run('oeis');
}

function openDecompositionTab() {
  switchTab('decomposition');
  run('decomposition');
}

function openRecurrenceTab() {
  switchTab('recurrence');
}

function renderProperties(text) {
  const t0 = performance.now();
  const data = JSON.parse(check_properties(text));
  lastPropsData = data;
  const ms = (performance.now() - t0).toFixed(1);
  const failed = data.filter(item => item.error).length;
  let counts = null;
  if (activeWorkflow === 'polynomial') {
    renderSinglePolynomial(data);
  } else {
    counts = computeInterlacingCounts(data);
    renderPropsTable(data, counts, readFirstInputIndex());
  }
  if (failed) {
    const rows = data.length === 1 ? 'The polynomial' : failed + ' of ' + data.length + ' rows';
    const rest = data.length === failed ? '.' : '; the other ' + (data.length - failed) + ' checked in ' + ms + ' ms.';
    setStatus(rows + ' could not be parsed' + rest, 'error');
  } else if (activeWorkflow === 'polynomial') {
    setStatus(propertiesStatusText(data, null, ms), 'ok');
  } else {
    setStatus(propertiesStatusText(data, counts, ms), 'ok');
  }
  if (typeof clearStale === 'function') clearStale('properties');
}

// The overall answer in words, for the status region: screen-reader users hear it without the table.
function propertiesStatusText(data, interlacingCounts, ms) {
  const valid = data.filter(item => !item.error);
  const count = (words, holds) => {
    const good = valid.filter(holds).length;
    return good === valid.length ? 'all ' + words : (good === 0 ? 'none ' + words : good + ' of ' + valid.length + ' ' + words);
  };
  if (interlacingCounts === null) {
    const item = valid[0];
    const facts = [item.real_rooted ? 'real-rooted' : 'not real-rooted',
      item.gamma_positive ? 'gamma-positive' : (item.palindromic ? 'palindromic, not gamma-positive' : 'not palindromic')];
    return 'Polynomial checked exactly in ' + ms + ' ms: ' + facts.join(', ') + '.';
  }
  const parts = [count('real-rooted', item => item.real_rooted), count('gamma-positive', item => item.gamma_positive)];
  const pairs = [];
  data.forEach((item, index) => {
    if (index > 0 && !item.error && interlacingCounts[index] !== null) pairs.push(interlacingCounts[index] > 0);
  });
  if (pairs.length) {
    const good = pairs.filter(Boolean).length;
    parts.push(good === pairs.length ? 'consecutive ones interlace'
      : (good === 0 ? 'no consecutive ones interlace' : good + ' of ' + pairs.length + ' consecutive pairs interlace'));
  }
  return data.length + ' polynomial' + (data.length === 1 ? '' : 's') + ' checked in ' + ms + ' ms: ' + parts.join(', ') + '.';
}

function computeInterlacingCounts(data) {
  const n = data.length;
  const counts = new Array(n).fill(null);
  if (n === 0) return counts;
  counts[0] = 0;

  for (let i = 1; i < n; i++) {
    const itemI = data[i];
    if (itemI.error || !itemI.coefficients) { counts[i] = null; continue; }
    let count = 0;
    const ci = JSON.stringify(itemI.coefficients);

    for (let j = i - 1; j >= 0; j--) {
      const itemJ = data[j];
      if (itemJ.error || !itemJ.coefficients) break;
      const cj = JSON.stringify(itemJ.coefficients);
      const result = JSON.parse(check_interlacing_pair(cj, ci));
      if (result.strict || result.weak) {
        count++;
      } else {
        break;
      }
    }
    counts[i] = count;
  }

  return counts;
}

// One count line: "All 14 ...", "12 of 14 ...; first exception at row 9.", or "None ...".
// `rows` are the indices of the polynomials examined; `holds` their outcomes.
function countLine(rows, holds, all, some, none) {
  const total = rows.length;
  const good = holds.filter(Boolean).length;
  if (good === total) return all(total);
  if (good === 0) return none(total);
  return some(good, total) + '; first exception at row ' + rows[holds.indexOf(false)] + '.';
}

// Verdict lines over the exact per-row results: counts and the first exception only.
function sequenceVerdict(data, interlacingCounts, firstIndex) {
  const rows = [];
  data.forEach((item, index) => { if (!item.error) rows.push(firstIndex + index); });
  const valid = data.filter(item => !item.error);
  const failedRows = data.length - valid.length;
  const lines = [];
  let tone = 'yes';
  if (valid.length) {
    const rootLine = countLine(rows, valid.map(item => Boolean(item.real_rooted)),
      total => total === 1 ? 'The polynomial is real-rooted.' : 'All ' + total + ' polynomials are real-rooted.',
      (good, total) => good + ' of ' + total + ' polynomials are real-rooted',
      total => total === 1 ? 'The polynomial is not real-rooted.' : 'None of the ' + total + ' polynomials is real-rooted.');
    lines.push(rootLine);
    if (valid.some(item => !item.real_rooted)) tone = 'warn';
    lines.push(countLine(rows, valid.map(item => Boolean(item.gamma_positive)),
      total => (total === 1 ? 'It is' : 'All ' + total + ' are') + ' gamma-positive (hence palindromic).',
      (good, total) => good + ' of ' + total + ' are gamma-positive',
      total => total === 1 ? 'It is not gamma-positive.' : 'None is gamma-positive.'));
    if (interlacingCounts) {
      const pairRows = [];
      const pairHolds = [];
      data.forEach((item, index) => {
        if (index === 0 || item.error || interlacingCounts[index] === null) return;
        pairRows.push(firstIndex + index);
        pairHolds.push(interlacingCounts[index] > 0);
      });
      if (pairRows.length) {
        lines.push(countLine(pairRows, pairHolds,
          total => total === 1 ? 'It interlaces its predecessor.' : 'Each interlaces its predecessor.',
          (good, total) => good + ' of ' + total + ' interlace their predecessor',
          total => total === 1 ? 'It does not interlace its predecessor.' : 'None interlaces its predecessor.'));
      }
    }
  }
  if (failedRows) {
    tone = 'error';
    const first = firstIndex + data.findIndex(item => item.error);
    lines.unshift(failedRows + ' of ' + data.length + ' rows could not be parsed (first at row ' + first + ').');
  }
  if (!lines.length) lines.push('No polynomials to check.');
  return { tone, lines };
}

function renderPropsTable(data, interlacingCounts, firstIndex) {
  const verdict = sequenceVerdict(data, interlacingCounts, firstIndex);
  const rows = [];
  for (const [position, item] of data.entries()) {
    const idx = firstIndex + position;
    if (item.error) {
      rows.push('<tr><td class="idx">' + idx + '</td><td colspan="4" class="err">' + esc(item.error) + '</td></tr>');
      continue;
    }
    let intCell;
    const count = interlacingCounts === null ? undefined : interlacingCounts[position];
    if (position === 0) {
      intCell = propertyBadge('interlacing', null, 'no predecessor', 'The first polynomial has nothing before it to interlace.', 'interlaces the previous polynomial');
    } else if (count === undefined || count === null) {
      intCell = propertyBadge('interlacing', null, 'unavailable', 'Interlacing data is unavailable for this row.', 'interlaces the previous polynomial');
    } else if (count > 0) {
      intCell = propertyBadge('interlacing', true, count + ' before it',
        'Interlaces ' + count + ' consecutive earlier polynomial' + (count === 1 ? '' : 's') + ' before the first failure.',
        'interlaces the previous polynomial (' + count + ' before it)');
    } else {
      intCell = propertyBadge('interlacing', false, 'none', 'Does not interlace the polynomial before it.', 'interlaces the previous polynomial');
    }
    rows.push(
      '<tr>' +
      '<td class="idx">' + idx + '</td>' +
      '<td class="poly">' + polynomialCellHtml(item.polynomial) + '</td>' +
      '<td class="icons">' + concavityLabel(item) + '</td>' +
      '<td class="icons">' + symmetryLabel(item) + '</td>' +
      '<td class="icons">' + intCell + '</td>' +
      '</tr>'
    );
  }
  const header = '<tr class="hdr"><th scope="col">n<span class="visually-hidden"> (index)</span></th>' +
    '<th scope="col">Polynomial</th>' +
    '<th scope="col">' + headerLabel('Zeros and shape', 'Real-rooted implies ultra-log-concave, which implies log-concave.') + '</th>' +
    '<th scope="col">' + headerLabel('Symmetry', 'Gamma-positive implies palindromic.') + '</th>' +
    '<th scope="col">' + headerLabel('Interlacing', 'How many earlier polynomials of degree within one of this one it interlaces, counting back until the first failure (Bézout method).') + '</th></tr>';
  const exact = typeof evidenceBadge === 'function' ? ' ' + evidenceBadge('finite_exact_observation') : '';
  const toolbar = '<div class="result-actions">' +
    resultButton('Find a recurrence', 'openRecurrenceTab()') +
    resultButton('Decomposition', 'openDecompositionTab()') +
    resultButton('Look up on OEIS', 'openOeisTab()') +
    copyRowsButton('Copy rows', data.map(item => item.error ? null : item.coefficients)) +
    '</div>';
  setResult(
    '<div class="verdict verdict-' + verdict.tone + '"><p class="verdict-line">' + esc(verdict.lines[0]) + exact + '</p>' +
      verdict.lines.slice(1).map(line => '<p>' + esc(line) + '</p>').join('') + '</div>' +
    toolbar +
    '<div class="prop-table-wrap"><div class="prop-table-scroll"><table class="table prop-table table-stack"><thead>' +
    header + '</thead><tbody>' + rows.join('') + '</tbody></table></div></div>');
}

function serializeCoeffRow(coeffs) {
  return coeffs && coeffs.length ? coeffs.join(', ') : '0';
}

function propsForRows(rows) {
  const lines = rows.map(serializeCoeffRow).join('\n');
  return JSON.parse(check_properties(lines));
}

function normalizeIntegerString(value) {
  const match = String(value).trim().match(/^([+-]?)(\d+)$/);
  if (!match) return null;
  const digits = match[2].replace(/^0+(?=\d)/, '');
  return digits === '0' ? '0' : (match[1] === '-' ? '-' : '') + digits;
}

function coeffsToPolyText(coeffs, variable) {
  if (!coeffs || !coeffs.length) return '0';
  const terms = [];
  for (let i = 0; i < coeffs.length; i++) {
    const coefficient = normalizeIntegerString(coeffs[i]);
    if (coefficient === null || coefficient === '0') continue;
    const negative = coefficient.startsWith('-');
    const abs = negative ? coefficient.slice(1) : coefficient;
    let term = '';
    if (i === 0) {
      term = abs;
    } else {
      const coeffPart = abs === '1' ? '' : abs;
      term = coeffPart + variable + (i === 1 ? '' : '^' + i);
    }
    terms.push((negative ? '- ' : '+ ') + term);
  }
  if (!terms.length) return '0';
  return terms.map((term, idx) => idx === 0 ? term.replace(/^\+\s/, '') : term).join(' ');
}

function gammaPolyText(coeffs) {
  if (!coeffs) return null;
  return coeffsToPolyText(coeffs, 'z');
}

// Help tips are small (?) buttons; ui.js shows their content in one floating layer on hover,
// focus and tap. `subject` names the tip for assistive technology.
function infoTip(text, subject) {
  return ' ' + helpTipHtml(subject || 'this column', esc(text));
}

function infoTipHtml(html, subject) {
  return ' ' + helpTipHtml(subject || 'this column', html);
}

function headerLabel(label, tip) {
  return esc(label) + (tip ? infoTip(tip, label) : '');
}

// Plain-text subject for a TeX header such as "a(t),\ \gamma_a(z)".
function texSubject(tex) {
  return String(tex).replace(/\\widetilde\{(\w)\}/g, '$1~').replace(/\\gamma/g, 'gamma')
    .replace(/\\[ ,;]/g, ' ').replace(/[\\{}]/g, '');
}

function mathHeader(tex, tipHtml) {
  return katexInline(tex) + (tipHtml ? infoTipHtml(tipHtml, texSubject(tex)) : '');
}

function renderInlineMath(root) {
  if (!root || !window.katex || typeof window.katex.render !== 'function') return;
  root.querySelectorAll('[data-tex]').forEach(node => {
    if (node.dataset.katexRendered === 'true') return;
    window.katex.render(node.dataset.tex, node, {
      displayMode: false,
      throwOnError: false,
    });
    node.dataset.katexRendered = 'true';
  });
}

function allZeroSeq(values) {
  return !values || !values.length || values.every(isZeroValue);
}

function vectorInner(values, compact) {
  if (values == null) {
    return '<div class="coords unavailable' + (compact ? ' compact' : '') + '">\u2014</div>';
  }
  const text = values.length ? values.join(', ') : '0';
  return '<div class="coords' + (compact ? ' compact' : '') + '">' + esc(text) + '</div>';
}

function vectorCell(values, compact) {
  return '<td>' + vectorInner(values, compact) + '</td>';
}

function stackedVectorCell(mainLabelTex, mainValues, subLabelTex, subValues, compact) {
  return '<td><div class="decomp-stack">' +
    '<div class="decomp-stack-line">' +
    '<div class="decomp-stack-label">' + katexInline(mainLabelTex) + '</div>' +
    '<div class="decomp-stack-value">' + vectorInner(mainValues, compact) + '</div>' +
    '</div>' +
    '<div class="decomp-stack-line sub">' +
    '<div class="decomp-stack-label">' + katexInline(subLabelTex) + '</div>' +
    '<div class="decomp-stack-value">' + vectorInner(subValues, compact) + '</div>' +
    '</div>' +
    '</div></td>';
}

function partialSumTooltip(magic) {
  if (!magic || !Array.isArray(magic.partial_sum_checks) || !magic.partial_sum_checks.length) {
    return 'partial-sum data unavailable';
  }
  const failAt = magic.partial_sum_checks.findIndex(flag => !flag);
  if (failAt === -1) {
    return 'The inequalities L_j <= R_j hold for all checked indices j = 0..' + (magic.partial_sum_checks.length - 1) + '.';
  }
  const left = Array.isArray(magic.left_partial_sums) ? magic.left_partial_sums[failAt] : '?';
  const right = Array.isArray(magic.right_partial_sums) ? magic.right_partial_sums[failAt] : '?';
  return 'Fails first at j = ' + failAt + ': L_' + failAt + ' = ' + left + ' > R_' + failAt + ' = ' + right + '.';
}

// A property badge from a boolean flag; callers pass the spelled-out word.
function mini(word, flag, yesTitle, noTitle, neutralTitle) {
  const tip = flag === true ? yesTitle : (flag === false ? noTitle : neutralTitle);
  return propertyBadge('', flag === true || flag === false ? flag : null, word, tip || word, word);
}

function iconRow(items) {
  return '<div class="decomp-icons">' + items.join('') + '</div>';
}

function mergeDecompositionData(decompRows, inputText) {
  const inputProps = JSON.parse(check_properties(inputText));
  const aProps = propsForRows(decompRows.map(item => item.error ? ['0'] : (item.a.coefficients || ['0'])));
  const bProps = propsForRows(decompRows.map(item => item.error ? ['0'] : (item.b.coefficients || ['0'])));

  return decompRows.map((item, idx) => {
    if (item.error) return item;
    const inputProp = inputProps[idx] || {};
    const aProp = aProps[idx] || {};
    const bProp = bProps[idx] || {};
    return {
      ...item,
      gamma_input_coefficients: inputProp.gamma_coefficients || null,
      gamma_input_text: gammaPolyText(inputProp.gamma_coefficients || null),
      gamma_a_coefficients: aProp.gamma_coefficients || null,
      gamma_a_text: gammaPolyText(aProp.gamma_coefficients || null),
      gamma_a_positive: aProp.gamma_positive,
      gamma_b_coefficients: bProp.gamma_coefficients || null,
      gamma_b_text: gammaPolyText(bProp.gamma_coefficients || null),
      gamma_b_positive: bProp.gamma_positive,
    };
  });
}

function renderDecompositions(text) {
  const t0 = performance.now();
  lastDecompFirstIndex = readFirstInputIndex();
  lastDecompData = mergeDecompositionData(JSON.parse(analyze_decompositions(text)), text);
  const ms = (performance.now() - t0).toFixed(1);
  renderDecompositionView();
  const failed = lastDecompData.filter(item => item.error).length;
  if (failed) {
    setStatus(failed + ' of ' + lastDecompData.length + ' rows could not be analyzed; the others took ' + ms + ' ms.', 'error');
  } else {
    setStatus(lastDecompData.length + ' polynomial' + (lastDecompData.length === 1 ? '' : 's') + ' analyzed in ' + ms + ' ms.', 'ok');
  }
  if (typeof clearStale === 'function') clearStale('decomposition');
}

function setDecompView(view) {
  activeDecompView = view;
  if (lastDecompData) renderDecompositionView();
}

const DECOMPOSITION_VIEWS = [
  ['core', 'Symmetric decomposition'],
  ['companion', 'R_d decomposition'],
  ['magic', 'Magic basis'],
];

// Badge for a boolean flag with a spelled-out word for each state.
function flagBadge(kind, flag, yesWord, noWord, yesTip, noTip, unavailableWord) {
  if (flag === true) return propertyBadge(kind, true, yesWord, yesTip, yesWord);
  if (flag === false) return propertyBadge(kind, false, noWord, noTip, yesWord);
  return propertyBadge(kind, null, unavailableWord || (yesWord + ': unavailable'), 'This could not be determined for this row.', yesWord);
}

// The properties shown per view: [kind, label of the property, read from a row, badge words and tips].
function decompositionStatements(view) {
  const partial = item => item.magic && item.magic.left_leq_right;
  const core = [
    ['a-real-rooted', 'a real-rooted', item => item.a_real_rooted],
    ['gamma-a', 'γ(a) ≥ 0', item => item.gamma_a_positive],
    ['b-real-rooted', 'b real-rooted', item => item.b_real_rooted],
    ['gamma-b', 'γ(b) ≥ 0', item => item.gamma_b_positive],
    ['b-interlaces-a', 'b interlaces a', item => item.b_interlaces_a],
    ['alternating', 'alternatingly increasing', item => item.alternatingly_increasing],
  ];
  const companion = [
    ['r-interlaces-f', 'R_d(f) interlaces f', item => item.r_interlaces_f],
    ['magic-nonnegative', 'magic coordinates nonnegative', item => item.magic.all_nonnegative],
    ['partial-sums', 'left partial sums ≤ right', partial],
  ];
  const magic = [
    ['magic-nonnegative', 'magic coordinates nonnegative', item => item.magic.all_nonnegative],
    ['partial-sums', 'left partial sums ≤ right', partial],
    ['alternating', 'alternatingly increasing', item => item.alternatingly_increasing],
  ];
  return { core, companion, magic }[view];
}

// One sentence per group of properties, from the exact flags the analysis reports.
function decompositionVerdict(view, clean) {
  const total = clean.length;
  if (!total) return { tone: 'info', lines: ['No row could be analyzed.'] };
  const every = [];
  const none = [];
  const some = [];
  for (const [, label, read] of decompositionStatements(view)) {
    const count = clean.filter(item => read(item) === true).length;
    if (count === total) every.push(label);
    else if (count === 0) none.push(label);
    else some.push(label + ' (' + count + ' of ' + total + ')');
  }
  const lines = [];
  const rowWord = total === 1 ? 'the row' : 'every row';
  if (every.length) lines.push('In ' + rowWord + ': ' + every.join('; ') + '.');
  if (some.length) lines.push('In some rows only: ' + some.join('; ') + '.');
  if (none.length) lines.push('In no row: ' + none.join('; ') + '.');
  return { tone: every.length && !some.length && !none.length ? 'yes' : 'info', lines };
}

function decompositionHelpHtml(view) {
  if (view === 'core') {
    return '<strong>Symmetric decomposition.</strong> For ' + katexInline('p(t)') + ' of degree at most ' + katexInline('d') +
      ', there are unique ' + katexInline('a(t)') + ' and ' + katexInline('b(t)') + ' with ' + katexInline('p(t)=a(t)+tb(t)') +
      ', ' + katexInline('I_d(a)=a') + ' and ' + katexInline('I_{d-1}(b)=b') + ', where ' + katexInline('I_d(q)(t)=t^d q(1/t)') +
      '. Gamma vectors are listed under ' + katexInline('a') + ' and ' + katexInline('b') +
      '. Reference: Petter Br&auml;nd&eacute;n and Liam Solus, <a href="https://academic.oup.com/imrn/article/2021/10/7764/5425553" target="_blank" rel="noopener">Symmetric decompositions and real-rootedness</a>, IMRN 2021:10.';
  }
  if (view === 'companion') {
    return '<strong>' + katexInline('R_d') + ' decomposition.</strong> With ' + katexInline('f(t)=\\sum_{k=0}^d p_k t^k(1+t)^{d-k}') +
      ' and ' + katexInline('R_d(f)(t)=(-1)^d f(-1-t)') + ', write ' + katexInline('f=\\widetilde{a}+t\\widetilde{b}') +
      ' with ' + katexInline('R_d(\\widetilde{a})=\\widetilde{a}') + ' and ' + katexInline('R_{d-1}(\\widetilde{b})=\\widetilde{b}') + '.';
  }
  return '<strong>Magic basis.</strong> The coordinates ' + katexInline('c_j') + ' of ' + katexInline('p(t)') + ' in the basis ' +
    katexInline('t^j(1+t)^{d-j}') + '. The partial-sum check asks ' +
    katexInline('c_0+\\cdots+c_j\\le c_d+\\cdots+c_{d-j}') + ' for every ' + katexInline('j') + '.';
}

function decompositionControlsHtml() {
  const buttons = DECOMPOSITION_VIEWS.map(([key, label]) =>
    '<button type="button" aria-pressed="' + (activeDecompView === key ? 'true' : 'false') +
    '" onclick="setDecompView(\'' + key + '\')">' + esc(label) + '</button>').join('');
  return '<div class="decomp-controls"><div class="segmented" role="group" aria-label="Decomposition view">' + buttons + '</div>' +
    helpTipHtml('the decomposition definitions', decompositionHelpHtml(activeDecompView)) + '</div>';
}

function decompositionBadgesAll(view, item) {
  if (view === 'core') {
    return ([
      flagBadge('a-real-rooted', item.a_real_rooted, 'a real-rooted', 'a not real-rooted',
        'The symmetric part a(t) has only real zeros.', 'The symmetric part a(t) has a non-real zero.'),
      flagBadge('gamma-a', item.gamma_a_positive, 'γ(a) ≥ 0', 'γ(a) has a negative entry',
        'The gamma vector of a(t) is nonnegative.', 'The gamma vector of a(t) has a negative coefficient.', 'γ(a) unavailable'),
      flagBadge('b-real-rooted', item.b_real_rooted, 'b real-rooted', 'b not real-rooted',
        'The companion b(t) has only real zeros.', 'The companion b(t) has a non-real zero.'),
      flagBadge('gamma-b', item.gamma_b_positive, 'γ(b) ≥ 0', 'γ(b) has a negative entry',
        'The gamma vector of b(t) is nonnegative.', 'The gamma vector of b(t) has a negative coefficient.', 'γ(b) unavailable'),
      flagBadge('b-interlaces-a', item.b_interlaces_a, 'b interlaces a', 'b does not interlace a',
        'b(t) interlaces a(t).', 'b(t) does not interlace a(t).', 'b versus a unavailable'),
      flagBadge('alternating', item.alternatingly_increasing, 'alternatingly increasing', 'not alternatingly increasing',
        'The coefficients are alternatingly increasing.', 'The coefficients are not alternatingly increasing.'),
    ]);
  }
  const magicNonnegative = flagBadge('magic-nonnegative', item.magic.all_nonnegative, 'magic coordinates nonnegative',
    'some magic coordinate negative', 'All coordinates in the basis t^j(1+t)^(d-j) are nonnegative.',
    'Some coordinate in the basis t^j(1+t)^(d-j) is negative.');
  const partialSums = flagBadge('partial-sums', item.magic.left_leq_right, 'left partial sums ≤ right',
    'partial-sum inequality fails', partialSumTooltip(item.magic), partialSumTooltip(item.magic), 'partial sums unavailable');
  if (view === 'companion') {
    return ([
      flagBadge('r-interlaces-f', item.r_interlaces_f, 'R_d(f) interlaces f', 'R_d(f) does not interlace f',
        'R_d(f) interlaces f.', 'R_d(f) does not interlace f.', 'R_d(f) versus f unavailable'),
      magicNonnegative, partialSums,
    ]);
  }
  return ([
    magicNonnegative, partialSums,
    flagBadge('alternating', item.alternatingly_increasing, 'alternatingly increasing', 'not alternatingly increasing',
      'The coefficients are alternatingly increasing.', 'The coefficients are not alternatingly increasing.'),
  ]);
}

// Properties that hold in every row are stated once in the verdict; a row lists only the others.
function decompositionUniformKinds(view, clean) {
  const kinds = new Set();
  if (!clean.length) return kinds;
  for (const [kind, , read] of decompositionStatements(view)) {
    if (clean.every(item => read(item) === true)) kinds.add(kind);
  }
  return kinds;
}

function decompositionBadges(view, item, uniform) {
  const shown = decompositionBadgesAll(view, item, uniform).filter(html => {
    const match = /data-property="([^"]*)"/.exec(html);
    return !(match && uniform.has(match[1]));
  });
  return shown.length ? iconRow(shown) : '<span class="decomp-as-stated">as stated above</span>';
}

function decompositionRows(view, columns, row) {
  const uniform = decompositionUniformKinds(view, lastDecompData.filter(item => !item.error));
  return lastDecompData.map((item, idx) => {
    if (item.error) {
      return '<tr><td class="idx">' + (lastDecompFirstIndex + idx) + '</td><td colspan="' + columns + '" class="err">' + esc(item.error) + '</td></tr>';
    }
    return '<tr><td class="idx">' + (lastDecompFirstIndex + idx) + '</td><td class="compact">' + item.degree + '</td>' + row(item) +
      '<td>' + decompositionBadges(view, item, uniform) + '</td></tr>';
  });
}

const DECOMPOSITION_PROPERTIES_TIP = 'Each row shows which properties of its parts hold: real-rootedness, nonnegative gamma vectors, interlacing, magic-basis coordinates and partial sums.';

function renderDecompositionView() {
  if (!lastDecompData) {
    setResult('<div class="empty-state"><p>Run the decomposition analysis to populate the sheet.</p></div>');
    return;
  }

  const view = activeDecompView;
  const clean = lastDecompData.filter(item => !item.error);
  const degreeHeader = '<th>' + headerLabel('Degree', 'Degree after trimming trailing zeros.') + '</th>';
  const propertiesHeader = '<th>' + headerLabel('Properties', DECOMPOSITION_PROPERTIES_TIP) + '</th>';
  let header = '';
  let rows = [];

  if (view === 'core') {
    const compactP = clean.every(item => allZeroSeq(item.coefficients));
    const compactA = clean.every(item => allZeroSeq(item.a.coefficients));
    const compactGammaA = clean.every(item => allZeroSeq(item.gamma_a_coefficients));
    const compactB = clean.every(item => allZeroSeq(item.b.coefficients));
    const compactGammaB = clean.every(item => allZeroSeq(item.gamma_b_coefficients));
    const compactAStack = compactA && compactGammaA;
    const compactBStack = compactB && compactGammaB;
    header = '<tr><th scope="col">n<span class="visually-hidden"> (index)</span></th>' + degreeHeader +
      '<th>' + mathHeader('p(t)', 'Coefficient vector of the input polynomial ' + katexInline('p(t)') + '.') + '</th>' +
      '<th>' + mathHeader('a(t),\\ \\gamma_a(z)', 'The first line gives the coefficient vector of the unique ' + katexInline('I_d') + '-symmetric part ' + katexInline('a(t)') + ', and the second line gives the gamma-coefficient vector of ' + katexInline('\\gamma_a(z)=\\sum_i \\gamma_i z^i') + '.') + '</th>' +
      '<th>' + mathHeader('b(t),\\ \\gamma_b(z)', 'The first line gives the coefficient vector of the unique ' + katexInline('I_{d-1}') + '-symmetric companion ' + katexInline('b(t)') + ', and the second line gives the gamma-coefficient vector of ' + katexInline('\\gamma_b(z)=\\sum_i \\gamma_i z^i') + '.') + '</th>' +
      propertiesHeader + '</tr>';
    rows = decompositionRows(view, 5, item =>
      vectorCell(item.coefficients, compactP) +
      stackedVectorCell('a(t)', item.a.coefficients, '\\gamma_a(z)', item.gamma_a_coefficients, compactAStack) +
      stackedVectorCell('b(t)', item.b.coefficients, '\\gamma_b(z)', item.gamma_b_coefficients, compactBStack));
  } else if (view === 'companion') {
    const compactF = clean.every(item => allZeroSeq(item.f_polynomial.coefficients));
    const compactR = clean.every(item => allZeroSeq(item.r_transform_of_f.coefficients));
    const compactRA = clean.every(item => allZeroSeq(item.r_a.coefficients));
    const compactRB = clean.every(item => allZeroSeq(item.r_b.coefficients));
    header = '<tr><th scope="col">n<span class="visually-hidden"> (index)</span></th>' + degreeHeader +
      '<th>' + mathHeader('f(t)', 'The auxiliary polynomial attached to the input ' + katexInline('p(t)') + ', namely ' + katexInline('f(t)=(1+t)^d p\\!\\left(\\frac{t}{1+t}\\right)=\\sum_{k=0}^d p_k t^k(1+t)^{d-k}') + '.') + '</th>' +
      '<th>' + mathHeader('R_d(f)', 'Coefficient vector of ' + katexInline('R_d(f)(t)=(-1)^d f(-1-t)') + '.') + '</th>' +
      '<th>' + mathHeader('\\widetilde{a}(t)', 'Coefficient vector of the unique ' + katexInline('R_d') + '-symmetric part in ' + katexInline('f(t)=\\widetilde{a}(t)+t\\widetilde{b}(t)') + ', so ' + katexInline('R_d(\\widetilde{a})=\\widetilde{a}') + '.') + '</th>' +
      '<th>' + mathHeader('\\widetilde{b}(t)', 'Coefficient vector of the unique companion part in ' + katexInline('f(t)=\\widetilde{a}(t)+t\\widetilde{b}(t)') + ', so ' + katexInline('R_{d-1}(\\widetilde{b})=\\widetilde{b}') + '.') + '</th>' +
      propertiesHeader + '</tr>';
    rows = decompositionRows(view, 6, item =>
      vectorCell(item.f_polynomial.coefficients, compactF) +
      vectorCell(item.r_transform_of_f.coefficients, compactR) +
      vectorCell(item.r_a.coefficients, compactRA) +
      vectorCell(item.r_b.coefficients, compactRB));
  } else {
    const compactP = clean.every(item => allZeroSeq(item.coefficients));
    const compactCoords = clean.every(item => allZeroSeq(item.magic.coordinates));
    header = '<tr><th scope="col">n<span class="visually-hidden"> (index)</span></th>' + degreeHeader +
      '<th>' + mathHeader('p(t)', 'Coefficient vector of the input polynomial ' + katexInline('p(t)') + '.') + '</th>' +
      '<th>' + mathHeader('c_j', 'Coordinates ' + katexInline('c_j') + ' in the basis ' + katexInline('t^j(1+t)^{d-j}') + '.') + '</th>' +
      propertiesHeader + '</tr>';
    rows = decompositionRows(view, 4, item =>
      vectorCell(item.coefficients, compactP) +
      vectorCell(item.magic.coordinates, compactCoords));
  }

  const verdict = decompositionVerdict(view, clean);
  const failed = lastDecompData.length - clean.length;
  const verdictLines = failed
    ? [failed + ' of ' + lastDecompData.length + ' rows could not be analyzed.'].concat(verdict.lines)
    : verdict.lines;
  setResult(
    decompositionControlsHtml() +
    verdictHtml(failed ? 'error' : verdict.tone, verdictLines) +
    renderDecompCopyBar(view, lastDecompData) +
    '<div class="decomp-sheet-wrap"><div class="decomp-sheet-scroll"><table class="table decomp-sheet"><thead>' + header +
    '</thead><tbody>' + rows.join('') + '</tbody></table></div></div>' +
    renderSheetOeisHelpers(view, lastDecompData));
}
