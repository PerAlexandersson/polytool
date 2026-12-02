// Run: POLYTOOL_SITE_DIR=/path/to/staged/site node --test web/tests/site-bundle.test.cjs
// Checks a site staged by web/stage-site.sh: every local asset the page loads is
// present (including the generated pkg/ glue and module), nothing else is
// shipped, versions agree, and provenance.json lists every file with its hash.
// Without POLYTOOL_SITE_DIR the tests are skipped (CI always sets it).
const fs = require('node:fs');
const path = require('node:path');
const crypto = require('node:crypto');
const assert = require('node:assert/strict');
const {test} = require('node:test');
const {loadPage} = require('./page_source.cjs');

const siteDir = process.env.POLYTOOL_SITE_DIR;
const skip = siteDir ? false : 'set POLYTOOL_SITE_DIR to a site staged by web/stage-site.sh';

function stagedFiles(dir, prefix = '') {
  return fs.readdirSync(dir, {withFileTypes: true}).flatMap(entry => entry.isDirectory()
    ? stagedFiles(path.join(dir, entry.name), prefix + entry.name + '/')
    : [prefix + entry.name]);
}

test('every local asset of the staged page exists, the WASM module included', {skip}, () => {
  const page = loadPage(path.join(siteDir, 'index.html'));
  const urls = [...page.stylesheets, ...page.scripts].filter(item => item.url).map(item => item.url.split('?')[0]);
  assert.ok(urls.includes('pkg/polytool_web.js'), 'the page loads the WASM glue');
  for (const url of [...urls, 'favicon.svg', 'pkg/polytool_web_bg.wasm']) {
    assert.ok(fs.existsSync(path.join(siteDir, url)), `missing ${url}`);
  }
  const wasm = fs.readFileSync(path.join(siteDir, 'pkg/polytool_web_bg.wasm'));
  assert.deepEqual([...wasm.subarray(0, 4)], [0x00, 0x61, 0x73, 0x6d], 'pkg/polytool_web_bg.wasm is a WASM module');
});

test('the staged site holds exactly the page, its assets and the provenance', {skip}, () => {
  const sourceScripts = fs.readdirSync(path.join(__dirname, '..', 'js')).map(name => 'js/' + name);
  const vendorFiles = stagedFiles(path.join(__dirname, '..', 'vendor')).map(name => 'vendor/' + name);
  const expected = ['app.css', 'favicon.svg', 'index.html', 'pkg/polytool_web.js',
    'pkg/polytool_web_bg.wasm', 'provenance.json', ...sourceScripts, ...vendorFiles].sort();
  assert.deepEqual(stagedFiles(siteDir).sort(), expected);
});

test('provenance names the commit, matching versions and the hash of every file', {skip}, () => {
  const provenance = JSON.parse(fs.readFileSync(path.join(siteDir, 'provenance.json'), 'utf8'));
  assert.equal(provenance.schema, 'polytool.web-site.v1');
  assert.match(provenance.source_commit, /^[0-9a-f]{40}$/);
  const crate = /^version\s*=\s*"([^"]+)"/m.exec(fs.readFileSync(path.join(__dirname, '..', 'Cargo.toml'), 'utf8'));
  assert.equal(provenance.web_crate_version, crate[1]);
  const page = loadPage(path.join(siteDir, 'index.html'));
  assert.equal(provenance.asset_version, /const ASSET_VERSION = '([^']+)';/.exec(page.js)[1]);
  const files = stagedFiles(siteDir).filter(name => name !== 'provenance.json').sort();
  assert.deepEqual(Object.keys(provenance.files).sort(), files);
  for (const name of files) {
    const digest = crypto.createHash('sha256').update(fs.readFileSync(path.join(siteDir, name))).digest('hex');
    assert.equal(provenance.files[name], digest, name);
  }
});
