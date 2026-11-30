// Run: node --test web/tests/no-thread-dependencies.test.cjs
// The WebAssembly build is single-threaded: the `parallel` feature of polytool (rayon) must not
// reach it. Checks the resolved dependency tree of the wasm32 target and, when POLYTOOL_WASM_DIR
// names a built bundle, that the module itself contains no rayon symbols.
const fs = require('node:fs');
const path = require('node:path');
const assert = require('node:assert/strict');
const { spawnSync } = require('node:child_process');
const { test } = require('node:test');

const webDir = path.resolve(__dirname, '..');
const forbidden = ['rayon', 'rayon-core', 'crossbeam-deque', 'crossbeam-epoch', 'crossbeam-utils'];

test('the wasm32 dependency tree has no thread pool crates', () => {
  const lock = path.join(webDir, 'Cargo.lock');
  const hadLock = fs.existsSync(lock);
  try {
    const run = spawnSync('cargo', [
      'tree', '--manifest-path', path.join(webDir, 'Cargo.toml'),
      '--target', 'wasm32-unknown-unknown', '--edges', 'normal,build', '--prefix', 'none',
    ], { encoding: 'utf8' });
    if (run.error && run.error.code === 'ENOENT') {
      return; // no cargo on this machine; the CI web job has one
    }
    assert.equal(run.status, 0, run.stderr);
    const crates = new Set(run.stdout.split('\n').map(line => line.trim().split(' ')[0]));
    assert.ok(crates.has('polytool'), 'the tree lists polytool');
    for (const name of forbidden) {
      assert.ok(!crates.has(name), `${name} is in the wasm32 dependency tree`);
    }
  } finally {
    if (!hadLock) {
      fs.rmSync(lock, { force: true });
    }
  }
});

test('a built wasm module contains no rayon symbols', t => {
  const dir = process.env.POLYTOOL_WASM_DIR;
  if (!dir || !fs.existsSync(dir)) {
    t.skip('POLYTOOL_WASM_DIR is not set');
    return;
  }
  const modules = fs.readdirSync(dir).filter(name => name.endsWith('.wasm'));
  assert.ok(modules.length > 0, 'no .wasm file in POLYTOOL_WASM_DIR');
  for (const name of modules) {
    const bytes = fs.readFileSync(path.join(dir, name)).toString('latin1');
    for (const symbol of ['rayon', 'crossbeam']) {
      assert.ok(!bytes.includes(symbol), `${name} mentions ${symbol}`);
    }
  }
});
