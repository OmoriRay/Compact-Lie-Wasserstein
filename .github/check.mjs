import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const version = '4.0.0';
const pages = 45;
const date = '2026-12-29';
const longDate = new Date(date).toLocaleDateString('en-US', { dateStyle: 'long', timeZone: 'UTC' });
const release = longDate + ' (v' + version + ')';
const author = 'omoriray';
const unfinished = /\b(?:draft|pending|placeholder)\b|to be confirmed|before submission|human sign-off/i;
const read = path => readFileSync(path, 'utf8').replace(/\r\n/g, '\n');
const problems = /warning:|(?:LaTeX|Package \S+|Class \S+) Warning|Overfull|Underfull|Missing character:|already defined|duplicate (?:anchor|destination)|undefined (?:references|citations)|destination with the same identifier|^!|\berror:/im;

function inspect(path) {
  if (statSync(path).isDirectory()) {
    for (const name of readdirSync(path)) inspect(join(path, name));
    return;
  }
  if (path.toLowerCase().endsWith('.pdf')) return;
  const bytes = readFileSync(path);
  const bad = bytes.findIndex(b => b > 127 || b === 0);
  assert.equal(bad, -1, path + ' invalid text byte at ' + bad);
  if (path.endsWith('.log')) assert.doesNotMatch(read(path), problems, path);
}
for (const path of ['paper', 'scripts', 'README.md', 'CITATION.cff', '.zenodo.json', '.github', '.gitignore']) {
  inspect(path);
}

const main = read('paper/main.tex');
const submission = read('paper/tlms-submission.tex');
assert.ok(readFileSync('paper/main.tex').equals(readFileSync('paper/tlms-submission.tex')),
  'Manuscripts must be byte-identical');
for (const edition of ['main', 'tlms-submission']) {
  const log = 'paper/' + edition + '.log';
  if (existsSync(log)) {
    assert.ok(read(log).includes('Output written on ' + edition + '.xdv (' + pages + ' pages,'), log);
  }
}
assert.ok(main.includes('\\date{' + release + '}'));
assert.ok(main.includes('hypertexnames=false'));

function keys(source, pattern) {
  return [...source.matchAll(pattern)].flatMap(m => m[1].split(',').map(x => x.trim()));
}
for (const source of [main, submission]) {
  const tex = source.replace(/(?<!\\)%.*$/gm, '');
  const labels = keys(tex, /\\label\{([^}]+)\}/g);
  const bib = keys(tex, /\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}/g);
  const cites = keys(tex, /\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g);
  const refs = keys(tex, /\\(?:eqref|ref|pageref|autoref|cref|Cref)\*?\{([^}]+)\}/g);
  assert.equal(new Set(labels).size, labels.length, 'Duplicate label');
  assert.equal(new Set(bib).size, bib.length, 'Duplicate bibliography key');
  for (const key of ['BDGL', 'Bo20', 'Bo21', 'BC', 'KU', 'Ra', 'MST', 'Ka', 'KS', 'KM']) {
    assert.ok(bib.includes(key), 'Missing reference ' + key);
  }
  for (const label of labels) assert.ok(refs.includes(label), 'Unused label ' + label);
  for (const key of ['orb', 'profile', 'small', 'op', 'dyadic', 'cross', 'components', 'sample',
    'walk', 'images', 'imageupper', 'imagelower', 'jointphase', 'jointscale', 'centralimages', 'localmap', 'joint', 'partial', 'general', 'reductive', 'mixed', 'circle',
    'tails', 'tailtable', 'buffer', 'stoploss', 'circleloss', 'extension', 'nosample', 'stability', 'split']) {
    assert.ok(labels.includes(key), 'Missing label ' + key);
  }
  assert.ok(tex.includes('arXiv:2510.21380') && tex.includes('arXiv:2505.22059v2'));
  assert.ok(tex.includes('arXiv:2610.16169v2') && tex.includes('Theorem~11.4'));
  const disclosure = tex.indexOf('\\subsection{Methodology and AI Assistance Disclosure}');
  assert.ok(disclosure > tex.indexOf('\\section{Introduction and results}') &&
    disclosure < tex.indexOf('\\section{Geometry and spectral estimates}'));
  assert.deepEqual(tex.match(/\\author\b[^}\n]*}/g), ['\\author{' + author + '}']);
  assert.deepEqual(tex.match(/\bpdfauthor\s*=[^}\n]*}/g), ['pdfauthor={' + author + '}']);
  const prose = tex.replace(/\s+/g, ' ');
  assert.doesNotMatch(prose, unfinished);
  const abstract = prose.split('\\begin{abstract}')[1].split('\\end{abstract}')[0];
  assert.ok(abstract.includes('A positive-dimensional central torus of the identity component precludes finite samples at sufficiently small tolerance.'));
  assert.doesNotMatch(abstract, /A torus in the identity component/);
  assert.doesNotMatch(prose, /verify\\?_certificates|(?:scripts|\.github)\/|\.(?:py|mjs)\b|(?<!\bNode)\.js\b/i);
  const statement = tex.slice(disclosure, tex.indexOf('\\section{Geometry and spectral estimates}'));
  assert.ok(statement.includes(author + ' is the sole author'));
  assert.ok(statement.includes('OpenAI and Gemini assisted'));
  const availability = tex.split('\\section*{Data and Code Availability}')[1].split('\\clearpage')[0];
  for (const section of [statement, availability]) {
    assert.match(section, /standalone\s+Python verification\s+program/);
    assert.match(section, /automated Node\.js consistency\s+checker/);
  }
  for (const key of refs) assert.ok(labels.includes(key), 'Unresolved reference ' + key);
  for (const key of cites) assert.ok(bib.includes(key), 'Unresolved citation ' + key);
  for (const key of bib) assert.ok(cites.includes(key), 'Uncited entry ' + key);
}
// Compare the printed rational exponents by cross multiplication.
for (const [group, D, rank, k] of [
  ['\\SU(2)', 3, 1, 1], ['\\SU(3)', 8, 2, 2], ['\\Sp(4)', 10, 2, 1],
  ['\\Sp(6)', 21, 3, 1], ['\\SO(4)', 6, 2, 1], ['G_2', 14, 2, 1],
]) {
  const rows = main.split(/\r?\n/).map(s => s.trim()).filter(s => s.startsWith(group + '&'));
  assert.equal(rows.length, 1, 'Missing or repeated appendix row ' + group);
  const [, dim, ...powers] = rows[0].replace(/\\\\$/, '').split('&');
  assert.equal(Number(dim), D);
  assert.equal(powers.length, 4);
  const expected = [[2, D], [2 * D + k, D * (D + k)], [2, D + k], [2, D + rank]];
  powers.forEach((value, i) => {
    assert.match(value, /^[1-9]\d*\/[1-9]\d*$/);
    const [a, b] = value.split('/').map(Number);
    const [u, v] = expected[i];
    assert.equal(a * v, b * u, group + ' incorrect exponent ' + value);
  });
}
const metadata = JSON.parse(read('.zenodo.json'));
assert.equal(main.match(/\\title(?:\[[^\]]*\])?\{([^}]+)\}/)?.[1], metadata.title);
assert.ok(main.includes('pdftitle={' + metadata.title + '}'));
assert.equal(metadata.version, version);
assert.equal(metadata.publication_date, date);
assert.deepEqual(metadata.creators, [{ name: author }]);
const cff = read('CITATION.cff');
assert.ok(cff.includes('version: ' + version) && cff.includes('date-released: ' + date));
assert.deepEqual(cff.match(/^ *title: .*$/gm), ['title: "' + metadata.title + '"', '  title: "' + metadata.title + '"']);
assert.deepEqual(cff.match(/^ *- .*$/gm), ['  - name: ' + author, '    - name: ' + author]);
assert.ok(cff.includes('Preprint v' + version + ', ' + longDate + '.'));
const readme = read('README.md');
assert.ok(readme.startsWith('# Compact-Lie-Wasserstein v' + version + '\n\n**' +
  metadata.title + '**\n\n' + author + ' | ' + date));
assert.ok(readme.includes(release));
assert.ok(readme.includes(pages + ' pages per edition'));
for (const path of ['.github/workflows/ci.yml', '.gitignore']) {
  assert.ok(read(path).startsWith('# v' + version + ' | ' + date + ' | ' + author + '\n'), path);
}
for (const text of [metadata.description, cff, readme]) {
  assert.doesNotMatch(text.replace(/\s+/g, ' '), unfinished);
}
execFileSync('python', ['-B', 'scripts/verify_certificates.py'], { stdio: 'inherit' });
execFileSync('python', ['-B', 'scripts/verify_reductive.py'], { stdio: 'inherit' });
execFileSync('python', ['-B', 'scripts/verify_v4.py'], { stdio: 'inherit' });
console.log('PASS ASCII, manuscript sync, labels, citations, release metadata and available logs');
