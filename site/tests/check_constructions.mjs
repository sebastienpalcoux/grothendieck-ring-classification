import fs from 'node:fs';
import vm from 'node:vm';
import assert from 'node:assert/strict';
import path from 'node:path';
import {fileURLToPath} from 'node:url';

const site = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const propertySource = fs.readFileSync(path.join(site, 'dist/properties.js'), 'utf8');
const constructionSource = fs.readFileSync(path.join(site, 'dist/constructions.js'), 'utf8');

// A small DOM fixture exercises the actual shipped scripts without dependencies.
class Element {
  constructor(tag) {
    Object.assign(this, {tag, children: [], events: {}, value: '', hidden: false,
      disabled: false, dataset: {}, textContent: '', className: '', parent: null});
  }
  append(...nodes) {
    for (const node of nodes) {
      if (node && typeof node === 'object') {
        if (node.parent) node.parent.children = node.parent.children.filter(child => child !== node);
        node.parent = this;
      }
      this.children.push(node);
    }
  }
  replaceChildren(...nodes) {
    for (const node of this.children) if (node && typeof node === 'object') node.parent = null;
    this.children = [];
    this.append(...nodes);
  }
  addEventListener(name, callback) { this.events[name] = callback; }
  querySelectorAll(selector) {
    const matches = node => selector.startsWith('.')
      ? node.className.split(/\s+/).includes(selector.slice(1)) : node.tag === selector;
    return this.children.flatMap(node => node && typeof node === 'object'
      ? [...(matches(node) ? [node] : []), ...node.querySelectorAll(selector)] : []);
  }
  setAttribute(name, value) { this[name] = value; }
  querySelector(key) { return this.querySelectorAll(key)[0]; }
  classList = {
    toggle: (name, active) => { this.className = active ? name : ''; },
    remove: () => { this.className = ''; },
  };
  get options() { return this.children; }
  focus() { this.focused = true; }
  scrollIntoView() { this.scrolled = true; }
  input(value) { this.value = value; this.events.input(); }
  change(value) { this.value = value; this.events.change(); }
}

function fixture(url = 'https://example.org/atlas/constructions.html', brokenProperties = false) {
  const selectors = new Map();
  for (const id of ['compact', 'construction-level', 'construction-search', 'construction-rank', 'construction-m',
    'construction-property-filters', 'construction-count', 'construction-empty', 'construction-reset']) {
    selectors.set('#' + id, new Element('div'));
  }
  selectors.get('#construction-rank').append(...['', '6', '8', '10'].map(value =>
    Object.assign(new Element('option'), {value})));
  const rows = [
    ['R8_2_11', 8, 2, 'inversion orbifold', false],
    ['R6_4_3', 6, 4, 'fermion quotient', true],
    ['R8_2_1', 8, 2, 'cyclic orbifold', true],
    ['R8_3_2', 8, 3, 'tensor extension', false],
    ['R10_1_2', 10, 1, 'tensor product', true],
    ['R8_12_1', 8, 12, 'higher multiplicity extension', true],
    ['C5+40', 6, 40, 'cyclic near-group category', false],
    ['Half-E6-m16', 6, 16, 'half-E6 extension', false],
  ];
  const entries = rows.map(([id, rank, m, search, integral]) => Object.assign(new Element('article'), {
    id, className: 'construction-entry',
    dataset: {id, rank: String(rank), multiplicity: String(m), search,
      properties: JSON.stringify({integral, weakly_integral: true, simple: false})},
  }));
  const list = new Element('div');
  const chapters = [], jumps = [];
  for (const value of ['1','2','3','4']) {
    const chapter = Object.assign(new Element('section'), {id: 'level-' + value, className: 'level', dataset: {level: value}});
    chapter.append(Object.assign(new Element('span'), {className: 'chapter-count'}));
    const jump = Object.assign(new Element('a'), {dataset: {jump: value}});
    jump.append(Object.assign(new Element('span'), {className: 'nav-total'}));
    chapters.push(chapter);
    jumps.push(jump);
    list.append(chapter);
  }
  // The static page, rather than the filter script, supplies the order.
  for (const [i, indices] of [[1, 7], [6], [2, 0, 3, 4], [5]].entries()) {
    for (const index of indices) {
      entries[index].dataset.level = String(i + 1);
      chapters[i].append(entries[index]);
    }
  }
  const extra = Object.assign(new Element('details'), {className: 'atlas-additions', open: false});
  extra.append(Object.assign(new Element('span'), {className: 'more-count'}), entries[4]);
  chapters[2].append(extra);
  selectors.set('.construction-list', list);
  selectors.set('.construction-toolbar', new Element('form'));
  const location = {};
  function navigate(value) {
    const parsed = new URL(value);
    Object.assign(location, {href: parsed.href, search: parsed.search, hash: parsed.hash});
  }
  navigate(url);
  const events = {}, errors = [];
  const context = vm.createContext({
    document: {querySelectorAll: key => key === '.level-nav a' ? jumps : [], querySelector: key => selectors.get(key), createElement: tag => new Element(tag)},
    location, history: {replaceState: (_state, _title, value) => navigate(value.href)},
    URL, URLSearchParams, requestAnimationFrame: callback => callback(),
    window: {addEventListener: (name, callback) => { events[name] = callback; }},
    console: {error: (...args) => errors.push(args)},
  });
  vm.runInContext(propertySource, context);
  if (brokenProperties) context.RingProperties.mount = () => { throw new Error('Simulated dependency failure'); };
  vm.runInContext(constructionSource, context);
  const get = id => selectors.get('#' + id);
  return {entries, list, chapters, jumps, get, location, events, errors, navigate,
    visible: () => list.querySelectorAll('.construction-entry').filter(entry => !entry.hidden).map(entry => entry.id),
    property: name => get('construction-property-filters').querySelectorAll('select')
      .find(select => select.id === 'construction-property-' + name)};
}

const fourth = fixture('https://example.org/atlas/constructions.html?level=4#level-4');
assert.deepEqual(fourth.visible(), ['R8_12_1']);
assert(fourth.chapters[3].scrolled);
const normal = fixture();
const extra = normal.list.querySelector('.atlas-additions');
assert.equal(extra.open, false);
normal.get('construction-rank').input('10');
assert(extra.open && !extra.hidden);
normal.get('construction-rank').input('8');
assert(extra.hidden);
normal.get('construction-reset').events.click();
assert(!extra.hidden && !extra.open);
assert.deepEqual(normal.visible(), ['R6_4_3', 'Half-E6-m16', 'C5+40', 'R8_2_1', 'R8_2_11', 'R8_3_2', 'R10_1_2', 'R8_12_1'],
  'Filtering must preserve the printed order of the sections');
assert.equal(normal.get('construction-count').textContent, 'Matching 8 of 8 entries');
assert(normal.get('construction-reset').disabled);
normal.get('construction-search').input('FERMION');
assert.deepEqual(normal.visible(), ['R6_4_3']);
assert.equal(new URL(normal.location.href).searchParams.get('q'), 'FERMION');
normal.get('construction-rank').input('8');
assert.deepEqual(normal.visible(), []);
assert.equal(normal.get('construction-count').textContent, 'Matching 0 of 8 entries');
assert.equal(normal.get('construction-empty').hidden, false);
normal.get('construction-reset').events.click();
assert.equal(normal.visible().length, 8);
assert.equal(normal.location.search, '');
assert(normal.get('construction-search').focused);
normal.get('construction-m').input('2');
assert.deepEqual(normal.visible(), ['R8_2_1', 'R8_2_11']);
normal.property('integral').change('yes');
assert.deepEqual(normal.visible(), ['R8_2_1']);
assert.equal(new URL(normal.location.href).searchParams.get('p_integral'), 'yes');
normal.get('construction-reset').events.click();
assert.equal(normal.property('integral').value, '');
assert.equal(normal.location.search, '');
assert.equal(normal.visible().length, 8);

const filtered = fixture('https://example.org/atlas/constructions.html?level=2&view=compact');
assert.deepEqual(filtered.visible(), ['C5+40']);
assert.equal(filtered.list.className, 'is-compact');
filtered.get('compact').events.click();
assert.equal(filtered.list.className, '');
assert.equal(filtered.location.search, '?level=2');
assert.deepEqual(filtered.chapters.map(c => c.hidden), [true, false, true, true]);
assert.deepEqual(filtered.jumps.map(j => j.querySelector('.nav-total').textContent), ['0','1','0','0']);
filtered.get('construction-level').input('3');
assert.equal(filtered.visible().length, 4);
filtered.navigate(filtered.location.href + '#level-1');
filtered.events.hashchange();
assert.equal(filtered.visible().length, 8);
assert(filtered.chapters[0].scrolled);
filtered.get('construction-search').input('C₅ + 40');
assert.deepEqual(filtered.visible(), ['C5+40']);
assert.equal(filtered.errors.length, 0);

const shared = fixture('https://example.org/atlas/constructions.html?rank=8&m=2&q=orbifold&p_integral=no&p_simple=no');
assert.deepEqual(shared.visible(), ['R8_2_11'], 'URL filters combine on initial load');
assert.equal(shared.property('integral').value, 'no');
assert.equal(shared.property('simple').value, 'no');
shared.navigate('https://example.org/atlas/constructions.html?rank=10&p_integral=yes');
shared.events.popstate();
assert.deepEqual(shared.visible(), ['R10_1_2'], 'Browser navigation restores controls and filters');
assert.equal(shared.get('construction-rank').value, '10');

const linked = fixture('https://example.org/atlas/constructions.html?rank=6&p_integral=yes#R8_2_11');
assert.equal(linked.visible().length, 8, 'A linked entry clears conflicting filters');
assert.equal(linked.location.search, '');
assert.equal(linked.location.hash, '#R8_2_11');
assert(linked.entries.find(entry => entry.id === 'R8_2_11').scrolled);
linked.get('construction-rank').input('6');
assert.equal(linked.location.hash, '', 'Changing filters removes a now-unrelated entry fragment');
linked.navigate(linked.location.href + '#R10_1_2');
linked.events.hashchange();
assert.equal(linked.visible().length, 8);
assert(linked.entries.find(entry => entry.id === 'R10_1_2').scrolled);
assert(linked.list.querySelector('.atlas-additions').open);

const fallback = fixture('https://example.org/atlas/constructions.html?rank=6', true);
assert.equal(fallback.visible().length, 8, 'Failed enhancement must leave every static entry readable');
assert.equal(fallback.get('construction-empty').hidden, true);
assert.equal(fallback.get('construction-property-filters').hidden, true);
assert.equal(fallback.get('construction-count').textContent,
  '8 entries. Filtering is unavailable.');
for (const control of ['construction-search', 'construction-rank', 'construction-m', 'construction-reset']) {
  assert(fallback.get(control).disabled, 'Unavailable filter controls must be disabled');
}
assert.equal(fallback.errors.length, 1);
assert.equal(normal.errors.length + shared.errors.length + linked.errors.length, 0);

const plus = fixture('https://example.org/atlas/constructions.html?rank=6&m=40&q=C5%2B40');
assert.deepEqual(plus.visible(), ['C5+40']);
assert.equal(new URL(plus.location.href).searchParams.get('q'), 'C5+40');
plus.navigate('https://example.org/atlas/constructions.html?rank=8#C5%2B40');
plus.events.popstate();
assert.equal(plus.visible().length, 8);
assert(plus.entries.find(entry => entry.id === 'C5+40').scrolled, 'Encoded plus fragments reveal the named construction');
assert.equal(plus.errors.length, 0);

// Check the generated static links as well as the filter enhancement: an
// unescaped '+' in a query would silently select the wrong identifier.
const html = fs.readFileSync(path.join(site, 'dist/constructions.html'), 'utf8');
const entries = [...html.matchAll(/<article class="construction-entry" id="([^"]+)"[\s\S]*?<\/article>/g)];
const shortlist = JSON.parse(fs.readFileSync(path.join(site, 'dist/data/constructions.json'), 'utf8'));
assert.match(html, /<title>New fusion categories<\/title>/);
for (const page of ['index', 'case', 'records', 'review', 'theory', 'unresolved', 'constructions']) {
  const content = fs.readFileSync(path.join(site, 'dist', page + '.html'), 'utf8');
  const navs = content.match(/<nav\b[^>]*>[\s\S]*?<\/nav>/g) || [];
  assert(navs.some(nav => /<a href="\.\/constructions\.html"[^>]*>New fusion categories<\/a>/.test(nav)), page);
}
assert.match(html, /aria-label="Jump to a section"/);
assert.match(html, /<label for="construction-level">Section<\/label>/);
assert.match(html, /<option value="">All sections<\/option>/);
for (const n of [1,2,3,4]) assert(html.includes('<span>Section ' + n + '</span>'));
assert(!/<span>Level [1-4]<\/span>/.test(html));
assert(!html.includes('All levels'));
assert.match(html, /Sections 1–3 describe how these examples arise/);
assert.match(html, /The four known examples in Section 4 are counted separately/);
assert.match(html, /A shared C₃ at levels 3 and 6/);
assert.equal(fourth.jumps[3].title, 'Jump to section 4');
assert.equal(entries.length, 79);
const he = shortlist.entries.find(e => e.id === 'Rank8-H40');
assert.deepEqual([he.level, he.rank, he.row, he.multiplicity], [1, 8, 103, 5]);
assert(he.links.some(link => link.url.endsWith('/checks/he40.py')));
assert(he.links.some(link => link.url.endsWith('/checks/he40.json')));
assert.match(html, /75 new entries/);
assert.match(html, /Known categories in search of a conceptual model/);
assert.equal(shortlist.entries.filter(e => !e.earlier && e.rank <= 8).length, 51);
assert.equal(html.split('class="atlas-additions"').length, 3);
assert(!shortlist.entries.some(e => ['R8_2_557','R8_3_458'].includes(e.id)));
assert(shortlist.entries.every(e => Boolean(e.earlier) === (e.level === 4)));
const earlier = shortlist.entries.filter(e => e.earlier);
assert.equal(earlier.length, 4);
assert(earlier.every(e => e.level === 4 && e.links.length > 0));
assert.equal(entries.filter(e => e[0].includes('class="earlier"')).length, earlier.length);
const family = earlier.filter(e => e.title.startsWith('Extended Haagerup'));
assert.deepEqual(family.map(e => [e.id, e.rank, e.multiplicity, e.row]), [
  ['R6_7_2274', 6, 7, undefined], ['Rank8-98', 8, 4,100],
  ['Rank8-114', 8, 7, 117], ['Rank8-99', 8, 4, 101],
]);
for (const e of family) {
  assert.deepEqual(e.related.slice().sort(), family.filter(x => x !== e).map(x => x.id).sort());
}
assert.deepEqual([1,2,3,4].map(n => shortlist.entries.filter(e => e.level === n).length), [11,19,45,4]);
assert.deepEqual(entries.map(match => match[1]), shortlist.entries.map(e => e.id));
for (const [i,e] of shortlist.entries.entries()) {
  const prev = shortlist.entries[i - 1];
  if (prev) assert(prev.level < e.level || (prev.level === e.level &&
    (prev.rank < e.rank || (prev.rank === e.rank && (e.level === 4 || prev.multiplicity <= e.multiplicity)))), e.id);
  for (const related of e.related) assert(shortlist.entries.some(other => other.id === related));
}
for (const id of ['C5+40', 'Rank8-123', 'Rank8-C7m42', 'HeckeDual', 'Exceptional', 'R8_3_1154', 'Rank8-125', 'Rank8-Q17']) {
  assert.equal(shortlist.entries.find(e => e.id === id)?.level, 2);
}
const additional = new Set([7,8].flatMap(rank => JSON.parse(fs.readFileSync(
  path.join(site, 'dist/data/rank' + rank + '_models.json'), 'utf8')).records.filter(r => r.outside_census).map(r => r.id)));
assert(!entries.some(([,id])=>["R7_4_35","R7_4_2665"].includes(id)), "Withdrawn models in construction shortlist");
assert.deepEqual(entries.map(match=>match[1]).sort(), shortlist.entries.map(entry=>entry.id).sort());
for (const entry of entries) {
  const href = /href="(\.\/case\.html\?[^"]+)"/.exec(entry[0])?.[1];
  const rules = /href="(\.\/index\.html\?ring=[^"]+)"/.exec(entry[0])?.[1];
  assert.equal(new URL(rules, 'https://example.org/atlas/').searchParams.get('ring'), entry[1]);
  if (additional.has(entry[1])) {
    assert.equal(href, undefined, 'Supplementary models have no case page');
    assert.match(entry[0], /Supplementary model/);
    continue;
  }
  assert(href, `Missing complete case link: ${entry[1]}`);
  const url = new URL(href.replaceAll('&amp;', '&'), 'https://example.org/atlas/');
  assert.equal(url.searchParams.get('id'), entry[1]);
  assert.equal(url.searchParams.get('rank'), /data-rank="(\d+)"/.exec(entry[0])[1]);
  assert.equal(url.searchParams.get('m'), /data-multiplicity="(\d+)"/.exec(entry[0])[1]);
  if (['Half-E6-m16','C5+40'].includes(entry[1])) {
    assert.match(entry[0], /outside the historical multiplicity-nine census/);
    assert.match(entry[0], /No census identifier is assigned/);
  }
}
assert.match(entries.find(entry=>entry[1]==='C5+40')[0], /id=C5%2B40/);

// All eight entries link to the construction and to the separate ring identification.
const fromInclusions = shortlist.entries.filter(e => e.links.some(a => a.url.includes('/Seven_subfactors.pdf#page=')));
assert.deepEqual(fromInclusions.map(e=>e.row).sort((a,b)=>a-b), [102,121,122,123,124,128,129,133]);
for (const e of fromInclusions) {
  assert(e.links.some(a=>a.url.endsWith('/evenparts/match_subfactors.py')),e.id);
  assert(e.links.some(a=>/^Rank 8 · Thm/.test(a.text)),e.id);
}
assert(!html.includes('Four_subfactors.pdf'));
assert(!html.includes('209.4'));
assert(html.includes('id="seven-subfactors"'));

// Only the appropriate entries get a closed graph disclosure.
const entryGraphs = {
  'Rank40': ['rank40-star', 'rank40-spider'],
  'R8_3_928': ['quat-left', 'quat-right'],
  'Rank8-118': ['s3-principal', 's3-dual'],
  'Rank8-121': ['q10r-principal', 'q10r-dual'],
  'Rank8-Q17': ['q17n-principal', 'q17n-dual'],
  'Rank8-124': ['q16r-principal', 'q16r-dual'],
  'Rank8-127': ['b27-principal', 'b27-dual'],
  'Rank8-R15': ['r15-k', 'r15-h'],
  'Rank8-100': ['s1', 's5'],
  'Rank8-119': ['s4'],
  'Rank8-120': ['s5', 's1'],
  'Exceptional': ['h2-principal', 'h2-module'],
  'R8_3_1154': ['h4-induction', 'h4-module'],
  'Rank8-125': ['h8-module'],
  'HeckeDual': ['h10-module', 'h10-auxiliary'],
  'R6_7_2274': ['eh1', 'eh2'],
  'Rank8-98': ['eh2', 'eh1', 'eh22', 'eh23', 'eh32'],
  'Rank8-114': ['eh3', 'eh4', 'eh33', 'eh34', 'eh43', 'eh32', 'eh23'],
  'Rank8-99': ['eh4', 'eh3', 'eh43', 'eh34'],
};
assert.equal(html.split('class="graph-disclosure"').length - 1, Object.keys(entryGraphs).length);
for (const [id, names] of Object.entries(entryGraphs)) {
  const row = entries.find(e => e[1] === id)[0];
  const panel = /<details class="graph-disclosure">([\s\S]*?)<\/details>/.exec(row)?.[1];
  const noun = names.length === 1 ? 'graph' : 'graphs';
  assert(panel && panel.includes('<span>Show ' + noun + '</span><span>Hide ' + noun + '</span>'), id);
  const indexed = ['Rank8-118', 'Rank8-121', 'Rank8-Q17', 'Rank8-100', 'Rank8-119', 'Rank8-120', 'Rank8-124', 'Rank8-127',
                   'Exceptional', 'R8_3_1154', 'R6_7_2274', 'Rank8-98', 'Rank8-114', 'Rank8-99'];
  assert.equal(panel.includes('Index '), indexed.includes(id), id);
  assert.equal(/<strong>[^<]*principal graph/i.test(panel), indexed.includes(id), id);
  const images = [...panel.matchAll(/<img [^>]*src="(\.\/graphs\/([\w-]+)\.svg\?v=[a-f0-9]+)" alt="[^"]+"/g)];
  assert.deepEqual(images.map(m => m[2]), names, id);
  for (const [,url,name] of images) {
    assert(panel.includes('href="' + url + '"'));
    assert(fs.existsSync(path.join(site, 'dist/graphs', name + '.svg')));
  }
}

console.log('Construction catalogue PASS: 75 new entries and 4 known categories, higher-rank disclosures, chapter navigation, compact mode, outside-census scope, encoded plus identifiers, numeric ordering, search/rank/multiplicity/property filters, shared URLs, reset, empty results, fragment reveal, navigation and readable static fallback.');
