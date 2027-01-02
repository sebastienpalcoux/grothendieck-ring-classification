// Real-browser checks for the complete census under the GitHub project prefix.
// Requires Playwright and a local Chromium/Chrome (BROWSER_EXECUTABLE override).
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const http = require('node:http');
const crypto = require('node:crypto');
const {chromium} = require('playwright');
const args = process.argv.slice(2), at = args.indexOf('--output-dir');
if (at < 0 || !args[at+1]) throw Error('Use --output-dir NEW_DIRECTORY');
const out = path.resolve(args[at+1]);
if (fs.existsSync(out)) throw Error('Choose a new output directory');
fs.mkdirSync(out, {recursive: true});
const dist = path.resolve(__dirname, 'dist'), prefix = '/grothendieck-ring-classification';
const manifest = JSON.parse(fs.readFileSync(path.join(dist, 'data/full-census/manifest.json')));
const rankEightPages = JSON.parse(fs.readFileSync(path.join(__dirname, '../manuscripts/revised/hexagon/metadata.json')))
  .papers.find(p => p.key === '8').pages;
const band = manifest.bands.find(b => b.rank === 4 && b.multiplicity === 128);
const mime = {'.pdf': 'application/pdf', '.html': 'text/html', '.js': 'application/javascript', '.css': 'text/css', '.json': 'application/json', '.bin': 'application/octet-stream', '.txt': 'text/plain'};
const server = http.createServer((req, res) => {
  try {
    const url = new URL(req.url, 'http://localhost');
    if (!url.pathname.startsWith(prefix + '/')) throw Error('Prefix');
    const file = path.resolve(dist, '.' + decodeURIComponent(url.pathname.slice(prefix.length)));
    if (!file.startsWith(dist + path.sep)) throw Error('Path');
    const raw = fs.readFileSync(file);
    res.writeHead(200, {'content-type': mime[path.extname(file)] || 'application/octet-stream'});res.end(raw);
  } catch {res.writeHead(404);res.end('Not found');}
});
const report = {layout: [], interactions: [], requests: []};
let browser;
async function ready(page) {
  await page.waitForFunction(() => (/^[\d,]+ matching /.test(document.querySelector('#record-count')?.textContent || '') && document.querySelector('#record-list')?.getAttribute('aria-busy') === 'false') || document.querySelector('#case-title')?.textContent.match(/^([CR]\d+_\d+_\d+|F_\{\d+,\d+\}|Half-E6-m16|C5\+40)$/));
}
async function noOverflow(page, width, route) {
  const value = await page.evaluate(() => ({width: innerWidth, document: document.documentElement.scrollWidth, body: document.body.scrollWidth}));
  assert(value.document <= width+1 && value.body <= width+1, JSON.stringify({route, width, ...value}));
  report.layout.push({route, width, ...value, passed: true});
}
(async () => {
  await new Promise(resolve => server.listen(0, '127.0.0.1', resolve));
  const base = 'http://127.0.0.1:' + server.address().port + prefix;
  browser = await chromium.launch({headless: true, ...(process.env.BROWSER_EXECUTABLE ? {executablePath: process.env.BROWSER_EXECUTABLE} : {}), args: ['--no-sandbox', '--disable-dev-shm-usage', '--disable-gpu']});
  for (const width of [320, 390, 430, 768, 1440]) {
    const context = await browser.newContext({viewport: {width, height: 900}, deviceScaleFactor: 1, isMobile: width < 500, hasTouch: width < 500, acceptDownloads: true, reducedMotion: 'reduce'});
    const page = await context.newPage(), errors = [], requests = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('response', r => {if (r.url().startsWith(base)) requests.push(r.url().slice(base.length));});
    for (const route of ['/records.html', '/case.html?id=C3_1000_1', '/case.html?id=R12_1_623', '/case.html?id=R8_3_1154', '/case.html?id=R8_3_928', '/case.html?id=F_%7B1%2C10%7D', '/case.html?id=Half-E6-m16', '/case.html?id=C5%2B40']) {
      await page.goto(base+route, {waitUntil: 'networkidle'});await ready(page);
      await noOverflow(page, width, route);
      assert(!requests.some(p => /^\/data\/(rank9_m2|rank12_m1|realized_rings|resolved_cases|unresolved_cases)\.json/.test(p)), 'Single-record views must not request full legacy tensor catalogues');
      if (route === '/records.html') {
        assert.match(await page.locator('#record-count').innerText(), /^1,434,042 matching census rings/);
        assert.equal(await page.locator('.census-card').count(), 24);
        assert(!requests.some(p => /\/rank\d+\/\d+\.bin/.test(p)), 'Directory must not request tensors');
        if ([390, 1440].includes(width)) await page.screenshot({path: path.join(out, `census-${width}.png`), fullPage: false});
      }
      if (route.includes('R8_3_1154')) {
        assert.match(await page.locator('#case-kicker').innerText(), /REALIZED RING/);
        assert.match(await page.locator('#case-detail').innerText(), /Theorem 26\.1/);
        assert.match(await page.locator('#case-subtitle').innerText(), /H₄/);
        assert.match(await page.locator('.census-profile-note').innerText(), /C8_3_/);
      }
      if (route.includes('R8_3_928')) {
        assert.match(await page.locator('#case-kicker').innerText(), /REALIZED RING/);
        assert.match(await page.locator('#case-detail').innerText(), /quaternion/i);
        assert.match(await page.locator('#case-subtitle').innerText(), /Unitary model/);
        assert.match(await page.locator('.census-profile-note').innerText(), /C8_3_/);
      }
      if (route.includes('R12_1_623')) {
        assert.match(await page.locator('#case-detail').innerText(), /[Uu]nitarity remains unproved/);
        assert.match(await page.locator('.census-profile-note').innerText(), /C12_1_/);
      }
      if (route.includes('Half-E6-m16') || route.includes('C5%2B40')) {
        const id = route.includes('Half-E6-m16') ? 'Half-E6-m16' : 'C5+40';
        assert.equal(new URL(base+route).searchParams.get('id'),id,'Query identifiers must preserve a literal plus');
        assert.equal(await page.locator('#case-title').innerText(),id);
        assert.match(await page.locator('#case-detail').innerText(),/outside the historical multiplicity-nine census/);
        assert.equal(await page.locator('.census-profile-note').count(),0);
        const downloadLink=page.getByRole('link',{name:'Download fusion tensor · Python .txt ↓',exact:true}).first();
        const href=await downloadLink.getAttribute('href');
        // A plus is literal in a URL path, while query values require %2B.
        assert.equal(decodeURIComponent(new URL(href,base).pathname),`${prefix}/downloads/fusion-tensors/${id}.txt`);
        const pendingNamedDownload=page.waitForEvent('download');
        await downloadLink.click();
        const namedDownload=await pendingNamedDownload;
        assert.equal(namedDownload.suggestedFilename(),id+'.txt');
        const local=path.join(out,`named-${width}-${id}.txt`);
        await namedDownload.saveAs(local);
        const tensor=JSON.parse(fs.readFileSync(local,'utf8'));
        assert.equal(tensor.length,6);
        assert.equal(Math.max(...tensor.flat(2)),id==='Half-E6-m16'?16:40);
        const checksum=crypto.createHash('sha256').update(JSON.stringify(tensor)).digest('hex');
        assert.equal(await page.locator('.case-checksum').innerText(),checksum);
        report.interactions.push(`${width}px: ${id} download filename, exact tensor and displayed checksum`);
      }
    }
    if ([390, 1440].includes(width)) {
      const atlas = await context.newPage();
      atlas.on('pageerror', e => errors.push(e.message));
      await atlas.goto(base+'/index.html?rank=7&m=4#rings', {waitUntil:'networkidle'});
      await atlas.locator('#ring-cards .ring-card').first().waitFor();
      assert.match(await atlas.locator('#catalogue-context').innerText(), /2 explicit models/);
      assert.deepEqual((await atlas.locator('.ring-card-meta').allInnerTexts()).map(x => x.split('/').at(-1).trim()),
                       ['R7_4_2','R7_4_2019']);
      await atlas.locator('#catalogue-scope').click();
      assert.match(await atlas.locator('#catalogue-context').innerText(), /33 realized rings at rank 7/);
      assert.equal(await atlas.locator('.ring-card').count(),33);
      assert.match(await atlas.locator('#atlas-coverage').innerText(), /28 realized rings through multiplicity five.*33 rings overall/);
      const scope = atlas.locator('#scope-cards .scope-card').filter({hasText:'RANK 7 / COMPLEX'});
      assert.match(await scope.innerText(), /ALL MULTIPLICITIES[\s\S]+33 realized Grothendieck rings/);
      const bandCell = m => atlas.locator(`#count-table tr[data-multiplicity="${m}"] .count-cell`);
      for (const [m, ids] of [
        [6,['C6plus6']], [10,['HeckeDual','Rank40']], [12,['DihedralPlus12']], [19,['Exceptional']],
      ]) {
        const cell = bandCell(m);
        assert.equal(await cell.innerText(), String(ids.length));
        await cell.click();
        assert.match(await atlas.locator('#cell-detail').innerText(), /Outside the published census/);
        assert.deepEqual((await atlas.locator('.ring-card-meta').allInnerTexts())
          .map(x => x.split('/').at(-1).trim()).sort(), ids.sort());
      }
      const exceptional = atlas.locator('.ring-card').filter({hasText:'Exceptional'});
      await exceptional.locator('.open-ring').click();
      const dialog = atlas.locator('#ring-dialog[open]');
      assert.match(await dialog.locator('#ring-kicker').innerText(), /MULTIPLICITY 19 · Exceptional/);
      assert.equal(await dialog.locator('.matrix-btn').count(),7);
      const pending = atlas.waitForEvent('download');
      await dialog.getByRole('link', {name:'Download Exceptional fusion tensor as a Python list (.txt)', exact:true}).click();
      const exactTensor = await pending;
      assert.equal(exactTensor.suggestedFilename(),'Exceptional.txt');
      const local = path.join(out,`rank7-exceptional-${width}.txt`);
      await exactTensor.saveAs(local);
      const tensor = JSON.parse(fs.readFileSync(local,'utf8'));
      assert.equal(tensor.length,7);
      assert.equal(Math.max(...tensor.flat(2)),19);
      assert.match(await dialog.locator('.profile-note').last().innerText(),
        new RegExp(crypto.createHash('sha256').update(JSON.stringify(tensor)).digest('hex')));
      await dialog.locator('#close-ring').click();
      await atlas.goto(base+'/index.html?rank=7&m=6', {waitUntil:'networkidle'});
      await atlas.locator('#ring-cards .ring-card').first().waitFor();
      assert.match(await atlas.locator('.ring-card-meta').innerText(),/C6plus6/);
      await atlas.route('https://raw.githubusercontent.com/sebastienpalcoux/fusion-ring-census/main/results/census.json', route => route.abort());
      await atlas.locator('#view-fusion').click();
      await atlas.locator('#table-scroll[aria-label="Fusion ring count table"]').waitFor();
      for (const [m, count] of [[1,'43'],[2,'319'],[3,'1,059'],[4,'2,780'],[5,'5,805']]) {
        assert.equal(await bandCell(m).innerText(),count);
      }
      for (const m of [6,10,12,19]) assert.equal(await bandCell(m).count(),0);
      const revised = atlas.locator('#revised-editions');
      assert.equal(await revised.locator('tbody tr').count(), 7);
      assert.match(await revised.locator('tbody tr').filter({hasText:'Rank 8'}).innerText(), new RegExp(`\\b134\\s+${rankEightPages}\\b`));
      assert.match(await revised.getByRole('link',{name:'Rank 8 PDF'}).getAttribute('href'), /manuscripts\/revised\/rank8\.pdf$/);
      assert.match(await revised.locator('tbody tr').filter({hasText:'Rank 6'}).innerText(), /61\s+95/);
      const rankSeven = revised.locator('tbody tr').filter({hasText:'Rank 7'});
      assert.match(await rankSeven.innerText(), /33\s+156/);
      assert.match(await rankSeven.getByRole('link',{name:'Rank 7 PDF'}).getAttribute('href'), /manuscripts\/revised\/rank7-v4\.pdf$/);
      assert.match(await rankSeven.getByRole('link',{name:'Rank 7 LaTeX source'}).getAttribute('href'), /manuscripts\/revised\/rank7-v4\.tex$/);
      assert.equal(await revised.locator('a[href$="/verification/rank7-v4/concordance.tsv"]').count(), 1);
      assert.equal(await revised.locator('a[href="https://hexagonmath.org/2612.01766v3"]').count(), 1);
      assert.equal(await revised.locator('a[href$="/Seven_subfactors.pdf"]').count(), 1);
      assert.equal(await revised.locator('a[href="./constructions.html#seven-subfactors"]').count(), 1);
      await atlas.locator('#atlas-paper-archive summary').click();
      const rank7Card = atlas.locator('.paper-card').filter({hasText:'Rank-seven Grothendieck rings'});
      assert.match(await rank7Card.innerText(), /10,006 analyzed; 28 models/);
      assert.equal(await rank7Card.locator('a[download]').filter({hasText:'Corrected supplement'}).getAttribute('href'),
                   './downloads/rank7-corrected-through-m5.zip');
      await rank7Card.getByRole('link',{name:/Correction and proof/}).click();
      await atlas.locator('#rank-seven-m5 details[open]').waitFor();
      assert.match(await atlas.locator('#rank-seven-m5').innerText(),/9,978 admit no complex categorification/);
      assert.match(await atlas.locator('#review-classification-scope').innerText(), /ranks 2–8.*ranks 9–12/);
      const reviewedRank5 = atlas.locator('#rank-five').getByRole('link', {name:'29-page paper',exact:true});
      assert.match(await reviewedRank5.getAttribute('href'), /manuscripts\/revised\/rank5\.pdf$/);
      await atlas.goto(base+'/index.html?rank=8&m=3#rings', {waitUntil:'networkidle'});
      await atlas.locator('#ring-cards .ring-card').first().waitFor();
      assert.match(await atlas.locator('#catalogue-context').innerText(), /19 explicit models/);
      assert.equal(await atlas.locator('#cell-detail .detail-row').filter({hasText:'Classification'}).locator('strong').innerText(), 'Complete');
      assert.equal(await atlas.locator('#cell-detail .detail-row.open').count(), 0);
      assert.match(await atlas.locator('#ring-cards').innerText(), /R8_3_1154/);
      assert.match(await atlas.locator('#ring-cards').innerText(), /R8_3_928/);
      await atlas.locator('#catalogue-scope').click();
      assert.match(await atlas.locator('#catalogue-context').innerText(), /134 realized rings at rank 8/);
      assert.equal(await atlas.locator('.ring-card').count(),134);
      assert.match(await atlas.locator('#ring-cards').innerText(), /Rank8-127/i);
      for (const q of ['#103', 'H40', 'ℋ₄₀']) {
        await atlas.locator('#catalogue-search').fill(q);
        assert.equal(await atlas.locator('.ring-card').count(),1);
        assert.match(await atlas.locator('#ring-cards').innerText(), /Rank8-H40/i);
      }
      await atlas.locator('#catalogue-search').fill('');
      assert.match(await atlas.locator('#ring-cards').innerText(), /Rank8-D10P/i);
      assert.match(await atlas.locator('#ring-cards').innerText(), /Rank8-Q17/i);
      assert.match(await atlas.locator('#ring-cards').innerText(), /Rank8-C7m42/i);
      await atlas.goto(base+'/index.html?rank=8&m=27#rings', {waitUntil:'networkidle'});
      await atlas.locator('#ring-cards .ring-card').first().waitFor();
      assert.match(await atlas.locator('#cell-detail').innerText(), /Outside the published census/i);
      assert.match(await atlas.locator('#cell-detail').innerText(), /Unrestricted rank/i);
      await atlas.goto(base+'/unresolved.html', {waitUntil:'networkidle'});
      await atlas.locator('#case-list .case-id-link').first().waitFor();
      assert.deepEqual((await atlas.locator('#case-list .case-id-link').allTextContents()).sort(), ['R9_2_137']);
      await noOverflow(atlas,width,'open cases');
      await atlas.close();
      const exactFour = '/records.html?rank=7&m=4&status=';
      await page.goto(base+exactFour+'realized', {waitUntil:'networkidle'});await ready(page);
      assert.match(await page.locator('#record-count').innerText(), /^2 matching census rings/);
      assert.deepEqual((await page.getByRole('link',{name:/^Detailed profile /}).allInnerTexts()).sort(),
                       ['Detailed profile R7_4_2 →', 'Detailed profile R7_4_2019 →'].sort());
      await page.goto(base+exactFour+'excluded', {waitUntil:'networkidle'});await ready(page);
      assert.match(await page.locator('#record-count').innerText(), /^2,778 matching census rings/);
      await page.goto(base+exactFour+'excluded&scope=profiles', {waitUntil:'networkidle'});await ready(page);
      assert.deepEqual((await page.locator('.census-card-title a').allInnerTexts()).sort(),
                       ['R7_4_35','R7_4_2665'].sort());
      for (const id of ['R7_4_35','R7_4_2665']) {
        const route = '/case.html?id='+id;
        await page.goto(base+route,{waitUntil:'networkidle'});await ready(page);
        await noOverflow(page,width,route);
        assert.match(await page.locator('#case-detail').innerText(), /No general categorification/);
        assert.match(await page.locator('#case-detail').innerText(), /twist orders/);
        assert.match(await page.locator('.census-profile-note').innerText(), /C7_4_/);
        const download = page.waitForEvent('download');
        await page.getByRole('link',{name:'Download fusion tensor · Python .txt ↓',exact:true}).first().click();
        const file = await download;
        assert.equal(file.suggestedFilename(),id+'.txt');
        const local = path.join(out,id+'-'+width+'.txt');
        await file.saveAs(local);
        const tensor = JSON.parse(fs.readFileSync(local,'utf8'));
        assert.equal(tensor.length,7);
        assert.equal(Math.max(...tensor.flat(2)),4);
        assert.equal(await page.locator('.case-checksum').innerText(),
                     crypto.createHash('sha256').update(JSON.stringify(tensor)).digest('hex'));
      }
      report.interactions.push(width+'px: all 33 rank-seven models, four new multiplicity bands, exact tensor download and the unchanged bounded census');
    }
    if (width === 390) {
      for (const [id,m] of [['Half-E6-m16',16],['C5+40',40]]) {
        await page.goto(base+`/records.html?scope=profiles&rank=6&m=${m}`,{waitUntil:'networkidle'});await ready(page);
        assert.match(await page.locator('#record-count').innerText(),/^1 matching detailed profiles/);
        assert.equal(await page.locator('.census-card-title a').innerText(),id);
        assert.match(await page.locator('.census-card').innerText(),/Outside the historical multiplicity-nine census/);
        assert.equal(await page.getByRole('link',{name:'View census basis →',exact:true}).count(),0);
        assert.equal(await page.getByRole('button',{name:'Fusion tensor .txt ↓',exact:true}).count(),0);
        await page.getByRole('link',{name:'Open record →',exact:true}).click();await ready(page);
        assert.equal(new URL(page.url()).searchParams.get('id'),id,'Generated profile links must round-trip query identifiers');
        assert.equal(await page.locator('#case-title').innerText(),id);
      }
      report.interactions.push('named rank-six models: high-multiplicity profile filters, encoded plus route, no fabricated census binding');
      await page.goto(base+'/records.html', {waitUntil: 'networkidle'});await ready(page);
      const first = await page.locator('.census-card-title a').first().innerText();
      await page.locator('#record-next').click();
      await page.waitForFunction(value => document.querySelector('.census-card-title a').textContent !== value, first);
      assert.equal(await page.locator('#record-page').inputValue(), '2');
      const second = await page.locator('.census-card-title a').first().innerText();
      await page.reload({waitUntil: 'networkidle'});await ready(page);
      assert.equal(await page.locator('.census-card-title a').first().innerText(), second);
      await page.locator('#record-previous').click();
      await page.waitForFunction(value => document.querySelector('.census-card-title a').textContent === value, first);
      await page.locator('#record-page').fill(String(Math.ceil(manifest.total/24)));
      await page.locator('#record-page').press('Enter');
      await page.waitForFunction(() => document.querySelector('.census-card-title a')?.textContent.startsWith('C12_'));
      assert.equal(await page.locator('.census-card-title a').last().innerText(), 'C12_1_632');
      report.interactions.push('phone: pagination, reload preservation, first/last page and Enter jump');

      await page.goto(base+'/records.html', {waitUntil: 'networkidle'});await ready(page);
      await page.locator('#record-rank').selectOption('4');
      await page.locator('#record-m').fill('128');
      await page.waitForFunction(n => document.querySelector('#record-count').textContent.startsWith(n.toLocaleString('en-US')+' matching'), band.count);
      await page.locator('.property-panel > summary').click();
      await page.locator('#record-property-integral').selectOption('yes');
      await page.waitForFunction(() => document.querySelector('#record-count').textContent.includes('matching') && !document.querySelector('#record-list').getAttribute('aria-busy').includes('true'));
      await noOverflow(page, width, 'rank4-m128-integral');
      await page.locator('#record-scope').selectOption('profiles');
      await page.waitForFunction(() => document.querySelector('#record-count').textContent.includes('matching detailed profiles'));
      await Promise.all([page.waitForURL(base+'/records.html'), page.locator('#record-reset').click()]);await ready(page);
      assert.match(await page.locator('#record-count').innerText(), /^1,434,042/);
      await page.locator('#record-search').fill('C4_128_1');
      await page.waitForFunction(() => document.querySelector('#record-count').textContent.startsWith('1 matching census ring'));
      await page.getByRole('link', {name: 'Open record →', exact: true}).click();await ready(page);
      assert.equal(await page.locator('#case-title').innerText(), 'C4_128_1');
      const pendingDownload = page.waitForEvent('download');
      await page.getByRole('button', {name: 'Download fusion tensor · Python .txt ↓', exact: true}).first().click();
      const download = await pendingDownload;
      assert.equal(download.suggestedFilename(), 'C4_128_1.txt');
      const local = path.join(out, download.suggestedFilename());await download.saveAs(local);
      const tensor = JSON.parse(fs.readFileSync(local, 'utf8'));
      assert.equal(tensor.length, 4);assert.equal(Math.max(...tensor.flat(2)), 128);
      const checksum = crypto.createHash('sha256').update(JSON.stringify(tensor)).digest('hex');
      assert.equal(await page.locator('.case-checksum').innerText(), checksum);
      await page.getByRole('button', {name: 'N3', exact: true}).click();
      assert.equal(await page.getByRole('button', {name: 'N3', exact: true}).getAttribute('aria-pressed'), 'true');
      await page.screenshot({path: path.join(out, 'phone-census-record.png'), fullPage: false});
      report.interactions.push('phone: rank, multiplicity, exact properties, coverage, reset, exact-ID search, tensor download and matrix switching');

      await page.goto(base+'/records.html?rank=3&m=1001', {waitUntil: 'networkidle'});
      await page.waitForFunction(() => document.querySelector('#record-list').textContent.includes('outside the published coverage'));
      assert(!/^0 matching/.test(await page.locator('#record-count').innerText()));
      report.interactions.push('unreleased bands are not displayed as zero census counts');

      await page.route('**/data/full-census/rank4/*.bin*', async route => {
        if (route.request().url().includes('/chunks.bin')) return route.continue();
        await route.fulfill({status: 200, contentType: 'application/octet-stream', body: Buffer.from('corrupt')});
      });
      await page.goto(base+'/case.html?id=C4_128_1', {waitUntil: 'networkidle'});
      await page.waitForFunction(() => document.querySelector('#case-detail').textContent.includes('does not match this snapshot'));
      assert.equal(await page.locator('#fusion-data').count(), 0);
      await page.unroute('**/data/full-census/rank4/*.bin*');
      report.interactions.push('corrupt binary payload produces an error and never a ring record');
    }
    assert.deepEqual(errors, [], 'Uncaught browser errors');
    report.requests.push({width, count: requests.length, no_full_legacy_catalogue: true});
    console.log('Complete census real-browser PASS:', width, 'px');
    await context.close();
  }
  fs.writeFileSync(path.join(out, 'report.json'), JSON.stringify(report, null, 2)+'\n');
  await browser.close();server.close();
})().catch(async error => {console.error(error);if (browser) await browser.close();server.close();process.exitCode=1;});
