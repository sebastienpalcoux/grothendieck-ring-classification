// Exercise complete-census queries and lossless record loading without a DOM.
import assert from "node:assert/strict";
import fs from "node:fs";
import path from "node:path";
import vm from "node:vm";
import {webcrypto} from "node:crypto";
import {fileURLToPath} from "node:url";
const dist = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../dist");
const requests = [];
const context = vm.createContext({URL, URLSearchParams, TextEncoder, TextDecoder, crypto: webcrypto,
  document: {body: {dataset: {}}}, location: {search: ""}, console,
  fetch: async url => {
    const relative = url.split("?")[0].replace(/^\.\//, "");
    const raw = fs.readFileSync(path.join(dist, relative));
    requests.push({path: relative, bytes: raw.length});
    return {ok: true, json: async () => JSON.parse(raw), arrayBuffer: async () => raw.buffer.slice(raw.byteOffset, raw.byteOffset+raw.byteLength)};
  }});
vm.runInContext(fs.readFileSync(path.join(dist, "vendor/fflate-0.8.2.js"), "utf8"), context);
vm.runInContext(fs.readFileSync(path.join(dist, "census.js"), "utf8"), context);
const api = context.RingCensus, manifest = await api.load();
assert.equal(manifest.total, 1434042);
const empty = api.readQuery(new URLSearchParams());
const first = await api.censusPage(manifest, empty, 0);
assert.equal(first.total, 1434042); assert.equal(first.records.length, 24);
assert.equal(first.records[0].id, "C3_1_1");
assert(requests.every(r => !/rank\d+\/\d+\.bin$/.test(r.path)), "Directory browsing must not request tensors");
const lastOffset = Math.floor((manifest.total-1)/24)*24;
const last = await api.censusPage(manifest, empty, lastOffset);
assert.equal(last.records.length, manifest.total-lastOffset);
assert.equal(last.records.at(-1).rank, 12);
const models = await api.censusPage(manifest, {...empty, status: "realized"}, 0);
assert.equal(models.total, 533, "The bounded census omits rank two and additional higher-multiplicity models");
const unresolved = await api.censusPage(manifest, {...empty, status: "unresolved"}, 0);
assert.equal(unresolved.total, 1);
assert.equal(new Set(unresolved.records.map(r => r.id)).size, 1);
const rankFour = await api.censusPage(manifest, {...empty, rank: 4}, 0);
assert.equal(rankFour.total, 889530);
const propertyQueries = [
  {p_integral: "yes"}, {p_integral: "no"}, {p_weakly_integral: "yes"},
  {p_simple: "yes", p_pointed: "no", m: 1}, {p_perfect: "yes", p_commutative: "no"},
  {rank: 12, status: "pseudo_unitarily_realized"}, {rank: 9, m: 2, status: "unresolved"}
];
for (const extra of propertyQueries) {
  const query = {...empty, ...extra};
  const page = await api.censusPage(manifest, query, 0);
  assert(page.records.length <= 24);
  assert(page.records.every(r => api.matches(r.flags, query)));
  assert.equal(page.total, manifest.bands.filter(b => (!query.rank || b.rank === query.rank) && (!query.m || b.multiplicity === query.m)).reduce((sum, b) => sum + api.matchingCount(b, query), 0));
}
const integral = await api.censusPage(manifest, {...empty, p_integral: "yes"}, 0);
const nonintegral = await api.censusPage(manifest, {...empty, p_integral: "no"}, 0);
assert.equal(integral.total + nonintegral.total, manifest.total, "Both sides of a property cover the full census");
for (const name of api.fields) {
  const yes = manifest.bands.reduce((n,b) => n + api.matchingCount(b, {["p_"+name]: "yes"}), 0);
  const no = manifest.bands.reduce((n,b) => n + api.matchingCount(b, {["p_"+name]: "no"}), 0);
  assert.equal(yes+no, manifest.total, name);
}
const beforeTensor = requests.length;
const record = await api.getRecord("C4_128_1");
assert.equal(record.fusion_tensor.length, 4); assert.equal(record.multiplicity, 128);
const tensorRequests = requests.slice(beforeTensor).filter(r => /rank\d+\/\d+\.bin$/.test(r.path));
assert.equal(tensorRequests.length, 1); assert(tensorRequests[0].bytes <= 32768);
assert.equal(record.tensor_sha256.length, 64);
await assert.rejects(() => api.getRecord("C4_129_1"));
await assert.rejects(() => api.getRecord("C4_128_9999999"));
await assert.rejects(() => api.getRecord("C13_1_1"));
assert.equal(api.parseID("C4_1_9007199254740993"), null);
for (const bad of ["?rank=0", "?rank=-3", "?m=1.1", "?page=NaN"])
  assert.throws(() => api.readQuery(new URLSearchParams(bad)));
const profiles = await api.profiles();
assert.equal(Object.keys(profiles.byID).length, 3464);
assert.equal(profiles.byCensus.size, 3460);
assert.equal(profiles.byID.R2_1_1.census_id, null);
assert.deepEqual(Object.keys(profiles.byID).filter(id=>profiles.byID[id].census_id===null).sort(),["C5+40","Half-E6-m16","R2_1_1","R2_1_2"]);
for(const [id,m] of [["Half-E6-m16",16],["C5+40",40]]) {
  assert.equal(api.parseID(id),null,"A named model is not a census identifier");
  const payload=await api.getProfile(id);
  assert.equal(payload.record.id,id);assert.equal(payload.record.atlas_id,null);
  assert.equal(payload.record.status,"unitarily_realized");
  assert.equal(payload.record.multiplicity,m);assert.equal(payload.census,null);
  assert.match(payload.record.census_membership,/outside.*multiplicity-nine census/);
  const search=api.metadataRows(profiles,{...empty,q:id,rank:6,m,scope:"profiles"});
  assert.deepEqual(Array.from(search,r=>r.id),[id]);
  assert(!manifest.bands.some(b=>b.rank===6&&b.multiplicity===m));
}
for(const id of ["R6_4_155","R6_8_1660","R8_3_941"]) {
  const payload=await api.getProfile(id);
  assert.equal(payload.record.status,"unitarily_realized");
  assert(payload.census.census_id.startsWith("C"));
  const record=await api.getRecord(payload.census.census_id);
  assert.equal(record.status,"unitarily_realized");assert.equal(record.profile.id,id);
}
const h4 = await api.getProfile("R8_3_1154"), a1 = await api.getProfile("R8_3_928");
assert.equal(h4.record.status, "unitarily_realized");
assert.equal(h4.record.categorification_scope.level_status.unitary, "realized");
assert.equal(h4.record.categorification_scope.braided.status, "excluded");
assert.equal(h4.record.paper_match.row, "96");
assert.equal(a1.record.status, "unitarily_realized");
assert.equal(a1.record.paper_match.row, "94");
assert.equal(a1.record.categorification_scope.level_status.unitary, "realized");
assert.equal(a1.record.categorification_scope.braided.status, "excluded");
assert.equal((await api.getRecord(a1.census.census_id)).status, "unitarily_realized");
assert.equal((await api.getRecord(h4.census.census_id)).status, "unitarily_realized");
const r9open = await api.getProfile("R9_2_137");
assert.deepEqual(Array.from(unresolved.records, r=>r.id).sort(), [r9open.census.census_id]);
for (const [status,count] of [["realized",19],["excluded",3508],["unresolved",0]]) {
  assert.equal((await api.censusPage(manifest,{...empty,rank:8,m:3,status},0)).total,count);
}
const expectedSeven = [13,10,2,2,1];
for (const [index,count] of expectedSeven.entries()) {
  const query = {...empty, rank:7, m:index+1, status:"realized"};
  const page = await api.censusPage(manifest, query, 0);
  assert.equal(page.total, count);
  const details = api.metadataRows(profiles, {...query, scope:"profiles"});
  assert.equal(details.length, count);
  if (index === 3) {
    assert.deepEqual(Array.from(details,r=>r.id).sort(), ["R7_4_2","R7_4_2019"].sort());
    assert.equal((await api.censusPage(manifest, {...query,status:"excluded"}, 0)).total,2778);
  }
}
for (const id of ["R7_4_35","R7_4_2665"]) {
  const payload = await api.getProfile(id);
  assert.equal(payload.record.status, "excluded");
  assert.equal(payload.record.criterion, "twist_order_obstruction");
  const record = await api.getRecord(payload.census.census_id);
  assert.equal(record.status, "excluded");
  assert.equal(record.profile.id, id);
  assert.equal(record.fusion_tensor.length, 7);
}
const r623 = await api.getProfile("R12_1_623");
assert.equal(r623.record.status, "pseudo_unitarily_realized");
assert.equal(r623.record.categorification_scope.level_status.unitary, "unresolved");
const c623 = await api.getRecord(r623.census.census_id);
assert.equal(c623.profile.id, "R12_1_623");
assert.equal(c623.status, "pseudo_unitarily_realized");
const nonpseudo = await api.getProfile("R6_2_124");
assert.equal(nonpseudo.record.status, "realized");
assert(!api.matches(profiles.byID.R6_2_124.flags, {status: "pseudo_unitarily_realized"}));
assert(api.matches(profiles.byID.R6_2_124.flags, {status: "realized"}));
const fib = api.metadataRows(profiles, {...empty, q: "Fibonacci"});
assert(fib.length > 0);
const lowProof = await api.getProfile("F_{1,10}");
assert(lowProof.census.census_id.startsWith("C4_1_"));
const idSearch = api.metadataRows(profiles, {...empty, q: "R10_1_189"});
assert.equal(idSearch.length, 1);
assert(requests.every(r => !/^data\/(?:rank9_m2|rank12_m1|realized_rings|resolved_cases|unresolved_cases)\.json$/.test(r.path)), "New routes never fetch full legacy tensor catalogues");
console.log("Full census browser data PASS: complete counts, every property complement, boundaries, exact IDs, profile aliases, retained mathematical scope and <=32 KB tensor fetches.");
