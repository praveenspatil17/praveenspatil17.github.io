// Checks the Recent results data as built into the page: run build.py first.
const fs = require("fs");
const path = require("path");
const FL = require("../src/engine.js");
FL.init(JSON.parse(fs.readFileSync(path.join(__dirname, "../data.json"), "utf8")));
// The built page: dist/index.html in the working copy, play/index.html in the site repository.
const built = [path.join(__dirname, "../dist/index.html"), path.join(__dirname, "../../play/index.html")].find((f) => fs.existsSync(f));
const html = fs.readFileSync(built, "utf8");
const m = html.match(/<script id="fl-results" type="application\/json">([\s\S]*?)<\/script>/);
let fails = 0;
const ok = (c, msg) => { console.log((c ? "ok   " : "FAIL ") + msg); if (!c) fails++; };
ok(!!m, "results JSON is embedded");
const R = JSON.parse(m[1]);
const ids = R.papers.map((p) => p.id);
ok(new Set(ids).size === ids.length, `${ids.length} unique paper ids`);
const FIGS = ["interval", "band", "bars", "limits", "q2", "levels", "loglog", "freeze", "angles"];
const strings = [];
const walk = (x) => { if (typeof x === "string") strings.push(x); else if (x && typeof x === "object") Object.values(x).forEach(walk); };
walk(R);
const unbalanced = strings.filter((s) => (s.match(/\\\(/g) || []).length !== (s.match(/\\\)/g) || []).length || (s.match(/\$\$/g) || []).length % 2);
ok(unbalanced.length === 0, `TeX delimiters balanced in all ${strings.length} strings${unbalanced.length ? ": " + unbalanced[0].slice(0, 80) : ""}`);
for (const p of R.papers) {
  const where = `[${p.id}]`;
  ok(/^\d{4}\.\d{4,5}$/.test(p.arxiv) && /^\d{4}-\d{2}-\d{2}$/.test(p.date), `${where} arXiv id and date are well formed`);
  ok(p.people.every((k) => R.people[k]) && p.topics.every((k) => R.topics[k]), `${where} people and topics are defined`);
  ok(p.people.every((k) => p.authors.includes(R.people[k].name)), `${where} tagged people are among the authors`);
  ok(p.points.length >= 2 && p.points.length <= 4 && p.key && p.key.value && p.key.label, `${where} has a key result and 2-4 points`);
  ok(p.figs.main && FIGS.includes(p.figs.main.type), `${where} main figure has a known type (${p.figs.main && p.figs.main.type})`);
  for (const [k, f] of Object.entries(p.figs)) {
    ok(FIGS.includes(f.type), `${where} figure ${k} type ${f.type}`);
    if (f.rows) ok(f.rows.every((r) => typeof r.v === "number" && r.v >= f.min && r.v <= f.max), `${where} figure ${k}: every value lies on its axis`);
    if (f.states) ok(f.states.every((st) => typeof st.m === "number" || FL.P[st.m]), `${where} figure ${k}: level masses resolve`);
    if (f.res) ok(f.res.every((id) => FL.P[id]), `${where} figure ${k}: resonances are PDG particles`);
  }
  ok((p.slides || []).every((s) => s.h && s.body && (!s.fig || p.figs[s.fig])), `${where} ${p.slides.length} slides, figure references resolve`);
  for (const l of p.lab || []) {
    const r = FL.check(l.parent, l.ds);
    const inPDG = FL.decaysOf(l.parent).some((d) => d.daughters.slice().sort().join() === l.ds.slice().sort().join());
    ok(["allowed", "suppressed"].includes(r.verdict) && inPDG, `${where} lab link ${l.parent} → ${l.ds.join(" ")}: ${r.verdict}, in PDG table: ${inPDG}`);
  }
}
for (const t of R.talks) ok(/^https:\/\//.test(t.url) && /^\d{4}-\d{2}-\d{2}$/.test(t.date), `talk "${t.title}" has a date and an https link`);
console.log(fails ? `\n${fails} FAILED` : "\nall passed");
process.exit(fails ? 1 : 0);
