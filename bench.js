/* Virtual Molecular Biology Bench - core logic. Rule-based, no ML, no server. */
(function (root) {
  const COMP = { A: 'T', T: 'A', G: 'C', C: 'G' };
  // [site, cut offset after the site start on the top strand]
  const ENZ = {
    EcoRI: ['GAATTC', 1], BamHI: ['GGATCC', 1], HindIII: ['AAGCTT', 1], XhoI: ['CTCGAG', 1],
    SalI: ['GTCGAC', 1], PstI: ['CTGCAG', 5], SmaI: ['CCCGGG', 3], NotI: ['GCGGCCGC', 2]
  };
  const EXAMPLE = 'AAAGCGGCACTTGTGAAGTGTTCCCCACGCCGCTTGGGTCTTCTGTGTTGTTCGCGTGGTGCTGAGACAAAGCACGCCATAAGGCCAAAAAAAGGCCCATATGGTAGTGTGGCCAACGGCTTTCGCTTTCCATAGTTACGTATCTGAGACAGCTTTGTATGTGATACGCAGGCACATCAGACCCCCATCTGGTAGTTACGTGTCGTTTGATTCCGGCTACCACGGTGAAGTCTACCCAGCCAATAGGGGTGGGACATATTCCGGGCTCAATGTAGCCGTGCTCGCGCATTCCGGTTGCAGACGACTTCGCAGCTAACATCGCTCATTGCTCAGATATGTGTAAGCTGCACTTTGCAGTAGATTCGTCTGAGGGGGTACTCAGACTCGAAATGCGGAGTGCAAGCTTCGGCACTCGCGCCCGTTGGGTGAGGTTCGGTTACGTCAAGCGATAGCTGTCGGCTACCGGCTGGAGCCCAGGACCATTGCGAGTCATTTGATTTCTTTAATCACATGTAGAGCCACTAGTATCATCACAACAGCCGTACACATCACTGTCACCCTCGGTCTCTGGAATGGTGCTCAACCCTACAGTACCGACACCATGCCGGATTATGAGACTGGTCTCCTTGTTGCTTCTGGAGAATTCCGAAACGAGGGTATTAGCCCCTATGATTCCGCCGTTCCAGCCTTATTTTTGCCCAAAATTTCGAGGTATCGAATACCCGCACGAACTCAGGTAGGAGAGGGTGCAAGTAGAATTTCCCAAGCGAACCTAGAACCCAATAGCATTCCTCTGACTTTCTCGCAGCCTGTTTCTTGCGGATCCATGGCTTGTCCTGGTACTATTTATTGGCCCCTTTCTGGTGGGATACTAAAGGGTCGATTCTAAGAGTCAAGTTATCCGCGGTTTGACGCGGCCCCTCTGCCATTGCCCTACCCAATCCGTAAGAGAGTTAATCCTAGCTAGGACATCCGTCAGTACCGGACCCAGAGAGACGCT';
  const B = 'TCAG', AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';

  const clean = s => s.split(/\r?\n/).filter(l => !l.trim().startsWith('>')).join('').toUpperCase().replace(/[^ACGT]/g, '');
  const rc = s => s.split('').reverse().map(c => COMP[c]).join('');
  const gcCount = s => [...s].filter(c => c === 'G' || c === 'C').length;
  const gc = s => 100 * gcCount(s) / s.length;
  const tm = s => 64.9 + 41 * (gcCount(s) - 16.4) / s.length; // basic GC formula, no salt correction

  function lcs(a, b) { // longest common substring length
    let best = 0, prev = new Array(b.length + 1).fill(0);
    for (let i = 1; i <= a.length; i++) {
      const cur = [0];
      for (let j = 1; j <= b.length; j++) {
        cur[j] = a[i - 1] === b[j - 1] ? prev[j - 1] + 1 : 0;
        if (cur[j] > best) best = cur[j];
      }
      prev = cur;
    }
    return best;
  }
  function hairpin(s) { // longest stem with a loop of at least 3 bases
    let best = 0;
    for (let k = 3; k <= s.length; k++) {
      let found = false;
      for (let i = 0; i + k <= s.length && !found; i++) {
        const st = rc(s.substr(i, k));
        for (let j = i + k + 3; j + k <= s.length; j++) if (s.substr(j, k) === st) { found = true; break; }
      }
      if (found) best = k; else break;
    }
    return best;
  }
  function evalPrimer(s) {
    const t = tm(s), g = gc(s), h = hairpin(s), d = lcs(s, rc(s));
    const checks = { tm: t >= 55 && t <= 65, gc: g >= 40 && g <= 60, hairpin: h <= 4, dimer: d <= 4 };
    const pen = Math.abs(t - 60) / 5 + Math.abs(g - 50) / 10 + Math.max(0, h - 4) * 2 + Math.max(0, d - 4) * 2;
    return { seq: s, len: s.length, tm: t, gc: g, hairpin: h, dimer: d, checks, ok: Object.values(checks).every(Boolean), pen };
  }
  function pickPrimers(seq, start, end) {
    const region = seq.slice(start - 1, end);
    if (region.length < 60) return { error: 'Region is too short. Use at least 60 bases between start and end.' };
    const best = cands => cands.map(c => ({ ...evalPrimer(c.s), off: c.off })).sort((a, b) => a.pen + a.off / 50 - b.pen - b.off / 50)[0];
    const fc = [], rcnd = [];
    for (let off = 0; off <= 30; off++) for (let L = 18; L <= 26; L++) {
      fc.push({ s: region.substr(off, L), off });
      rcnd.push({ s: rc(region.slice(region.length - off - L, region.length - off)), off });
    }
    const fwd = best(fc), rev = best(rcnd);
    return { fwd, rev, product: region.length - fwd.off - rev.off, deltaTm: Math.abs(fwd.tm - rev.tm), cross: lcs(fwd.seq, rc(rev.seq)) };
  }

  function sites(seq, name) {
    const [site, cut] = ENZ[name], out = [];
    let i = seq.indexOf(site);
    while (i >= 0) { out.push(i + cut); i = seq.indexOf(site, i + 1); }
    return out;
  }
  function digest(seq, names) {
    let cuts = [];
    names.forEach(n => cuts.push(...sites(seq, n)));
    cuts = [...new Set(cuts)].sort((a, b) => a - b);
    const fragments = []; let p = 0;
    cuts.forEach(c => { fragments.push(c - p); p = c; });
    fragments.push(seq.length - p);
    return { cuts, fragments };
  }

  const aa = c => AA[B.indexOf(c[0]) * 16 + B.indexOf(c[1]) * 4 + B.indexOf(c[2])];
  const protein = s => { let p = ''; for (let i = 0; i + 3 <= s.length; i += 3) p += aa(s.substr(i, 3)); return p; };
  function findCds(seq) {
    const s = seq.indexOf('ATG');
    if (s < 0) return null;
    let e = s, stop = false;
    for (; e + 3 <= seq.length; e += 3) if (aa(seq.substr(e, 3)) === '*') { e += 3; stop = true; break; }
    return { start: s, seq: seq.slice(s, e), stop };
  }
  function classify(cds, pos, base) {
    const i = pos - 1;
    if (i < 0 || i >= cds.length || cds[i] === base) return null;
    const ci = Math.floor(i / 3), old = cds.substr(ci * 3, 3);
    const nw = old.slice(0, i - ci * 3) + base + old.slice(i - ci * 3 + 1);
    const a = aa(old), b = aa(nw);
    const type = a === b ? 'silent' : b === '*' ? 'nonsense' : a === '*' ? 'stop-loss' : 'missense';
    return { codon: ci + 1, old, nw, from: a, to: b, type };
  }
  function scanAll(cds) {
    const n = { silent: 0, missense: 0, nonsense: 0, 'stop-loss': 0, total: 0 };
    for (let p = 1; p <= cds.length; p++) for (const b of 'ACGT') {
      const r = classify(cds, p, b);
      if (r) { n[r.type]++; n.total++; }
    }
    return n;
  }

  function selfTest() {
    const eq = (a, b) => JSON.stringify(a) === JSON.stringify(b);
    const ex = digest(EXAMPLE, Object.keys(ENZ)).fragments;
    const eco = digest('A'.repeat(399) + 'GAATTC' + 'A'.repeat(595), ['EcoRI']).fragments;
    const t = [
      ['Cleaning keeps only A, C, G, T', clean('>x\nacgt nnA1') === 'ACGTA'],
      ['Reverse complement of ATGC is GCAT', rc('ATGC') === 'GCAT'],
      ['GC% of GGCCAATT is 50', gc('GGCCAATT') === 50],
      ['Tm of a 20-mer with 10 G/C is 51.78 C', Math.abs(tm('GCGCGCGCGCATATATATAT') - 51.78) < 0.01],
      ['EcoRI at base 400 gives 400 and 600 bp', eq(eco, [400, 600])],
      ['No enzyme site gives one uncut fragment', eq(digest('A'.repeat(500), ['EcoRI']).fragments, [500])],
      ['Example DNA digest gives 401, 240, 180, 179 bp', eq(ex, [401, 240, 180, 179])],
      ['Fragments add up to the DNA length', ex.reduce((a, b) => a + b, 0) === EXAMPLE.length],
      ['ATGGCCTAA translates to MA*', protein('ATGGCCTAA') === 'MA*'],
      ['GCC to GCT is silent, GCC to GAC is missense', classify('ATGGCCTAA', 6, 'T').type === 'silent' && classify('ATGGCCTAA', 5, 'A').type === 'missense'],
      ['TAC to TAA is nonsense', classify('ATGTACTAA', 6, 'A').type === 'nonsense']
    ];
    return t.map(([name, pass]) => ({ name, pass }));
  }

  const api = { ENZ, EXAMPLE, clean, rc, gc, tm, evalPrimer, pickPrimers, digest, sites, findCds, protein, classify, scanAll, selfTest };
  if (typeof module !== 'undefined') module.exports = api; else root.Bench = api;
})(typeof window !== 'undefined' ? window : globalThis);
