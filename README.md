# Virtual Molecular Biology Bench

A lab bench in your browser. Paste any DNA sequence and:

1. **Design PCR primers** and check Tm, GC%, hairpins and primer-dimers.
2. **Cut the DNA with restriction enzymes** (EcoRI, BamHI, HindIII, XhoI, SalI, PstI, SmaI, NotI) and see a virtual gel.
3. **Check a mutation** and see if it is silent, missense or nonsense. Or classify every single-base change in the gene at once.

Built by Team NASC for HackNorth: Polar Edition (Open Innovation, Track 5).
Team: Deepak M, Rohini Shree M, Sandhya S, Dharanya ST.

## Run it

No install, no server, no build step.

```bash
git clone <your-repo-url>
cd <your-repo>
# just open index.html, or serve it:
python3 -m http.server 8000   # then open http://localhost:8000
```

## Samples

- **Sample menu** in the page: built-in synthetic 1000 bp example, the same example in FASTA format, and two bad-input tests.
- **Import file**: load your own `.fasta`, `.fa`, `.fna`, `.txt` or `.seq` file. It is read in the browser and never uploaded.
- **Real sequences:** NCBI Nucleotide (https://www.ncbi.nlm.nih.gov/nucleotide/). Open an entry, then Send to > File > FASTA. Use linear DNA up to 50,000 bases, one record per file, and no human or patient data. Note the accession number under Data below if you use one.

## Test it

```bash
node -e "console.log(require('./bench.js').selfTest())"
```

The same 11 known-answer checks also run in the page (open "Self-test" at the bottom). Example: EcoRI at base 400 must give 400 and 600 bp fragments.

## Deploy on Vercel

1. Push this folder to a **public** GitHub repository.
2. Go to vercel.com, choose **Add New > Project**, and import the repository.
3. Framework preset: **Other**. Leave build command and output directory empty. Click **Deploy**.

## How it works

| Task | Method |
|---|---|
| Primers | Scans 18 to 26 base primers, within 30 bases of each region edge. Scores Tm (basic GC formula, no salt correction), GC%, hairpin stem and self-dimer run. Rules: Tm 55 to 65 C, GC 40 to 60%, stem and dimer run up to 4. |
| Digest | Finds each enzyme site, cuts on the top strand, and draws fragments on a log-size gel. |
| Mutation | Reads from the first ATG to a stop codon, changes one base, compares amino acids with the standard codon table. |

Files: `index.html` (page), `bench.js` (all logic, rule-based, no ML).

## Data, licences and AI use

- **No external dataset.** The example DNA is synthetic (random bases with three planted enzyme sites and a 216-base gene). The codon table and enzyme sites are standard published ones.
- **No real personal data. Nothing is stored or sent anywhere.** There is no server, account or database.
- **Fonts:** Public Sans and JetBrains Mono (open licence, loaded from Google Fonts, with system fallbacks).
- **ML models:** none.
- **AI assistant:** the code was written with Claude (Anthropic). The team chose the idea, tested the tool and checked the biology.

## Limits

- Screening tool for learning and planning. Confirm primers and cuts in the lab.
- Tm has no salt correction, and the self-tests check known answers only. Next: nearest-neighbour Tm and a comparison with Primer3 and NEBcutter.
- Linear DNA only. Cuts are on the top strand.
