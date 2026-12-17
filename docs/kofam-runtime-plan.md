# Runtime KOfam annotation

Status: implemented. This document records the design and its rationale.

## Goal and scope

Assign KEGG Orthologs (KOs) to CDSs by searching KOfam HMMs while Bakta runs,
instead of relying only on the KOs stored per UniRef90 cluster in `bakta.db`.
Hits that narrowly miss their KEGG threshold are rescued with the rule used by
`anvi-run-kegg-kofams`.

- Opt-in through `--kofam <dir>`. Without it, output does not change.
- Works with existing full and light databases. No schema change or rebuild.
- KO assignment is the main output. Existing gene symbols and products are never
  changed; only CDSs that would be a `hypothetical protein` are named by a KO.
- Intended mainly for genomes that are poorly covered by the Bakta database.
- Out of scope: KEGG modules, BRITE, anvi'o's contigs-db storage and worker
  processes, KOs without a KEGG threshold (anvi'o also skips these by default),
  and sORFs.

## Why a runtime search is worthwhile

Measured on the *E. coli* O157 fixture (`test/data/GCF_000008865.2.fna.gz`,
5,388 CDSs) with a local KOfam copy dated November 2024:

| Policy | CDSs with a KO |
|---|---|
| Database-build filter (`full` score type only, F-measure >= 0.77) | 2,078 (39%) |
| All prokaryotic KOs at their KEGG threshold (prototype) | 3,593 (67%) |
| Same, plus anvi'o rescue (prototype) | 3,719 (69%) |
| **Implemented: all KOs with a threshold, plus rescue** | **3,726 (69%)** |

The first row applies the database-build filter directly to the CDSs. It does
not measure the KOs that a production database would transfer.

Most of the gain comes from including `domain`-scored KOs, which
`db-scripts/buid-db.sh` removes with `grep full`. The rescue adds 126 CDSs.

Searching all KOs takes just under 3 minutes on 8 threads and peaks at about
2.4 GB of memory.

## Assignment rule

Reference: `_parse_hits` and `_apply_heuristic` in anvi'o's
[`annotate.py`](https://github.com/merenlab/anvio/blob/0539100089adc890f3e12c0521e8c69e5786d6b1/anvio/metabolism/annotate.py).

For each hit, the KO's `score_type` selects which values are compared:

| `score_type` | Score | E-value |
|---|---|---|
| `full` | `hit.score` | `hit.evalue` |
| `domain` | `hit.best_domain.score` | `hit.best_domain.i_evalue` |

**Pass 1, threshold.** Keep every hit with `score >= threshold`. A CDS can
receive several KOs (242 CDSs did in the benchmark).

**Pass 2, rescue.** Only for CDSs that received nothing in pass 1:

1. Collect hits with `evalue <= 1e-5` and `score > 0.75 * threshold`.
2. If they all point to the same KO, assign that KO.
3. If they point to different KOs, assign nothing (71 CDSs in the benchmark).

Details that must be preserved:

- Pass 1 uses `>=`; the rescue score test is a strict `>`.
- Pass 1 has no E-value filter. Do not apply `bc.MIN_HMM_EVALUE` (1e-6): it
  would drop 5 valid assignments in the benchmark.
- Keep HMMER's default reporting cutoff (E = 10). Do not use `bit_cutoffs`:
  it would hide the sub-threshold hits that the rescue needs.
- Use `i_evalue`, not `c_evalue`. It matches the best-domain E-value in the
  `hmmsearch` table that anvi'o parses.
- Round scores to one decimal before comparing, as in that table.

Checked against anvi'o: `_parse_hits` and `_apply_heuristic` from the commit
above, applied to an `hmmsearch` 3.3.2 table of the O157 proteins, gave exactly
the same 3,980 KO assignments (3,854 at threshold, 126 rescued).

## KOfam data

`bakta_db kofam --output <dir>` creates `<dir>/kofam`:

1. Downloads `ko_list.gz` and `profiles.tar.gz` (1.6 GB) from
   `https://www.genome.jp/ftp/db/kofam/` into a temporary directory.
2. Keeps every KO that has a KEGG threshold, including eukaryotic and viral
   KOs. There is no F-measure or score-type filter.
3. Writes the files below and moves the finished directory into place. An
   incomplete download is detected and leaves nothing behind.

| File | Content |
|---|---|
| `kofam.h3m` | HMMs in binary format (about 2.9 GB) |
| `kofam.tsv` | KO, threshold, score type, definition without EC, EC numbers |
| `version.json` | Download date, model count, URL, MD5s |

The directory stays separate from the Bakta database. KEGG holds copyright over
the KO definitions and restricts commercial use, so users download the data
themselves and it is not added to the Zenodo archives.

## Integration with Bakta

### Data flow

1. `bakta/kofam.py` searches all CDSs after annotations are combined and
   pseudogenes detected, and before hypotheticals are analyzed. A KO name
   therefore cannot hide a pseudogene candidate.
2. Assigned KOs are stored in `cds['kofam']`, best score first, with definition,
   ECs, method (`threshold` or `rescue`), score type, score, threshold, E-value,
   and coverages.
3. KOs and ECs are added to the DbXrefs as `KEGG:K00001` and `EC:1.1.1.1`.
4. If the CDS is hypothetical, its best-scoring informative KO provides the
   product. The definition passes through Bakta's usual product revision.

KOs do not enter `cds['expert']`: the top expert hit always overrides the
IPS/PSC product, which would replace existing names.

### Rules

- **Uninformative definitions.** KOs defined only as "uncharacterized protein"
  add xrefs but do not name a CDS.
- **Precomputed KOs.** With `--kofam`, KOs from the pre-annotated PSC are removed
  from the CDS DbXrefs, so that a CDS cannot carry KOs from two KOfam releases
  and two filters. They stay in the JSON under `psc.kegg_orthology_id`. KOs from
  expert hits, such as user proteins, are kept. sORFs are not searched and keep
  their precomputed KOs.
- **Inference TSV.** A CDS named by a KO reports the KOfam score, E-value,
  coverages, and `KEGG:K…` accession.

### Outputs

- `<prefix>.kofam.tsv`: one row per assignment, including method, score,
  threshold, and whether the KO names the product. `bakta_io` recreates it.
- `bakta_proteins` adds a `KEGG` column to its TSV when `--kofam` is used.
- The JSON stores the KOfam version under `version.kofam`.

## Validation

- `test/test_kofam.py` covers the assignment rule and its boundary values, the
  data build, naming, precomputed KOs, the inference TSV, and complete runs of
  `bakta` (full and light database), `bakta_io`, and `bakta_proteins`. Its HMMs
  are built from fixture proteins, so no KEGG data is committed.
- Without `--kofam`, O157 output files match the previous version except for
  timestamps.

Remaining:

1. Run with a production database to review named CDSs; the test database leaves
   almost every CDS hypothetical.
2. Run on an archaeal genome and on a poorly characterized genome or MAG.
