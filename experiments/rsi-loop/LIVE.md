# Measurement feedback for the C40 sirolimus analogue panel

The live experiment asks which registered analogue best preserves the mTORC2-associated signal relative to sirolimus at comparable mTORC1 inhibition and acceptable cell viability in matched older donor fibroblasts. Each result must come from a verified experimental record. The endpoint supports compound prioritisation. Lifespan, clinical benefit and cell rejuvenation require their own measurements.

## Run and receive results

Python 3.9+ with the standard library. Run these commands in the `rsi-loop` directory. The first command opens or creates the database, reads any new input and exports the current work orders. The second monitors the inbox in the foreground and prints only changed status.

```sh
python live_step.py --state-dir live --source-root live/sources
python live_step.py --state-dir live --source-root live/sources --watch 60
```

- `live/work_orders.csv` contains the current round’s requests, registered stereochemical identifiers, known donor counts and required panel. The first two IDs are `vicinal_cis_at` (WCHYOJHTZRQYAI-NBLQZIPESA-N) and `vicinal_trans_at` (WCHYOJHTZRQYAI-CCTVEUAWSA-N). Their keys come from the previous full-scaffold geometry lock. Neither a structure nor a calculation establishes synthesis, availability or potency.
- `live/incoming/` accepts completed CSV files. Stage each file elsewhere on the same filesystem, then rename it into the inbox so readers see the complete file. Every successful file is recorded by SHA-256. Local raw-source references resolve against `--source-root`; create that directory when placing source records. The software writes local files only. No assay is commissioned by this program.
- `live/status.json` reports independent candidate–donor pairs, the raw count including technical repeats, shared panel donors, open candidates and ingestion errors. `live/rounds.csv` records every proposal, candidate similarities, model scores and the frozen training data used for decisions. `live/live.sqlite` is the source of truth. The CSV and JSON views refresh by re-running the command. Keep a consistent snapshot of the database and associated source records for backup.
- An explicit single file can be imported without waiting for the next polling interval. A malformed file gives a nonzero one-shot exit status and leaves all its rows uncommitted. Poll mode continues after reporting the error. Place corrected content into the inbox and remove the rejected copy from the inbox to clear the error.
  
```sh
python live_step.py --state-dir live --source-root live/sources --measurements /path/to/completed.csv
python inbox.py --db live/live.sqlite evidence --out live/evidence.csv
```

## Required measurement columns

Copy the requested identifiers and context into one row for each *paired experimental result*. The same raw sample and source table cell must not be given a new donor or replicate identifier. Empty request templates, model predictions, published summaries without a matching sample and computer-generated activity estimates do not constitute measurements.

| Columns | Required meaning |
|---|---|
| `request_id,id` | Exact work order and registered compound. |
| `cohort,endpoint,unit,control,condition` | Exact requested assay identity. One context per import file. The condition version is a reference to a prespecified SOP. Before collecting samples, document the donor eligibility and stable pseudonymous IDs, sampling time, mTORC1 matching bounds, viability rules, measurement normalisation and exclusion criteria. |
| `measurement_id,donor_id,replicate_id` | Stable unique observation ID, independent donor and technical repeat. Each pair of candidate/control values belongs to the same donor and matching run. |
| `candidate_value,control_value` | Two finite measured numbers. Each arm uses its paired within-donor vehicle reference, where 100 represents vehicle. Values are for pAKT(S473)/total AKT. Comparable mTORC1 engagement and viability must be checked with separate assay readouts. Record the associated matching evidence, control-arm identity and exclusion information in the source. |
| `source_ref,source_locator` | Relative file path under the source root, a public HTTPS reference, or a DOI prefixed with `doi:`. Use a stable source plus a unique row, plate/well pair or sample index. Local files are hashed. Web or DOI references are retained for review and are not downloaded or authenticated. |
| `qc_status` | Set to `pass` only after the source and paired-QC checks are reviewed. Keep failed/unusable samples and their reasons in the raw experimental records. This interface accepts eligible feedback. |

The logger rejects a differing replay of any observation ID, a new ID for the same requested donor/replicate, or a reused locator for that request. It accepts identical retries directly against stored observation values. Donor identity, pairing, provenance and equivalence of assay conditions require verification by the data provider. New measurements on the same registered compound in another assay can be recorded in a distinct database.

## Decisions by round

1. Register eight compounds using their InChIKeys and matching 2,048-bit chiral Morgan fingerprints. Request the two locked stereoisomers against sirolimus under the fixed condition. The database stores a digest of both input files and the registered configuration.
2. Collect the first 18 common independent donors across **both** requests. Repeated reads within one donor are averaged. If more eligible complete donors arrive in the initial file batch, the program chooses 18 by stable donor-ID hash without looking at the readouts. It freezes this panel for the subsequent comparisons. The file arrival order can affect which donors have become available at the initial freeze. For prospective use, preregister a fixed donor roster with the laboratory. The round-three planning document obtains 18 from an assumed paired effect size of 0.8 and two primary comparisons. The required count can differ with the desired effect, variance and attrition.
3. Calculate each donor’s paired difference in percentage points, then weight donors equally. The next round’s first slot maximises the estimated difference among unmeasured candidates, using similarity-weighted averages of measured candidates. Weights are the fourth power of the Tanimoto similarity; the mean observed difference is the fallback if every weight is zero. The second slot favours the candidate least similar to those already measured or chosen. Stable IDs resolve ties. Late technical replicates are retained for audit; previously frozen round labels are kept in later ranking decisions.
4. Require the same fixed donors in every subsequent round. Record model inputs and all ranking scores. Repeat until all eight have been measured or continue waiting for missing observations. The eight-candidate catalogue with batch size two yields four rounds. A different catalogue, scoring protocol or donor threshold starts a separate state directory.
5. Treat the selection ranking as exploratory. It does not test superiority or adjust for adaptive selection. Confirm the selected observations against a preregistered endpoint on independently held-out donors, with effect sizes, confidence intervals and a multiple-comparison plan appropriate to that confirmatory study. Historical worm lifespan, mouse survival, docking scores and a cell transcriptomic age clock are separate endpoints.

## Ledger and verification

For a separate assay registry (or read-only exports on the live database), use the following interfaces. Use the live-step command above to run the C40 campaign. Creating requests manually on that campaign can mix workflows.

```sh
python inbox.py --db other.sqlite init --candidates data/unmeasured_candidates.csv
python inbox.py --db other.sqlite request --ids vicinal_cis_at --cohort COHORT --endpoint ENDPOINT --unit UNIT --control CONTROL --condition CONDITION
python inbox.py --db other.sqlite export-requests --out template.csv
python inbox.py --db other.sqlite ingest --csv completed.csv --source-root ./sources
python inbox.py --db other.sqlite labels --cohort COHORT --endpoint ENDPOINT --unit UNIT --control CONTROL --condition CONDITION --out summaries.csv
python inbox.py --db other.sqlite evidence --out raw-evidence.csv
python -m unittest -v test_live
```

The labels export uses each candidate's available donors in the exact context and reports their count; it does not impose the fixed live-campaign panel. Use the stored round training snapshots for the precise live policy inputs. Tests use temporary databases and clearly synthetic fixtures. They cover four rounds, matched donor gates, repeated measurements, forbidden overwrites and evidence-driven changes in selection.

## Optional GPT shadow ranking

Run the observer alongside the fixed work-order policy, on the machine holding the same live database. Pass an exact model ID supported by its authenticated Codex CLI. The example uses a shell variable containing that ID. A one-shot poll with no eligible round makes zero model requests.

```sh
python live_advisor.py --state-dir live --model "$AVAILABLE_MODEL"
python live_advisor.py --state-dir live --model "$AVAILABLE_MODEL" --watch 60
python -m unittest -v test_live test_live_advisor
```

**Trigger.** Only completed rounds with the campaign's fixed endpoint and configured shared-donor count can trigger advice for the next round. The first eligible prediction targets round 2, the last targets round 4. The next work order must still have zero recorded values at dispatch and at sealing. After a late start the observer skips already exposed cohorts. The observer can learn about data entry only through the ledger; withhold access to outside assay results until predictions are sealed.

**Payload.** The external model receives percentage-point differences averaged over donors, their shared count, anonymous candidate aliases, chiral fingerprint similarities, the assay objective, and aggregate scores from previous sealed shadow predictions. It returns an ordered prediction and expected mean difference for every remaining candidate, with a short rationale. The prompt excludes donor identifiers, raw readings, source files, registry names, chemical structures, and current work-order identity. The model runs with explicit model selection in a temporary working directory, ephemeral and read-only, user config ignored, shell tools and web search disabled. The CLI must display the requested model in its runtime banner; missing or different model identification invalidates the reply. This checks the CLI-reported model, not a server-side attestation.

**Sealing and budget.** The observer opens `live.sqlite` read-only and records its own ledger in `live/shadow.sqlite`. It reserves no more than three dispatches for the campaign and at most one per target round. A failed call or process crash after reservation consumes that round's slot, preventing duplicate paid requests and retrospective revisions. Stored `attempt`, `outcome`, and `score` rows preserve model, anonymous input, prompt hash, returned forecast, timestamps and later assessment. The program never updates a prior sealed forecast. A successful poll can yield a status of `sealed`, `late_excluded`, or a recorded failure class; an unresolved reservation indicates an interrupted call. The live fixed policy continues to issue its own requests.

**Scoring.** After the predicted round closes, evaluate both methods on precisely the candidates selected by the fixed policy in that round. Report mean absolute error in percentage points and pairwise concordance; exclude ties in observed effects, and count ties in predicted effects as one half. In a two-candidate round there is at most one ordered pair. Predictions for untested candidates that round have no score. Selection by the fixed policy and reuse of the fixed donor panel limit generalisation. These scores test forecasts of the cell assay and confer no statistical evidence of clinical superiority. Watch mode exits after the live catalogue is exhausted.

Inspect sealed tickets locally without triggering the observer:

```sh
python -c "import sqlite3; c=sqlite3.connect('file:live/shadow.sqlite?mode=ro',uri=True); print(c.execute('SELECT target_round,status,returned_model,reply FROM outcome ORDER BY target_round').fetchall()); c.close()"
```

