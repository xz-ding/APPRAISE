# Rank your binders against one receptor

Open the notebook and run **Start APPRAISE**. Paste or upload your sequences, select a compute provider, and click **Preview run**. Review the workload, time and billing estimate, then click **Rank binders**. The same run monitors predictions, measures the structures and displays the results. [Open Colab-APPRAISE](https://colab.research.google.com/github/xz-ding/APPRAISE/blob/main/Colab_APPRAISE.ipynb)

## Sequences

Paste the amino-acid sequence of the exact receptor construct or upload one named FASTA record. For binders, upload or paste a multi-FASTA with one record per candidate, or a CSV with the columns `name,sequence`. Original APPRAISE candidate CSV headers `peptide_name,peptide_seq` work too. Use unique names and one-letter standard amino-acid codes. A single candidate receives an individual APPRAISE score. Two or more candidates receive a competitive ranking.

To try the workflow first, choose **Load an example** beneath the uploads. The two-nanobody starter and six-nanobody paper benchmark fill in the sequences and scoring settings. Leave **Published data (CPU)** selected, click **Preview run**, then **Rank binders**. You can also choose a folding provider to predict fresh structures. **My own sequences** restores your previous inputs and settings. [Example data and expected ranks](nanobody-runner.md)

The **Receptor scoring** menu in **Advanced settings and saved projects** offers the following options. The three numbered options use the corresponding APPRAISE scoring functions from the paper. [APPRAISE paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11184338/)

| Option | Terms in the score | What you supply |
|---|---|---|
| Sequence only (default) | Energetic contacts and clashes plus pocket depth | Receptor sequence. APPRAISE fits the minor radius from the modeled receptor Cα coordinates. |
| Scoring v1.0 (ΔB₀) | Energetic contacts and clashes | Receptor sequence |
| Scoring v1.1 (ΔB₁) | Scoring v1.0 plus the binding angle | Receptor sequence and membrane anchor |
| Scoring v1.2 (ΔB₂) | Scoring v1.1 plus pocket depth | Receptor sequence, membrane anchor, maximum dimension, axial ratio and minor radius |

The sequence-only option estimates the minor radius of a uniform ellipsoid as the square root of five times the smallest eigenvalue of the receptor Cα population covariance.

For a multichain construct, enable **Allow physical chains** in Advanced and use a colon between each chain within that record. Each binder record still denotes one candidate. Folding and confidence reporting use the separate physical chains. Geometric scoring treats each binder and the receptor as separate groups. For a multichain receptor, enter a numbered anchor using the order and lengths of the chains in your record, beginning at 1.

## Preview compute

Fresh predictions start at seed **42**. To use a different starting seed, set **Starting seed** in Advanced, pass `seed=` to `RunConfig`, or use the CLI `--seed` option. Resuming a project reuses its recorded settings.

The form is designed for 1–50 binders. Each distinct pair is modeled in both orders with five predictions per order by default. Two binders need 10 predictions, 10 need 450, and 50 need 12,250. The preview shows the exact count for your settings. For more than 10 binders, we strongly recommend parallel **JapanFold ESMFold2-Fast** for speed. On a single Colab GPU, speed depends on the hardware and input. ESMFold2-Fast is experimental for ranking accuracy. It finished the published six-binder comparison with the weakest experimental binder fifth. [Validation record](implementation-status.md#japanfold-benchmark-and-ranking)

For stability on longer runs, choose JapanFold or a paid Colab plan. Google charges for paid Colab compute and assigns available GPUs. A free GPU can work for shorter jobs. JapanFold bills the API-key owner's account for its workers. The JapanFold option runs from a Colab CPU runtime. [Colab plans](https://colab.research.google.com/signup) · [Google's availability and usage FAQ](https://research.google.com/colaboratory/faq.html#resource-limits) · [JapanFold model limits and costs](https://japanfold.aiand.com/docs/models-and-limits/)

<details>
<summary>How to set up a JapanFold API key in Colab</summary>

1. Open the JapanFold account page. Sign in with your email and the six-digit code. Your first sign-in creates an account. [JapanFold account and API keys](https://japanfold.aiand.com/account/token)
2. Copy the API key when JapanFold displays it. Returning users can create and name a new key on the same page. JapanFold displays each new key once. [JapanFold authentication guide](https://japanfold.aiand.com/docs/authentication/)
3. In Colab’s left sidebar, open **Secrets** (the key icon) and select **Add new secret**. Set **Name** to `JAPANFOLD_API_KEY` and paste the key into **Value**.
4. Turn on **Notebook access** for that entry. Back in APPRAISE, select **JapanFold (paid)**, set a parallel job limit and USD spending cap, and click **Preview run**.

</details>

| Colab GPU | When to choose it | Illustrative CU/hour | Estimated time for 10 AF2 models | Estimated compute units |
|---|---|---:|---:|---:|
| T4, 15 GiB | Short complexes comparable to the measured 554-residue case | 1.07 | 48–105 min | 0.85–1.87 |
| L4, 22.5 GiB | More GPU memory for a larger complex | 1.54 | 48–105 min | 1.22–2.70 |
| A100, 40 GiB | Long complexes or a job that exceeds L4 memory | 5.30 | 48–105 min | 4.20–9.28 |

These are planning estimates. The timing uses the observed T4 medians of 5.0 minutes per AlphaFold2 structure and 5.7 minutes per local ESMFold2-Fast structure, plus setup and a runtime allowance. Above 554 residues the preview adds a quadratic length allowance. L4 and A100 use the same T4-based time allowance until measured on those GPUs. The CU/hour examples are published observations from individual assignments. Check the live rate in Colab **Resources**. Hardware, queueing, session lifetime, MSA service load and protein length can change elapsed time. [APPRAISE T4 measurements](implementation-state.json) · [Observed Colab CU/hour rates](https://github.com/jouyang4/AgenticColab#readme)

For JapanFold, set a USD cap and a maximum number of parallel jobs. The preview multiplies JapanFold's recent 90th-percentile cost per prediction by your model count. Its time estimate uses the provider's rate, available parallel reservations, and a queue and scoring allowance. For example, a measured 10-model, 554-residue run with two parallel jobs took 198 seconds after launch. JapanFold estimated **$0.019000** and charged **$0.012311** against a **$0.25** cap. Your preview uses the current catalog, and the final amount comes from settled receipts. Add your API key in Colab Secrets as `JAPANFOLD_API_KEY` and grant this notebook access. [Measured run](implementation-status.md#direct-japanfold-support-in-appraise-150) · [JapanFold authentication](https://japanfold.aiand.com/docs/authentication/)

For longer runs, choose **Save resumable project in Google Drive** at preview. A connected runner refreshes JapanFold pricing hourly and continues automatically under the same cap. The notebook records accepted jobs, structures, charge receipts and scoring progress. After a disconnect, open the notebook, enter the saved project path in **Advanced → Resume project** and preview. Use the same JapanFold account. Reopening the same project retrieves work already submitted.

## Read the results

- **Ranked table and comparison coverage.** Check each binder's observed and planned opponents and the number of competitive models. A one-binder assessment shows the individual score and zero opponents.
- **Score matrix.** Both axes follow rank order. Blue means the row binder has positive mean ΔB against the column binder, red means negative, and gray marks a missing matchup. The symmetric color scale is centered on zero. The matrix CSV retains the numerical values.
- **Follow-up CSV.** Select binders in the results and download their names, original sequences, ranks, scores and comparison counts. You can also download the entire ranking and matrix.
- **Per-model confidence.** Open the detailed competition results for each physical chain's role, mean Cα pLDDT (0–100), native chain pTM (0–1), and native chain-to-rest ipTM (0–1), where supplied. The binder-to-receptor pair ipTM has its own column. For multichain receptors it averages directed scores to each receptor chain. Individual chain-pair values are downloadable. Global complex pTM and ipTM have their own columns.
- **Whole-complex statistics.** Each distinct-pair model contributes once to the mean Cα pLDDT and native complex pTM and ipTM, including tied models. Each value lists the number of models supplying it.
- **Winner and loser statistics.** In each non-self competitive model the binder with the higher individual APPRAISE B score wins. Each decisive model contributes once to each outcome. The summary gives mean pLDDT, pTM, chain-to-rest ipTM and binder–receptor pair ipTM, with the number of available and eligible models for every mean. Ties and singleton models have no winner or loser. For a multichain binder, pLDDT is residue-weighted and the TM metrics are averaged across the binder's physical chains. An incomplete group contributes no value for that metric.

Local ESMFold2 can supply both chain-to-rest and directional pair ipTM. JapanFold's observed ESMFold2 output supplies chain pTM and directional chain-pair ipTM. ColabFold's extra-pTM output supplies per-chain pTM and a symmetric interface ipTM. When an engine omits a metric the table shows it as unavailable and the CSV leaves it blank. A structure file with native pLDDT can be scored without a TM sidecar. For external files, place a native confidence dictionary next to the model as `<model stem>.confidence.json`. Matching ColabFold scores files are also recognized. [AlphaFold confidence definitions](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md) · [ColabFold extra metrics](https://github.com/sokrypton/ColabFold/blob/84c27d9cc500489fd9b97545d2325b9d00f251d5/colabfold/alphafold/extra_ptm.py)

## Use the same runner from Python

Install `appraise[structures]`. Write a binder CSV with `peptide_name,peptide_seq` columns and a one-row receptor CSV with `receptor_name,receptor_seq,scoring_mode` (use `soluble` for sequence-only scoring). Supply your key through the environment or pass `japanfold_api_key` to `run`.

```python
from appraise.runner import RunConfig, preflight, run

config = RunConfig(
    example="custom", engine="japanfold", candidates_csv="binders.csv",
    receptor_csv="receptor.csv", output_dir="my-ranking",
    japanfold_model="esmfold2-fast", japanfold_max_parallel_jobs=2,
    japanfold_max_spend_usd="0.50",
)
print(preflight(config)["japanfold"])
result = run(config)
print(result["status"], result["paths"])
```

The command-line equivalent supports `--preview` before submission and `python -m appraise resume --run-dir my-ranking` for recovery. [CLI and saved-structure options](nanobody-runner.md#run-your-own-pairwise-panel)
