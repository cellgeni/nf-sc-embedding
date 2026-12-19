{% comment %}
The PBMC pair's figures and scores for some runs, from _data/pbmc_pair.json (written by
_scripts/pbmc_pair/collect_figures.py).
  runs:      comma-separated run names, e.g. "pca,pca_harmony"
  reference: the run the kNN agreement column compares with (default: the first of runs)
{% endcomment %}
{%- assign data = site.data.pbmc_pair -%}
{%- assign runs = include.runs | split: "," -%}
{%- assign reference = include.reference | default: runs[0] -%}
{%- if data %}
{% for run in runs %}{% assign r = data.runs[run] %}
**`{{ run }}`** ({{ r.steps }})

![PBMC pair, run {{ run }}, coloured by sample]({{ r.figures.sample | relative_url }}){: width="49%" }
![PBMC pair, run {{ run }}, coloured by CellTypist label]({{ r.figures.celltype | relative_url }}){: width="49%" }
{% endfor %}
{{ data.n_obs }} cells, {{ data.n_batches }} samples, {{ data.n_labels }} CellTypist labels. scib-metrics' aggregates
(unscaled) and the kNN agreement with `{{ reference }}`:

| Run | Engine | Bio conservation | Batch correction | Total | PCR comparison | iLISI | kNN agreement with `{{ reference }}` |
|---|---|---|---|---|---|---|---|
{% for run in runs %}{% assign r = data.runs[run] %}{% assign s = r.scib %}| `{{ run }}` | {{ r.device | upcase }} | {{ s["Bio conservation"] }} | {{ s["Batch correction"] }} | {{ s["Total"] }} | {{ s["PCR comparison"] }} | {{ s["iLISI"] }} | {{ data.agreement[run][reference] }} |
{% endfor %}
{% else %}
*The PBMC pair's figures come from `docs/_scripts/pbmc_pair/run.sh`, which has not been run for this build.*
{% endif -%}
