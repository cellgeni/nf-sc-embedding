{% comment %}
PBMC10K figures and numbers of some runs, from _data/pbmc10k.json (written by _scripts/pbmc10k/collect_figures.py).
  modality: gex, atac or multiome (the runs of a multiome route)
  runs:     comma-separated run names, e.g. "lsi,lsi_drop_first"
  compare:  true to show the modality's comparison figure (every run side by side) instead of each run's figure
{% endcomment %}
{%- assign data = site.data.pbmc10k[include.modality] -%}
{%- assign runs = include.runs | split: "," -%}
{%- if data %}
{% if include.compare %}
![PBMC10K {{ include.modality }} runs side by side, coloured by CellTypist label]({{ '/assets/pbmc10k/' | append: include.modality | append: '.compare.png' | relative_url }})
{% else %}{% for run in runs %}
![PBMC10K, run {{ run }}, coloured by CellTypist label]({{ data[run].figure | relative_url }})
{% endfor %}{% endif %}
| Run | Components | Cells | Device | Step runtime |
|---|---|---|---|---|
{% for run in runs %}{% assign r = data[run] %}| `{{ run }}` | {{ r.n_dims }} | {{ r.n_obs }} | {{ r.device | upcase }} | {{ r.runtime_s }} s |
{% endfor %}
{% else %}
*The PBMC10K figures come from `docs/_scripts/pbmc10k/run.sh`, which has not been run for this build.*
{% endif -%}
