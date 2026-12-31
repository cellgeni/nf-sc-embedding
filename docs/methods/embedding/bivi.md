---
title: biVI
parent: Embedding
grand_parent: Methods
nav_order: 7
---

# biVI
{: .no_toc }

biVI is scVI for two counts per gene: the unspliced (nascent) and the spliced (mature) molecules of every gene in
every cell. Its decoder gives each gene's pair of counts a joint distribution from a model of transcription, splicing
and degradation (bursty, extrinsic or constitutive), so the model's means can be read as rates. Its latent means are
an embedding, like scVI's, of data that also says how far along each gene's molecules are.

1. TOC
{:toc}

## At a glance

| Route | `gex:bivi` |
|---|---|
| Input | the unspliced and spliced counts (`--unspliced_key`, `--spliced_key`, whole numbers) of the run's genes: by default the highly variable genes `gex:pca` selects |
| CPU | biVI 0.1.1 (the bivi package, cellgeni/biVI: pachterlab/CGCCP_2023's code at 8e4b6c9) on scvi-tools 1.5, with PyTorch |
| GPU | the same, on CUDA (the default: `auto`) |
| Output | `X_<run>`, cells × `bivi_n_latent`; the trained model in `models/tasks/<task>/` |
| Deterministic | on the same hardware and software, given the seed |

## How it works

For cell $$n$$ and gene $$g$$, with unspliced count $$u_{ng}$$, spliced count $$s_{ng}$$, batch $$b_n$$ and library
size $$\ell_n$$ (the cell's total of both):

1. **Latent variable:** $$z_n \sim \mathcal{N}(0, I)$$, of dimension `n_latent`.
2. **Decoder:** a neural network $$f$$ gives each of the $$2G$$ counts its share of the cell's molecules,
   $$\rho_n = \operatorname{softmax}(f(z_n, b_n))$$, and the means are $$\mu^u_{ng} = \ell_n \rho_{n,g}$$ and
   $$\mu^s_{ng} = \ell_n \rho_{n,G+g}$$.
3. **One shape per gene:** a parameter $$\theta_g$$, learned like scVI's dispersion, is shared by the gene's two
   counts.
4. **Counts:** the pair $$(u_{ng}, s_{ng})$$ has a joint distribution, the mode's (`bivi_mode`):
   - **constitutive** (biVI's `Poisson`): the gene is transcribed at a constant rate; $$u$$ and $$s$$ are independent
     Poisson counts of means $$\mu^u$$ and $$\mu^s$$, and $$\theta_g$$ is not used.
   - **extrinsic** (`NBcorr`): the rate is constant in each cell but varies between cells, as a gamma variable of shape
     $$\theta_g$$. The pair is then a bivariate negative binomial,

     $$p(u, s) = \frac{\Gamma(u + s + \theta)}{\Gamma(\theta)\, u!\, s!}
       \left(\frac{\theta}{\theta + \mu^u + \mu^s}\right)^{\theta}
       \left(\frac{\mu^u}{\theta + \mu^u + \mu^s}\right)^{u}
       \left(\frac{\mu^s}{\theta + \mu^u + \mu^s}\right)^{s},$$

     whose two counts are correlated through the shared rate.
   - **bursty** (`Bursty`, the default): the gene is transcribed in bursts of geometrically distributed size, with
     mean $$B$$; each nascent molecule is spliced at rate $$\beta$$ and each mature one degraded at rate $$\gamma$$, both
     relative to the burst frequency. biVI sets $$\beta_g = 1/\theta_g$$, $$B_{ng} = \mu^u_{ng} \beta_g$$ and
     $$\gamma_{ng} = B_{ng} / \mu^s_{ng}$$. The unspliced count is then a negative binomial of mean $$\mu^u$$ and shape
     $$\theta_g$$; the spliced count given it has no closed form, and biVI evaluates it with a small neural network
     trained on the exact distribution, which it ships (`nnNB`).
5. **Inference:** as in [scVI](scvi.md), an encoder gives $$q(z_n \mid u_n, s_n, b_n)$$ and training maximises the
   evidence lower bound by stochastic gradient descent on minibatches of cells.

The embedding is the posterior mean of $$z_n$$. The three modes differ only in the likelihood: the encoder and the
decoder are the same networks, so their embeddings differ by what each likelihood makes the decoder explain. The
constitutive model has the least noise of the three (Poisson); the extrinsic and bursty models allow overdispersion,
through $$\theta_g$$.

## In the pipeline

```yaml
- route: gex:scvi
- route: gex:bivi                   # log1pnorm > hvg > bivi: the genes scVI reads, bursty
- route: gex:bivi
  name: bivi_modes
  bivi_mode: [extrinsic, constitutive]   # a grid: bivi_modes-01, bivi_modes-02
```

- **What it reads:** the unspliced and spliced counts in the genes of the matrix the step before it wrote, as scVI
  does: at its defaults it shares `gex:pca`'s `log1pnorm` and `hvg` tasks, which select on `X`. The model's input is
  the cells × 2G matrix of the unspliced counts then the spliced ones (var names `<gene>_unspliced` and
  `<gene>_spliced`).
- **Where the counts are:** `--spliced_key` (default `layers/spliced`) and `--unspliced_key` (default
  `layers/unspliced`) name `X` or a layer; several joined by commas are summed, so
  `--unspliced_key layers/unspliced,layers/ambiguous` counts Velocyto's ambiguous reads as unspliced. They are
  pipeline parameters, the same for every run, not runs-sheet keys. STARsolo (`--soloFeatures Velocyto`) and velocyto
  write the three layers; `X` can stay the counts Cell Ranger or STARsolo's `Gene` gives.
- **Checked at launch:** ANNDATA_INSPECT lists every dataset's matrices, and a dataset that a `gex:bivi` run applies
  to without them stops the run before any task, naming the runs and the matrices the dataset has. Leave it out of
  those runs with their `datasets` patterns.
- **The counts are checked:** non-integer or negative values in either matrix stop the task, and so does one element
  given as both.
- **Batch:** `bivi_batch_key` (default `--batch_key`; `none` for no batch), which the decoder is told, as in scVI.
  biVI takes no other covariates. A `gex:bivi` run, like the other generative models, refuses `integrate`.
- **Training:** 3 hidden layers of 128 units (biVI's own default is 1), dropout 0.1, 10 latent dimensions,
  minibatches of 128 cells, Adam with learning rate 0.001, 90% of the cells for training, and scvi-tools' epoch
  heuristic (400 up to 20,000 cells, then 400 × 20,000 / cells) unless `bivi_max_epochs` is set. The KL term warms
  up over the first half of the epochs. The seed is `--seed`.
- **Steps with non-finite gradients are skipped:** the bursty likelihood divides by the square of each unspliced
  mean, so its gradient overflows float32 when the decoder gives a mean below about $$10^{-13}$$. On PBMC10K that
  happened at epoch 213 of 400, and the one infinite gradient made every weight NaN. The pipeline drops such a
  step's gradients, so Adam leaves the weights as they were, and counts the steps in the summary
  (`skipped_steps`): 141 of 31,200 on PBMC10K, 1,950 of 56,350 (3.5%) on the PBMC pair. The likelihood is biVI's
  own ([cellgeni/biVI#1](https://github.com/cellgeni/biVI/issues/1)); on PBMC10K, flooring the means at
  $$10^{-6}$$ instead gave the same final loss. The extrinsic and
  constitutive likelihoods have no such term and skipped none. The task warns when it skips any; a count near the
  number of steps means the model learned little, which its training curves (`history.csv`) show.
- **Engines:** `bivi_engine` (`auto`: the GPU), in the scvi-tools image with biVI added (`quay.io/cellgeni/bivi`). On
  the Sanger farm a GPU task asks for 10 GB of GPU memory, as scVI's do.
- **Outputs:** the latent means as `X_<run>`; the model, as scvi-tools saves it, and its training curves
  (`history.csv`) in `models/tasks/<task>/` ([Outputs](../../reference/outputs.md#models)); the step's summary (the
  share of unspliced counts, epochs, the final ELBO and reconstruction loss, the device and GPU, the versions) in
  `embeddings/embeddings.json`.
- **The rates are not written:** the pipeline keeps the embedding. Loaded with `biVI.biVI.load` (after
  `from BIVI import biVI`), a model's `get_likelihood_parameters()` gives each cell's unspliced and spliced means and
  its mode's rates: the burst size (bursty), and the splicing and degradation rates relative to the transcription.

## On PBMC10K

scVI at its defaults and biVI in its three modes, on the same 5,000 highly variable genes, trained on a GPU. The
unspliced and spliced counts are STARsolo's Velocyto counts of PBMC10K's FASTQ files, for Cell Ranger's cells and
genes (`docs/_scripts/bivi/objects.sh`); ambiguous reads are left out. These runs installed biVI from
pachterlab/CGCCP_2023 at commit 8e4b6c9 (0.1.0+8e4b6c9). The bivi package 0.1.1 holds the same model code.

{% assign data = site.data.bivi %}
{%- if data %}
![PBMC10K: scVI, then biVI bursty, extrinsic and constitutive, coloured by CellTypist label]({{ data.pbmc10k.figure | relative_url }})

| Run | Model | Components | Epochs | Skipped steps | Device | Training |
|---|---|---|---|---|---|---|
{% for run in data.runs %}{% assign r = data.pbmc10k.runs[run] %}| `{{ run }}` | {{ r.params.mode | default: "scVI" }} | {{ r.n_dims }} | {{ r.epochs }} | {{ r.skipped_steps | default: "–" }} | {{ r.device | upcase }} | {{ r.runtime_s | round }} s |
{% endfor %}
{% else %}
*The biVI figures come from `docs/_scripts/bivi/run.sh`, which has not been run for this build.*
{% endif %}

The four embeddings separate the same lineages: classical and non-classical monocytes, B cells, CD16+ NK cells,
pDCs and the T cells, whose subsets overlap in all of them. Beyond that they differ: biVI's modes share 12–13% of
each cell's 15 nearest neighbours with each other, and 10% with scVI. biVI's runs read different counts from scVI's (Velocyto's
spliced and unspliced molecules against Cell Ranger's), so the comparison is of the counts as much as of the models.
The bursty mode is the slow one: its likelihood evaluates the `nnNB` network on every gene of every cell, and it
trained 5–10 times longer than the other three on the same GPU.

## On the PBMC pair

The same four runs on PBMC10K pooled with 10x's sorted PBMC 10k (the PBMC pair, which
[Harmony](../batch-correction/harmony.md#on-the-pbmc-pair) describes), each model told the sample as its batch.
scib-metrics' aggregates (unscaled) and the kNN agreement with `scvi`:

{% if data %}
| Run | Bio conservation | Batch correction | Total | iLISI | kNN agreement with `scvi` |
|---|---|---|---|---|---|
{% for run in data.runs %}{% assign s = data.pair.scib[run] %}| `{{ run }}` | {{ s["Bio conservation"] }} | {{ s["Batch correction"] }} | {{ s["Total"] }} | {{ s["iLISI"] }} | {{ data.pair.agreement[run]["scvi"] }} |
{% endfor %}
{{ data.pair.n_obs }} cells, {{ data.pair.n_batches }} samples, {{ data.pair.n_labels }} CellTypist labels.
{% endif %}

biVI's three modes mix the two samples more than scVI (iLISI 0.76–0.79 against 0.65), at a slightly lower bio
conservation (0.49 against 0.50), which gives them the higher totals (0.57–0.58 against 0.56). Each sample on its
own tells the same about bio conservation: scVI 0.47 on PBMC10K and 0.52 on the sorted sample, biVI 0.46–0.47 and
0.51. The modes share 14–17% of their neighbours with each other and 12% with scVI; for comparison, scVI shares
8.5% with a PCA of the same genes and 43% with scANVI, which continues scVI's model
([Harmony](../batch-correction/harmony.md#on-the-pbmc-pair)).

## References

- Carilli, Gorin, Choi, Chari & Pachter 2024, Biophysical modeling with variational autoencoders for bimodal,
  single-cell RNA sequencing data, *Nature Methods* 21:1466,
  [doi:10.1038/s41592-024-02365-9](https://doi.org/10.1038/s41592-024-02365-9). Code:
  [pachterlab/CGCCP_2023](https://github.com/pachterlab/CGCCP_2023), packaged as
  [cellgeni/biVI](https://github.com/cellgeni/biVI).
- La Manno et al. 2018, RNA velocity of single cells, *Nature* 560:494,
  [doi:10.1038/s41586-018-0414-6](https://doi.org/10.1038/s41586-018-0414-6).
- Lopez, Regier, Cole, Jordan & Yosef 2018, Deep generative modeling for single-cell transcriptomics, *Nature
  Methods* 15:1053, [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2).
