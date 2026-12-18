# Chapter 11 · Deconvolution and Bayesian models

**What you will learn**

- What deconvolution is, and the simple linear idea behind it.
- The basics of probability: random variables, distributions, and likelihood.
- Bayes' theorem, and what priors and posteriors are.
- The Gamma, Poisson, and negative binomial distributions, and how they relate.
- How the cell2location reference model and spatial model work, term by term.
- What variational inference does, and what the ELBO loss in your training plots means.
- How to read posterior summaries such as q05, and the limitations of deconvolution.

**Where this appears in the project:** notebook 04 on Colab (both models, the training plots, and the QC plots), the `cell2location` section of `config.yaml`, and notebook 04b.

---

## 11.1 The deconvolution problem

### The question

Each Visium spot contains several cells, often of different types (Chapter 5, Section 5.8). The counts of a spot are the sum of the RNA from all these cells. **Deconvolution** estimates the cell-type composition of each spot from its counts.

To do this, we need to know what each cell type looks like on its own. This information comes from a single-cell **reference**: for each cell type, the average expression of every gene. This average profile is the cell type's **signature** (Chapter 4, Section 4.11).

### The linear idea

Suppose a spot contains 10 B cells and 20 T cells. If cells simply add their RNA, then the expected count of each gene is:

$$\text{expected count of gene } g = 10 \cdot (\text{B-cell signature of } g) + 20 \cdot (\text{T-cell signature of } g)$$

With 34 cell types, the formula has 34 terms. Written with symbols, for spot *s* and gene *g*:

$$\mu_{s,g} = \sum_{f} w_{s,f} \cdot g_{f,g}$$

- μ (mu) is the expected count.
- *w*ₛ,f is the number of cells of type *f* in spot *s*. These are the unknowns.
- *g*f,g is the signature: the expected count of gene *g* from one cell of type *f*. This comes from the reference.

Each spot gives about 10,000 equations (one per gene) for 34 unknowns (one per cell type). So the system has much more information than unknowns, and the unknowns can be estimated. Exercise 11.4 solves it with a simple method called **non-negative least squares**.

### Why a simple linear fit is not enough

The linear idea is correct, but real data adds four complications:

1. **Counts are noisy.** They follow a count distribution with overdispersion (Chapter 3, Section 3.10). Genes with high counts also have large random variation.
2. **Spots differ in RNA capture.** Some spots capture more RNA than others, for technical reasons (Chapter 8, Section 8.6).
3. **Single-cell and Visium measure genes differently.** A gene can be detected more efficiently by one technology than by the other.
4. **There is background RNA.** Some RNA does not come from the cells in the spot, for example through diffusion (Chapter 5, Section 5.8).

cell2location adds one term for each complication. To understand these terms, we first need some probability.

---

## 11.2 Probability basics

### Random variables and distributions

A **random variable** is a quantity whose value is uncertain. The count of a gene in a spot is a random variable: repeating the experiment would give a slightly different number.

A **probability distribution** describes which values a random variable can take, and how likely each value is (Chapter 3, Section 3.10). A distribution has **parameters**: numbers that set its shape, for example its mean.

- For **discrete** variables, such as counts (0, 1, 2, …), the distribution gives a probability for each value.
- For **continuous** variables, such as a number of cells that can be 12.7, the distribution gives a **density**: a curve whose area over an interval is the probability of that interval.

### Likelihood

Suppose a gene in a spot has count 7. Different values of the mean μ make this count more or less probable. The **likelihood** of a parameter value is the probability of the observed data, if the parameter had that value.

- If μ = 2, a count of 7 is unlikely. The likelihood is low.
- If μ = 7, a count of 7 is quite likely. The likelihood is high.

The likelihood is written *P*(data | parameter). The vertical line "|" means "given". So *P*(*D* | θ) is "the probability of the data *D*, given the parameter θ (theta)".

**Maximum likelihood estimation** chooses the parameter value with the highest likelihood. This is the basis of many statistical methods. For many observations, the likelihoods are multiplied. Because products of many small numbers become very small, software uses the **log-likelihood**: the sum of the logarithms.

---

## 11.3 Bayes' theorem

### Prior, likelihood, posterior

Maximum likelihood uses only the data. **Bayesian statistics** combines the data with prior knowledge. It treats unknown parameters as random variables with their own distributions.

**Bayes' theorem** connects three distributions:

$$P(\theta \mid D) = \frac{P(D \mid \theta) \cdot P(\theta)}{P(D)}$$

| Term | Name | Meaning |
|---|---|---|
| *P*(θ) | **Prior** | What we believe about θ before seeing the data |
| *P*(*D* \| θ) | **Likelihood** | How probable the data are for each value of θ |
| *P*(θ \| *D*) | **Posterior** | What we believe about θ after seeing the data |
| *P*(*D*) | **Evidence** | The probability of the data over all θ. It makes the posterior sum to 1. |

In words: **the posterior is proportional to the likelihood times the prior**.

### A small example

Is a spot rich in plasma cells? Before looking at its counts, we know from the anatomy that about 10% of spots in a lymph node are in the medulla. So the prior is *P*(plasma-rich) = 0.10.

Now we observe a very high `IGKC` count. From other data, we know:

- In plasma-rich spots, such a high count occurs in 90% of cases: *P*(high | plasma-rich) = 0.90.
- In other spots, it occurs in 5% of cases: *P*(high | not plasma-rich) = 0.05.

Bayes' theorem gives:

$$P(\text{plasma-rich} \mid \text{high}) = \frac{0.90 \cdot 0.10}{0.90 \cdot 0.10 + 0.05 \cdot 0.90} = \frac{0.090}{0.135} = 0.67$$

The denominator is the evidence: the total probability of a high count, from both kinds of spots. After seeing the data, the probability rose from 10% to 67%. Exercise 11.1 computes this.

### Why priors are useful here

Priors are often seen as the weak point of Bayesian methods, because they add assumptions. In deconvolution, they are useful for two reasons:

1. **They keep estimates reasonable.** Without a prior, a model might estimate 500 cells in a spot that can only hold about 40. A prior on the number of cells prevents such values.
2. **They help with similar cell types.** `T_CD4+` and `T_CD4+_naive` have similar signatures. The data alone cannot always separate them. The prior adds weak, general expectations, for example that a spot contains only a few cell types.

With much data, the likelihood dominates the prior. With little data, the prior has more influence.

### The posterior is a distribution

A Bayesian method does not give one number per parameter. It gives a whole distribution: the **posterior distribution**. From it, we can compute summaries:

- the **posterior mean**: the average value;
- **quantiles**, such as the 5% quantile (q05) and the 95% quantile (q95). The true value lies between q05 and q95 with 90% probability, according to the model. This interval is a **credible interval**.

This is why notebook 04 could export `q05_cell_abundance_w_sf` (Section 11.7).

---

## 11.4 Three distributions

cell2location is built from three distributions.

### The Gamma distribution

The **Gamma distribution** is a continuous distribution for **positive** values. It is used for quantities that cannot be negative, such as numbers of cells, signatures, and detection efficiencies.

It has two parameters. In the form used by cell2location, they are the **shape** α and the **rate** β:

- mean = α / β
- variance = α / β²

A large α gives a narrow distribution around the mean. A small α gives a wide distribution. Most priors in cell2location are Gamma distributions.

### The Poisson distribution

The **Poisson distribution** describes counts of random independent events with a fixed mean μ (Chapter 3, Section 3.10). Its variance equals its mean. It fits pure technical sampling: if a spot had a fixed true amount of RNA, and each molecule were captured randomly, the counts would follow a Poisson distribution.

### The negative binomial distribution

Real counts vary more than Poisson (Chapter 3, Section 3.10). The **negative binomial (NB) distribution** allows this. It can be built in two steps:

1. Draw a rate λ (lambda) from a Gamma distribution with mean μ.
2. Draw a count from a Poisson distribution with mean λ.

So each observation has its own rate, which varies around μ. This extra variation, on top of Poisson sampling, produces overdispersion. This construction is called a **Gamma–Poisson mixture**. Exercise 11.2 simulates it.

The NB distribution has two parameters: the mean μ and a shape parameter α that controls the extra variance:

$$\text{variance} = \mu + \frac{\mu^2}{\alpha}$$

- With a large α, the second term is small, and the NB distribution approaches the Poisson distribution.
- With a small α, the variance is much larger than the mean.

1/α is called the **overdispersion**. Each gene has its own value: genes that vary strongly between cells of the same type, such as immunoglobulin genes, have high overdispersion. Exercise 11.3 estimates it for real genes.

---

## 11.5 The cell2location reference model

### Purpose

The first model in notebook 04 (`RegressionModel`) estimates the signatures *g*f,g from the single-cell reference. A simple average of each cell type's expression would mix the signatures with technical effects. The model separates them.

**Regression** is a method that explains a measured value as a function of other known variables. Here, the count of each gene in each cell is explained by the cell's type, its sample, and its chemistry.

### The model

For cell *c* and gene *g*, the count *D*c,g follows an NB distribution:

$$D_{c,g} \sim \text{NB}(\mu_{c,g}, \alpha_g)$$

"∼" means "is distributed as". The expected count is:

$$\mu_{c,g} = \big( g_{f,g} + s_{e,g} \big) \cdot y_e \cdot t_{m,g}$$

| Term | Meaning | Set by in notebook 04 |
|---|---|---|
| *g*f,g | Signature of gene *g* in cell type *f*: what we want | `labels_key="Subset"` |
| *s*e,g | Background RNA of gene *g* in sample *e* (ambient RNA, Chapter 4, Section 4.4) | `batch_key="Sample"` |
| *y*e | RNA detection level of sample *e* | `batch_key="Sample"` |
| *t*m,g | Effect of chemistry *m* (3′ or 5′) on gene *g* | `categorical_covariate_keys=["Method"]` |
| α_g | Overdispersion of gene *g* | Estimated by the model |

The model estimates all these terms at once. The signatures *g*f,g are then free of sample, background, and chemistry effects. Notebook 04 exported them as `means_per_cluster_mu_fg` and saved them in `04_reference_signatures.csv`.

The second QC plot of the reference model compared these signatures with simple averages. The points lay close to the diagonal, with small differences. These differences are the technical effects that the model removed.

---

## 11.6 The cell2location spatial model

### The model

For spot *s* and gene *g*, the count *d*s,g follows an NB distribution:

$$d_{s,g} \sim \text{NB}(\mu_{s,g}, \alpha_{g})$$

with the expected count:

$$\mu_{s,g} = \Big( \underbrace{\sum_f w_{s,f} \cdot g_{f,g}}_{\text{cells in the spot}} \cdot\, m_g \;+\; s_{e,g} \Big) \cdot y_s$$

This is the linear idea from Section 11.1, with the four complications added:

| Term | Meaning | Complication it handles | Prior |
|---|---|---|---|
| *w*s,f | **Abundance**: number of cells of type *f* in spot *s* | The quantity we want | Gamma; total around `N_cells_per_location` |
| *g*f,g | Reference signatures | Fixed from the reference model | None: these are inputs |
| *m*g | Gene-specific **technology effect**: how much better or worse Visium detects gene *g* than the single-cell method | 3: technology differences | Gamma around 1 |
| *s*e,g | Gene-specific **background** in experiment *e* | 4: background RNA | Gamma, small |
| *y*s | **Detection efficiency** of spot *s* | 2: RNA capture differences | Gamma, controlled by `detection_alpha` |
| α_g | Overdispersion of gene *g* | 1: count noise | Gamma |

Notice that the model uses **raw counts** with the NB distribution. It does not use normalized data. The spot efficiency *y*s does the job of normalization inside the model. This is why notebook 04 used `layer="counts"` (Chapter 6, Section 6.7).

### The two parameters you set

**`N_cells_per_location = 30`** sets the prior for the total number of cells per spot. The model expects about this many cells, but the data can move the estimate up or down. The cell2location authors recommend estimating this value from the tissue image. In Chapter 5, Exercise 5.3, you estimated about 37 cells for dense lymphoid tissue. So 30 was a reasonable choice. In regions with few cells, such as the capsule, the data pulls the estimate down.

The prior also contains two further parameters with default values: the expected number of cell types per spot and the expected number of groups of co-located cell types. They encode the idea that a spot contains a limited set of cell types that often occur together.

**`detection_alpha = 20`** sets the shape α of the Gamma prior on *y*s (Section 11.4). A large α keeps all spots' efficiencies close to the average. A small α allows them to vary strongly. The authors recommend 20 for most tissues, where capture efficiency varies within a slide, and 200 for very uniform tissues. The value 20 allows *y*s to absorb real technical differences between spots.

### What the abundances mean

*w*s,f is an estimated **number of cells**, not a share. A spot with `B_naive = 8.3` and `T_CD4+_naive = 12.1` contains, according to the model, about 8 naive B cells and 12 naive CD4+ T cells. The sum over all cell types is the estimated total number of cells in the spot. Exercise 11.6 maps it.

---

## 11.7 Variational inference and the ELBO

### The problem

Bayes' theorem defines the posterior, but computing it exactly is impossible for a model of this size. The spatial model has about 3,991 × 34 abundances, plus all the gene-level terms. The evidence *P*(*D*) would require summing over all possible combinations of these values.

### The idea of variational inference

**Variational inference** replaces the exact posterior with a simpler distribution that is easy to compute. This simpler distribution is called the **approximate posterior** or **guide**, written *q*(θ). In cell2location, it is a normal distribution on the log scale for each parameter.

The method then adjusts the parameters of *q*, for example its means and spreads, until *q* is as close as possible to the true posterior.

The import error you met in notebook 04 came from cell2location's guide module, `AutoAmortisedNormalMessenger`. **Amortised** means that a small neural network computes the guide's parameters for each spot from that spot's counts, instead of storing separate parameters for every spot. A **neural network** is a flexible function with many adjustable numbers, which are tuned during training.

### The ELBO

The closeness of *q* to the true posterior is measured indirectly with the **ELBO (evidence lower bound)**:

$$\text{ELBO} = \mathbb{E}_q\big[\log P(D, \theta)\big] - \mathbb{E}_q\big[\log q(\theta)\big]$$

𝔼q[…] means the average when θ is drawn from *q*.

- The first term rewards values of θ that explain the data well and fit the prior.
- The second term rewards a spread-out *q*. It prevents *q* from collapsing onto a single point.

The ELBO is always smaller than or equal to log *P*(*D*). This is why it is called a "lower bound". Increasing the ELBO brings *q* closer to the true posterior.

The **loss** in your training plots is the negative ELBO. Training minimizes the loss, which is the same as maximizing the ELBO.

### Training

Training adjusts the parameters of *q* in many small steps. Each step computes how the loss changes when each parameter changes slightly. This is the **gradient**. Then it moves each parameter a small step in the direction that lowers the loss. This is **gradient descent**. cell2location uses a variant called **Adam**, which adapts the step size for each parameter.

One **epoch** is one pass over all the data. The spatial model used `batch_size=None`, so each epoch used all spots at once.

### Reading the loss plots

Your spatial loss was about 45 million. This large number is not a problem. The loss is a sum over all 3,991 spots × 10,039 genes, so it is large for any model. Only its **change** over time matters:

- A steep drop at the start: the model moves from random starting values to a reasonable fit.
- A flat curve at the end: the model has **converged**. More epochs would not improve it.
- Small spikes at the end: random variation from the gradient steps. In your plot, they were about 0.3% of the loss.

### Posterior samples

After training, `export_posterior` draws 1,000 samples from *q* (`num_samples=1000`). From these samples, it computes the mean, the standard deviation, q05, and q95 of every parameter. The results were stored in `adata.obsm`:

| Key | Content |
|---|---|
| `means_cell_abundance_w_sf` | Posterior mean of each abundance |
| `stds_cell_abundance_w_sf` | Posterior standard deviation |
| `q05_cell_abundance_w_sf` | 5% quantile |
| `q95_cell_abundance_w_sf` | 95% quantile |

"w_sf" refers to *w*s,f, the abundance of cell type *f* in spot *s*.

### Why q05

Your project used **q05** for all maps and statistics. The 5% quantile is a cautious estimate: according to the model, the true abundance is above it with 95% probability.

- If a cell type has a high q05 in a spot, the model is confident that it is present.
- If a cell type has a high mean but a q05 near 0, the model is uncertain. The cell type may or may not be present.

So q05 maps show only confident signals. This makes the maps cleaner, and it suppresses uncertain estimates of rare or similar cell types. Exercise 11.5 compares q05 with the mean.

---

## 11.8 Limitations of deconvolution

Deconvolution can only be as good as its reference and its assumptions. Six limitations matter for your project:

1. **Missing cell types.** The reference has no fibroblasts or FRCs (Chapter 4, Section 4.2). Their RNA in the stroma region must be explained by other types. The model assigned part of it to `VSMC` and `Endo`, the closest stromal types in the reference, and part to the background term.
2. **Tissue differences.** The reference combines lymph nodes, tonsils, and spleen. A cell type in tonsil can differ slightly from the same type in lymph node.
3. **Similar cell types.** Types with similar signatures, such as `T_CD4+` and `T_CD4+_naive`, are hard to separate. The model may split their abundance between them in an uncertain way.
4. **Rare reference types.** Signatures from few cells, such as Mast (18 cells), are noisy. Their abundances are less reliable.
5. **Prior choices.** `N_cells_per_location` and `detection_alpha` influence the absolute numbers. Relative patterns across the tissue depend much less on them.
6. **Approximate posterior.** Variational inference often gives credible intervals that are somewhat too narrow. The q05 values are useful for ranking and mapping, but they are not exact probabilities.

The strongest check of a deconvolution result is independent evidence. Your project compared it with the clustering regions (notebook 04b). The two methods agreed on every main region.

---

## 11.9 Other deconvolution methods

| Method | Approach |
|---|---|
| **cell2location** | Bayesian NB model, as described in this chapter |
| **RCTD** | Probabilistic model with a Poisson distribution; can assume one or two cell types per spot (for high-resolution data) |
| **Stereoscope** | NB model, similar to cell2location, without the hierarchical prior |
| **DestVI** | Part of scvi-tools; also estimates continuous cell states within each type |
| **Tangram** | Maps single cells to spots, instead of estimating abundances |
| **SPOTlight** | Matrix factorization, a non-probabilistic method |

Independent benchmark studies have compared these methods on simulated and real data. cell2location and RCTD were among the most accurate methods in such comparisons.

---

## Hands-on

### Getting the files from Google Drive

Some exercises need files that are only on your Google Drive. Download them into your local `data/processed/` folder:

- `04_reference_signatures.csv` (needed for Exercise 11.4).
- `04_c2l.h5ad`, **renamed** to `04_c2l_full.h5ad` (needed for Exercises 11.5 and 11.6). Rename it, because your local notebook 04b already writes a different file called `04_c2l.h5ad`.

### Setup

```python
import warnings
warnings.filterwarnings("ignore", category=FutureWarning)

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
from scipy.optimize import nnls
from scipy.stats import spearmanr

from spatialproj.io import load_config

cfg = load_config()
PROCESSED = cfg["paths"]["processed_dir"]
adata = sc.read_h5ad(PROCESSED / "04_c2l.h5ad")
```

### Exercise 11.1: Bayes' theorem

```python
prior = 0.10
p_high_given_plasma = 0.90
p_high_given_other = 0.05

evidence = p_high_given_plasma * prior + p_high_given_other * (1 - prior)
posterior = p_high_given_plasma * prior / evidence
print(f"Posterior P(plasma-rich | high IGKC) = {posterior:.2f}")
```

**Questions:**
1. Does the result match Section 11.3?
2. Change the prior to 0.01, as for a tissue with very few plasma cells. What is the posterior now? Why does the same observation lead to a weaker conclusion?
3. Change `p_high_given_other` to 0.20. What happens? What does this tell you about the value of a specific marker?

### Exercise 11.2: The negative binomial as a Gamma–Poisson mixture

```python
rng = np.random.default_rng(0)
mu, alpha, n = 10, 2, 100_000

rates = rng.gamma(shape=alpha, scale=mu / alpha, size=n)   # step 1: Gamma with mean mu
nb_counts = rng.poisson(rates)                             # step 2: Poisson with that rate
poisson_counts = rng.poisson(mu, size=n)

print(f"Poisson: mean {poisson_counts.mean():.2f}, variance {poisson_counts.var():.2f}")
print(f"NB:      mean {nb_counts.mean():.2f}, variance {nb_counts.var():.2f}")
print(f"Formula: variance = mu + mu^2/alpha = {mu + mu**2 / alpha:.2f}")

bins = np.arange(0, 50)
plt.hist(poisson_counts, bins=bins, alpha=0.5, density=True, label="Poisson")
plt.hist(nb_counts, bins=bins, alpha=0.5, density=True, label="Negative binomial")
plt.xlabel("Count")
plt.ylabel("Share of observations")
plt.legend()
plt.show()
```

NumPy's Gamma uses `shape` (α) and `scale`, which is 1/β. With scale = μ/α, the mean is α · μ/α = μ.

**Questions:**
1. Do the means of the two distributions agree? Do the variances?
2. Does the NB variance match the formula from Section 11.4?
3. Change `alpha` to 100. How does the NB distribution change? Why?

### Exercise 11.3: Overdispersion of real genes

Estimate α for a few genes with the **method of moments**: solve the variance formula for α, using the observed mean and variance. The method of moments estimates parameters by setting the distribution's mean and variance equal to the observed ones.

```python
counts = adata.layers["counts"]
genes = ["ACTB", "GAPDH", "MS4A1", "CD3E", "CCL21", "IGKC"]

rows = []
for g in genes:
    x = counts[:, adata.var_names.get_loc(g)].toarray().ravel()
    m, v = x.mean(), x.var()
    alpha_est = m**2 / (v - m) if v > m else np.inf
    rows.append({"gene": g, "mean": m, "variance": v, "alpha": alpha_est, "overdispersion": 1 / alpha_est})

pd.DataFrame(rows).set_index("gene").round(3)
```

Solving variance = μ + μ²/α for α gives α = μ² / (variance − μ).

This simple estimate ignores differences in library size between spots, so it overstates overdispersion. It is still useful for comparing genes.

**Questions:**
1. Which gene has the highest overdispersion? Why? (Hint: where is it expressed?)
2. Housekeeping genes are expressed in all cells. Do they have low or high overdispersion compared with regional markers?

### Exercise 11.4: Deconvolution by non-negative least squares

Solve the linear equations from Section 11.1 directly, without the noise model or priors. **Non-negative least squares (NNLS)** finds the abundances *w* ≥ 0 that make Σ *w*f · *g*f,g closest to the observed counts, in squared distance.

```python
signatures = pd.read_csv(PROCESSED / "04_reference_signatures.csv", index_col=0)

# Match genes by Ensembl ID (Chapter 1, Section 1.8)
gene_ids = adata.var["gene_ids"]
shared = gene_ids[gene_ids.isin(signatures.index)]
G = signatures.loc[shared.to_numpy()].to_numpy()            # genes × cell types
X = adata[:, shared.index].layers["counts"].toarray()       # spots × genes
print(f"Shared genes: {len(shared):,}   Signature matrix: {G.shape}")

w_nnls = np.vstack([nnls(G, X[i])[0] for i in range(X.shape[0])])
w_nnls = pd.DataFrame(w_nnls, index=adata.obs_names, columns=signatures.columns)
```

This solves 3,991 small problems, one per spot. It takes about a minute.

Now compare each cell type's NNLS map with the cell2location q05 map, across all spots:

```python
q05 = adata.obsm["c2l_q05"][signatures.columns]
agreement = pd.Series(
    {ct: spearmanr(w_nnls[ct], q05[ct]).statistic for ct in signatures.columns}
).sort_values()
print(agreement.round(2))

adata.obs["NNLS_B_GC_DZ"] = w_nnls["B_GC_DZ"]
sq.pl.spatial_scatter(adata, color=["NNLS_B_GC_DZ", "B_GC_DZ"], cmap="magma", ncols=2,
                      title=["NNLS", "cell2location q05"])
```

`spearmanr(...).statistic` is the **Spearman correlation**. It compares the rankings of the spots in two lists: +1 means the same ranking, 0 means no relation. You used it in notebook 06.

**Questions:**
1. For which cell types do NNLS and cell2location agree well? For which do they disagree?
2. Do the types with poor agreement have something in common? (Hint: rare types, similar types.)
3. NNLS has no noise model and no detection efficiency per spot. What does it do with a spot that captured twice as much RNA as its neighbours?

### Exercise 11.5: Posterior uncertainty

Use the full cell2location result to compare the mean, q05, and q95.

```python
full = sc.read_h5ad(PROCESSED / "04_c2l_full.h5ad")

def summary(key):
    df = full.obsm[key].copy()
    df.columns = [c.split("cell_abundance_w_sf_")[1] for c in df.columns]
    return df

mean, q05, q95 = (summary(k) for k in
                  ["means_cell_abundance_w_sf", "q05_cell_abundance_w_sf", "q95_cell_abundance_w_sf"])

uncertainty = pd.DataFrame({
    "mean abundance": mean.mean(),
    "q05 / mean": (q05.sum() / mean.sum()),
}).sort_values("q05 / mean")
uncertainty.round(2)
```

The column names in `obsm` have a prefix such as `meanscell_abundance_w_sf_`. The function removes it.

The ratio q05 / mean is close to 1 when the model is confident, and close to 0 when it is uncertain.

**Questions:**
1. Which cell types have the lowest q05 / mean ratio? Are these the rare or similar types from Section 11.8?
2. For one spot of your choice, print `q05.loc[spot]`, `mean.loc[spot]`, and `q95.loc[spot]` for the 5 most abundant types. How wide are the intervals?

### Exercise 11.6: Total cells per spot

```python
full.obs["total_cells_mean"] = mean.sum(axis=1).to_numpy()
print(full.obs["total_cells_mean"].describe().round(1))
sq.pl.spatial_scatter(full, color="total_cells_mean", cmap="viridis",
                      title="Estimated cells per spot (posterior mean)")
```

**Questions:**
1. What is the median estimated number of cells per spot? How does it compare with the prior of 30?
2. Where are the estimates lowest? Does this match the pink, fibre-rich areas in the H&E image (Chapter 5, Section 5.5)?

---

## Self-check

1. Write the linear deconvolution idea for one spot in words.
2. Name the four complications that a simple linear fit ignores.
3. What is the difference between a likelihood and a posterior?
4. In Bayes' theorem, what role does the prior play when there is a lot of data?
5. How can the negative binomial distribution be built from a Gamma and a Poisson distribution?
6. In the reference model, which term removes the effect of 3′ versus 5′ chemistry?
7. In the spatial model, what does *y*s do, and which project parameter controls its prior?
8. What does `N_cells_per_location` mean, and how could you estimate it?
9. Why does cell2location use raw counts instead of normalized data?
10. What is the ELBO, and why is the loss in the training plot so large?
11. Why did the project use q05 instead of the posterior mean?
12. The reference has no fibroblasts. What happens to fibroblast RNA in the stroma region?

---

## Key terms

| Term | Definition |
|---|---|
| Deconvolution | Estimating the cell-type composition of each spot |
| Signature | Expected expression of every gene in one cell of a given type |
| Abundance (*w*s,f) | Estimated number of cells of type f in spot s |
| Non-negative least squares (NNLS) | Finding non-negative coefficients that best fit data in squared distance |
| Random variable | Quantity whose value is uncertain |
| Parameter | Number that sets the shape of a distribution |
| Discrete / continuous variable | Takes separate values (counts) / any value in a range |
| Density | Curve whose area over an interval gives the probability of that interval |
| Likelihood | Probability of the observed data for a given parameter value |
| Maximum likelihood estimation | Choosing the parameter value with the highest likelihood |
| Log-likelihood | Logarithm of the likelihood; a sum over observations |
| Bayesian statistics | Statistics that combines data with prior distributions over parameters |
| Bayes' theorem | Posterior ∝ likelihood × prior |
| Prior | Distribution of a parameter before seeing the data |
| Posterior | Distribution of a parameter after seeing the data |
| Evidence | Probability of the data over all parameter values |
| Posterior mean | Average of the posterior distribution |
| Credible interval | Range that contains the parameter with a given posterior probability |
| Gamma distribution | Continuous distribution for positive values, with shape and rate |
| Gamma–Poisson mixture | Poisson counts whose rate is drawn from a Gamma distribution; gives the NB distribution |
| Overdispersion (1/α) | Strength of extra variance beyond Poisson in an NB distribution |
| Regression | Explaining a measured value as a function of known variables |
| Technology effect (*m*g) | Gene-specific detection difference between Visium and single-cell data |
| Detection efficiency (*y*s) | Spot-specific RNA capture level |
| Variational inference | Approximating a posterior with a simpler distribution |
| Approximate posterior (guide, *q*) | The simpler distribution used in variational inference |
| Amortised inference | A neural network computes the guide's parameters from each data point |
| Neural network | Flexible function with many adjustable numbers |
| ELBO (evidence lower bound) | Quantity that variational inference maximizes; the loss is its negative |
| Gradient / gradient descent | Rate of change of the loss / repeatedly stepping against it |
| Adam | Gradient descent variant with adaptive step sizes |
| Converged | Training reached a point where more steps do not improve the fit |
| q05 / q95 | 5% / 95% quantiles of the posterior |
| Method of moments | Estimating parameters by matching observed mean and variance |

---

## Further reading

- Kleshchevnikov V. et al. Cell2location maps fine-grained cell types in spatial transcriptomics. *Nature Biotechnology* 40, 661–671 (2022). The methods section describes the full model.
- The cell2location documentation (cell2location.readthedocs.io), section on parameter choices.
- Blei D. M., Kucukelbir A., McAuliffe J. D. Variational inference: a review for statisticians. *Journal of the American Statistical Association* 112, 859–877 (2017).
- McElreath R. *Statistical Rethinking.* A beginner-friendly textbook on Bayesian statistics, with free video lectures.
- Li B. et al. Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution. *Nature Methods* 19, 662–670 (2022).

---

## Answers to the self-check

1. The expected count of each gene in a spot is the sum, over all cell types, of the number of cells of that type times the type's expected count of the gene.
2. Count noise with overdispersion, differences in RNA capture between spots, gene-specific detection differences between technologies, and background RNA.
3. The likelihood is the probability of the data for a given parameter value. The posterior is the distribution of the parameter after combining the likelihood with the prior.
4. Little: with a lot of data, the likelihood dominates, and the posterior depends mainly on the data.
5. Draw a rate from a Gamma distribution, then draw a count from a Poisson distribution with that rate.
6. *t*m,g, set by `categorical_covariate_keys=["Method"]`.
7. It scales all expected counts of a spot by that spot's RNA capture level. `detection_alpha` sets how much it may vary between spots.
8. The expected total number of cells per spot, used as a prior. It can be estimated from the tissue image, for example by counting nuclei in a few spots or from cell size and spot area.
9. The NB distribution describes raw counts. The spot efficiency *y*s handles library size differences inside the model, so normalization outside the model is not needed and would distort the count distribution.
10. The ELBO is a lower bound on the log-probability of the data under the model. Training maximizes it, so the loss is its negative. The loss is large because it is a sum over all spots and genes. Only its change over time matters.
11. q05 is a cautious estimate: the true value is above it with 95% probability. It shows only confident signals and suppresses uncertain estimates of rare or similar cell types.
12. The model must explain it with the available signatures and the background term. Part of it is assigned to the most similar stromal types, `VSMC` and `Endo`, and part to the background.