# Chapter 7 · A reproducible analysis project

**What you will learn**

- What reproducibility means, and the most common reasons an analysis cannot be reproduced.
- Why the project has its folder structure, and which files belong in git.
- How virtual environments, version numbers, and lock files work, and what uv does.
- How the project kept the Colab environment reproducible.
- The core git concepts behind the commands you used.
- Why the project uses a config file, a `src/` package, and fixed notebook conventions.
- Where randomness enters the analysis, and what a random seed does.

**Where this appears in the project:** every file outside the notebooks: `pyproject.toml`, `uv.lock`, `.python-version`, `.gitignore`, `config.yaml`, `src/spatialproj/`, `scripts/`, `requirements-colab.txt`, and the README.

---

## 7.1 What reproducibility means

An analysis is **reproducible** when another person can take the same data and the same code, run it, and get the same results.

This is different from **replicability**. An analysis is replicable when a new experiment, with new samples, gives the same conclusion. Reproducibility is a minimum requirement. Replicability is the stronger scientific test. Your project's README lists "one tissue section from one donor" as a limitation. This is a limit on replicability, not on reproducibility.

Three groups of people need your analysis to be reproducible:

1. **Other scientists**, who want to check or extend your work.
2. **Reviewers and employers**, who judge your skills from your repository.
3. **You, in the future.** After six months, you will not remember which package version or which threshold you used.

### Common causes of irreproducible analyses

| Cause | Example | Solution in this project |
|---|---|---|
| Different package versions | A function changes its default between versions | `uv.lock`, `requirements-colab.txt` (Sections 7.3, 7.4) |
| Hard-coded paths | `C:\Users\Aida\Desktop\data.h5ad` works only on one computer | `config.yaml` and `load_config()` (Sections 7.6, 7.7) |
| Hidden notebook state | Cells were run out of order, or edited after running | Restart and run all (Section 7.8) |
| Randomness | UMAP and Leiden give different results on each run | Fixed seeds (Section 7.9) |
| Manual steps | A file was edited by hand and nobody wrote it down | Every step in code; the download is a script |
| Unclear data source | Which version of the dataset was used? | The download script and the README name the source |

---

## 7.2 The project structure

```
lymph-node-spatial/
├── README.md               what, why, results, how to reproduce
├── LICENSE                 terms for reuse (MIT)
├── pyproject.toml          project description and dependencies
├── uv.lock                 exact versions of all packages
├── .python-version         Python version for uv
├── requirements-colab.txt  exact Colab package versions for notebook 04
├── .gitignore              files git must not track
├── config.yaml             all paths and parameters
├── scripts/
│   └── download_data.py    gets the raw data
├── src/spatialproj/        reusable functions
├── notebooks/              one notebook per analysis stage
├── results/                small result tables
├── figures/                saved figures
├── docs/                   this booklet
└── data/                   NOT in git
    ├── raw/                downloaded files; never edited
    └── processed/          intermediate .h5ad files
```

Four principles shape this structure:

1. **Separate code, data, and results.** Each kind of file has its own folder. A reader knows where to look.
2. **Raw data is read-only.** Files in `data/raw/` are never changed. Every change produces a new file in `data/processed/`. So you can always restart from the original.
3. **Every intermediate file can be rebuilt.** The files in `data/processed/` are numbered by the notebook that created them: `00_raw.h5ad`, `02_qc.h5ad`, `03_clusters.h5ad`, and so on. If one is lost, the matching notebook recreates it.
4. **Large data stays out of git.** Git is made for text files of moderate size. The script `download_data.py` and the README replace the data in the repository.

The `results/` folder is an exception to rule 4, on purpose. It holds small tables, such as `04_cell_abundance_q05.csv`. This table is the result of a GPU computation (notebook 04). Keeping it in git means that anyone can run notebooks 04b, 05, and 06 without a GPU.

---

## 7.3 Environments and dependencies

### Dependencies

A **dependency** is a package that your code needs. Your project depends on Scanpy, Squidpy, and a few others. These are **direct dependencies**: you listed them yourself.

But Scanpy itself needs NumPy, pandas, SciPy, and many more. These are **transitive dependencies**: dependencies of your dependencies. Your project has a few direct dependencies, but more than a hundred packages in total (Exercise 7.1).

### Virtual environments

A **virtual environment** is a separate folder with its own Python and its own installed packages. Your project's environment is the `.venv` folder.

Without separate environments, all projects on a computer share one set of packages. If project A needs pandas 2 and project B needs pandas 3, one of them breaks. With a virtual environment per project, each project has the versions it needs.

`.venv` is never committed to git. It is large, and it is specific to one operating system. Instead, the repository contains the information to rebuild it.

### Version numbers

Most Python packages use **semantic versioning**: `MAJOR.MINOR.PATCH`, for example `1.13.0`.

- A **PATCH** change (1.13.0 → 1.13.1) fixes errors. Your code should keep working.
- A **MINOR** change (1.13 → 1.14) adds features. Your code should keep working, but defaults or warnings can change.
- A **MAJOR** change (1.x → 2.0) can remove or change features. Your code may break.

In practice, packages do not always follow these rules. Your project met an example in notebook 04. Pyro 1.9.2 is a PATCH change from 1.9.1. But it removed a function that cell2location imports, so cell2location stopped working.

### Version specifiers and the lock file

In `pyproject.toml`, `uv add` wrote lines like:

```toml
dependencies = [
    "scanpy>=1.13.0",
    "squidpy>=1.8.4",
]
```

`>=1.13.0` is a **version specifier**: any version from 1.13.0 upward is allowed. This is flexible, but it does not say which version was actually used.

The **lock file** `uv.lock` records the exact version of **every** package, direct and transitive. It also records a **hash** of each package file. A hash is a short code computed from the file's content. If the file changes, the hash changes. So uv can check that it installs exactly the same files.

| File | Written by | Content | Purpose |
|---|---|---|---|
| `pyproject.toml` | You (via `uv add`) | Direct dependencies with allowed ranges | What the project needs |
| `uv.lock` | uv | Exact versions and hashes of all packages | What was actually installed |

Both files belong in git.

### The uv commands you used

| Command | What it does |
|---|---|
| `uv python pin 3.13` | Writes `.python-version`, so uv uses Python 3.13 in this folder |
| `uv add scanpy` | Adds a dependency to `pyproject.toml`, updates `uv.lock`, installs it |
| `uv add --dev jupyterlab` | Adds a **development dependency**: needed to work on the project, not to run the analysis |
| `uv remove --dev pytest` | Removes a dependency |
| `uv sync` | Makes `.venv` match `uv.lock` exactly |
| `uv run <command>` | Runs a command inside the project environment, after syncing it |

When another person clones your repository and runs `uv sync`, they get the same versions you used. This is the key step for reproducibility.

### Updating packages

The lock file does not update by itself. To update one package on purpose, use `uv lock --upgrade-package scanpy`, then `uv sync`. After an update, re-run all notebooks and check that the results did not change. Then commit the new `uv.lock`.

---

## 7.4 The Colab environment

Notebook 04 ran on Google Colab, which has its own Python and its own pre-installed packages. Colab updates them often. So the same `pip install cell2location` can install different versions in different months.

The project handled this in three ways:

1. **Pinning the problem package.** `pyro-ppl==1.9.1` uses `==`, which allows only this exact version. Pinning means fixing one exact version.
2. **Recording the full environment.** `pip freeze` writes the exact version of every installed package into `requirements-colab.txt`. Another person can install the same versions with `pip install -r requirements-colab.txt`.
3. **Documenting the reason.** The notebook header and the README explain why the pin exists. Without this explanation, a later reader might remove the pin.

`requirements-colab.txt` is a simpler form of a lock file. It has exact versions, but no hashes, and it also contains many Colab packages that the analysis does not need.

---

## 7.5 Git

### Core concepts

**Git** is a **version control system**: software that records the history of changes to a set of files. **GitHub** is a website that hosts git repositories online.

| Concept | Meaning |
|---|---|
| **Repository (repo)** | A project folder whose history git records. The history is stored in the hidden `.git` folder. |
| **Working tree** | The files as they are on your disk now |
| **Staging area** | The set of changes selected for the next commit |
| **Commit** | A saved record of the state of all tracked files, with a message, an author, and a unique ID |
| **Remote** | A copy of the repository on another computer, for example on GitHub. Its default name is `origin`. |
| **Branch** | An independent line of commits. Your project used one branch, `main`. |

The commands you used move changes through these places:

```mermaid
flowchart LR
    W["Working tree<br/>(your files)"] -->|git add| S["Staging area"]
    S -->|git commit| L["Local repository<br/>(.git)"]
    L -->|git push| R["Remote<br/>(GitHub)"]
    R -->|git clone / git pull| L
```

- `git status` shows which files changed and which are staged.
- `git add .` stages all changes in the current folder.
- `git commit -m "message"` saves the staged changes as a commit.
- `git push` sends new commits to GitHub.
- `git log --oneline` lists the commits.

### What to commit

| Commit | Do not commit |
|---|---|
| Code, notebooks, config | Data files (`data/`) |
| `pyproject.toml`, `uv.lock`, `.python-version` | The environment (`.venv/`) |
| Small result tables and figures | Trained models (`models/`) |
| README, LICENSE, docs | Passwords, API keys, tokens |
| `.gitignore` | Temporary files (`.ipynb_checkpoints/`) |

**`.gitignore`** lists files and patterns that git should not track. You added `data/`, `*.h5ad`, and `models/` in Stage 0. `git check-ignore -v <file>` shows which line of `.gitignore` ignores a file (Exercise 7.4).

Never commit secrets. A commit stays in the history even if the file is deleted later. If you commit a password by mistake, change the password.

### Commit messages

A good commit message says **what** the commit changes, in the imperative form: "Add clustering and marker genes", not "added stuff". One commit should contain one logical change. Your project followed this pattern: one commit per stage.

### Notebooks in git

A notebook file (`.ipynb`) is a JSON text file. **JSON** is a text format for structured data. A notebook's JSON contains the code, the text cells, and the **outputs**, including images encoded as text.

Outputs have a cost and a benefit:

- **Cost:** images make notebook files large, and every re-run changes them. So git differences between versions are hard to read.
- **Benefit:** GitHub shows the outputs. A visitor sees your plots without running anything.

Tools like **nbstripout** remove outputs before each commit. Your project kept the outputs on purpose, because it is a portfolio: visitors should see the results. For a team project with frequent changes, removing outputs is often the better choice.

---

## 7.6 The configuration file

### The idea

A **configuration file** stores the settings of an analysis separately from the code. Your `config.yaml` holds all paths and all parameters: QC thresholds, the number of PCs, the clustering resolution, the cell2location settings, and the spatial settings.

This has three benefits:

1. **One place to look.** A reader sees every decision in one short file.
2. **One place to change.** To try `min_counts: 3000`, you change one line, not several notebooks.
3. **Shared between environments.** Notebook 04 on Colab cloned the repository and read the same `config.yaml`. So the local notebooks and the Colab notebook could not drift apart.

The comments in `config.yaml` record why each value was chosen, for example `# valley in the total-counts histogram (notebook 02)`. This turns the config into a short record of decisions.

### YAML basics

**YAML** is a text format for configuration. Its main elements:

```yaml
# A comment starts with #

qc:                       # a key with nested keys below it (a mapping)
  min_counts: 5000        # key: value
  max_pct_mt: 10

clustering:
  resolutions: [0.3, 0.5, 1.0]   # a list

paths:
  raw_dir: data/raw       # text needs no quotes
```

Indentation shows nesting. Use spaces, not tabs.

`yaml.safe_load` turns this text into Python dictionaries and lists: `cfg["qc"]["min_counts"]` gives `5000`.

YAML has some surprising rules. The PyYAML library reads `1e4` as **text**, not as a number. It needs a decimal point and a sign: `1.0e+4`. This is why the config writes `10000` (Exercise 7.3).

---

## 7.7 The `src/` package

### Why a package

Code that is used in two or more places belongs in one function, in one file. Your project has three modules in `src/spatialproj/`:

| Module | Function | Used in |
|---|---|---|
| `io.py` | `load_config()` | All notebooks and the download script |
| `qc.py` | `add_qc_metrics()`, `qc_pass_mask()` | Notebook 02 |
| `plotting.py` | `save_figure()` | Notebooks 03–06 |

A shared function has three advantages over copied code:

1. A fix in one place fixes every use.
2. The function has a name and a **docstring**, which explain its purpose. A docstring is the text in triple quotes at the start of a function.
3. It can be tested separately.

### How the import works

Your notebooks write `from spatialproj.io import load_config`. For this to work, Python must find the package. The `pyproject.toml` sections `[build-system]` and `[tool.hatch.build.targets.wheel]` tell uv how to install `src/spatialproj` into the environment.

uv installs your own project in **editable mode**. The environment does not contain a copy of your code. It contains a link to the `src/` folder. So when you edit `qc.py`, the change is active at the next import, without reinstalling. Together with `%autoreload 2` in the notebooks, the change is active even without restarting the kernel.

The `src/` layout, with the package one level below the project root, is a common convention. It prevents Python from importing the folder directly by accident, so the code is always used through the installed package.

### Resolving paths

`load_config()` contains this line:

```python
PROJECT_ROOT = Path(__file__).resolve().parents[2]
```

- `__file__` is the path of the current file: `.../lymph-node-spatial/src/spatialproj/io.py`.
- `.resolve()` turns it into a full, absolute path.
- `.parents[0]` is `spatialproj/`, `.parents[1]` is `src/`, and `.parents[2]` is the project root.

Then every path in the config is joined to this root. So `data/raw` becomes `E:\Project\lymph-node-spatial\data\raw` on your computer, and the correct path on any other computer. It works the same from `notebooks/`, from `scripts/`, or from the root.

`Path` comes from Python's `pathlib` module. It handles the different path separators of Windows (`\`) and Linux or macOS (`/`) automatically.

### Type hints

The functions in `src/` use **type hints**, for example:

```python
def qc_pass_mask(adata: AnnData, min_counts: int, max_pct_mt: float) -> pd.Series:
```

`adata: AnnData` says that `adata` should be an AnnData object. `-> pd.Series` says that the function returns a pandas Series. Python does not enforce type hints when the code runs. But they document the function, and code editors use them to show errors early.

---

## 7.8 Notebook conventions

### Hidden state

A notebook keeps all variables in memory between cells. This memory is the notebook's **state**. You can run cells in any order, run one cell several times, or edit a cell after running it. The saved notebook then shows code and outputs that may not match each other.

This is called **hidden state**. It is the most common cause of notebooks that cannot be reproduced. Two examples:

- You ran a cell, then deleted it. A later cell still uses its variable. On a fresh run, that cell fails.
- You ran `sc.pp.log1p(adata)` twice. The data is now logged twice (Chapter 6, Section 6.9).

The fix is simple: before you commit, use **Kernel → Restart Kernel and Run All Cells**. The restart clears the state. Running all cells in order proves that the notebook works from top to bottom. The execution counts on the left of the cells (1, 2, 3, …) then increase without gaps, which a reader can check.

### The conventions of this project

1. **One notebook per stage.** Each notebook answers one question.
2. **A fixed header.** Number, title, goal, input, and output. A reader knows what each notebook does from its first cell.
3. **Each notebook reads one file and writes one file.** The notebooks are linked by files, not by memory. You can rerun notebook 05 without running 01–04 again.
4. **Settings come from the config.** No numbers are typed directly into the analysis code.
5. **Interpretation in Markdown cells.** The results are explained next to the plots that show them.
6. **Figures are saved with one helper.** `save_figure()` gives every figure the same format and location.

### Scripts and notebooks

Notebooks are good for exploration and explanation: code, plots, and text together. **Scripts** (`.py` files) are good for steps without interaction, such as downloading data.

`scripts/download_data.py` ends with:

```python
if __name__ == "__main__":
    main()
```

Python sets the variable `__name__` to `"__main__"` only for the file that you run directly. If another file imports this file, `__name__` is the module name instead. So `main()` runs when you call `uv run python scripts/download_data.py`, but not on import.

---

## 7.9 Randomness and seeds

### Where randomness enters

Several steps in the analysis use random numbers:

| Step | Why it uses randomness |
|---|---|
| PCA (`sc.pp.pca`) | The algorithm for large matrices starts from a random vector |
| UMAP (`sc.tl.umap`) | Starts from a random layout and improves it step by step |
| Leiden (`sc.tl.leiden`) | Visits nodes in a random order |
| Moran's I and neighbourhood enrichment | Permutation tests shuffle labels randomly (Chapter 12) |
| cell2location | Starts the model parameters randomly and samples from distributions |

Without control, each run gives slightly different results: different UMAP pictures, different cluster numbers, different p-values.

### Seeds

Computers do not produce truly random numbers. They use a **pseudo-random number generator**: an algorithm that computes a long sequence of numbers that look random. The sequence is fully determined by its starting value, the **seed**. The same seed always gives the same sequence.

Your project sets one seed in the config (`project.seed: 0`) and passes it to every random step:

```python
sc.tl.leiden(adata, ..., random_state=SEED)
sq.gr.spatial_autocorr(adata, ..., rng=SEED)
scvi.settings.seed = SEED
```

Exercise 7.2 shows the effect: the same seed gives identical clusters, and a different seed gives slightly different clusters.

### Limits of seeds

A seed guarantees identical results only with the **same package versions** and usually the **same hardware**. Two cases break this:

1. A new package version can change the algorithm, so the same seed gives a different sequence of steps. This is another reason for the lock file.
2. GPUs run many calculations in parallel. The order of additions can vary between runs, and small rounding differences can follow. So cell2location results can differ slightly between runs, even with a seed.

A robust result does not depend on the seed. Exercise 7.2 also tests this: if a different seed changed the main regions completely, the clusters would not be trustworthy.

---

## 7.10 Documentation and licensing

### The README

The README is the first file a visitor reads. Your project README answers six questions in order:

1. What is this project? (title and summary)
2. What did it find? (key findings and figures)
3. What data does it use? (data sources)
4. How was it done? (methods table and key decisions)
5. What are its limits? (limitations)
6. How can I run it? (reproduction steps and structure)

### The license

A **software license** states what others may do with your code. Without a license, others may legally not reuse it, even if it is public. Your project uses the **MIT License**. It allows anyone to use, copy, change, and share the code, as long as they keep the copyright notice. It is one of the most permissive and most common open-source licenses.

The license covers your code and text. The data has its own terms, set by 10x Genomics and by the authors of the reference. This is why the README links to the data sources and cites the papers.

---

## Hands-on

Run the commands in this section in PowerShell from the project root. Run the Python code in your scratch notebook.

### Exercise 7.1: Inspect the environment

```powershell
uv tree --depth 1
uv pip list | Measure-Object -Line
```

`uv tree` shows each direct dependency and, with `--depth 1`, one level of its transitive dependencies. `Measure-Object -Line` is a PowerShell command that counts lines.

Now find Scanpy in the lock file:

```powershell
Select-String -Path uv.lock -Pattern '^name = "scanpy"' -Context 0,3
```

`Select-String` searches a file for a pattern. `-Context 0,3` also prints the 3 lines after each match.

**Questions:**
1. How many packages are installed in total? How many did you list yourself in `pyproject.toml`?
2. Which exact Scanpy version does the lock file contain? Does it match the version printed in Stage 0?

### Exercise 7.2: Seeds and cluster stability

Run Leiden clustering with the same seed twice, then with other seeds. Compare the results with the **adjusted Rand index (ARI)**. The ARI measures how similar two clusterings are. It is 1 for identical clusterings and close to 0 for random agreement. It does not depend on the cluster numbers: if cluster "2" in one run is called "5" in the other, the ARI is still 1.

```python
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

from spatialproj.io import load_config

cfg = load_config()
adata = sc.read_h5ad(cfg["paths"]["processed_dir"] / "03_clusters.h5ad")

def leiden(seed):
    sc.tl.leiden(adata, resolution=0.5, key_added="tmp", flavor="igraph",
                 n_iterations=2, directed=False, random_state=seed)
    return adata.obs["tmp"].copy()

base = leiden(0)
print("Same seed (0 vs 0):", adjusted_rand_score(base, leiden(0)))
for seed in [1, 2, 3]:
    labels = leiden(seed)
    print(f"Seed 0 vs {seed}: ARI = {adjusted_rand_score(base, labels):.3f}, "
          f"{labels.nunique()} clusters")
```

scikit-learn (`sklearn`) is a machine-learning library. Scanpy installs it as a dependency.

The neighbour graph is already stored in `03_clusters.h5ad`, so only Leiden runs again.

**Questions:**
1. Is the ARI exactly 1.0 for the same seed?
2. How high is the ARI for other seeds? Do the number of clusters change?
3. What would a low ARI (for example 0.4) tell you about the clustering?

### Exercise 7.3: YAML surprises

```python
import yaml

text = """
a: 1e4
b: 10000
c: 1.0e+4
d: [0.3, 0.5, 1.0]
e: yes
f: "0.5"
"""
for key, value in yaml.safe_load(text).items():
    print(key, repr(value), type(value).__name__)
```

`repr` shows a value in the form Python uses in code. Text appears with quotes.

**Questions:**
1. Which of `a`, `b`, `c` are numbers, and which is text?
2. What type does `e: yes` become? Why can this be a problem for a value like a country code `NO` (Norway)?
3. Why is `f` text?

### Exercise 7.4: Git history and ignore rules

```powershell
git log --oneline
git show --stat HEAD
git check-ignore -v data/processed/02_qc.h5ad
git check-ignore -v results/04_cell_abundance_q05.csv
```

`git show --stat HEAD` lists the files changed by the latest commit. `HEAD` means the current commit.

**Questions:**
1. How many commits does your project have? Does each message describe one logical change?
2. Which line of `.gitignore` ignores `02_qc.h5ad`?
3. The second `check-ignore` command prints nothing. What does this mean for the CSV file?

### Exercise 7.5: Hidden state

Create three cells in your scratch notebook:

```python
# Cell A
import numpy as np
values = np.array([0.0, 9.0, 99.0])
```

```python
# Cell B
values = np.log1p(values)
values
```

```python
# Cell C
print("Max:", values.max())
```

Run A, then B, then C. Then run B **again**, then C.

**Questions:**
1. What is the maximum after one run of B? After two runs?
2. Your saved notebook shows Cell B with a single output. Can a reader see that it ran twice? What would reveal it?
3. Which menu command would have prevented this mistake before a commit?

---

## Self-check

1. What is the difference between reproducibility and replicability?
2. Why are the files in `data/processed/` numbered?
3. What is the difference between `pyproject.toml` and `uv.lock`?
4. Pyro 1.9.1 → 1.9.2 is a PATCH change. Why did it still break cell2location?
5. What does `uv sync` do, and why is it the key reproduction step?
6. What is the difference between `git add` and `git commit`?
7. Why should you never commit a password, even if you delete the file in the next commit?
8. How does `load_config()` find the correct folder on any computer?
9. What is hidden state in a notebook, and how do you remove it?
10. A seed is set. Why can cell2location results still differ slightly between runs?

---

## Key terms

| Term | Definition |
|---|---|
| Reproducibility | Same data and same code give the same results |
| Replicability | A new experiment with new samples gives the same conclusion |
| Dependency | Package that a project needs |
| Direct / transitive dependency | Listed by you / needed by one of your dependencies |
| Virtual environment | Separate folder with its own Python and packages (`.venv`) |
| Semantic versioning | `MAJOR.MINOR.PATCH` version numbers that signal the size of a change |
| Version specifier | Rule for allowed versions, for example `>=1.13.0` or `==1.9.1` |
| Pinning | Fixing a package to one exact version |
| Lock file | File with the exact versions and hashes of all packages (`uv.lock`) |
| Hash | Short code computed from a file's content; changes if the file changes |
| Development dependency | Package needed to work on a project, not to run the analysis |
| `pip freeze` | Command that lists the exact versions of all installed packages |
| Version control system | Software that records the history of changes to files |
| Git / GitHub | Version control system / website that hosts git repositories |
| Repository | Project folder with recorded history |
| Working tree | The files as they are on disk |
| Staging area | Changes selected for the next commit |
| Commit | Saved record of the state of all tracked files, with a message and an ID |
| Remote | Copy of a repository on another computer (`origin`) |
| Branch | Independent line of commits |
| `.gitignore` | File listing what git should not track |
| JSON | Text format for structured data; used by notebook files |
| nbstripout | Tool that removes notebook outputs before commits |
| Configuration file | File that stores settings separately from code |
| YAML | Text format for configuration files |
| Docstring | Text in triple quotes that documents a function |
| Editable mode | Installing a package as a link to its source folder |
| `src/` layout | Convention of placing the package one level below the project root |
| Absolute path | Full path from the drive or root folder |
| `pathlib.Path` | Python object for file paths on any operating system |
| Type hint | Annotation of the expected type of a variable or return value |
| Hidden state | Notebook memory that no longer matches the visible code and outputs |
| `__name__ == "__main__"` | Check that is true only for the file run directly |
| Pseudo-random number generator | Algorithm that produces random-looking numbers from a seed |
| Seed | Starting value of a pseudo-random number generator |
| Adjusted Rand index (ARI) | Similarity of two clusterings: 1 identical, about 0 random |
| Software license | Statement of what others may do with code |
| MIT License | Permissive open-source license that allows reuse with attribution |

---

## Further reading

- Wilson G. et al. Good enough practices in scientific computing. *PLOS Computational Biology* 13, e1005510 (2017). Practical rules for project organization, for beginners.
- Sandve G. K. et al. Ten simple rules for reproducible computational research. *PLOS Computational Biology* 9, e1003285 (2013).
- The uv documentation (docs.astral.sh/uv), section "Working on projects".
- *Pro Git* by Scott Chacon and Ben Straub, chapters 1–3. Free online at git-scm.com/book.

---

## Answers to the self-check

1. Reproducibility means the same data and code give the same results. Replicability means a new, independent experiment reaches the same conclusion.
2. The number shows which notebook created each file. So you know which notebook to run to rebuild a missing file, and the order of the stages is clear.
3. `pyproject.toml` lists the direct dependencies with allowed version ranges. `uv.lock` records the exact versions and hashes of all packages that were installed.
4. The Pyro developers removed a function in a PATCH release, against the usual rules of semantic versioning. Version numbers signal intent, but they do not guarantee compatibility.
5. It makes the environment match `uv.lock` exactly. Another person gets the same package versions you used.
6. `git add` selects changes for the next commit (staging). `git commit` saves the staged changes as a permanent entry in the history.
7. The commit with the password stays in the history. Anyone with access to the repository can still read it.
8. It finds its own file location with `Path(__file__)` and moves two folders up to the project root. All config paths are joined to this root.
9. Hidden state is variables in memory that no longer match the visible cells, for example after running cells out of order. Restart the kernel and run all cells from the top.
10. GPU calculations run in parallel, and the order of additions can vary. This causes small rounding differences between runs.