# Nine smaller-diameter parts for structured sets in eight dimensions

The paper gives a sharp nine-part bound for every positive-diameter set with at most two positive distances in real affine dimension at most eight. Its proof reduces a hypothetical counterexample to squared distances proportional to 2 and 4. A complete finite census then checks 8,210 feasible affine bases. A regular eight-simplex attains the bound.

Other nine-part results cover positive-diameter subsets of the first E₈ shell, subsets of the usual E₈ lattice of positive squared diameter at most four, full conjugacy orbits of nonzero traceless Hermitian 3 × 3 matrices in the Frobenius norm, and three-distance sets with nine diameter anchors. Seven diameter anchors suffice when the squared distances are proportional to 2, 4 and 6. The unrestricted problem in dimension eight remains open in this work.

Astra 6.2 and I developed this work together. The release includes two reproducible Python verifiers. The second reconstructs the basis classes and candidate pools independently and checks the witnesses exported by the first. The accompanying Lean file was checked with Lean 4.19.0 and mathlib v4.19.0. It covers five explicit pool colorings and selected lemmas.

## Licenses

The article (PDF, LaTeX and Markdown versions) is licensed under [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0.txt). Credit NerimoZ, link to the license and indicate any changes.

Both Python verifiers and the Lean source are licensed under the [MIT License](LICENSE-MIT.txt). Keep the copyright and permission notices when redistributing copies or substantial portions of this code.

## Files

| File | Contents |
|---|---|
| [borsuk-r8.pdf](borsuk-r8.pdf) | Typeset article with proofs, finite reductions and references. |
| [borsuk-r8.tex](borsuk-r8.tex) | Standalone LaTeX source for the article. |
| [borsuk-r8-audited.md](borsuk-r8-audited.md) | Editable manuscript with the same mathematical text. |
| [audit-report.md](audit-report.md) | Referee findings, source revisions, line-by-line two-distance review, boundary cases, corrections and formal coverage. |
| [verify_borsuk_r8.py](verify_borsuk_r8.py) | Primary exact verifier and embedded witnesses. The optional export supports per-basis comparison. |
| [audit_independent.py](audit_independent.py) | Second implementation from unlabeled graphs, bordered distance matrices, direct Euclidean geometry and independently reconstructed sign tests. |
| [BorsukAudit.lean](BorsukAudit.lean) | Kernel-checked finite pool colorings, explicit incompatible distances and selected analytic lemmas. |
| [verification.txt](verification.txt) | Recorded run output for both verifiers and Lean, toolchain identifiers and SHA-256 fingerprints. |
| [audit-results.json](audit-results.json) | Output of the independent run, including versions, exact counts, hashes and numerical diagnostics. |
| [gram-certificates.json](gram-certificates.json) | Full rational Gram matrices, barycentric coordinates, squared distances to basis vertices and color labels for the five highlighted cases. |

## Reproduce the computations

The commands below run from this directory on a Unix-like system. The recorded run used CPython 3.12.16. The primary verifier uses the standard library. The second verifier also needs the following packages and the nauty 2.8.9 graph generator. It accepts either `geng` or `nauty-geng` on the executable path, or an explicit `--geng /path/to/geng`. Building the nauty source with `./configure` and `make geng` produces that executable. [nauty 2.8.9 source](https://pallini.di.uniroma1.it/nauty2_8_9.tar.gz)

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0 sympy==1.14.0 python-flint==0.9.0 igraph==1.0.0
python verify_borsuk_r8.py --export witnesses.json
OPENBLAS_NUM_THREADS=1 python audit_independent.py --witnesses witnesses.json \
    --output audit-results.json --grams gram-certificates.json
```

The temporary export is reproducible from the primary verifier. The independent program never imports that verifier. It reads the proposed witness data, rebuilds the full list of basis classes and eligible pools, and checks membership, every entry in the distance-four adjacency matrix and every assigned color. It also rejects four deliberately corrupted witnesses. The report gives the exact analytic margin for the projector cover and identifies which numerical results are stress tests.

In the five full Gram certificates, row numbers and colors start at zero. The first rows are the ordered affine basis. For a stored integer matrix $N$ and its positive `gram_denominator` $d$, the Gram matrix is $N/d$ and the squared distance between rows $i,j$ is $(N_{ii}+N_{jj}-2N_{ij})/d$. The pools contain mutually incompatible candidates. For example, rows 23 and 25 of the 59-point pool have squared distance 6. Its color certificate checks every pair at squared distance 4, which proves the required property after restriction to each genuine two-distance configuration.

## Reproduce the Lean check

The recorded check used Lean 4.19.0 (commit `6caaee842e94`) and mathlib v4.19.0. With Elan, Git and the usual mathlib build prerequisites installed, run the following commands from the release directory.

```sh
git clone --branch v4.19.0 --depth 1 https://github.com/leanprover-community/mathlib4.git mathlib4
cp BorsukAudit.lean mathlib4/
cd mathlib4
lake exe cache get Mathlib/Data/Real/Basic.lean Mathlib/Tactic/Linarith.lean Mathlib/Tactic/NormNum.lean Mathlib/Tactic/Ring.lean
lake env lean BorsukAudit.lean
```

Lean checks the four exceptional pools of sizes 49, 59, 49 and 49 and the 144-point pool using explicit weighted Euclidean coordinates. All five closed coloring checks reduce in the kernel. The file prints their axiom dependencies. It also proves the pool-restriction lemma, spectral arithmetic and the real inequalities behind the cap margin. The general graph and geometry reductions and the full census are established in the article and the two verifiers. A complete Lean formalization of the four main theorem statements remains open.

## Build the article

Run `tectonic -X compile borsuk-r8.tex` from the release directory. The article uses standard LaTeX packages and requires no external figures or bibliography files. The review copy omits a byline; the submitting authors can add their names to the title block.
