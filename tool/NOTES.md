# FolioClade 1.0.0

FolioClade infers one unrooted topology from aligned FASTA on a CPU. It supports DNA and protein. The only supplied development alignment was DNA.

## Algorithm

### Guide tree

FolioClade collapses identical encoded sequences during inference. For each sequence it packs canonical residues into bit planes and keeps a separate mask of observations. Population counts of bitwise differences give pairwise mismatch fractions on overlapping sites. With several loci of sufficient average length, each locus gets a relative diversity estimate from its mean heterozygosity. This scales the overlap denominator to reduce the effect of missing fast or slow loci. For pairs with no overlap the program estimates a distance from short two-edge paths and the global mean.

For mismatch fraction p and saturation level s derived from the stationary frequencies, the starting distance is a s ((1 - p/s)^(-1/a) - 1), with bounds near saturation. The initial exponent parameter a is 0.8 for DNA and 1 for protein. The guide uses neighbor joining with a variance-weighted reduction. Above 600 active clusters, it batches disjoint row minima and updates the matrix after each join. Above 4096 tips, it recursively separates tips using their distances to two far-apart tips. Each side keeps one representative from the other side to locate the connecting edge.

### Likelihood and parameter fitting

The model has four or twenty states and a symmetric matrix of exchangeabilities. The off-diagonal rate from i to j is their exchangeability times the frequency of j. Frequencies are empirical with a half-count per state. The rate matrix is normalized to unit mean substitution rate. A symmetric change of coordinates and Jacobi rotations supply the eigendecomposition. Four equiprobable site classes use the conditional means of a gamma distribution. A search on log shape uses bracketing evaluations and a parabolic proposal.

FolioClade combines identical columns and computes conditional likelihoods for both orientations of each edge. All classes for a pattern share a power-of-two scale. In the eigenbasis, the length of an edge enters its likelihood only through scalar exponentials. The program uses analytic first and second derivatives, bounded Newton steps and damping for branch updates.

Exchangeabilities start equal. During fitting, derivatives of the matrix exponential yield expected transition counts and time in each state, integrating over unknown ancestral states and rate classes. Regularized count-to-exposure ratios give an expectation-maximization update. The change in successive update directions controls extrapolation in log space. This calculation reuses the same projected partials as branch optimization. The input alignment supplies all fitted parameters, including those for proteins.

### Topology search and resources

For a nearest-neighbor interchange, the program optimizes the central edge of each resolution while holding the four neighboring lengths fixed. It skips well-supported edges using the likelihood loss on contracting the edge. A stable ordering by gain selects compatible moves. Subsequent sweeps refit lengths across the tree. The main fit allows eight model rounds and additional topology sweeps, with early stopping. Bounded subtree pruning and regrafting can cross several weak splits. It updates messages along the traversed path and optimizes the three lengths at an insertion. Search depth is at most five and decreases with estimated work. The program retains the best whole-tree likelihood it records during refinement.

A budget of about 4 GiB for likelihood profiles and per-thread work arrays sets the pattern limit. Large fits can start with a smaller sample and finish with a larger one. If sampling is needed, a fixed integer hash orders the patterns. Systematic sampling favors frequent and variable patterns with inverse-probability weighting. For very large input matrices there is also a stratified column cap before pattern counting. Guide distances and composition use the full alignment.

OpenMP distributes independent branches and topology proposals. Message updates use either dependency levels or independent ranges of site patterns. Four SIMD lanes represent four patterns. Per-edge numerical results are combined in fixed order. The tool uses deterministic tie handling and no runtime random seed.

## Workflow

Build and run from an offline copy of the submission.

```sh
./build.sh
./run.sh msa.fasta out.nwk 8
```

The build script compiles main.cpp with G++ in C++17 mode, native CPU optimization and OpenMP. It writes folioclade in that copy. The launcher also builds if the executable is missing. Its arguments are the aligned FASTA path, output Newick path and requested thread count. tool.json declares the two CPU profiles.

1. core.h reads the FASTA, selects the alphabet, encodes ambiguity sets and reads the optional adjacent loci.tsv. The first token of each FASTA header is the case-sensitive name. Locus coordinates are converted from one-based inclusive to zero-based half-open intervals. Uncovered ranges are retained. Missing or unusable partitions default to a single alignment.
2. join.h computes distances and constructs a guide tree. model.h counts site patterns, constructs the reversible model and evaluates the gamma distribution.
3. kernel.h supplies likelihood and derivative operations. engine.h schedules pruning and length optimization. estimate.h updates exchangeabilities. nni.h and spr.h search alternative topologies. main.cpp controls the stages and the resource budget.
4. core.h restores all names, groups duplicate sequences and writes one semicolon-terminated Newick tree. Its internal display node has no rooting interpretation. Fitted lengths and support values are omitted.

## References

These papers informed the statistical methods. I wrote the implementation in C++ and used no external phylogeny software or fitted model files for inference.

- O. Gascuel (1997). [BIONJ, an improved version of the NJ algorithm based on a simple model of sequence data](https://doi.org/10.1093/oxfordjournals.molbev.a025808).
- J. Felsenstein (1981). [Evolutionary trees from DNA sequences](https://doi.org/10.1007/BF01734359).
- Z. Yang (1994). [Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites](https://pubmed.ncbi.nlm.nih.gov/7932792/).

## Development results

All tests used ../dev/mini/msa.fasta or subsets of its rows or columns. The full set has 60 sequences and 800 DNA sites. The supplied ../dev/mini/true.nwk has 57 nontrivial unrooted splits. I used the installed scorer package's nbb.phylo_rapid.score_tree function. These are development measurements on one example used in choosing defaults. The subsets are correlated with one another and with the full example.

### Clean build measurements

The final executable recovered 53/57 splits (0.929825), with four incorrect splits, normalized RF distance 0.070175 and resolved fraction 1. All 60 names were present. The scorer returned failed = False. The table gives medians of seven independent invocations. Wall time includes shell and process startup, input, inference and output. CPU seconds are summed user and system time over the child process and its threads. Build time and scoring are excluded.

| Input | Threads | Splits of 57 | Wall seconds | CPU seconds |
|---|---:|---:|---:|---:|
| Full | 8 | 53 | 0.041621 | 0.251307 |
| Full | 1 | 53 | 0.103915 | 0.102384 |
| part2_0.fa | 8 | 47 | 0.034553 | 0.213344 |
| part2_1.fa | 8 | 47 | 0.034794 | 0.216367 |
| part4_0.fa | 8 | 40 | 0.029890 | 0.191519 |
| part4_1.fa | 8 | 41 | 0.030786 | 0.197015 |
| part4_2.fa | 8 | 38 | 0.031072 | 0.202886 |
| part4_3.fa | 8 | 36 | 0.029729 | 0.192832 |

Full-input eight-thread wall times ranged from 0.040611 to 0.043341 s. One-thread wall times ranged from 0.101258 to 0.104201 s. Eight threads reduced elapsed time at the cost of greater aggregate CPU time. A separate /usr/bin/time invocation on the full data with eight threads reported 36,528 KiB peak resident memory. Output bytes matched across the repetitions, the two clean builds and the two thread counts tested on the full data.

### Commands and measurement protocol

All commands ran from work/. The driver command was `sh clean.sh`. The local helpers and test artifacts are outside treebuild. These were the build and test steps in that driver.

```sh
cp -r treebuild cleanA
cp -r treebuild cleanB
cleanA/build.sh
cleanB/build.sh
python3 subsets.py
(
    ulimit -v 8388608
    timeout 30 cleanA/run.sh smoke.fa clean-smoke.nwk 8
    timeout 120 python3 bench.py
    /usr/bin/time -f 'user=%U sys=%S wall=%e peak_KiB=%M' timeout 30 cleanA/run.sh ../dev/mini/msa.fasta clean.nwk 8
    timeout 30 cleanB/run.sh ../dev/mini/msa.fasta compare.nwk 1
    cmp clean.nwk compare.nwk
)
```

The subset helper retains all names and takes the original sequence columns i::d in Python indexing for d in (2,4) and 0 <= i < d. The file is named part{d}_{i}.fa. The benchmark helper times `subprocess.run(['cleanA/run.sh', file, 'pred.nwk', threads], check=True)` with time.perf_counter. It also takes differences of ru_utime + ru_stime from resource.getrusage(resource.RUSAGE_CHILDREN). It scores each input after the repetitions and checks bytes against `cleanB/run.sh FILE other.nwk 8`. The direct full-input scoring command is reproducible with just the submission, the supplied files and the development environment.

```sh
python3 - <<'PY'
from pathlib import Path
from nbb.phylo_rapid import score_tree
print(score_tree(Path('../dev/mini/true.nwk'), Path('clean.nwk')))
PY
```

### Development tradeoffs

For interim builds, `sh compile.sh` ran `mkdir -p trial`, `cp treebuild/* trial/`, and `trial/build.sh`. The initial checks used the following commands.

```sh
head -n 16 ../dev/mini/msa.fasta > smoke.fa
(ulimit -v 8388608; timeout 30 python3 check.py 8 smoke.fa && timeout 30 python3 check.py 8)
python3 subsets.py
(ulimit -v 8388608; timeout 60 python3 panel.py 8 3)
```

The check helper timed `trial/run.sh INPUT pred.nwk THREADS` once. It printed the subset tree or used the full alignment and scored it. The panel helper ran the same command for the full data and each column subset, checked equal bytes and reported median wall times. The final positional argument is the repetition count.

- The original distance-only version emitted a tree with all eight smoke-test names in 0.00624 s. It recovered 39/57 splits on the full alignment in 0.00692 s. Fitting just lengths and rate variation on that topology took 0.03421 s end to end with unchanged recall.
- Six substitution updates with local rearrangements gave 52/57 in 0.07938 s. A longer fit with ten updates gave 53/57 in 0.14085 s. An early version with regrafting gave 53/57 in a median 0.12383 s over three runs.
- Reusing spectral calculations between parameter and branch updates gave 52/57 in a median 0.05762 s in an intermediate version. I also tested varying update relaxation, shrinkage of nucleotide rates toward common transition and transversion values, and local reoptimization of four flanking branch lengths. I found and fixed an inconsistency in how the experimental flanking-length search handled scaled likelihoods. Correct scaling changed the scores, and some short subsets lost splits. The final local comparison fits only the central length. The four flanking lengths are still optimized in whole-tree sweeps.
- In instrumented trial copies, I ran `(ulimit -v 8388608; timeout 60 python3 models.py)`, `(ulimit -v 8388608; timeout 60 python3 rounds.py)` and `(ulimit -v 8388608; timeout 60 python3 sweeps.py)`. Each used the same seven inputs and eight threads. The substitution variants in models.py recovered 52/57 on the full set. In rounds.py, central-only comparisons recovered 53/57 and took 0.270 s for the seven tests including scoring. One early and three late flanking-length iterations recovered 52/57 and took 0.350 s for the same tests. These exploratory totals are distinct from the inference timings above.
- With seven model rounds, dropping regrafts left the full score at 53 but reduced the half-alignment counts to 45 and 43. Three regraft passes gave 47 and 47. I chose eight model rounds and up to three regraft passes for the main fit. A later `(ulimit -v 8388608; timeout 60 python3 panel.py 8 5)` comparison of message schedules reduced median full-input wall time from 0.05102 s to 0.04131 s by dividing longer profiles among threads. Both schedules recovered 53 splits.

### Validation and stress checks

- `sh sanitize.sh` built a trial copy with `g++ -std=c++17 -O1 -march=native -fopenmp -D_GLIBCXX_ASSERTIONS -fsanitize=undefined,float-divide-by-zero -fno-sanitize-recover=all trial/main.cpp -o trial/folioclade`. It ran `(ulimit -v 8388608; timeout 120 python3 edgecases.py && timeout 120 python3 panel.py 8)`. No sanitizer failure occurred. The 49 prefix subsets used the first 1, 2, 3, 4, 5, 8 or 60 sequences and the first 1, 2, 3, 4, 10, 100 or 800 columns. Each passed name multiplicity, parentheses and terminal semicolon checks. I did not score these tiny format checks.
- `sh invariants.sh` compiled a local test with `g++ -Itrial -O2 -fopenmp -march=native -std=c++17 invariants.cpp -o inv` and ran `(ulimit -v 8388608; timeout 60 ./inv ../dev/mini/msa.fasta)`. It repeated the test after forcing the twenty-state specialization in the test copy. After four fitting rounds, the largest change in log likelihood when evaluating at each of 117 edges was below 1.1e-10. The largest transition row sum error was below 7.1e-14. The maximum absolute gradient discrepancy versus centered differences of step 1e-6 on lengths above 0.005 was below 5.2e-5. The twenty-state check used exactly the supplied DNA letters. It tests numerical machinery only.
- `sh stages.sh` lowered preliminary and final pattern limits to 160 and 512 in a trial copy and repeated `(ulimit -v 8388608; timeout 60 python3 panel.py 8)` with different regraft schedules. The reduced fit recovered 49 full-input splits without a final regraft pass and 51 with it. `sh thresholds.sh` also lowered the divide-and-join threshold to 24, batching threshold to 12 and scaling exponent to 6, then ran `(ulimit -v 8388608; timeout 60 python3 panel.py 8 2)`. The stressed version recovered 50 splits on the full input and all seven inputs produced valid repeatable trees. These modified-copy experiments exercise alternate code paths on the supplied data. They do not measure scaling on genuinely large alignments.

## Limits

- Only one DNA example was available. There was no independent holdout, real protein input, multi-locus file, ambiguous or gapped example, large case, focal quartet set or empirical group reference. Quality and resource use in those settings were not measured. I did not benchmark competing programs, evaluation hardware or GPU execution. The submission supports CPU only. Compilation time was not measured because the requested inference interval starts with a built copy.
- The alphabet is inferred from residue letters. A protein containing almost exclusively DNA-compatible symbols can be misclassified. DNA U maps to T. IUPAC partial ambiguity and protein B, Z and J use state sets in likelihood calculations. Gaps and unknowns are missing data. FASTA identifiers must be unique first tokens.
- All loci share one topology, frequency vector and substitution model. The optional coordinates affect distance initialization. FolioClade does not estimate separate gene histories. Severe saturation, incomplete overlap, lineage-specific composition, recombination and very short internal branches can all limit accuracy. Protein exchangeability estimates can be uncertain on short alignments.
- The search is heuristic. Distance matrices are quadratic within each guide group. Approximate joining and sampling can lose information. The profile budget excludes input, matrices, allocator overhead and other working memory. When fewer than 32 patterns fit that budget, the program retains the guide tree. Sample limits depend on thread count. Bitwise reproducibility across different devices or compilers was not measured.
