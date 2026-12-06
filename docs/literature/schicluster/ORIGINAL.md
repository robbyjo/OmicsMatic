# Original scHiCluster 1.3.2 comparison

The 1.3.2 release supplies single-cell cis imputation in `hic-internal impute-chromosome`. The published PyPI distribution and the authors' annotated Git tag agree on the edition. The tag resolves to `300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6`. The runtime validator compared nine installed source modules byte-for-byte with the pinned source archive and checked the original CLI entry point. [Author source](https://github.com/zhoujt1994/scHiCluster/tree/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6) · [Original release](https://pypi.org/project/schicluster/1.3.2/) · [Runtime verification](RUNTIME.json)

## Reproduce the original environment

The qualified Linux runtime uses the existing pinned HiCExplorer 3.7.2 Conda environment as the Python base. It supplies Python 3.9, NumPy 1.21.4, SciPy 1.7.3, pandas 1.3.4, Cooler 0.8.11, h5py 3.6.0 and PyTables 3.6.1. The installer verifies those dependencies, creates a separate virtual environment, installs four pinned wheels and installs unmodified scHiCluster 1.3.2 there. It exercises the imputation and group-loop imports. The downloaded archives have independently verified GCS generations. A second installation in a fresh directory returned the same source/dependency verification receipt. [Setup script](../../../tools/literature/schicluster/install_original.py) · [Archive restore commands](REFERENCE-GCS.json) · [Base environment and portable package lock](../nfcore-hic210-conda/ENVIRONMENTS.md)

```sh
base="$HOME/.local/opt/omicsmatic/nfcore-hic/2.1.0/conda-v3/envs/hicexplorer-3.7.2/bin/python"
runtime="$HOME/.local/opt/omicsmatic/schicluster/1.3.2"
python3 -B tools/literature/schicluster/install_original.py \
  --base-python "$base" --prefix "$runtime" --cache "$PWD/sc-original-downloads"
```

Use a fresh installation directory for setup. Use `--verify` with the existing prefix and the archive directory to verify an installed copy. **SKIP3** reports an unavailable runtime or dependency. Supply the pinned base interpreter, restore the archives from their recorded generations, and retry in a fresh prefix. **FAIL2** reports an unexpected archive, source or dependency fingerprint. Check that the fetched objects and interpreter match the recorded versions.

## Computation and file semantics

1. The upstream reader fetches an unbalanced sparse cis matrix from the selected Cooler or scool group. It optionally applies `log2(count+1)`, discards the input diagonal and adds the matrix to its transpose. For positive padding it converts to float32 and applies SciPy's Gaussian filter in mirror mode, with the supplied standard deviation and truncation parameter.
2. Isolated bins receive a unit self contact for construction of the transition matrix. The original uses its column sums to normalize the symmetric input and casts the transition matrix to float32. Starting from that matrix, it performs up to 30 random-walk updates and stops when the Frobenius norm of the update difference is below the tolerance. Restart probability 1 returns the transition matrix directly.
3. A whole-chromosome fit is used when the integer window size covers the chromosome or restart probability is 1. Smaller windows use the original first, middle and last overlap masks. The terminal window starts at the chromosome end minus the window size, even when the regular step does not land there. The program sums the retained local results, adds the transpose and applies square-root coverage normalization.
4. It keeps the upper triangle, including the diagonal, up to the requested genomic separation after integer resolution conversion. A positive cutoff retains values strictly greater than the cutoff. A single bin with imputed score 1 therefore produces an empty filtered result at cutoff 1. Cis bin indices in a single chromosome's original HDF start at zero.
5. The original Python `write_coo` uses pandas fixed-format HDF5 blocks named `/c0`, `/c1`, and so on. The columns are `bin1_id`, `bin2_id`, and `count`. In the direct writer test, coordinates were int32 and counts retained the supplied float32 or float64 dtype. Eight entries with a two-row chunk size produced four blocks. Empty input under the default 5,000,000-row chunk setting produced an HDF5 file with zero blocks. With `chunk_size=None`, empty input produced one empty `/c0`. The original chromosome aggregator reads block numbers numerically, adds chromosome offsets and writes float32 counts in a standard Cooler. [Original imputation](https://github.com/zhoujt1994/scHiCluster/blob/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6/schicluster/impute/impute_chromosome.py) · [Writer and aggregation](https://github.com/zhoujt1994/scHiCluster/blob/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6/schicluster/cool/utilities.py)

Original defaults are no log transform, pad 1, standard deviation 1, restart probability 0.5, tolerance 0.01, window 500,000,000 bp, step 10,000,000 bp, output distance 500,000,000 bp, and minimum cutoff 0. The historical command parser requires integer pad and standard deviation. The underlying Python function also accepts fractional values. The fractional-kernel comparison uses that function directly. [Release CLI](https://github.com/zhoujt1994/scHiCluster/blob/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6/schicluster/_hicluster_internal.py)

## Compare all coordinates and values

The deterministic structural controls contain four mammalian-style chromosomes, isolated rows, partial terminal bins, input diagonals, a large trans contact and two distinct single-cell groups. Separate cases use integer and float64 source counts, a square matrix with unequal reciprocal contacts, and the 20 kb group of a two-resolution Cooler. The test reassembles every upstream output with the original `aggregate_chromosomes` and compares it with both the direct HDF output and the Java Cooler. It verifies bin boundaries, coordinates and both HDF5 indexes, then compares all stored values with absolute tolerance 0.000002 and relative tolerance 0.00002. Using Cooler 0.8.11 and h5py 3.6.0, it checks format recognition, scalar text attributes and dense matrix fetches on square and rectangular intervals for every output chromosome. [Comparison driver](../../../tools/literature/schicluster/original_controls.py)

The tested JAR passed all 23 cases. All 4,554 stored coordinate/value pairs matched the original HDF blocks and merged Cooler exactly. Across 52 genomic interval queries, all 1,007 matrix entries matched. Both fully filtered cases produced recognizable Cooler files with empty pixel arrays. The 20 kb resolution group contributed 92 stored contacts, the asymmetric square input 326, and the float64 input 378. The upstream aggregator infers variable-width bins for a one-bin chromosome. The Java file retains its nominal bin size and has the same genomic interval and queried matrix. [Per-case comparison and JAR fingerprint](ORIGINAL-COMPARISON.json)

```sh
"$runtime/bin/python" -B tools/literature/schicluster/original_controls.py inputs fresh-inputs
"$runtime/bin/python" -B tools/literature/schicluster/original_controls.py original fresh-inputs fresh-original
"$runtime/bin/python" -B tools/literature/schicluster/original_controls.py compare \
  fresh-inputs fresh-original omicsmatic.jar fresh-comparison
```

## Group-loop study inputs

P053 also reports group-level loop calling. The original `call_loops` enumerates chromosomes from `<prefix>.Q.cool` or `<prefix>.Q.mcool::/resolutions/10000`. For each chromosome it opens the group's `E.cool`, `E2.cool`, `T.cool` and `T2.cool` files and reads `group_n_cells` from the E file. Both first and second moments enter the local and global tests. Replaying the paper's reported loop calling requires the matched group moment files or the authors' complete contributing per-cell inputs and grouping. The imputation comparisons measure a separate operation. [Original group-loop implementation](https://github.com/zhoujt1994/scHiCluster/blob/300a134b8fb0b5a7ad2bf3d445908e9c388c3cb6/schicluster/loop/loop_calling.py)
