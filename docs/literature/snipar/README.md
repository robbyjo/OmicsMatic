# Reproduce the R023 snipar check

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7619614/) describes the screening cutoffs. The [authors' second script](https://github.com/mcps-analysts/Within-family-effect-of-ancestry-on-complex-traits-in-a-Mexican-population/blob/6f101ccdd399794e86182d4acc3deec99e542fa8/2.%20Estimation%20of%20IBD.sh) supplies the BED, KING and fixed error settings. Its SHA-256 is `f9c9c40591d96dbb4d2e5a05d26e86ff2eb87579f3a23d5cb82ec60d0ae969ce`. No protected participant data are involved. The [snipar tutorial](https://snipar.readthedocs.io/en/latest/tutorial.html) documents the public example.

Use Python 3.14 with NumPy 2.5.5, SciPy 1.18.1, Numba 0.68.1, pysnptools 1.1.0, pandas 2.3.3 and bed-reader 1.3.0. Download the [snipar 0.0.25 source distribution](https://files.pythonhosted.org/packages/53/b1/dddec05fb7214f05904d00423d27d79229bdc0275eee9a1758e08e3938ac/snipar-0.0.25.tar.gz) into scratch space. The verifier checks SHA-256 `42879ffa7c12e8b1c7697d26396f99aa0ce7df202069b3130fe124df02641039` before reading code or examples.

```sh
python -B docs/literature/snipar/verify.py --jar omicsmatic.jar --source snipar-0.0.25.tar.gz --work new-check --receipt check.json
```

The work directory must be new. For repeated JAR comparisons in one session, add `--reference new-private-directory` on the first run and use that same path for subsequent runs. The verifier hashes its generated reference files and checks every file on reuse. Remove scratch after validation. The Java analysis needs none of these Python packages.

The verifier imports selected definitions directly from the pinned upstream source with the original decorators. It runs the KING reader, BED reader, genotype filters, LD scoring, Viterbi inference, smoothing and writers through `infer_ibd_chr`. A recording wrapper observes the allele frequencies and raw paths before smoothing. The script skips unrelated imputation imports and the upstream command-line parser. It checks marker and pair ordering, A1 frequencies, LD scores, every raw and smoothed state and every segment boundary. It calculates cM and bp sharing independently from the source segments. That summary and the optional R023 screening are project additions.

## Results

| Panel | Pairs | Pair–marker calls checked before and after smoothing | States changed by smoothing | Segments | Maximum absolute LD error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Public tutorial, 1 chromosome | 2,014 | 2,014,000 | 0 | 2,014 | 4.89 × 10⁻¹⁵ |
| Synthetic, 2 chromosomes | 81 | 16,200 | 19 | 171 | 6.67 × 10⁻¹⁶ |

Every compared state, segment endpoint, frequency and sharing value matched. LD differences are shown rounded upward.

The example contains 8,014 FAM rows and 2,014 full-sibling pairs. The synthetic case has a repeated sibling, an ignored parent–offspring record, missingness, contrasting states and two chromosome maps. It uses `--qc prefiltered --min-length 6` to exercise short runs. Five Java tests cover sample handling, chromosome resets, error paths and model edge cases. The verifier also requires exit 3 for a missing BED set and exit 2 for an invalid error probability, a visible warning in both cases and no published analysis TSVs.

These checks validate the implemented BED and KING workflow. They do not reproduce the study cohort or validate downstream trait analyses. For options and assumptions see [snipar](../../snipar.md).
