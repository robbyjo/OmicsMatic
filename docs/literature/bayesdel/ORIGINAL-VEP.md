# Original BayesDel annotation through Ensembl VEP

`bayesdel original` runs Ensembl VEP 115.2 with Ensembl's release-115 BayesDel plugin. The plugin looks up the score for the input chromosome, position and alleles in an indexed author table. VEP supplies transcript consequences and alternate-allele indices. Run each frequency model separately so their values retain distinct identities. [Plugin source](https://github.com/Ensembl/VEP_plugins/blob/45a35485281f17d39e0e86137c75a15ed85a8d8d/BayesDel.pm) · [Author distributions](https://bjfenglab.org/BayesDel.html)

```sh
omicsmatic bayesdel original --input variants.vcf --build GRCh37 --model noAF \
  --scores BayesDel_170824_noAF.GRCh37.gz --reference GRCh37.fa \
  --gff genes.sorted.gff.gz --out annotated-noAF
```

The FASTA needs its `.fai` index. A BGZF-compressed FASTA also needs its `.gzi` index. The GFF and the selected author score table must be coordinate-sorted and block-gzipped, with a `.tbi` beside each. Match the assembly of all inputs, including the gene models. With an installed VEP 115 human cache, replace `--gff` with `--cache-dir` and the cache's parent directory. The paired score benchmarks used GRCh37 and a local Ensembl GFF. GRCh38 users can obtain the authors' indexed noAF distribution. The public addAF release uses GRCh37. [Reference sources](UPSTREAM-REFERENCES.json) · [Supported native sources](ANNOTATION.md)

**Outputs.** `annotated.vcf` preserves the original VEP records. `annotations.tsv` has one row per VEP consequence and carries the original REF, ALT, one-based alternate index, VEP allele, feature, consequence and score. Multiple transcripts can share a variant and its score. Empty scores remain empty. The output manifest counts missing alternate-allele scores separately. Inspect `vep-warnings.txt` and `WARNINGS.md` for upstream feature-type warnings or missing allele matches.

**Installation and recovery.** On Linux the command defaults to `$HOME/.local/opt/omicsmatic/bayesdel/vep-115.2/bin/vep` and the adjacent installation's `Plugins` directory. Set `--vep /path/to/vep --plugin-dir /path/to/plugins` for another private installation. The command checks the actual VEP version and SHA-256 of BayesDel.pm. A missing runtime or indexed reference returns exit 3 with a recovery message. An unsuccessful VEP run, incompatible header or corrupt scientific output returns exit 2. Retry with a new output directory.

The [environment lock](VEP-ENVIRONMENT.json) records the exact Linux package URLs and hashes used in qualification. For a new environment, generate a micromamba explicit spec from the lock, install the packages, and place the [pinned plugin](https://raw.githubusercontent.com/Ensembl/VEP_plugins/45a35485281f17d39e0e86137c75a15ed85a8d8d/BayesDel.pm) in its `Plugins` directory.

```sh
python3 -c 'import json; print("@EXPLICIT"); print("\n".join(p["url"]+"#"+p["md5"] for p in json.load(open("VEP-ENVIRONMENT.json"))["packages"]))' > vep-linux-64.lock
micromamba create -y -p "$HOME/.local/opt/omicsmatic/bayesdel/vep-115.2" -f vep-linux-64.lock
```

The [direct replay](../../../tools/literature/bayesdel/vep_replay.py) rebuilds the reference FASTA and GFF indices and groups the original variant queries into a multiallelic VCF. All 6,071 consequences across 1,146 VCF records and 3,162 alternate alleles matched the direct upstream run and its author score file for each frequency model. The comparison verifies allele index, feature, consequence and exact score text including repeated transcript entries. [Comparison](UPSTREAM-COMPARISON.json) · [Private scientific-output recovery](UPSTREAM-RETENTION.json) · [Source score recovery](ORIGINAL-REFERENCES.json)

The original VEP plugin reads previously calculated scores. Computing a novel indel or noncoding score requires a separate predictive backend such as the authors' VICTOR installation. The authors describe this distinction and report their online calculator unavailable. [BayesDel implementation options](https://bjfenglab.org/BayesDel.html) · [Software availability](https://bjfenglab.org/) · [VICTOR manual](https://bjfenglab.org/victor-2020-09-08/Manual.html)
