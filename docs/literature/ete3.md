# ETE3 gene-family alignments and codon projection

**Choose a tree input explicitly.** The [P017 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849945/) describe trees on back-translated alignments. The [released instructions](https://github.com/AlvaroRodriguezDelRio/nov-fams-pipeline/blob/60cb02006eeb67998ff37bed911ce6a0c80a3d39/README.md#L75-L77) describe FastTree on proteins. The workflow name `clustalo_default-none-none-none` selects no tree builder. ETE writes a placeholder that OmicsMatic discards. Use `--tree protein` for the repository interpretation, `--tree codon` for the paper interpretation or `--tree none` to stop after alignment. Downstream selection estimates require their own methods and controls.

## Inputs

Supply one family per run. Use FASTA with unique, unquoted IDs and no description fields. Use the same IDs for coding DNA and protein even if the record order differs. Supply standard-code, in-frame, ungapped DNA without a terminal stop. The `project` command accepts proteins already aligned, including gap positions. A gap consumes no codon. Each non-gap residue consumes three nucleotides. Unambiguous codons must translate to their residue. Ambiguous codons are retained and counted, with no assertion about their translation.

## Commands

```sh
java -jar omicsmatic.jar ete3 project --alignment aligned.fa --cds family.cds --out projection
java -jar omicsmatic.jar ete3 build --protein family.faa --runtime runtime --tree protein --fasttree /path/to/FastTree --out protein-run
java -jar omicsmatic.jar ete3 build --protein family.faa --cds family.cds --runtime runtime --tree codon --fasttree /path/to/FastTree --out codon-run
```

Review `WARNINGS.md` and `analysis-status.json` in the fresh output directory. **SKIP3** means a required file or dependency is unavailable. Supply the input or install the pinned runtime if permitted. Otherwise skip the analysis. **FAIL2** means the inputs, options or runtime output failed validation. Correct the reported problem and retry in a new directory.

## Installing ETE

Use the native `project` command without external software. For `build`, the [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC10849945.1/41586_2023_6955_MOESM1_ESM.pdf#page=1) specifies ETE3 3.1.2, Clustal Omega 1.2.4 and FastTree 2.1. The [installer](ete3/install.py) verifies the ETE source and three Linux binary packages. It creates a private environment with pinned Python dependencies, Clustal Omega, statAl 1.4.rev6 and its runtime library. Use an isolated Linux x86-64 environment with Python 3.8, venv and pip. This historical ETE release calls `base64.encodestring`, which Python 3.10 lacks. Use a fresh path without spaces or shell characters. The build never downloads tools automatically.

```sh
python3.8 docs/literature/ete3/install.py --allow-download --out runtime
```

If installation fails, leave the partial runtime unused. Check Python, binary wheel availability and host libraries. Reinstall into a new directory if permitted or skip the upstream analysis. The optional [FastTree step](fasttree/WORKFLOW.md) uses a separately installed 2.1.11 executable. The paper gives no patch version. Output `fasttree/results/tree.nwk` comes from that program. It uses the default protein model or nucleotide `-nt` with the codon alignment, without estimating dN/dS. A missing runtime skips the requested analysis. Request `--tree none` explicitly if alignment alone is useful.

## Validation and limitations

The [ETE workflow](https://github.com/etetoolkit/ete/blob/97e0ce9fab2f2286c69fb31577df75684613e769/ete3/tools/ete_build_lib/workflow/genetree.py) runs with an amino-acid identity switch threshold of 0.0, one CPU, a fixed Python hash seed of 0 and the P017 flags inside a new temporary directory. Input paths are staged under fixed names. ETE needs no image output. The Java checks preserve the full identifier set and ungapped residues and compare every projected codon with the ETE result when CDS is supplied. Use letters, digits and `_.@|-` in IDs. Supply plain or gzipped FASTA. Omit descriptions. Uppercase conversion and dot-to-gap conversion are explicit. Unsupported symbols, including stops and J/O/U protein residues, cause failure instead of automatic replacement.

[Zenodo 10242439](https://zenodo.org/records/10242439) contains 404,085 matching protein and tree entries. The supplied archives lack paired coding DNA. [families.py](ete3/families.py) joins both to the published family statistics and selects the first ocean-only family in archive order for each of eight prespecified member counts with maximum length up to 450. A stray editor file in the FASTA archive is ignored. The eight protein analyses cover 83 tips. All eight matched the deposited unrooted topology. NOVU8MOL has no informative internal split. Comparing the printed Newick values, 46 of 117 edge lengths and seven of 34 internal support values differed. Maximum absolute differences were 0.00152 and 0.05, respectively. No deposited tree matched byte for byte.

The [ETE NUP62 example](https://github.com/etetoolkit/cookbook/tree/022ee93e0bf6b48562a1de8e708334aabf889d5f/recipes/data) provides a separate paired check with 25 sequences and 11,175 codons. The protein and DNA alignments have 589 and 1,767 columns. Six ambiguous codons were retained. FastTree reported 12 ignored unknown characters. These checks do not establish the original study's coding DNA, nucleotide trees, selection estimates or family-wide reproducibility.

## Repeating the comparisons

Download the three Zenodo files named in [sources.json](ete3/sources.json) to `study` and verify the recorded hashes. Add the two NUP62 files to `inputs` after running the first command below. The other commands require the installed runtime. Use absolute paths for the JAR and FastTree, replacing the example paths. The reference script runs original ETE and FastTree independently. The second run compares every generated alignment and inferred tree by SHA-256. [edges.py](ete3/edges.py) compares the corresponding unrooted splits to the published Newick files.

```sh
python3 docs/literature/ete3/families.py study inputs
# Add the two NUP62 files to inputs here.
runtime/env/bin/python docs/literature/ete3/verify.py --inputs inputs --runtime runtime --fasttree /path/to/FastTree --out direct
runtime/env/bin/python docs/literature/ete3/verify.py --inputs inputs --runtime runtime --fasttree /path/to/FastTree --reference direct --jar /path/to/omicsmatic.jar --out checked
runtime/env/bin/python docs/literature/ete3/edges.py inputs direct
```
