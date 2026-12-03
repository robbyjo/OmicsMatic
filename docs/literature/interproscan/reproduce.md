# Reproduce the crop annotation comparisons

Use a private Linux working directory. Restore the public inputs listed in REFERENCE-GCS.json and verify the SHA-256 of each restored file. The two wheat inputs are byte prefixes of versioned Zenodo files. Their entries give the exact prefix lengths and the MD5s of the complete deposited files. Reconstruct each protein panel with the input preparation script.

~~~sh
python3 interproscan_inputs.py
~~~

The millet panel uses translated coding sequences from BC264. The wheat panel uses spliced CDS from the high-confidence Kronos models on chromosome 1A. The script applies strand and exon phase checks and discards partial coding sequences. The cucumber panel uses the 9930 v3 RefSeq protein set. Each panel contains the first twelve eligible distinct sequences in source order, 80–800 residues long. The qualification records each protein’s identifier, length and MD5. The cucumber reference panel exercises the software on a study-related cultivar. The authors’ complete EVidenceModeler queries are a separate input.

Install each archived release in a directory named for its version beneath one prefix. The 5.52 release provides `initial_setup.py`, which works from the release directory without arguments. A release containing `setup.py` uses `python3 setup.py -f interproscan.properties`. Check the installer output and the executable’s `-version` result. Build the project executable JAR and place it, the three protein FASTAs, and `interproscan_run.py` and `interproscan_compare.py` in the working directory. Start each profile in a fresh result directory. The validation helper runs the historical indexer when the release only provides `initial_setup.py`.

~~~sh
prefix="$HOME/.local/opt/omicsmatic/interproscan"
for job in millet-pfam millet-all wheat-all cucumber-all aliases-pfam; do
  python3 interproscan_run.py "$job" "$prefix" /usr/lib/jvm/java-11-openjdk-amd64
done
~~~

The alias control reuses the first millet sequence with two identifiers and adds a two-residue no-hit query. The 5.73-104.0 runtime is retained on the authorized Linux host. Restore and index the two historical runtimes as described in the [command guide](../../interproscan.md).

The direct and packaged commands use equal protein inputs and options, GO and pathway flags matched by profile, and offline execution. Comparison retains the complete multiset of TSV records, including duplicate signatures, scores, coordinates, annotation text and empty fields. It permits differences in row order and the execution-date column. The independent Python calculation checks the native span union at residue resolution and compares every Pfam occurrence and protein–GO mapping.

To repeat the native wheat example, obtain the authors’ `interproscan_GO_Ath.py` at the pinned revision, save it as `authors_GO.py`, and restore `Gel.pep.tsv` from the reference manifest. The comparator executes the two original Python transformation functions on the released table and compares the selected result byte for byte. [Original functions](https://github.com/Lucio-Yang/Pan-genome/blob/18a837162977d7a331a702c5990df1bd8f29edee/05.Pan-syntenic_gene_analysis/2.Phylogenetic_analysis/GO_enrichment/interproscan_GO_Ath.py)

~~~sh
java -jar omicsmatic-0.4.1.jar interproscan --method summarize --matches Gel.pep.tsv \
  --wheat-selection true --out example-native
python3 interproscan_compare.py --out example-comparison.json
~~~
