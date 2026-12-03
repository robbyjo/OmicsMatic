# Reproduce the Verkko comparisons

Use a new directory on Linux with free space for the reads, two mouse genomes, working assemblies and comparison copies. Restore the seven objects with the generation-qualified commands in REFERENCE-GCS.json and verify every SHA-256. Install the two explicit Verkko environments in separate version-named prefixes as described in the [command guide](../../verkko.md). Use minimap2 2.21-r1071 for the comparison alignments. Build the project with the executableJar Gradle task and copy the resulting omicsmatic-0.4.1.jar here. Copy the three scripts named below from tools/literature. Run these commands from the validation directory.

~~~sh
set -eu
prefix="$HOME/.local/opt/omicsmatic/verkko"
aligner="$HOME/.local/opt/omicsmatic/syri-1.6.3/bin/minimap2"

for edition in 1.3.1 2.0; do
  case "$edition" in 1.3.1) tag=131;; 2.0) tag=20;; esac
  PATH="$prefix/$edition/bin:$PATH" "$prefix/$edition/bin/verkko" \
    -d "$PWD/k12-$tag-direct" --hifi "$PWD/ecoli_hifi_subset24x.fastq.gz" \
    --nano "$PWD/ecoli_ont_subset50x.fastq.gz" --local --local-cpus 8 --local-memory 32
done

python3 verkko_trio_fixture.py C57.fna.gz CAST.fna.gz "$aligner" trio2
python3 verkko_trio_fixture.py C57.fna.gz CAST.fna.gz "$aligner" trio3 --shared-tracts
for control in trio2 trio3; do (
  cd "$control"
  export PATH="$prefix/1.3.1/bin:$PATH"
  for parent in 1 2; do
    meryl threads=4 memory=2 count compress k=30 output "all$parent.meryl" "parent$parent.fa"
  done
  for parent in 1 2; do
    meryl threads=4 memory=2 difference "all$parent.meryl" "all$((3-parent)).meryl" output "parent$parent.meryl"
  done
  rc=0
  verkko -d "$PWD/direct" --hifi "$PWD/hifi.fa" --nano "$PWD/nano.fa" \
    --hap-kmers "$PWD/parent1.meryl" "$PWD/parent2.meryl" trio \
    --local --local-cpus 8 --local-memory 32 >direct.log 2>&1 || rc=$?
  case "$control" in trio2) test "$rc" -eq 1;; trio3) test "$rc" -eq 0;; esac
); done
python3 verkko_validate.py "$prefix"
python3 verkko_compare.py "$aligner"
~~~

The validation script uses the packaged Java entry points. It runs the hybrid read example with both releases, submits the chromosome 19 diploid controls, summarizes the complete C57 and CAST deposited FASTAs, and tests unavailable and mismatched releases, identical and changed resumes, and an actively locked directory. Its public read runs use individual library options and the relative-path library sheet respectively. A host with fewer resources can run the assemblies, phasing and controls stages separately using the stage option.

The unmodified linear mouse templates in trio2 produced a graph with no links. Verkko 1.3.1 stopped in step 3b of processONT. The second control copies two precisely recorded 45 kb intervals from the C57 template into the CAST template before sampling reads. These deliberately shared intervals exercise graph branching and phasing. The second CAST template is synthetic. Both controls retain their own template checksums, coordinates, input reads and parental k-mer databases during validation.

The comparison script reports exact FASTA hashes and the union of aligned reference intervals. Matching bases divided by aligned columns measures alignment identity and includes indels. The K-12 comparison uses MG1655 NC_000913.3 as a reference. For trio phasing the target is the two known parent sequences together, so mappings show the parent supported by each haplotype. Read the orientation and parental assignment from the observed alignments. The native statistics comparison pairs every measure with the corresponding NCBI Datasets value for each accession. The generator fixes the random seed and records the exact parental intervals and sequence digests in truth.json.
