/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Human Mendelian disease annotations at GWAS loci. */
final class MendelVarCli {
    private MendelVarCli() {}

    private static final String OVERLAP = "overlap --intervals LOCI.tsv --annotations ANNOTATIONS.tsv "
            + "--genome-build BUILD --annotation-version RELEASE [--gene-upstream BP --gene-downstream BP] --out NEW";
    private static final String REVIEW = "review --input disease_overlap.txt --genome-build BUILD --annotation-version RELEASE "
            + "--fields FIELD,FIELD --keywords TERMS.txt [--hpo-obo hp.obo --do-obo doid.obo] --out NEW";
    private static final Set<String> HELP = Set.of("help", "-h", "--help");

    static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(a -> !a.equals("--no-log") && !a.equals("--no-config")).toArray(String[]::new);
        if (args.length == 0 || HELP.contains(args[0])) {
            out.println("MendelVar annotates human GWAS loci. Available commands");
            out.println("  mendelvar " + OVERLAP);
            out.println("  mendelvar " + REVIEW);
            out.println("  mendelvar original-overlap --help");
            out.println("  mendelvar study --help");
            return 0;
        }
        String operation = args[0];
        if (operation.equals("original-overlap")) return MendelVarUpstream.run(args, out, err);
        if (operation.equals("study")) return MendelVarStudy.run(args, out, err);
        boolean overlap = operation.equals("overlap");
        if (!overlap && !operation.equals("review")) {
            err.println("FAIL2. Unknown operation. See mendelvar --help.");
            return 2;
        }
        if (args.length == 2 && HELP.contains(args[1])) {
            out.println("mendelvar " + (overlap ? OVERLAP : REVIEW));
            out.println("Use GRCh37 or GRCh38 and an explicit annotation release. TSV inputs may be gzip-compressed.");
            if (overlap) {
                out.println("Loci columns: genome_build ID chrom interval_start interval_end. Coordinates are 1-based inclusive.");
                out.println("Annotation columns: genome_build annotation_version chrom gene_start gene_end strand "
                        + "gene_name alias_symbol hgnc_id Ensembl_gene_id and one or more disease-evidence columns.");
                out.println("Supply a canonical transcript interval per HGNC gene and one row per evidence record. "
                        + "Strand-specific gene flanks default to 0 bp. Output: disease_overlap.txt.");
            } else {
                out.println("Supply an original disease_overlap.txt or a native overlap table. Declare its source build and release. "
                        + "Filters match literal case-insensitive substrings in the named columns. Use one term per line.");
                out.println("Add --hpo-obo and/or --do-obo to search the names and definitions of the IDs in the selected hpo/do fields. "
                        + "Use release OBO files with data-version. The command retains original input IDs.");
                out.println("Outputs: selected.tsv and keyword-matches.tsv (data records numbered from 1). With OBO input, "
                        + "ontology-matches.tsv and ontology-unmapped.tsv report matches and unresolved IDs.");
            }
            return 0;
        }
        try {
            var allowed = overlap ? Set.of("intervals", "annotations", "genome-build", "annotation-version", "gene-upstream", "gene-downstream", "out")
                    : Set.of("input", "genome-build", "annotation-version", "fields", "keywords", "hpo-obo", "do-obo", "out");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("MendelVar", operation, opts, out, err, (work, manifest, warnings) -> {
                String build = FollowupSupport.required(opts, "genome-build");
                String release = FollowupSupport.required(opts, "annotation-version");
                if (!Set.of("GRCh37", "GRCh38").contains(build)) throw new IllegalArgumentException("Choose GRCh37 or GRCh38");
                if (Set.of("unknown", "na", ".", "latest").contains(release.toLowerCase(java.util.Locale.ROOT)))
                    throw new IllegalArgumentException("Supply the exact annotation release or source snapshot");
                manifest.put("genome_build", build);
                manifest.put("annotation_version", release);
                manifest.put("mendelvar_source_revision", "3b06b9f957d319f6cf4cfdc8de13a505951e0de2");
                for (String field : overlap ? List.of("intervals", "annotations") : List.of("input", "keywords"))
                    manifest.put(field + "_sha256", FollowupSupport.hash(input(opts, field)));
                if (overlap) {
                    int upstream = FollowupSupport.integer(opts, "gene-upstream", 0, 0, 20000);
                    int downstream = FollowupSupport.integer(opts, "gene-downstream", 0, 0, 20000);
                    manifest.put("gene_upstream_bp", upstream);
                    manifest.put("gene_downstream_bp", downstream);
                    MendelVarOverlap.overlap(input(opts, "intervals"), input(opts, "annotations"),
                            build, release, upstream, downstream, work, manifest);
                } else {
                    var ontologies = new java.util.LinkedHashMap<String,MendelVarOntology>();
                    for (String field : List.of("hpo", "do")) {
                        String option = field + "-obo";
                        if (opts.containsKey(option)) {
                            Path file = input(opts, option);
                            manifest.put(option + "_sha256", FollowupSupport.hash(file));
                            var ontology = MendelVarOntology.read(file, field.equals("hpo") ? "HP" : "DOID");
                            manifest.put(option + "_data_version", ontology.release());
                            ontologies.put(field, ontology);
                        }
                    }
                    MendelVarOverlap.review(input(opts, "input"), input(opts, "keywords"), FollowupSupport.required(opts, "fields"),
                            build, release, ontologies, work, manifest, warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mendelvar " + operation + " --help.");
            return 2;
        }
    }

    private static Path input(Map<String, String> opts, String key) {
        return Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
    }
}
