/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.GreatDomains.check;

final class GreatCli {
    static final String HELP = """
        great domains --sizes CHROM.SIZES --tss TSS.tsv --rule oneClosest|basalPlusExtension|twoClosest
                      [--max-extension 1000000] [--basal-upstream 5000 --basal-downstream 1000]
        great associate --sizes CHROM.SIZES --domains DOMAINS.bed --regions PEAKS.bed
        great enrich --sizes CHROM.SIZES --domains DOMAINS.bed --background ALL.bed --foreground SELECTED.bed --gmt BP.gmt
        great test-counts --counts COUNTS.tsv
        Each command requires --assembly BUILD --out NEW_DIRECTORY. Use 'great domains' output or prepared
        computational/curated GREAT domains. TSS fields are chromosome, coordinate, strand and gene ID.
        Explicit-background enrichment requires an exact subset of the BED records and matching GMT gene IDs.
        Count tables have group, term, background, foreground, background_hits, foreground_hits (tab-separated).
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) { out.print(HELP); return 0; }
        try {
            if (args.length == 0) throw new IOException("Choose a GREAT operation");
            String op = args[0];
            List<String> inputs = switch(op) {
                case "domains" -> List.of("sizes","tss");
                case "associate" -> List.of("sizes","domains","regions");
                case "enrich" -> List.of("sizes","domains","background","foreground","gmt");
                case "test-counts" -> List.of("counts");
                default -> throw new IOException("Unknown GREAT operation: " + op);
            };
            Set<String> allowed = new HashSet<>(inputs);
            allowed.addAll(List.of("out","assembly"));
            if (op.equals("domains")) allowed.addAll(List.of("rule","max-extension","basal-upstream","basal-downstream"));
            var opts = options(Arrays.copyOfRange(args,1,args.length),allowed);
            String assembly = required(opts,"assembly");
            transaction(opts,"great-"+op,(directory,manifest) -> {
                Map<String,String> digests = new TreeMap<>();
                Map<String,Path> files = new HashMap<>();
                for (String key : inputs) {
                    Path f = Path.of(required(opts,key));
                    files.put(key, f);
                    digests.put(key, hash(f));
                }
                String warning = execute(op, opts, files, directory, manifest);
                for (String key : inputs) check(hash(files.get(key)).equals(digests.get(key)), "Input changed: " + key);
                manifest.put("input_sha256",digests);
                manifest.put("assembly",assembly);
                manifest.put("results_admitted",true);
                Files.writeString(directory.resolve("WARNINGS.md"),warning + "\n");
                if (!warning.isEmpty()) err.println("WARNING: " + warning);
            });
            out.println("Completed GREAT " + op + " in " + opts.get("out"));
            return 0;
        } catch (Exception e) {
            err.println("ERROR: " + e.getMessage() + "\nCheck the genome build, complete input tables and BED records. Retry with a new output directory. See great --help.");
            return 2;
        }
    }

    private static String execute(String op, Map<String,String> opts, Map<String,Path> files, Path dir,
                                  Map<String,Object> manifest) throws IOException {
        if (op.equals("test-counts")) {
            GreatEnrichment.write(dir.resolve("enrichment.tsv"), GreatEnrichment.readCounts(files.get("counts")), false);
            return "Count-table replay calculates raw probabilities. Adjusted probabilities require the full tested ontology.";
        }
        var sizes = GreatDomains.sizes(files.get("sizes"));
        if (op.equals("domains")) {
            String rule = required(opts,"rule");
            check(Set.of("oneClosest","twoClosest","basalPlusExtension").contains(rule),"Unknown GREAT rule");
            check(rule.equals("basalPlusExtension") || (!opts.containsKey("basal-upstream") && !opts.containsKey("basal-downstream")),
                    "Basal settings require basalPlusExtension");
            var domains = GreatDomains.compute(files.get("tss"),sizes,rule,integer(opts,"max-extension",1000000,0,Integer.MAX_VALUE),
                    integer(opts,"basal-upstream",5000,0,Integer.MAX_VALUE), integer(opts,"basal-downstream",1000,0,Integer.MAX_VALUE));
            try (var writer = Files.newBufferedWriter(dir.resolve("domains.bed"))) {
                for (var d : domains) {
                    var t = d.tss();
                    writer.write(String.join("\t",t.chr(),String.valueOf(d.start()),String.valueOf(d.end()),
                            t.gene(),String.valueOf(t.position()),t.strand()));
                    writer.newLine();
                }
            }
            manifest.put("domains",domains.size());
            return "Computational domains generated. Supply assembly-matched curated domains if required by the study.";
        }
        var domains = GreatDomains.domains(files.get("domains"), sizes);
        if (op.equals("enrich")) {
            var background = GreatDomains.regions(files.get("background"),sizes);
            var foreground = GreatDomains.regions(files.get("foreground"),sizes);
            var counts = GreatEnrichment.count(background,foreground,domains,files.get("gmt"),manifest);
            GreatEnrichment.write(dir.resolve("enrichment.tsv"),counts,true);
            return "BH correction covers every supplied GMT term. Compare FDR only for matching ontology versions and term filters.";
        }
        var regions = GreatDomains.regions(files.get("regions"),sizes);
        try (var writer = Files.newBufferedWriter(dir.resolve("associations.tsv"))) {
            writer.write("chr\tstart\tend\tregion\tleft_median\tgene\tsigned_tss_distance\n");
            GreatDomains.associate(regions,domains,(r,hits) -> {
                String prefix = String.join("\t",r.chr(),String.valueOf(r.start()),String.valueOf(r.end()),
                        r.name(),String.valueOf(r.midpoint())) + "\t";
                if (hits.isEmpty()) writer.write(prefix + "NONE\tNA\n");
                for (var hit : hits) {
                    var t = hit.tss();
                    long delta = (long)r.midpoint() - t.position();
                    writer.write(prefix + t.gene() + "\t" + (t.strand().equals("+") ? delta : -delta) + "\n");
                }
            });
        }
        manifest.put("regions",regions.size());
        return "";
    }

    private GreatCli() {}
}
