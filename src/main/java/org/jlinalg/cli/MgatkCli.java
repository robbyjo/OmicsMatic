/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.input;

/** Human P144 four-site subset of the mgatk 0.7.0 tenx counters. */
final class MgatkCli {
    private MgatkCli() {}

    static final String HELP = """
            mitohpc mgatk --cells QC.tsv (--input MT.sam|MT.bam | --counts counts.tsv | --frequencies AF.tsv) --out NEW
              Use prefiltered, deduplicated human mitochondrial alignments and anonymized cells.
              QC columns are barcode, features, mitochondrial_percent. Count m.1227G>A,
              m.9369T>C, m.1230C>T and m.1233C>T. See docs/literature/mgatk.md.
              Alignment options [--tag CB] [--base-quality 0] [--map-quality 0] [--overlap false]
              Both thresholds are strict. Overlap mode requires lexical query-name order.
              [--profile methods|143b|hek293] defaults to the article Methods. See guide for differences.
              Optional [--expression normalized.tsv] [--adjust true] for P144 gene associations.
              SKIP3 missing input. FAIL2 invalid data. Inspect WARNINGS.md and analysis-status.json.
            """;

    private static boolean flag(Map<String,String> options, String key) throws IOException {
        return switch (options.getOrDefault(key,"false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use true or false for --" + key);
        };
    }

    private static int threshold(Map<String,String> options, String key, int max) throws IOException {
        try {
            int n = Integer.parseInt(options.getOrDefault(key,"0"));
            if (n >= 0 && n <= max) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Choose --" + key + " between 0 and " + max);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","cells","counts","frequencies","profile","tag","base-quality","map-quality",
                            "overlap","expression","adjust","out"));
            return VariantScoreAnalysis.execute("mitohpc","mgatk",opts,out,err,(dir,m,warnings) -> {
                boolean adjusted = flag(opts,"adjust"), reads = opts.containsKey("input");
                var profile = MgatkCounts.Profile.parse(opts.getOrDefault("profile","methods"));
                boolean supplied = opts.containsKey("frequencies");
                if ((reads ? 1 : 0) + (supplied ? 1 : 0) + (opts.containsKey("counts") ? 1 : 0) != 1)
                    throw new IOException("Choose exactly one of --input, --counts and --frequencies");
                if (adjusted && (supplied || profile == MgatkCounts.Profile.HEK293))
                    throw new IOException("Adjusted analysis requires four sites and the methods or 143b profile");
                m.put("profile",opts.getOrDefault("profile","methods"));
                if (!reads && !Collections.disjoint(opts.keySet(),Set.of("tag","base-quality","map-quality","overlap")))
                    throw new IOException("Remove alignment options when importing counts");
                if (adjusted && !opts.containsKey("expression")) throw new IOException("Supply --expression with --adjust true");
                var cells = input(opts,"cells");
                String key = reads ? "input" : supplied ? "frequencies" : "counts";
                var data = input(opts,key);
                var expression = opts.containsKey("expression") ? input(opts,"expression") : null;
                m.put("study","P144");
                m.put("mgatk","0.7.0");
                m.put("cells_sha256",cells.sha256());
                m.put(key + "_sha256",data.sha256());
                var counts = new MgatkCounts(cells.path(),profile);
                if (reads) {
                    String tag = opts.getOrDefault("tag","CB");
                    if (!tag.matches("[A-Za-z][A-Za-z0-9]")) throw new IOException("Supply a two-character SAM tag");
                    boolean overlap = flag(opts,"overlap");
                    int base = threshold(opts,"base-quality",93), map = threshold(opts,"map-quality",255);
                    m.put("overlap",overlap);
                    m.put("barcode_tag",tag);
                    m.put("base_quality_gt",base);
                    m.put("map_quality_gt",map);
                    counts.alignments(data.path(),base,map,overlap,tag);
                } else if (!supplied) counts.importCounts(data.path());
                var doses = supplied ? counts.frequencies(data.path(),dir,warnings) : counts.write(dir,adjusted,warnings);
                if (expression != null) {
                    m.put("expression_sha256",expression.sha256());
                    m.put("adjust",adjusted);
                    if (!doses.isEmpty()) MgatkAssociations.run(expression.path(),doses,dir,warnings,profile != MgatkCounts.Profile.METHODS);
                    expression.check();
                }
                data.check();
                cells.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mitohpc mgatk --help.");
            return 2;
        }
    }
}
