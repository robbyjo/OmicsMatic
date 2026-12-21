/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.genetics.CnvGeneCounts;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.CnvGeneInputs.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native P114 per-gene PLINK 1.07 segment exports on prepared calls. */
final class PlinkCnvGenes {
    static final String HELP = """
            plink-tools --task cnv-genes --cnv CALLS --fam FAM --regions RANGES --out NEW
                [--cnv-type all|del|dup] [--cnv-kb MIN] [--cnv-sites MIN]
                CNV header FID IID CHR BP1 BP2 TYPE SCORE SITES. Six-field FAM, phenotype 2 case or 1 control.
                One independent job per region row (CHR START END ID, no header, closed coordinates).
                summary.csv counts calls. See regions.tsv for distinct carriers, events.tsv for PLINK frequency.
                SKIP3 means restore inputs or eligible people. FAIL2 means correct inputs. Check WARNINGS.md.
                See docs/literature/plink-cnv.md.
            """;
    static final Set<String> ALLOWED = Set.of("task", "cnv", "fam", "regions", "cnv-type", "cnv-kb",
            "cnv-sites", "out", "options-file");

    private PlinkCnvGenes() {}

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools", "cnv-genes", opts, out, err, (dir, manifest, warnings) -> {
            PlinkToolsCli.validateOptions(opts, ALLOWED);
            if (parsed.recipeSha256() != null) manifest.put("recipe_sha256", parsed.recipeSha256());
            Filters filters = new Filters(opts.getOrDefault("cnv-type", "all"),
                    Double.parseDouble(opts.getOrDefault("cnv-kb", "0")),
                    Integer.parseInt(opts.getOrDefault("cnv-sites", "0")));
            var pins = new LinkedHashMap<String,Pin>();
            for (String key : List.of("cnv", "fam", "regions")) pins.put(key, input(opts, key));
            var fam = samples(pins.get("fam").path(), warnings);
            var ranges = regions(pins.get("regions").path());
            var groups = calls(pins.get("cnv").path(), fam, filters, dir, warnings);
            manifest.put("eligible_cases", Collections.frequency(fam.values(), 2));
            manifest.put("eligible_controls", Collections.frequency(fam.values(), 1));
            manifest.put("cnv_type", filters.type());
            manifest.put("minimum_kb", filters.kb());
            manifest.put("minimum_sites", filters.sites());
            report(dir, ranges, groups, manifest, warnings);
            var hashes = new LinkedHashMap<String,String>();
            for (var entry : pins.entrySet()) {
                Pin p = entry.getValue();
                p.check();
                if (!FollowupSupport.hash(p.path()).equals(p.sha256())) throw new IOException("Input changed during analysis");
                p.check();
                hashes.put(entry.getKey(), p.sha256());
            }
            manifest.put("input_sha256", hashes);
        });
    }

    private static void report(Path dir, List<Region> ranges, Map<Integer,List<Call>> groups,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        var index = new HashMap<Integer,CnvGeneCounts>();
        groups.forEach((chr, rows) -> index.put(chr, new CnvGeneCounts(rows.stream().map(Call::span).toList())));
        int empty = 0, repeated = 0;
        long total = 0;
        try (var summary = Files.newBufferedWriter(dir.resolve("summary.csv"));
             var sizes = output(dir, "regions.tsv", "region", "events", "carriers", "cases", "controls");
             var map = output(dir, "map.tsv", "region", "CHR", "SNP", "CM", "BP");
             var events = output(dir, "events.tsv", "region", "row", "FID", "IID", "CHR", "BP1", "BP2",
                     "TYPE", "SCORE", "SITES", "FREQ")) {
            summary.write("File Name,CopyN,Case,Control\n");
            for (Region r : ranges) {
                String gene = r.label();
                int chr = r.chr();
                var block = index.get(chr);
                if (block == null) {
                    sizes.printRecord(gene, 0, 0, 0, 0);
                    empty++;
                    continue;
                }
                var hits = block.overlapping(r.span()).stream().map(groups.get(chr)::get).toList();
                if (hits.isEmpty()) empty++;
                int[] frequencies = CnvGeneCounts.frequencies(hits.stream().map(Call::span).toList());
                var tally = new TreeMap<Integer,int[]>();
                var people = new HashSet<Id>();
                var positions = new TreeSet<Integer>();
                int cases = 0;
                for (int i = 0; i < hits.size(); i++) {
                    Call c = hits.get(i);
                    if (people.add(c.id()) && c.affected()) cases++;
                    tally.computeIfAbsent(c.type(), k -> new int[2])[c.affected() ? 0 : 1]++;
                    positions.add(c.span().start());
                    positions.add(c.span().end());
                    positions.add(c.span().end() + 1);
                    events.printRecord(gene, c.row(), c.id().fid(), c.id().iid(), chr, c.span().start(),
                            c.span().end(), c.type(), c.score(), c.sites(), frequencies[i]);
                }
                for (var entry : tally.entrySet()) {
                    String type = switch (entry.getKey()) {
                        case 1 -> "del";
                        case 3 -> "dup";
                        default -> entry.getKey().toString();
                    };
                    int[] a = entry.getValue();
                    CSVFormat.DEFAULT.print(gene + ".log", summary, true);
                    summary.write("," + type + "," + a[0] + "," + a[1] + "\n");
                }
                for (int bp : positions) map.printRecord(gene, chr, "p" + chr + "-" + bp, 0, bp);
                sizes.printRecord(gene, hits.size(), people.size(), cases, people.size() - cases);
                if (hits.size() > people.size()) repeated++;
                total += hits.size();
            }
        }
        manifest.put("regions", ranges.size());
        manifest.put("empty_regions", empty);
        manifest.put("regions_with_repeated_carriers", repeated);
        manifest.put("event_region_pairs", total);
        warnings.add("WARNING. summary.csv counts events. For distinct people check regions.tsv. "
                + repeated + " regions have repeated carriers. FREQ counts overlapping calls including self. "
                + "Review prior filtering and keep events.tsv private. No association P values are calculated.");
        if (empty > 0) warnings.add("WARNING. " + empty + " regions have no retained calls. "
                + "Check coordinate build, sample linkage, coverage and filters before interpreting zeros.");
    }
}
