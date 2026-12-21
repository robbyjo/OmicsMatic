/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.RefGeneIndex.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human genomic location and coding-region selection from RefSeq coordinate tables. */
final class RefGeneRegions {
    private RefGeneRegions() {}
    private static final String HELP = """
            refgene annotate --build GRCh37|GRCh38 --refgene refGene.txt.gz --input TSV --out NEW
                [--near BP] [--splice BP]
            TSV fields: id build chrom start end. Use 1-based inclusive intervals and unique row IDs.
            Supply the matching UCSC 16-field human refGene dump. Default windows are 1000 bp
            beyond transcripts and 2 bp inside introns. Set a window to zero to disable it.
            Read regions.tsv, transcripts.tsv and WARNINGS.md. SKIP3 for missing inputs,
            FAIL2 for invalid inputs. These are region calls only. See docs/literature/refgene.md.
            """;
    private static final Map<String,String> BUILDS = Map.of(
            "28e7fe22cf1923a6887c7b60e6004c75987f810b8374d4d396021a34ac0410d1", "GRCh37",
            "58fbc18d60bcda5fd4635e71b99dffde09d6eb67995c7f9ded3af194eb789756", "GRCh38");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("annotate")) throw new IllegalArgumentException("Choose annotate");
            var opts = options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("build", "refgene", "input", "near", "splice", "out"));
            return VariantScoreAnalysis.execute("refgene", "annotate", opts, out, err,
                    (dir, manifest, warnings) -> annotate(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See refgene --help.");
            return 2;
        }
    }

    private static void annotate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws IOException {
        String build = required(opts, "build");
        if (!Set.of("GRCh37", "GRCh38").contains(build)) throw new IOException("Choose GRCh37 or GRCh38");
        int near = integer(opts, "near", 1000, 0, Integer.MAX_VALUE);
        int splice = integer(opts, "splice", 2, 0, Integer.MAX_VALUE);
        var pin = AnalysisFileSupport.input(opts, "refgene");
        manifest.put("refgene_sha256", pin.sha256());
        manifest.put("assembly", build);
        manifest.put("near_bp", near);
        manifest.put("splice_bp", splice);
        String known = BUILDS.get(pin.sha256());
        if (known != null && !known.equals(build))
            throw new IOException("The supplied UCSC refGene file is for " + known + ". Restore the matching build");
        if (known == null) warnings.add("Custom reference. Verify its genome build and completeness before using calls.");
        warnings.add("Location evidence only. Check reference release, isoforms and interval representation. "
                + "An exonic hit alone cannot establish an amino acid change.");
        var db = RefGeneIndex.read(pin.path(), manifest, warnings);
        var data = new GwasCatalogTables(opts, manifest);
        var seen = new HashSet<String>();
        int selected = 0, tied = 0;
        try (var t = data.open("input", "id", "build", "chrom", "start", "end");
             var regions = output(dir, "regions.tsv", "id", "build", "chrom", "start", "end", "function",
                     "genes", "left_genes", "left_distance", "right_genes", "right_distance", "coding_or_splice");
             var evidence = output(dir, "transcripts.tsv", "id", "refgene_line", "transcript", "gene", "strand",
                     "tx_start", "tx_end", "function", "selected")) {
            while (t.next()) {
                String id = t.id("id");
                if (id.equals(".") || !seen.add(id)) throw t.invalid("Use a unique observation id per row");
                if (!build.equals(t.field("build"))) throw t.invalid("Expected build " + build);
                String chrom = RefGeneIndex.chrom(t.field("chrom"));
                if (chrom == null || !db.chromosomes.containsKey(chrom))
                    throw t.invalid("Unknown or unrepresented chromosome. Restore the matching reference");
                int a = GwasCatalogTables.pos(t.field("start")), b = GwasCatalogTables.pos(t.field("end"));
                if (a < 1 || b < a) throw t.invalid("Check 1-based start and end");
                Chromosome index = db.chromosomes.get(chrom);
                var matches = index.nearby(a, b, near);
                var states = new ArrayList<EnumSet<Region>>();
                int best = Region.intergenic.priority;
                for (Transcript tx : matches) {
                    var hits = tx.regions(a, b, splice);
                    if (hits.isEmpty()) throw t.invalid("Missing region for transcript " + tx.name());
                    states.add(hits);
                    for (Region region : hits) best = Math.min(best, region.priority);
                }

                var functions = EnumSet.noneOf(Region.class);
                var genes = new TreeSet<String>();
                for (int i = 0; i < matches.size(); i++) {
                    Transcript tx = matches.get(i);
                    for (Region region : states.get(i)) {
                        boolean winner = region.priority == best;
                        if (winner) {
                            functions.add(region);
                            genes.add(tx.gene());
                        }
                        evidence.printRecord(id, tx.line(), tx.name(), tx.gene(), tx.forward() ? "+" : "-",
                                tx.start(), tx.end(), region, winner ? 1 : 0);
                    }
                }
                Flank left = Flank.NONE, right = Flank.NONE;
                if (matches.isEmpty()) {
                    functions.add(Region.intergenic);
                    left = index.left(a);
                    right = index.right(b);
                }
                boolean keep = best == Region.exonic.priority;
                if (keep) selected++;
                if (functions.size() > 1 || genes.size() > 1) tied++;
                regions.printRecord(id, build, chrom, a, b,
                        String.join(";", functions.stream().map(Region::name).toList()),
                        genes.isEmpty() ? "." : String.join(";", genes), left.genes(), left.distance(),
                        right.genes(), right.distance(), keep ? 1 : 0);
            }
        }
        if (seen.isEmpty()) throw new IOException("No human genomic intervals");
        manifest.put("observations", seen.size());
        manifest.put("coding_or_splice", selected);
        manifest.put("tied_calls", tied);
        if (tied > 0) warnings.add("Review " + tied + " tied rows in transcripts.tsv before assigning a single gene.");
        data.check();
        pin.check();
    }
}
