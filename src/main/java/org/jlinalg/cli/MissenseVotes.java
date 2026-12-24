/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.GwasCatalogTables.Table;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Apply study masks and bound agreement among supplied human annotations. */
final class MissenseVotes {
    private static final String HELP = """
            missense-votes coast --input annotations.tsv --build GRCh38 --out NEW
                chrom pos genomic_ref genomic_alt gene transcript consequence SIFT PolyPhen LoF
            missense-votes tally --input variants.tsv --build GRCh38 --sift-max X --polyphen-min Y --out NEW
                genome_build chrom pos ref alt transcript sift polyphen alphamissense_class
            Use GRCh37 or GRCh38 consistently. Supply tab-separated precomputed annotations.
            For tally enter inclusive cutoffs in [0,1]. Review unknown votes and max_positive.
            For coast review excluded rows and tied transcripts before using masks.tsv.
            Read WARNINGS.md. Exit 3 skips missing data. Exit 2 indicates invalid options or data.
            See docs/literature/missense-votes.md.
            """;
    private static final Set<String> TRUNCATING = Set.of(
            "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant");
    private static final Set<String> ALTERING = Set.of(
            "missense_variant", "inframe_deletion", "inframe_insertion", "stop_lost",
            "start_lost", "protein_altering_variant");
    private static final Set<String> MISSING = Set.of("", ".", "-", "NA", "unknown");

    private MissenseVotes() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            out.print(FiveVotes.HELP);
            return 0;
        }
        try {
            String mode = args[0];
            var allowed = new HashSet<>(List.of("input", "build", "out"));
            if (mode.equals("five")) allowed.addAll(FiveVotes.FLAGS);
            else if (mode.equals("tally")) allowed.addAll(List.of("sift-max", "polyphen-min"));
            else if (!mode.equals("coast")) throw new IOException("Select coast, tally or five");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("missense-votes", mode, opts, out, err, (dir, manifest, warnings) -> {
                String build = FollowupSupport.required(opts, "build");
                if (!Set.of("GRCh37", "GRCh38").contains(build))
                    throw new IOException("Specify GRCh37 or GRCh38");
                manifest.put("assembly", build);
                var data = new GwasCatalogTables(opts, manifest);
                warnings.add("Research use only. Verify build, alleles and source annotations. "
                        + "These summaries use supplied predictions and cannot establish clinical significance.");
                int n = mode.equals("five") ? FiveVotes.run(data, dir, build, opts, manifest, warnings)
                        : mode.equals("coast") ? coast(data, dir, warnings)
                        : tally(data, dir, build, opts, manifest, warnings);
                if (n == 0) throw new VariantScoreAnalysis.Unavailable("No annotation rows in --input");
                manifest.put("annotation_rows", n);
                data.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See missense-votes --help.");
            return 2;
        }
    }

    private record Allele(String chrom, int pos, String ref, String alt) {
        static Allele read(Table row, String prefix) throws IOException {
            var a = new Allele(row.id("chrom"), GwasCatalogTables.pos(row.id("pos")),
                    row.id(prefix + "ref"), row.id(prefix + "alt"));
            if (GwasCatalogTables.chrom(a.chrom) == null || a.pos < 1 || a.ref.equals(a.alt)
                    || !a.ref.matches("[ACGTN]+|-") || !a.alt.matches("[ACGTN]+|-"))
                throw row.invalid("Check chromosome, 1-based position and distinct uppercase alleles");
            return a;
        }
    }

    private record Key(Allele allele, String gene) {}

    private static final class Mask {
        int anno, rows, ties;
        void include(int value) {
            rows++;
            if (value > anno) {
                anno = value;
                ties = 0;
            }
            if (value == anno) ties++;
        }
    }

    // Preserve low-confidence categorical calls. Never reclassify from a rounded VEP score.
    private static int call(Table row, String name) throws IOException {
        String value = row.field(name);
        int i = value.indexOf('(');
        if (i >= 0) {
            if (i == 0 || !value.endsWith(")") ||
                    GwasCatalogTables.fraction(value.substring(i + 1, value.length() - 1)) == null)
                throw row.invalid("Expected " + name + " label with optional score in [0,1]");
            value = value.substring(0, i);
        }
        if (MISSING.contains(value)) return -1;
        if (name.equals("SIFT")) return switch (value) {
            case "deleterious", "deleterious_low_confidence" -> 1;
            case "tolerated", "tolerated_low_confidence" -> 0;
            default -> throw row.invalid("Unknown SIFT label " + value);
        };
        return switch (value) {
            case "probably_damaging", "possibly_damaging" -> 1;
            case "benign" -> 0;
            default -> throw row.invalid("Unknown PolyPhen label " + value);
        };
    }

    private static int coast(GwasCatalogTables data, Path dir, List<String> warnings) throws IOException {
        Map<Key, Mask> groups = new LinkedHashMap<>();
        Map<String, String> spellings = new HashMap<>();
        int n = 0, excluded = 0, selected = 0;
        try (Table row = data.open("input", "chrom", "pos", "genomic_ref", "genomic_alt", "gene",
                     "transcript", "consequence", "SIFT", "PolyPhen", "LoF");
             var out = output(dir, "rows.tsv", "source_line", "chrom", "pos", "genomic_ref",
                     "genomic_alt", "gene", "transcript", "anno", "reason")) {
            while (row.next()) {
                Allele a = Allele.read(row, "genomic_");
                String previous = spellings.putIfAbsent(GwasCatalogTables.chrom(a.chrom), a.chrom);
                if (previous != null && !previous.equals(a.chrom))
                    throw row.invalid("Mixed chromosome spellings. Use one prefix convention");
                String gene = row.id("gene");
                String transcript = row.id("transcript");
                var terms = Arrays.asList(row.id("consequence").split("&", -1));
                if (terms.stream().anyMatch(s -> !s.matches("[A-Za-z0-9_]+")))
                    throw row.invalid("Use VEP consequence names joined by &");
                String lof = row.field("LoF");
                if (!MISSING.contains(lof) && !lof.equals("LC") && !lof.equals("HC"))
                    throw row.invalid("Expected HC, LC or missing LoF");
                int sift = call(row, "SIFT"), pp = call(row, "PolyPhen");
                int anno = 0;
                String reason;
                boolean ptv = !Collections.disjoint(terms, TRUNCATING);
                if (ptv && lof.equals("HC")) {
                    anno = 3;
                    reason = "PTV";
                } else if (Collections.disjoint(terms, ALTERING)) {
                    reason = ptv ? "NO_HIGH_CONFIDENCE_LOF" : "OUTSIDE_MASK";
                } else if (sift < 0 || pp < 0) {
                    reason = "MISSING_CALL";
                } else if (sift != pp) {
                    reason = "DISAGREEMENT";
                } else {
                    anno = 1 + sift;
                    reason = sift == 1 ? "DMV" : "BMV";
                }
                n++;
                if (anno == 0) excluded++;
                out.printRecord(row.line, a.chrom, a.pos, a.ref, a.alt, gene, transcript, anno, reason);
                groups.computeIfAbsent(new Key(a, gene), key -> new Mask()).include(anno);
            }
        }
        try (var out = output(dir, "masks.tsv", "chrom", "pos", "genomic_ref", "genomic_alt", "gene",
                "anno", "transcripts", "top_ties")) {
            for (var e : groups.entrySet()) {
                var a = e.getKey().allele;
                var mask = e.getValue();
                if (mask.anno > 0) selected++;
                out.printRecord(a.chrom, a.pos, a.ref, a.alt, e.getKey().gene, mask.anno, mask.rows, mask.ties);
            }
        }
        warnings.add("Exclude anno 0 before testing. Review " + excluded + " unclassified rows in rows.tsv. "
                + selected + " of " + groups.size() + " allele–gene pairs have a qualifying call. "
                + "Use consistent allele normalization. Transcript totals count rows, including repeats.");
        if (selected == 0) warnings.add("No qualifying masks. Skip downstream association testing.");
        return n;
    }

    private static BigDecimal cutoff(Map<String,String> opts, String key) throws IOException {
        BigDecimal value = GwasCatalogTables.fraction(FollowupSupport.required(opts, key));
        if (value == null) throw new IOException("Specify --" + key + " in [0,1]");
        return value;
    }

    private static int vote(Table row, String column, BigDecimal threshold, boolean low) throws IOException {
        String text = row.field(column);
        if (MISSING.contains(text)) return -1;
        BigDecimal value = GwasCatalogTables.fraction(text);
        if (value == null) throw row.invalid("Expected " + column + " in [0,1] or a missing marker");
        int cmp = value.compareTo(threshold);
        return (low ? cmp <= 0 : cmp >= 0) ? 1 : 0;
    }

    private static int tally(GwasCatalogTables data, Path dir, String build, Map<String,String> opts,
                             Map<String,Object> manifest, List<String> warnings) throws IOException {
        BigDecimal max = cutoff(opts, "sift-max"), min = cutoff(opts, "polyphen-min");
        manifest.put("sift_max_inclusive", max.toString());
        manifest.put("polyphen_min_inclusive", min.toString());
        int n = 0, incomplete = 0;
        try (Table row = data.open("input", "genome_build", "chrom", "pos", "ref", "alt", "transcript",
                     "sift", "polyphen", "alphamissense_class");
             var out = output(dir, "rows.tsv", "source_line", "chrom", "pos", "ref", "alt", "transcript",
                     "sift_vote", "polyphen_vote", "alphamissense_vote", "positive", "unknown", "max_positive")) {
            while (row.next()) {
                if (!build.equals(row.field("genome_build"))) throw row.invalid("Input build differs from --build");
                Allele a = Allele.read(row, "");
                int s = vote(row, "sift", max, true), p = vote(row, "polyphen", min, false);
                String label = row.field("alphamissense_class");
                int am = switch (label) {
                    case "likely_pathogenic" -> 1;
                    case "likely_benign" -> 0;
                    case "ambiguous" -> -1;
                    default -> {
                        if (!MISSING.contains(label)) throw row.invalid("Unknown alphamissense_class " + label);
                        yield -1;
                    }
                };
                int yes = (s == 1 ? 1 : 0) + (p == 1 ? 1 : 0) + (am == 1 ? 1 : 0);
                int unknown = (s < 0 ? 1 : 0) + (p < 0 ? 1 : 0) + (am < 0 ? 1 : 0);
                if (unknown > 0) incomplete++;
                n++;
                out.printRecord(row.line, a.chrom, a.pos, a.ref, a.alt, row.id("transcript"),
                        s, p, am, yes, unknown, yes + unknown);
            }
        }
        warnings.add("Check the user-selected inclusive thresholds. " + incomplete + " rows have uncertain counts. "
                + "Votes of -1 are missing or ambiguous. Use positive through max_positive as bounds. "
                + "Repeated rows are preserved. These choices may differ from the authors' figure.");
        return n;
    }
}
