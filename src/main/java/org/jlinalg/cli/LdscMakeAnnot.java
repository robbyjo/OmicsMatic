/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.LdscIntervalSources.Track;
import org.jlinalg.genetics.LdscIntervals.Convention;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.LdscIntervalSources.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Stream binary SNP annotations in the exact input panel order. */
final class LdscMakeAnnot {
    private LdscMakeAnnot() {}
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static final String HELP = """
        ldsc-tools make-annot --bimfile PANEL.bim --genome-build GRCh37|GRCh38 --out NEW
          (--bed-file BED | --gene-set-file IDS --gene-coord-file COORD --windowsize BP
           | --annotations MANIFEST [--gene-coord-file COORD])
          [--name ANNOT] [--include-base true|false] [--coordinate bp|cm|retained-index]
          [--snp-convention one-base|p023-point]
        Use one sorted autosome per BIM and the same assembly throughout. No liftover.
        BED uses zero-based half-open intervals. COORD uses GENE CHR START END, one-based inclusive.
        MANIFEST is TSV with annotation, bed, gene_set, window. Use . for inactive fields.
        Default one-base uses [BP-1,BP). Only use p023-point for the distinct P023 BED rule.
        Check coverage.tsv, gene-audit.tsv and WARNINGS.md before using reference.tsv to compute LD scores.
        SKIP3: restore missing inputs. FAIL2: correct data or options and retry in a new directory.
        See docs/literature/ldsc-make-annot.md.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> opts;
        try {
            opts = options(args, Set.of("bimfile","genome-build","bed-file","gene-set-file","gene-coord-file",
                    "annotations","windowsize","name","coordinate","include-base","snp-convention","out"));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ldsc-tools make-annot --help.");
            return 2;
        }
        return execute("ldsc-tools", "make-annot", opts, out, err,
                (dir, manifest, warnings) -> annotate(opts, dir, manifest, warnings));
    }

    private static void annotate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws IOException {
        String build = required(opts,"genome-build"), unit = opts.getOrDefault("coordinate","bp");
        if (!Set.of("GRCh37","GRCh38").contains(build)) throw new IOException("Choose --genome-build GRCh37 or GRCh38");
        if (!Set.of("bp","cm","retained-index").contains(unit)) throw new IOException("Choose --coordinate bp, cm or retained-index");
        boolean base = bool(opts,"include-base",false);
        String rule = opts.getOrDefault("snp-convention","one-base");
        Convention convention = switch (rule) {
            case "one-base" -> Convention.ONE_BASE;
            case "p023-point" -> Convention.P023_POINT;
            default -> throw new IOException("Choose --snp-convention one-base or p023-point");
        };
        var inputs = new LdscIntervalSources(warnings);
        Path bim = inputs.pin(Path.of(required(opts,"bimfile")));
        try (var reader = textReader(bim)) {
            String first = reader.readLine();
            if (first == null || first.isBlank()) throw new IOException("Empty first BIM row");
            if (first.startsWith("\uFEFF")) first = first.substring(1);
            String chr = chromosome(fields(first)[0]);
            if (!chr.matches("[1-9]|1[0-9]|2[0-2]")) throw new IOException("Use a single BIM autosome 1 through 22");
            List<Track> tracks = inputs.load(opts, dir, chr, base);
            if (convention == Convention.P023_POINT) {
                if (tracks.stream().anyMatch(t -> !t.type().equals("bed")))
                    throw new IOException("p023-point is restricted to BED inputs");
                warnings.add("WARNING. P023 zero-width SNPs include the BED start. Use one-base for standard LDSC.");
            }
            var labels = new ArrayList<String>();
            if (base) labels.add("base");
            for (Track t : tracks) labels.add(t.name());
            manifest.put("genome_build_declared", build);
            manifest.put("chromosome", chr);
            manifest.put("snp_convention", rule);
            manifest.put("coordinate_units", unit.equals("retained-index") ? "retained-snp-index" : unit);
            manifest.put("annotations", labels);
            var panel = new Panel(chr, unit, convention, base, tracks);
            panel.write(reader, first, dir, String.join("\t", labels));
            panel.audit(dir, manifest, warnings);
        }
        inputs.verify(manifest);
    }

    private static BufferedWriter gzip(Path file) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(
                new GZIPOutputStream(Files.newOutputStream(file), 65536), StandardCharsets.UTF_8));
    }

    private static final class Panel {
        final String chr, unit;
        final Convention convention;
        final boolean base;
        final List<Track> tracks;
        final long[] counts;
        final Set<String> ids = new HashSet<>();
        int previous, ties, negativeCm;
        double lastCm;
        boolean varied;

        Panel(String chr, String unit, Convention convention, boolean base, List<Track> tracks) {
            this.chr = chr;
            this.unit = unit;
            this.convention = convention;
            this.base = base;
            this.tracks = tracks;
            counts = new long[tracks.size()];
        }

        void write(BufferedReader reader, String first, Path dir, String labels) throws IOException {
            try (var thin = gzip(dir.resolve("thin.annot.gz"));
                 var full = gzip(dir.resolve("reference.annot.gz"));
                 var table = Files.newBufferedWriter(dir.resolve("reference.tsv"))) {
                thin.write(labels + "\n");
                full.write("CHR\tBP\tSNP\tCM\t" + labels + "\n");
                table.write("variant\tcoordinate\t" + labels + "\n");
                var bits = new StringBuilder();
                int line = 0;
                for (String s = first; s != null; s = reader.readLine()) {
                    line++;
                    try {
                        String[] f = fields(s);
                        int bp = validate(f);
                        bits.setLength(0);
                        if (base) bits.append("1\t");
                        for (int i = 0; i < tracks.size(); i++) {
                            boolean hit = tracks.get(i).index().contains(bp, convention);
                            if (hit) counts[i]++;
                            if (i > 0) bits.append('\t');
                            bits.append(hit ? '1' : '0');
                        }
                        String row = bits.append('\n').toString();
                        String coordinate = switch (unit) {
                            case "cm" -> f[2];
                            case "bp" -> Integer.toString(bp);
                            default -> "retained-index";
                        };
                        thin.write(row);
                        full.write(chr + "\t" + bp + "\t" + f[1] + "\t" + f[2] + "\t" + row);
                        table.write(f[1] + "\t" + coordinate + "\t" + row);
                    } catch (IllegalArgumentException ex) {
                        throw new IOException("BIM line " + line + ": " + ex.getMessage(), ex);
                    }
                }
            }
        }

        int validate(String[] f) {
            if (f.length != 6 || !chromosome(f[0]).equals(chr))
                throw new IllegalArgumentException("Expected six BIM fields on chromosome " + chr);
            if (f[1].equals(".") || !ids.add(f[1]))
                throw new IllegalArgumentException("Missing or duplicate SNP ID " + f[1]);
            int bp = integerField(f[3]);
            if (bp < 1 || bp < previous) throw new IllegalArgumentException("Require positive nondecreasing BP");
            if (bp == previous) ties++;
            if (!DECIMAL.matcher(f[2]).matches()) throw new IllegalArgumentException("Invalid BIM cM");
            double cm = Double.parseDouble(f[2]);
            if (!Double.isFinite(cm) || unit.equals("cm") && previous != 0 && cm < lastCm)
                throw new IllegalArgumentException("Require finite cM, nondecreasing for --coordinate cm");
            if (cm < 0) negativeCm++;
            if (previous != 0 && cm != lastCm) varied = true;
            previous = bp;
            lastCm = cm;
            return bp;
        }

        void audit(Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
            int n = ids.size();
            manifest.put("bim_rows", n);
            manifest.put("negative_cm_rows", negativeCm);
            manifest.put("repeated_bp_rows", ties);
            if (ties > 0) warnings.add("WARNING. " + ties + " repeated positions. Each distinct SNP ID has one row. "
                    + "Check order before comparing to a position-only join.");
            if (unit.equals("cm") && !varied) warnings.add("WARNING. Constant cM map. Supply a genetic map or select bp before distance-based scoring.");
            try (var intervals = Files.newBufferedWriter(dir.resolve("intervals.bed"));
                 var summary = output(dir, "coverage.tsv", "annotation","source","window","source_intervals",
                         "on_chromosome","merged","variants","hits")) {
                if (base) summary.printRecord("base","background",".",".",".",".",n,n);
                for (int i = 0; i < tracks.size(); i++) {
                    Track t = tracks.get(i);
                    for (var r : t.index().regions())
                        intervals.write("chr" + chr + "\t" + r.start() + "\t" + r.end() + "\t" + t.name() + "\n");
                    summary.printRecord(t.name(),t.type(),t.type().equals("bed") ? "." : t.window(),
                            t.rows(),t.onChromosome(),t.index().regions().size(),n,counts[i]);
                    if (counts[i] == 0 || counts[i] == n)
                        warnings.add("WARNING. " + t.name() + " has " + counts[i] + " hits among " + n
                                + " variants. Check chromosome, build and coverage before fitting a constant annotation.");
                }
            }
        }
    }
}
