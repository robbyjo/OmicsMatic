/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** P213. Partition by one-based GRCh37 POS, without changing genotype or chromosome encoding. */
final class MichiganImputationX {
    private MichiganImputationX() {}

    private enum Segment {
        PAR1, PAR2, NONPAR;

        static Segment at(int pos) throws IOException {
            if (pos < 1 || pos > 155270560) throw new IOException("Position outside GRCh37 X: " + pos);
            if (pos >= 60001 && pos <= 2699520) return PAR1;
            if (pos >= 154931044 && pos <= 155260560) return PAR2;
            return NONPAR;
        }
    }

    private static final class Input implements Closeable {
        final BufferedReader reader;
        final List<String> header = new ArrayList<>();
        final Set<String> alleles = new HashSet<>();
        final Boolean expectPar;
        int width, pos;
        String line;
        Segment segment;

        Input(Path path, Boolean expectPar) throws IOException {
            this.expectPar = expectPar;
            reader = FollowupSupport.textReader(path);
            try {
                String h;
                while ((h = reader.readLine()) != null && h.startsWith("##")) header.add(h);
                if (header.isEmpty() || !header.get(0).startsWith("##fileformat=VCFv4.")
                        || h == null || !h.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                    throw new IOException("Expected a VCF 4 header with sample columns in " + path);
                header.add(h);
                String[] columns = h.split("\t", -1);
                width = columns.length;
                Set<String> samples = new HashSet<>();
                for (int i = 9; i < width; ++i)
                    if (columns[i].isBlank() || !samples.add(columns[i]))
                        throw new IOException("Missing or duplicate VCF sample ID in " + path);
                advance();
            } catch (IOException | RuntimeException e) {
                reader.close();
                throw e;
            }
        }

        void advance() throws IOException {
            line = reader.readLine();
            if (line == null) return;
            // Avoid splitting millions of individual genotype fields into temporary strings.
            String[] v = line.split("\t", 6);
            if (v.length < 6 || line.chars().filter(c -> c == '\t').count() != width - 1
                    || v[3].isBlank() || v[4].isBlank())
                throw new IOException("Invalid VCF row or sample count after X:" + pos);
            int next = Integer.parseInt(v[1]);
            if (next < pos) throw new IOException("Sort each VCF by increasing POS before analysis");
            segment = Segment.at(next);
            boolean par = segment != Segment.NONPAR;
            switch (v[0]) {
                case "X", "chrX", "23" -> { }
                case "XY", "chrXY", "25" -> {
                    if (!par) throw new IOException("PAR chromosome label outside a PAR at " + next);
                }
                default -> throw new IOException("Supply X only, found " + v[0]);
            }
            if (expectPar != null && expectPar != par)
                throw new IOException("Wrong partition for X:" + next + ". Check hg19 PAR boundaries");
            if (next != pos) alleles.clear();
            if (!alleles.add(v[3] + "\t" + v[4]))
                throw new IOException("Duplicate X variant at " + next + ". Resolve duplicate allele rows first");
            pos = next;
        }

        public void close() throws IOException { reader.close(); }
    }

    private static void write(BufferedWriter writer, String line) throws IOException {
        writer.write(line);
        writer.write('\n');
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings, boolean join) throws Exception {
        if (!"hg19".equals(FollowupSupport.required(opts, "build")))
            throw new IOException("Use --build hg19 only for GRCh37 data. No liftover is performed");
        var first = AnalysisFileSupport.input(opts, join ? "par" : "vcf");
        var second = join ? AnalysisFileSupport.input(opts, "nonpar") : null;
        long[] counts = new long[Segment.values().length];
        try (var a = new Input(first.path(), join ? Boolean.TRUE : null);
                var b = join ? new Input(second.path(), false) : null;
                var primary = Files.newBufferedWriter(dir.resolve(join ? "joined.vcf" : "par.vcf"));
                var other = join ? null : Files.newBufferedWriter(dir.resolve("nonpar.vcf"))) {
            if (join && !a.header.equals(b.header))
                throw new IOException("VCF headers and sample order must match exactly. Reconcile before joining");
            for (String h : a.header) {
                write(primary, h);
                if (!join) write(other, h);
            }
            while (a.line != null || (join && b.line != null)) {
                Input row = !join || b.line == null || (a.line != null && a.pos < b.pos) ? a : b;
                write(join || row.segment != Segment.NONPAR ? primary : other, row.line);
                ++counts[row.segment.ordinal()];
                row.advance();
            }
            manifest.put("samples", a.width - 9);
        }
        first.check();
        if (join) second.check();
        manifest.put("source_sha256", join ? Map.of("par", first.sha256(), "nonpar", second.sha256())
                : Map.of("vcf", first.sha256()));
        manifest.put("partition", "GRCh37 X POS inclusive PAR1 60001-2699520, PAR2 154931044-155260560");
        try (var t = VariantScoreAnalysis.output(dir, "summary.tsv", "segment", "records")) {
            for (Segment s : Segment.values()) {
                long n = counts[s.ordinal()];
                t.printRecord(s.name(), n);
                if (n == 0) warnings.add("No " + s + " rows. Check the input interval and genome build.");
            }
        }
    }
}
