/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.assembly;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Streaming scaffold and contig statistics in uncompressed nucleotide coordinates. */
public final class AssemblyContiguity {
    public record Metrics(long count, long bases, long maximum, long n50, long l50) {}
    public record Summary(Metrics scaffolds, Metrics contigs, long gc, long ambiguous, long ns, long gapRuns) {}

    private final int gapMin;
    private final List<Long> scaffolds = new ArrayList<>(), contigs = new ArrayList<>();
    private final Set<String> names = new HashSet<>();
    private long scaffold, contig, run, ns, gc, ambiguous, gaps;

    private AssemblyContiguity(int gapMin) {
        if (gapMin < 1) throw new IllegalArgumentException("Gap length must be positive");
        this.gapMin = gapMin;
    }

    private void endRun() {
        if (run >= gapMin) {
            if (contig > 0) contigs.add(contig);
            contig = 0;
            gaps++;
        } else {
            contig += run;
        }
        run = 0;
    }

    private void endScaffold() throws IOException {
        if (scaffold == 0) throw new IOException("Empty FASTA record");
        endRun();
        if (contig > 0) contigs.add(contig);
        scaffolds.add(scaffold);
        scaffold = contig = 0;
    }

    private static Metrics metrics(List<Long> lengths) {
        lengths.sort(Comparator.reverseOrder());
        long total = 0, covered = 0, count = 0;
        for (long length : lengths) total = Math.addExact(total, length);
        long half = total / 2 + total % 2;
        for (long length : lengths) {
            count++;
            covered += length;
            if (covered >= half) return new Metrics(lengths.size(), total, lengths.get(0), length, count);
        }
        return new Metrics(0, 0, 0, 0, 0);
    }

    public static Summary read(Path file, int gapMin) throws IOException {
        AssemblyContiguity counter = new AssemblyContiguity(gapMin);
        try (var raw = new BufferedInputStream(Files.newInputStream(file), 65536)) {
            raw.mark(2);
            boolean compressed = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            try (var data = compressed ? new GZIPInputStream(raw, 65536) : raw) {
                return counter.parse(data);
            }
        }
    }

    private Summary parse(InputStream in) throws IOException {
        byte[] block = new byte[65536];
        boolean start = true, header = false, afterId = false, record = false;
        StringBuilder id = new StringBuilder();
        for (int used; (used = in.read(block)) != -1;) {
            for (int i = 0; i < used; i++) {
                int b = block[i] & 255;
                if (b == '\n' || b == '\r') {
                    if (header && (id.isEmpty() || !names.add(id.toString())))
                        throw new IOException("Missing or duplicate FASTA record ID: " + id);
                    header = false;
                    start = true;
                } else if (start && b == '>') {
                    if (record) endScaffold();
                    record = true;
                    header = true;
                    start = afterId = false;
                    id.setLength(0);
                } else if (header) {
                    if (b == ' ' || b == '\t') afterId = true;
                    if (!afterId) id.append((char)b);
                } else {
                    if (!record) throw new IOException("Sequence before FASTA header");
                    start = false;
                    if (b >= 'a' && b <= 'z') b -= 32;
                    switch (b) {
                        case 'N' -> { run++; ns++; }
                        case 'G','C','A','T','R','Y','S','W','K','M','B','D','H','V' -> {
                            if (run > 0) endRun();
                            contig++;
                            if (b == 'G' || b == 'C') gc++;
                            else if (b != 'A' && b != 'T') ambiguous++;
                        }
                        default -> throw new IOException("Invalid FASTA sequence byte " + b + " in " + id);
                    }
                    scaffold++;
                }
            }
        }
        if (!record) throw new IOException("Missing FASTA record");
        endScaffold();
        return new Summary(metrics(scaffolds), metrics(contigs), gc, ambiguous, ns, gaps);
    }

    public static void write(Path file, Path output, int gapMin) throws IOException {
        Summary s = read(file, gapMin);
        try (var out = Files.newBufferedWriter(output, StandardOpenOption.CREATE_NEW)) {
            out.write("level\tcount\tbases\tmaximum_bp\tN50_bp\tL50\tgap_min_bp\tgap_runs\tN_bases\tGC_bases\tother_ambiguous_bases\n");
            for (var label : List.of("scaffold","contig")) {
                Metrics m = label.equals("scaffold") ? s.scaffolds() : s.contigs();
                out.write(String.join("\t", label, ""+m.count(), ""+m.bases(), ""+m.maximum(), ""+m.n50(), ""+m.l50(),
                        ""+gapMin, ""+s.gapRuns(), ""+s.ns(), ""+s.gc(), ""+s.ambiguous()) + "\n");
            }
        }
    }
}
