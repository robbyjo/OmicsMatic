/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;

/** hapROH 0.70 autosomal PostProcessing.call_roh and merge_called_blocks_custom. */
final class HaprohSegments {
    private HaprohSegments() {}
    static final Set<String> OPTIONS = Set.of("cutoff-post", "min-initial-cm", "min-final-cm",
            "max-gap-cm", "min-short-cm", "min-long-cm", "extend-snps");
    static final CSVFormat CSV = CSVFormat.DEFAULT.builder().setRecordSeparator("\n").get();
    static final List<String> HEADER = List.of("Start", "End", "StartM", "EndM", "length", "lengthM", "iid", "ch");
    static final String START_BP = "StartPosGRCh37", END_BP = "EndPosGRCh37";

    record Settings(double cutoff, double initialM, double finalM, double gapM,
                    double shortM, double longM, int extendSnps) {
        Settings {
            if (!Double.isFinite(cutoff) || cutoff < 0 || cutoff > 1 || extendSnps < 0)
                throw new IllegalArgumentException("Posterior cutoff must be in [0,1] and SNP extension nonnegative");
            for (double value : new double[]{initialM, finalM, gapM, shortM, longM})
                if (!Double.isFinite(value) || value < 0)
                    throw new IllegalArgumentException("Genetic lengths and gap must be finite and nonnegative");
        }
        static Settings defaults() { return new Settings(.999, .02, .04, .005, .02, .04, 0); }
    }

    static Settings settings(Map<String,String> options) {
        return new Settings(FollowupSupport.number(options, "cutoff-post", .999),
                cmOption(options, "min-initial-cm", 2) / 100, cmOption(options, "min-final-cm", 4) / 100,
                cmOption(options, "max-gap-cm", .5) / 100, cmOption(options, "min-short-cm", 2) / 100,
                cmOption(options, "min-long-cm", 4) / 100,
                FollowupSupport.integer(options, "extend-snps", 0, 0, Integer.MAX_VALUE));
    }

    static double cmOption(Map<String,String> options, String key, double fallback) {
        double value = FollowupSupport.number(options, key, fallback);
        if (value < 0) throw new IllegalArgumentException("--" + key + " must be nonnegative");
        return value;
    }

    record Block(long start, long end, double startM, double endM, long length, double lengthM,
                 String iid, String ch, Long startBp, Long endBp) {}
    record Call(List<Block> blocks, boolean physicalColumns) {
        Call { blocks = List.copyOf(blocks); }
    }

    static Call call(double[] posterior0, double[] mapM, long[] positions, String iid, String chromosome,
                     Settings cfg) {
        int n = posterior0.length;
        if (n == 0 || n != mapM.length || n != positions.length || iid.isBlank() || chromosome.isBlank())
            throw new IllegalArgumentException("Supply equal nonempty chromosome vectors and sample and chromosome identifiers");
        List<Block> initial = new ArrayList<>();
        int start = -1;
        boolean physicalColumns = false;
        for (int i = 0; i <= n; i++) {
            if (i < n) {
                double p = posterior0[i];
                if (!Double.isFinite(p) || p < 0 || p > 1 || !Double.isFinite(mapM[i]) || positions[i] < 0
                        || (i > 0 && (mapM[i] < mapM[i-1] || positions[i] < positions[i-1])))
                    throw new IllegalArgumentException("Invalid posterior, genetic map or physical coordinate at marker " + (i + 1));
                if (1.0 - p > cfg.cutoff()) {
                    if (start < 0) start = i;
                    continue;
                }
            }
            if (start < 0) continue;
            physicalColumns = true;
            if (mapM[i-1] - mapM[start] > cfg.initialM()) {
                int left = Math.max(0, start - cfg.extendSnps());
                int right = (int) Math.min(n, (long) i + cfg.extendSnps());
                // SNP extension changes marker/genetic ends only in the source routine.
                initial.add(new Block(left, right, mapM[left], mapM[right-1], right-left, mapM[right-1]-mapM[left],
                        iid, chromosome, positions[start], positions[i-1]));
            }
            start = -1;
        }
        List<Block> merged = merge(initial, cfg.gapM(), cfg.shortM(), cfg.longM(), true);
        return new Call(merged.stream().filter(b -> b.lengthM() > cfg.finalM()).toList(), physicalColumns);
    }

    /** Both upstream merge routines walk in input order; only the chromosome caller updates end BP. */
    static List<Block> merge(List<Block> ordered, double maxGap, double shortM, double longM, boolean updateBp) {
        List<Block> result = new ArrayList<>();
        for (Block next : ordered) {
            if (!result.isEmpty()) {
                int last = result.size() - 1;
                Block prev = result.get(last);
                if (next.iid().equals(prev.iid()) && next.ch().equals(prev.ch()) && next.startM()-prev.endM() < maxGap
                        && Math.min(prev.lengthM(),next.lengthM()) >= shortM && Math.max(prev.lengthM(),next.lengthM()) >= longM) {
                    result.set(last, new Block(prev.start(), next.end(), prev.startM(), next.endM(),
                            next.end()-prev.start(), next.endM()-prev.startM(), prev.iid(), prev.ch(),
                            prev.startBp(), updateBp ? next.endBp() : prev.endBp()));
                    continue;
                }
            }
            result.add(next);
        }
        return result;
    }

    /** CSVFormat handles escaping and inserts separators between successive fields. */
    record Records(BufferedWriter writer, CSVFormat format) implements AutoCloseable {
        void printRecord(List<?> fields) throws IOException {
            for (int i=0; i<fields.size(); i++) format.print(fields.get(i), writer, i==0);
            writer.write('\n');
        }
        void printRecord(Object... fields) throws IOException { printRecord(java.util.Arrays.asList(fields)); }
        @Override public void close() throws IOException { writer.close(); }
    }

    static Records records(Path file, CSVFormat format) throws IOException {
        return new Records(Files.newBufferedWriter(file), format);
    }

    static void write(Path file, Call calls) throws IOException {
        List<String> header = new ArrayList<>(HEADER);
        if (calls.physicalColumns()) header.addAll(List.of(START_BP, END_BP));
        try (var writer = records(file, CSV)) {
            writer.printRecord(header);
            for (Block b : calls.blocks()) {
                var values = new ArrayList<Object>(List.of(b.start(), b.end(), b.startM(), b.endM(),
                        b.length(), b.lengthM(), b.iid(), b.ch()));
                if (calls.physicalColumns()) {
                    values.add(b.startBp());
                    values.add(b.endBp());
                }
                writer.printRecord(values);
            }
        }
    }
}
