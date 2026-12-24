/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static java.nio.file.StandardOpenOption.*;
import static org.jlinalg.cli.PlinkLdPanel.*;

/** Pairwise-complete, unphased dosage correlation on a founder panel. */
final class PlinkNativeLd {
    private PlinkNativeLd() {}

    static void run(Map<String,String> options, Path input, Path sample, Path association, boolean p107,
                    Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String stat = options.getOrDefault("stat","r"), order = options.getOrDefault("allele-order","ref");
        if (!Set.of("r","r2").contains(stat) || !Set.of("ref","major").contains(order))
            throw new IOException("Choose --stat r|r2 and --allele-order ref|major");
        var clump = association == null ? null : PlinkNativeClump.settings(options, p107);
        manifest.put("engine","java");
        manifest.put("ld_mode","unphased");
        manifest.put("ld_missing","pairwise complete");
        try (var panel = PlinkLdPanel.read(options, input, sample, dir, manifest, warnings)) {
            if (clump != null) clump.run(panel, association, dir, manifest, warnings);
            else {
                manifest.put("stat", stat);
                matrix(panel, dir, stat.equals("r2"), order.equals("major"));
                PlinkDosageReports.matrix(dir, stat, order, panel.markers, manifest, warnings);
            }
        }
    }

    record Pair(int overlap, double r, double r2) {}

    private static double centered(int n, long product, long x, long y) {
        // n^2 * 16384^2 fits in a signed long up to 185363 founders.
        if (n <= 185363) return n * product - x * y;
        return BigInteger.valueOf(n).multiply(BigInteger.valueOf(product))
                .subtract(BigInteger.valueOf(x).multiply(BigInteger.valueOf(y))).doubleValue();
    }

    static Pair pair(char[] a, char[] b) {
        long sx = 0, sy = 0, xx = 0, xy = 0, yy = 0;
        int n = 0;
        for (int i = 0; i < a.length; i++) {
            if (a[i] == MISSING || b[i] == MISSING) continue;
            int x = a[i] - SCALE, y = b[i] - SCALE;
            n++;
            sx += x;
            sy += y;
            xx += x * x;
            xy += x * y;
            yy += y * y;
        }
        double denom = centered(n, xx, sx, sx) * centered(n, yy, sy, sy);
        if (denom == 0) return new Pair(n, Double.NaN, Double.NaN);
        double num = centered(n, xy, sx, sy);
        return new Pair(n, Math.max(-1, Math.min(1, num / Math.sqrt(denom))), Math.min(1, num * num / denom));
    }

    private static void matrix(PlinkLdPanel panel, Path dir, boolean squared, boolean major) throws IOException {
        int n = panel.sites.size();
        if (n > 400_000 || 8L*n*n > Files.getFileStore(dir).getUsableSpace())
            throw new IOException("Select a smaller locus for square LD. At least 8 bytes per matrix cell are required");
        Path file = dir.resolve("panel.unphased.vcor" + (squared ? "2" : "1") + ".bin");
        try (var vars = Files.newBufferedWriter(Path.of(file + ".vars"));
             var counts = Files.newBufferedWriter(dir.resolve("panel.acount"));
             var miss = Files.newBufferedWriter(dir.resolve("panel.vmiss"))) {
            counts.write("#CHROM\tID\tREF\tALT\tALT_CTS\tOBS_CT\n");
            miss.write("#CHROM\tPOS\tID\tMISSING_DOSAGE_CT\tMISSING_CT\tOBS_CT\n");
            for (Site s : panel.sites) {
                var m = panel.markers.get(s.id());
                vars.write(s.id() + "\n");
                counts.write(s.chr()+"\t"+s.id()+"\t"+m.ref()+"\t"+m.alt()+"\t"
                        + (s.sum()/(double) SCALE)+"\t"+(2L*s.called())+"\n");
                miss.write(s.chr()+"\t"+s.bp()+"\t"+s.id()+"\t"+(panel.samples-s.called())
                        +"\t"+s.hardMissing()+"\t"+panel.samples+"\n");
            }
        }
        // Compute each pair only once. Mirror each tile into row-major float64 output.
        int width = (int) Math.max(1, Math.min(128, (Runtime.getRuntime().maxMemory() / 16) / (4L * panel.samples)));
        double[][] block = new double[width][width];
        ByteBuffer line = ByteBuffer.allocate(8 * width).order(ByteOrder.LITTLE_ENDIAN);
        try (var matrix = FileChannel.open(file, CREATE_NEW, WRITE)) {
            for (int i = 0; i < n; i += width) {
                char[][] a = rows(panel, i, width);
                for (int j = 0; j <= i; j += width) {
                    char[][] b = i == j ? a : rows(panel, j, width);
                    for (int u = 0; u < a.length; ++u) {
                        for (int v = 0; v < b.length && (i != j || v <= u); ++v) {
                            Pair p = pair(a[u], b[v]);
                            boolean reverse = major && panel.sites.get(i+u).flip() != panel.sites.get(j+v).flip();
                            block[u][v] = squared ? p.r2 : reverse ? -p.r : p.r;
                            if (i == j) block[v][u] = block[u][v];
                        }
                    }
                    write(matrix, n, i, j, a.length, b.length, block, line, false);
                    if (i != j) write(matrix, n, j, i, b.length, a.length, block, line, true);
                }
            }
        }
    }

    private static char[][] rows(PlinkLdPanel panel, int start, int width) throws IOException {
        char[][] result = new char[Math.min(width, panel.sites.size() - start)][];
        for (int i = 0; i < result.length; ++i) result[i] = panel.row(start+i);
        return result;
    }

    private static void write(FileChannel matrix, int n, int i, int j, int rows, int cols,
                              double[][] block, ByteBuffer line, boolean transpose) throws IOException {
        for (int u = 0; u < rows; u++) {
            line.clear();
            for (int v = 0; v < cols; v++) line.putDouble(transpose ? block[v][u] : block[u][v]);
            line.flip();
            matrix.position(8L * ((long) (i+u) * n + j));
            while (line.hasRemaining()) matrix.write(line);
        }
    }
}
