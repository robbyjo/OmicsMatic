/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.gwas;

import java.io.BufferedInputStream;
import java.io.DataInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;

/** GCTB banded sparse LD stored as consecutive little-endian index and float arrays per SNP. */
public final class GctbSparseLd {
    private GctbSparseLd() { }

    public record Variant(String id, int chromosome, int position, String a1, String a2,
                          float frequency, int first, int last, int count) { }
    public record Reference(List<Variant> variants, long entries) {
        public Reference { variants = List.copyOf(variants); }
    }
    private static final String HEADER = "Chrom ID GenPos PhysPos A1 A2 A2Freq Index WindStart WindEnd WindSize WindWidth N SamplVar LDsum";

    private static void require(boolean ok, String reason) throws IOException {
        if (!ok) throw new IOException(reason);
    }

    private static float finite(String text) throws IOException {
        float value = Float.parseFloat(text);
        require(Float.isFinite(value), "Nonfinite sparse LD metadata value");
        return value;
    }

    public static Reference readInfo(Path info) throws IOException {
        var variants = new ArrayList<Variant>();
        var seen = new HashSet<String>();
        long entries = 0;
        try (var input = Files.newBufferedReader(info)) {
            String line = input.readLine();
            require(line != null && HEADER.equals(line.strip().replaceAll("\\s+", " ")), "Expected GCTB banded sparse LD metadata");
            while ((line = input.readLine()) != null) {
                String[] f = line.strip().split("\\s+");
                int index = variants.size();
                require(f.length == 15 && Integer.parseInt(f[7]) == index && seen.add(f[1]), "Invalid sparse LD index or duplicate SNP");
                int chr = Integer.parseInt(f[0]), pos = Integer.parseInt(f[3]);
                int first = Integer.parseInt(f[8]), last = Integer.parseInt(f[9]), count = Integer.parseInt(f[10]);
                float af = finite(f[6]);
                require(chr > 0 && pos > 0 && (index == 0 || chr == variants.get(0).chromosome()) &&
                        first >= 0 && first <= index && index <= last && count > 0 && count <= 1L + last - first &&
                        af > 0 && af < 1 && !f[4].equals(f[5]) && finite(f[12]) > 0, "Invalid sparse LD metadata for " + f[1]);
                finite(f[2]); finite(f[11]); finite(f[13]); finite(f[14]);
                variants.add(new Variant(f[1], chr, pos, f[4], f[5], af, first, last, count));
                entries = Math.addExact(entries, count);
            }
        } catch (NumberFormatException error) {
            throw new IOException("Invalid numeric field in sparse LD metadata", error);
        }
        require(!variants.isEmpty(), "Empty sparse LD metadata");
        for (var v : variants) require(v.last() < variants.size(), "Sparse LD window extends beyond reference");
        return new Reference(variants, entries);
    }

    public static void validate(Reference ref, Path binary) throws IOException {
        scan(ref, binary, null);
    }

    /** Compute R times the supplied coefficient vector in original metadata order. */
    public static double[] multiply(Reference ref, Path binary, double[] coefficients) throws IOException {
        require(coefficients != null && coefficients.length == ref.variants().size(), "Coefficient vector must span the LD axis");
        for (double b : coefficients) require(Double.isFinite(b), "Nonfinite LD coefficient");
        return scan(ref, binary, coefficients);
    }

    private static double[] scan(Reference ref, Path binary, double[] coefficients) throws IOException {
        require(Files.size(binary) == Math.multiplyExact(ref.entries(), 8L), "Sparse LD size differs from metadata");
        double[] product = coefficients == null ? null : new double[coefficients.length];
        int[] columns = new int[0];
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(binary), 1 << 20))) {
            for (int row = 0; row < ref.variants().size(); row++) {
                Variant v = ref.variants().get(row);
                if (columns.length < v.count()) columns = new int[v.count()];
                int previous = -1;
                for (int i = 0; i < v.count(); i++) {
                    int col = Integer.reverseBytes(in.readInt());
                    require(col > previous && col >= v.first() && col <= v.last(), "Invalid sparse LD column order/window");
                    columns[i] = previous = col;
                }
                boolean diagonal = false;
                double sum = 0;
                for (int i = 0; i < v.count(); i++) {
                    float corr = Float.intBitsToFloat(Integer.reverseBytes(in.readInt()));
                    require(Float.isFinite(corr) && Math.abs(corr) <= 1.0001f, "Invalid sparse LD correlation");
                    if (columns[i] == row) {
                        require(Math.abs(corr - 1) <= 0.0001f, "Invalid sparse LD diagonal");
                        diagonal = true;
                    }
                    if (product != null) sum += corr * coefficients[columns[i]];
                }
                require(diagonal, "Sparse LD row lacks its diagonal");
                if (product != null) {
                    require(Double.isFinite(sum), "Sparse LD product overflow");
                    product[row] = sum;
                }
            }
            require(in.read() == -1, "Excess sparse LD data");
        }
        return product;
    }
}
