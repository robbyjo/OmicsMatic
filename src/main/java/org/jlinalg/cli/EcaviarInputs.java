/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.FinemapTables.fields;
import static org.jlinalg.cli.FinemapTables.number;

/** Verified, ordered eCAVIAR locus inputs, with explicit handling for original inputs lacking allele metadata. */
final class EcaviarInputs {
    private static final List<String> ANNOTATED_Z = List.of("rsid", "chromosome", "position", "allele1", "allele2", "z");

    static List<FinemapTables.Variant> study(Path z, Path axis, Path ld, boolean annotated,
                                            Path rawZ, Path rawLd) throws IOException {
        List<FinemapTables.Variant> zAxis = readAxis(z, true, annotated, rawZ);
        List<FinemapTables.Variant> ldAxis = readAxis(axis, false, annotated, null);
        sameAxis(zAxis, ldAxis, "Z scores and LD axis");
        try (var input = VisiumInputs.reader(ld); var out = Files.newBufferedWriter(rawLd)) {
            for (String line; (line = input.readLine()) != null;) {
                out.write(line);
                out.newLine();
            }
        }
        FinemapTables.denseLd(rawLd, zAxis.size(), false);
        return zAxis;
    }

    static void sameAxis(List<FinemapTables.Variant> first, List<FinemapTables.Variant> second, String pair) throws IOException {
        if (first.size() != second.size()) throw new IOException(pair + " contain different numbers of variants.");
        for (int i = 0; i < first.size(); i++) {
            if (!first.get(i).equals(second.get(i))) {
                throw new IOException(pair + " differ in ID, row order, position or allele orientation at row "
                        + (i + 1) + " (" + first.get(i).rsid() + ", " + second.get(i).rsid()
                        + "). Harmonize signed Z and LD axes before running eCAVIAR.");
            }
        }
    }

    private static List<FinemapTables.Variant> readAxis(Path file, boolean z, boolean annotated, Path rawZ) throws IOException {
        List<String> header = annotated ? (z ? ANNOTATED_Z : FinemapTables.AXIS)
                : (z ? List.of("rsid", "z") : List.of("rsid"));
        var seen = new HashSet<String>();
        var rows = new ArrayList<FinemapTables.Variant>();
        try (var input = VisiumInputs.reader(file); var out = z ? Files.newBufferedWriter(rawZ) : null) {
            String line = input.readLine();
            if (Arrays.asList(fields(line)).equals(header)) line = input.readLine();
            else if (annotated) throw new IOException("Expected " + String.join(" ", header) + " in " + file.getFileName());
            for (; line != null; line = input.readLine()) {
                String[] data = fields(line);
                if (data.length != header.size()) throw new IOException("Invalid row width in " + file.getFileName() + " at variant " + (rows.size() + 1));
                if (!seen.add(data[0])) throw new IOException("Duplicate variant ID " + data[0] + " in " + file.getFileName());
                if (data[0].equals(".") || data[0].equals("NA")) throw new IOException("Missing variant ID in " + file.getFileName());
                if (annotated) {
                    for (int i : new int[]{1, 3, 4})
                        if (data[i].equals(".") || data[i].equals("NA"))
                            throw new IOException("Missing coordinate or allele metadata for " + data[0]);
                }
                rows.add(annotated ? FinemapTables.Variant.read(data, 0)
                        : new FinemapTables.Variant(data[0], "", 0, "", ""));
                if (z) {
                    double value = number(data[data.length - 1], "Z score for " + data[0]);
                    out.write(data[0] + "\t" + value + "\n");
                }
            }
        }
        if (rows.isEmpty()) throw new IOException("Empty variant axis in " + file.getFileName());
        return rows;
    }

    static Map<String, Object> spectrum(Path ld, int n, String trait, List<String> warnings) throws IOException {
        long elements = (long) n * n;
        // Hold the dense diagnostic workspace only when spare heap supports multiple solver buffers.
        Runtime heap = Runtime.getRuntime();
        long available = heap.maxMemory() - (heap.totalMemory() - heap.freeMemory());
        if (elements > Integer.MAX_VALUE || elements * Double.BYTES > available / 10) {
            warnings.add("The " + trait + " LD spectrum exceeds the available Java diagnostic workspace. "
                    + "Check matrix definiteness separately before interpreting the original results.");
            return Map.of("status", "skipped-heap", "variants", n);
        }
        double[] matrix = new double[(int) elements];
        try (var in = Files.newBufferedReader(ld)) {
            for (int i = 0; i < n; i++) {
                String[] row = fields(in.readLine());
                for (int j = 0; j <= i; j++) {
                    double value = Double.parseDouble(row[j]);
                    matrix[i + n * j] = value;
                    matrix[j + n * i] = value;
                }
            }
        }
        try {
            double[] eigen = new jdistlib.accelerator.CpuComputeBackend().dsyev(matrix, n).eigenvalues();
            double minimum = Arrays.stream(eigen).min().orElseThrow();
            if (!Double.isFinite(minimum)) throw new ArithmeticException("nonfinite eigenvalue");
            long negative = Arrays.stream(eigen).filter(x -> x < -1e-7).count();
            if (negative > 0)
                warnings.add("The " + trait + " LD matrix has " + negative + " eigenvalues below -1e-7 "
                        + "(minimum " + minimum + "). The original input was passed through. Verify the LD panel "
                        + "and its precision before interpreting the posterior or comparing variant orders.");
            return Map.of("status", "completed", "minimum_eigenvalue", minimum,
                    "eigenvalues_below_minus_1e_7", negative, "diagnostic_triangle", "lower");
        } catch (RuntimeException failure) {
            warnings.add("The " + trait + " LD spectrum could not be evaluated. Check its definiteness separately.");
            return Map.of("status", "failed-diagnostic", "variants", n);
        }
    }

    private EcaviarInputs() {}
}
