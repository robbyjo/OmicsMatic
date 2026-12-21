/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** shaPRS 1.21 LDRefBlend for an aligned, non-overlapping pair of signed LD blocks. */
final class ShaPrsLd {
    private ShaPrsLd() {}

    // Each coefficient includes the standard deviation in the denominator of the correlation.
    private record Coeff(double proximal, double adjunct) {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        Pin weights = input(opts, "weights"), a = input(opts, "ld-a"), b = input(opts, "ld-b");
        manifest.put("weights_sha256", weights.sha256());
        manifest.put("ld_a_sha256", a.sha256());
        manifest.put("ld_b_sha256", b.sha256());
        try (var left = FollowupSupport.textReader(a.path()); var right = FollowupSupport.textReader(b.path())) {
            String[] ids = header(left, "--ld-a");
            if (!Arrays.equals(ids, header(right, "--ld-b")))
                throw new IOException("Use identical SNP IDs and column order for --ld-a and --ld-b");
            Coeff[] c = coefficients(weights.path(), ids, manifest, warnings);
            // Two upper triangles use about as much memory as a single full square matrix.
            if (8L * ids.length * (ids.length + 1L) > Runtime.getRuntime().maxMemory())
                throw new IOException("Insufficient heap for two signed LD triangles. Use a smaller LD block or increase -Xmx");
            double[][] x = triangle(left, ids, "--ld-a");
            double[][] y = triangle(right, ids, "--ld-b");
            try (var out = Files.newBufferedWriter(dir.resolve("ld.tsv"))) {
                out.write("SNP\t" + String.join("\t", ids) + "\n");
                for (int i = 0; i < ids.length; i++) {
                    out.write(ids[i]);
                    for (int j = 0; j < ids.length; j++) {
                        int row = Math.min(i, j), offset = Math.abs(i - j);
                        double r = c[i].proximal * c[j].proximal * x[row][offset]
                                + c[i].adjunct * c[j].adjunct * y[row][offset];
                        if (!Double.isFinite(r) || Math.abs(r) > 1 + 1e-12)
                            throw new IOException("Invalid blended correlation between " + ids[i] + " and " + ids[j]);
                        out.write('\t');
                        out.write(Double.toString(r));
                    }
                    out.write('\n');
                }
            }
        }
        weights.check();
        a.check();
        b.check();
        warnings.add("Use independent samples and signed LD. Verify that each panel counts the corresponding "
                + "A1.x or A1.y allele in the weights. Matrix IDs alone cannot verify the counted alleles.");
    }

    private static Coeff[] coefficients(Path path, String[] ids, Map<String,Object> manifest,
                                        List<String> warnings) throws IOException {
        var index = new HashMap<String,Integer>();
        for (int i = 0; i < ids.length; i++) index.put(ids[i], i);
        var result = new Coeff[ids.length];
        int ignored = 0, flipped = 0;
        try (var table = open(path, "SNP", "lFDR", "SE_A", "SE_B", "A1.x", "A2.x", "A1.y", "A2.y", "rho")) {
            for (var row : table) {
                String id = field(row, "SNP");
                Integer i = index.get(id);
                if (i == null) {
                    ignored++;
                    continue;
                }
                if (result[i] != null) throw new IOException("Duplicate weight for " + id);
                if (number(field(row, "rho"), "rho") != 0)
                    throw new IOException("LDRefBlend requires rho=0 at " + id + ". Use independent reference panels");
                String a1 = allele(row, "A1.x"), a2 = allele(row, "A2.x");
                String b1 = allele(row, "A1.y"), b2 = allele(row, "A2.y");
                boolean swap = a1.equals(b2) && a2.equals(b1);
                if (a1.equals(a2) || !(swap || a1.equals(b1) && a2.equals(b2)))
                    throw new IOException("Align both LD allele pairs to the same strand at " + id);
                if (swap) flipped++;
                double local = number(field(row, "lFDR"), "lFDR");
                double sa = number(field(row, "SE_A"), "SE_A");
                double sb = number(field(row, "SE_B"), "SE_B");
                if (local < 0 || local > 1 || sa <= 0 || sb <= 0)
                    throw new IOException("Require lFDR in [0,1] and positive SE_A and SE_B at " + id);
                result[i] = scale(id, sa, sb, local, swap);
            }
        }
        for (int i = 0; i < ids.length; i++)
            if (result[i] == null) throw new IOException("Missing weight for LD variant " + ids[i]);
        manifest.put("variants", ids.length);
        manifest.put("rho", 0.0);
        manifest.put("flipped_variants", flipped);
        manifest.put("ignored_weight_rows", ignored);
        if (ignored > 0) warnings.add("Ignored " + ignored + " weight rows outside the selected LD block.");
        return result;
    }

    private static String allele(CSVRecord row, String key) throws IOException {
        String value = field(row, key);
        if (value.length() != 1 || "ACGT".indexOf(value.charAt(0)) < 0)
            throw new IOException("Use a single uppercase A, C, G or T in " + key + " at " + row.get("SNP"));
        return value;
    }

    private static Coeff scale(String id, double sa, double sb, double local, boolean swap) throws IOException {
        // Supplement §3.1. The proximal-only weight is 1 - lFDR. Flipping both SNPs preserves the sign.
        double a = 1 / (sa * sa), b = 1 / (sb * sb), total = a + b;
        double w = 1 - local;
        double sd = Math.sqrt(w * w / a + (1 - w * w) / total);
        double u = (a + w * b) / total / Math.sqrt(a) / sd;
        double v = (1 - w) * b / total / Math.sqrt(b) / sd;
        double norm = u * u + v * v;
        if (!Double.isFinite(norm) || Math.abs(norm - 1) > 1e-12)
            throw new IOException("Unrepresentable LD precision for " + id + ". Check both standard errors");
        return new Coeff(u, swap ? -v : v);
    }

    private static String[] header(BufferedReader in, String label) throws IOException {
        String[] columns = FinemapTables.fields(in.readLine());
        if (columns.length < 2 || !columns[0].equals("SNP"))
            throw new IOException("Expected a header starting with SNP and variant IDs for " + label);
        var seen = new HashSet<String>();
        for (int i = 1; i < columns.length; i++) {
            String id = columns[i];
            if (id.equals(".") || id.equals("NA") || !seen.add(id))
                throw new IOException("Missing or duplicate SNP ID in " + label + " header at column " + (i + 1));
        }
        return Arrays.copyOfRange(columns, 1, columns.length);
    }

    private static double[][] triangle(BufferedReader in, String[] ids, String label) throws IOException {
        var upper = new double[ids.length][];
        for (int i = 0; i < ids.length; i++) {
            String[] row = FinemapTables.fields(in.readLine());
            if (row.length != ids.length + 1 || !row[0].equals(ids[i]))
                throw new IOException("Expected row " + ids[i] + " with " + ids.length + " correlations in " + label);
            upper[i] = new double[ids.length - i];
            for (int j = 0; j < ids.length; j++) {
                double r = number(row[j + 1], "signed LD correlation");
                if (Math.abs(r) > 1 + 1e-12 || i == j && Math.abs(r - 1) > 1e-12)
                    throw new IOException("Use correlations in [-1,1] and a unit diagonal in " + label + " at " + ids[i]);
                if (i <= j) upper[i][j - i] = r;
                else if (upper[j][i - j] != r)
                    throw new IOException("Asymmetric LD in " + label + " at " + ids[i] + " and " + ids[j]);
            }
        }
        if (in.readLine() != null) throw new IOException("Extra rows in " + label + ". Supply a square LD matrix");
        return upper;
    }
}
