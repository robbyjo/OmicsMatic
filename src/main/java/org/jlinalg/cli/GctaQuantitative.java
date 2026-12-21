/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.GctaWorkflowFiles.*;

/** Admission of one-step quantitative fastGWA results from the pinned executable. */
final class GctaQuantitative {
    private GctaQuantitative() {}

    static final String WARNING = """
            **QUANTITATIVE fastGWA.** Check the requested model, the fitted cohort, the MAF filter and
            source_absent_markers in model-objects.json. Review worker/result.log, especially variance,
            calibration and any original warnings. Negative residual variance or heritability above one
            requires investigation. Printed estimates are preserved without clamping. A mixed-model
            request that falls back to ordinary regression is rejected. To use linear regression,
            justify the independent-sample assumption and submit a new FASTGWA_LINEAR request.

            """;
    private static final String MLM = "Performing fastGWA mixed model association analysis...";
    private static final String LINEAR = "Performing fastGWA linear regression analysis...";
    private static final String[] HEADER = {"CHR","SNP","POS","A1","A2","N","AF1","BETA","SE","P"};

    static boolean supports(Object model) {
        return "FASTGWA_MLM".equals(model) || "FASTGWA_LINEAR".equals(model);
    }

    static void outputs(Path root, Map<String,Object> r, Prepared input, Map<String,Object> report)
            throws IOException {
        int n = input.samples().size();
        Path worker = root.resolve("worker");
        String log = GctaWorkflowAudit.log(worker.resolve("result.log"), r);
        var fit = fitted(log, r, n);
        var known = new HashMap<String,Variant>();
        for (Variant v : input.variants()) known.put(v.id(), v);
        var seen = new HashSet<String>();
        boolean[] first = {true};
        try (var bed = new BufferedInputStream(Files.newInputStream(root.resolve("inputs/genotypes.bed")))) {
            bed.skipNBytes(3);
            int[] next = {0};
            byte[] packed = new byte[(int)((n + 3L) / 4)];
            rows(worker.resolve("result.fastGWA"), r, number(r,"maximum_result_rows") + 1, f -> {
                if (first[0]) {
                    if (!Arrays.equals(f, HEADER)) throw new IOException("Unexpected quantitative fastGWA columns");
                    first[0] = false;
                    return;
                }
                width(f, HEADER.length, "quantitative association");
                Variant v = known.get(f[1]);
                if (v == null || !seen.add(v.id()) || v.ordinal() < next[0]
                        || Integer.parseInt(f[0]) != v.chromosome() || Long.parseLong(f[2]) != v.position()
                        || !f[3].equals(v.a1()) || !f[4].equals(v.a2()))
                    throw new IOException("Check fastGWA marker identity, order and alleles at " + f[1]);
                int called = whole(f[5], 1, n, "fastGWA called sample count");
                double af = finite(f[6],"AF1");
                finite(f[7],"BETA");
                double se = finite(f[8],"SE"), p = finite(f[9],"P");
                if (af < 0 || af > 1 || se <= 0 || p < 0 || p > 1)
                    throw new IOException("Invalid quantitative result for " + v.id());
                bed.skipNBytes((long)(v.ordinal() - next[0]) * packed.length);
                next[0] = v.ordinal() + 1;
                if (bed.readNBytes(packed, 0, packed.length) != packed.length)
                    throw new IOException("Truncated BED at " + v.id());
                checkCalls(packed, n, v.id(), called, af, ((Number)r.get("maf")).doubleValue());
            });
        }
        if (seen.isEmpty() || !has(log, "Saved " + seen.size() + " SNPs."))
            throw new IOException("Quantitative association count disagrees with source log or no variants passed");
        report.put("quantitative_fit", fit);
        report.put("association_rows", seen.size());
        report.put("source_absent_markers", input.variants().stream().map(Variant::id)
                .filter(id -> !seen.contains(id)).toList());
    }

    static void checkCalls(byte[] bed, int n, String id, int called, double af, double maf) throws IOException {
        int count = 0;
        long copies = 0;
        for (int i = 0; i < n; i++) {
            int code = (bed[i / 4] >>> (2 * (i % 4))) & 3;
            if (code == 1) continue;
            count++;
            copies += code == 0 ? 2 : code == 2 ? 1 : 0;
        }
        double exact = copies / (2.0 * count);
        // Original AF1 is printed to six significant digits. Compare the MAF on the BED scale.
        if (count != called || count == 0 || Math.abs(af - exact) > 5.01e-7
                || Math.min(exact, 1 - exact) + 1e-12 < maf)
            throw new IOException("Check fastGWA N, A1 frequency, MAF and BED data for " + id);
    }

    private static boolean has(String log, String line) {
        return log.lines().anyMatch(s -> s.strip().equals(line));
    }

    private static String[] match(String log, String pattern, String field) throws IOException {
        var m = Pattern.compile("^" + pattern + "\\h*$", Pattern.MULTILINE).matcher(log);
        if (!m.find()) throw new IOException("Missing fastGWA " + field);
        String[] fields = new String[m.groupCount()];
        for (int i = 0; i < fields.length; i++) fields[i] = m.group(i + 1);
        if (m.find()) throw new IOException("Duplicate fastGWA " + field);
        return fields;
    }

    static Map<String,Object> fitted(String log, Map<String,Object> request, int n) throws IOException {
        boolean mixed = "FASTGWA_MLM".equals(request.get("model"));
        if (!supports(request.get("model"))) throw new IOException("Expected a quantitative fastGWA model");
        if (mixed && (has(log, LINEAR) || log.contains("will use linear regression")))
            throw new IOException("GCTA switched to linear regression. No mixed-model result admitted. "
                    + "Review genetic variance and relatedness. Use FASTGWA_LINEAR only if independently justified");
        if (has(log, MLM) != mixed || has(log, LINEAR) == mixed)
            throw new IOException("Requested fastGWA model differs from fitted model");
        String samples = match(log, "After matching all the files, (\\d+) individuals to be included in the analysis\\.",
                "cohort count")[0];
        if (whole(samples, 1, Integer.MAX_VALUE, "matched samples") != n)
            throw new IOException("Original fastGWA fitted cohort differs from prepared sample count");
        var fit = new LinkedHashMap<String,Object>();
        fit.put("model", request.get("model"));
        fit.put("samples", n);
        if (!mixed) return fit;
        if (!has(log, "fastGWA-REML converged.") || !has(log, "Seed used: " + number(request,"seed")))
            throw new IOException("Missing fastGWA-REML convergence or requested calibration seed");
        for (String key : List.of("Vg","Ve")) {
            String[] fields = match(log, key + "\\h+(\\S+)\\h+(\\S+)", key);
            double estimate = finite(fields[0], key), se = finite(fields[1], key + " SE");
            if (se < 0) throw new IOException("Negative " + key + " SE");
            fit.put(key, estimate);
            fit.put(key + "_se", se);
        }
        double vp = finite(match(log, "Vp\\h+(\\S+)", "Vp")[0], "Vp");
        double gamma = finite(match(log, "Mean GRAMMAR-Gamma value = (\\S+)", "Gamma")[0], "Gamma");
        String[] h2 = match(log, "Heritability = (\\S+) \\(Pval = (\\S+)\\)", "heritability");
        double h = finite(h2[0],"heritability"), p = finite(h2[1],"heritability P");
        if (gamma <= 0 || vp <= 0 || p < 0 || p > 1)
            throw new IOException("Invalid fastGWA calibration or phenotype variance");
        fit.put("Vp", vp);
        fit.put("heritability", h);
        fit.put("heritability_p", p);
        fit.put("gamma", gamma);
        fit.put("review_variance", h < 0 || h > 1 || (double)fit.get("Ve") < 0 || (double)fit.get("Vg") < 0);
        return fit;
    }
}
