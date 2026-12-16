/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.math3.linear.LUDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.special.Erf;

/** Local adapter for the feature-level hm run documented in cellgeni/nf-fgwas. */
final class PhmOriginal {
    private PhmOriginal() {}

    static final Set<String> OPTIONS = Set.of("associations", "features", "cell-type", "atac-column",
            "executable", "timeout", "out");
    static final String HELP = """
            phm enrich-original --associations ASSOCIATIONS.tsv[.gz] --features FEATURES.tsv[.gz]
              --cell-type COLUMN --executable PATH --out NEW [--atac-column COLUMN --timeout SECONDS]
            Uses an installed PHM hm/fgwas_hm for one expression enrichment, adjusted for baseline.
            Associations require feature, log_bf and log_prior; group rows by feature. Optional variant IDs
            must be unique per feature. The optional ATAC column encodes SNP accessibility as 0 or 1.
            Feature table starts with feature and ends with baseline. Other columns name cell types.
            """;

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String supplied = opts.get("executable");
        if (supplied == null || supplied.isBlank()) throw new VariantScoreAnalysis.Unavailable(
                "Set --executable to an installed local PHM hm or the nf-fgwas fgwas_hm launcher.");
        Path exe = Path.of(supplied).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) throw new VariantScoreAnalysis.Unavailable(
                "Install the study team's nf-fgwas runtime and set --executable to its runnable fgwas_hm or hm.");
        var exePin = Impute5Original.Pin.read(exe);
        var assoc = Impute5Original.Pin.read(Path.of(FollowupSupport.required(opts,"associations")));
        var features = Impute5Original.Pin.read(Path.of(FollowupSupport.required(opts,"features")));
        String cell = FollowupSupport.required(opts,"cell-type");
        String atac = opts.get("atac-column");
        if (atac != null && (atac.isBlank() || Set.of("feature","variant","log_bf","log_prior").contains(atac)))
            throw new IOException("--atac-column must identify a distinct binary accessibility field.");
        int timeout = FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path work = Files.createTempDirectory(out, "hm-input-").toAbsolutePath();
        try {
            Path geneFile = work.resolve("features.gz"), snpFile = work.resolve("associations.gz");
            Map<String,Integer> ids = features(features.path(), cell, geneFile);
            var data = associations(assoc.path(), ids, atac, snpFile);
            Path original = out.resolve("original").toAbsolutePath();
            Files.createDirectory(original);
            var args = List.of(exe.toString(), "-v", "--ab-feature-level", "1.0", "100.0",
                    "-r", Integer.toString(data.rows()), "-f", Integer.toString(ids.size()), "-o", original.toString(),
                    "-i", snpFile.toString(), "-c", atac == null ? "I,B,O" : "I,B,O,C2",
                    "-j", geneFile.toString(), "-d", "S,S,N0,N0");
            Path log = out.resolve("original.log");
            int code = Impute5Original.process(args, log, work, timeout);
            if (code != 0) {
                String detail = Impute5Original.diagnostic(log);
                if (code == 126 || code == 127 || detail.contains("shared libraries"))
                    throw new VariantScoreAnalysis.Unavailable("Restore the original executable and its runtime libraries. " + detail);
                throw new IOException("PHM hm exited " + code + ". Check the feature design and original runtime. " + detail);
            }
            for (var pin : List.of(exePin, assoc, features)) pin.check();
            int absent = ids.size() - data.order().size();
            if (absent > 0) warnings.add(absent + (absent == 1
                    ? " feature has no supplied variants and was excluded by hm."
                    : " features have no supplied variants and were excluded by hm."));
            manifest.put("original_overflow_capped_rows", overflowWarnings(log, warnings));
            validateResult(original, out, cell, data, atac != null, manifest, warnings);
            manifest.put("association_rows", data.rows());
            manifest.put("input_features", ids.size());
            manifest.put("fitted_features", data.order().size());
            manifest.put("cell_type", cell);
            if (atac != null) manifest.put("atac_column", atac);
            manifest.put("associations_sha256", assoc.sha256());
            manifest.put("features_sha256", features.sha256());
            manifest.put("executable_sha256", exePin.sha256());
            manifest.put("feature_prior_alpha_beta", List.of(1.0,100.0));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    static long overflowWarnings(Path log, List<String> warnings) throws IOException {
        long occurrences = 0;
        try (var lines = Files.newBufferedReader(log)) {
            String line;
            while ((line = lines.readLine()) != null) {
                if (line.contains("Bayes factor is Inf at ") && line.contains(" row.")) occurrences++;
            }
        }
        if (occurrences > 0) warnings.add("Original hm reported Bayes-factor overflow in " + occurrences
                + (occurrences == 1 ? " association row" : " association rows")
                + " and substituted exp(500). Verify the natural-log BF scale before interpreting the result.");
        return occurrences;
    }

    private static BufferedWriter gzip(Path path) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(path)), StandardCharsets.UTF_8));
    }

    private static List<String> header(BufferedReader reader) throws IOException {
        String first = reader.readLine();
        if (first == null) throw new IOException("Supply a nonempty named TSV.");
        var h = Arrays.asList(first.split("\t",-1));
        if (h.stream().anyMatch(String::isBlank) || new HashSet<>(h).size() != h.size())
            throw new IOException("Supply unique nonblank TSV column names.");
        return h;
    }

    private static String[] fields(String line, int width) throws IOException {
        String[] values = line.split("\t",-1);
        if (values.length != width) throw new IOException("TSV row has " + values.length + " columns; expected " + width + ".");
        return values;
    }

    private static int column(List<String> header, String key) throws IOException {
        int i = header.indexOf(key);
        if (i < 0) throw new IOException("Missing required column " + key + ".");
        return i;
    }

    private static double number(String raw, String name) throws IOException {
        try {
            double value = Double.parseDouble(raw);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Supply a finite numeric value in " + name + ".");
    }

    static Map<String,Integer> features(Path source, String cell, Path dest) throws IOException {
        var ids = new LinkedHashMap<String,Integer>();
        try (var r = FollowupSupport.textReader(source); var w = gzip(dest)) {
            var h = header(r);
            if (h.size() < 3 || !h.get(0).equals("feature") || !h.get(h.size()-1).equals("baseline"))
                throw new IOException("Feature table must start with feature, name at least one cell type, and end with baseline.");
            int selected = column(h,cell);
            if (selected == 0 || selected == h.size()-1) throw new IOException("Select a named cell-type predictor.");
            String line;
            while ((line = r.readLine()) != null) {
                var v = fields(line,h.size());
                int id = ids.size()+1;
                if (v[0].isBlank() || ids.putIfAbsent(v[0],id) != null)
                    throw new IOException("Supply unique nonblank feature identifiers.");
                // hm's skipped columns do not affect the fit. Transport only generated IDs and numeric cells.
                w.write(id + "\t0\t" + number(v[selected],cell) + "\t" + number(v[h.size()-1],"baseline") + "\n");
            }
        }
        if (ids.isEmpty()) throw new IOException("Feature table has no observations.");
        return ids;
    }

    record Data(int rows, List<String> order) {}

    static Data associations(Path source, Map<String,Integer> ids, String atac, Path dest) throws IOException {
        var groups = new ArrayList<String>();
        var seenGroups = new HashSet<String>();
        var variants = new HashSet<String>();
        String last = null;
        int rows = 0;
        try (var r = FollowupSupport.textReader(source); var w = gzip(dest)) {
            var h = header(r);
            int f = column(h,"feature"), b = column(h,"log_bf"), p = column(h,"log_prior");
            int v = h.indexOf("variant"), a = atac == null ? -1 : column(h,atac);
            String line;
            while ((line = r.readLine()) != null) {
                var row = fields(line,h.size());
                String gene = row[f];
                Integer index = ids.get(gene);
                if (index == null) throw new IOException("Association feature is absent from the feature table: " + gene);
                if (!gene.equals(last)) {
                    if (!seenGroups.add(gene)) throw new IOException("Group all association rows for each feature together.");
                    groups.add(gene);
                    variants.clear();
                    last = gene;
                }
                if (v >= 0 && (row[v].isBlank() || !variants.add(row[v])))
                    throw new IOException("Supply one row per nonblank variant ID per feature.");
                w.write(index + "\t" + number(row[b],"log_bf") + "\t" + number(row[p],"log_prior"));
                if (a >= 0) {
                    double value = number(row[a],atac);
                    if (value != 0 && value != 1) throw new IOException("SNP accessibility requires a binary 0 or 1.");
                    w.write(value == 1 ? "\t1" : "\t0");
                }
                w.write("\n");
                rows = Math.incrementExact(rows);
            }
        }
        if (rows == 0) throw new IOException("No feature has a supplied association row.");
        return new Data(rows, List.copyOf(groups));
    }

    private static double[] doubles(Path file, int count) throws IOException {
        if (!Files.isRegularFile(file) || Files.size(file) != 8L * count)
            throw new IOException("Unexpected original output length for " + file.getFileName() + ". Check the upstream release.");
        var bytes = ByteBuffer.wrap(Files.readAllBytes(file)).order(ByteOrder.nativeOrder());
        double[] values = new double[count];
        for (int i=0; i<count; i++) {
            values[i] = bytes.getDouble();
            if (!Double.isFinite(values[i])) throw new IOException("Nonfinite value in original " + file.getFileName()
                    + ". Inspect the model design and association scale.");
        }
        return values;
    }

    static void validateResult(Path original, Path out, String cell, Data data, boolean atac,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        double[] param = doubles(original.resolve("feature_level.bin"),12);
        double[] pi = doubles(original.resolve("Pi1.bin"),data.order().size());
        double[] variant = doubles(original.resolve("variant_level.bin"),atac ? 2 : 0);
        var log = new LinkedHashMap<String,String>();
        for (String line : Files.readAllLines(original.resolve("log.txt"))) {
            int sep = line.indexOf(':');
            if (sep > 0) log.put(line.substring(0,sep).trim(),line.substring(sep+1).trim());
        }
        int iterations;
        try { iterations = Integer.parseInt(log.getOrDefault("N iterations","")); }
        catch (NumberFormatException e) { throw new IOException("Missing valid signed iteration count in original log.txt.",e); }
        manifest.put("likelihood",number(log.getOrDefault("Likelihood",""),"original likelihood"));
        manifest.put("signed_iterations",iterations);
        manifest.put("converged",iterations > 0);
        if (iterations <= 0) throw new IOException("Original hm reported nonconvergence (signed iteration count "
                + iterations + "). Review expression variation, collinearity and association inputs before retrying.");
        var info = MatrixUtils.createRealMatrix(3,3);
        for (int j=0; j<3; j++) for (int i=0; i<3; i++) info.setEntry(i,j,param[3+i+3*j]);
        var solver = new LUDecomposition(info,Double.MIN_VALUE).getSolver();
        double effect = param[1], se;
        boolean fallback = !solver.isNonSingular();
        if (!fallback) {
            var inv = solver.getInverse();
            fallback = 1 / (info.getNorm() * inv.getNorm()) < Math.ulp(1.0);
            se = Math.sqrt(inv.getEntry(1,1));
        } else se = Double.NaN;
        if (fallback) {
            effect = 0;
            se = 1;
            warnings.add("Feature information is singular. The published makeForest.R convention substitutes log OR 0 and SE 1; raw coefficients are retained.");
        } else if (!Double.isFinite(se) || se <= 0)
            throw new IOException("Original feature-level matrix produced an invalid standard error. Review the expression design.");
        try (var w = Files.newBufferedWriter(out.resolve("enrichment.tsv"))) {
            w.write("cell_type\tlog_or\tse\tci_lower\tci_upper\tp_value\tsingular_fallback\n");
            FollowupSupport.row(w,new String[]{cell,""+effect,""+se,""+(effect-1.96*se),""+(effect+1.96*se),
                    ""+Erf.erfc(Math.abs(effect/se)/Math.sqrt(2)), ""+fallback});
        }
        try (var w = Files.newBufferedWriter(out.resolve("feature-priors.tsv"))) {
            w.write("feature\tprobability\n");
            for (int i=0; i<pi.length; i++) {
                if (pi[i] < 0 || pi[i] > 1) throw new IOException("Original feature probability is outside [0,1].");
                FollowupSupport.row(w,new String[]{data.order().get(i),Double.toString(pi[i])});
            }
        }
        manifest.put("raw_feature_coefficients",List.of(param[0],param[1],param[2]));
        if (atac) manifest.put("atac_coefficient",variant[0]);
    }
}
