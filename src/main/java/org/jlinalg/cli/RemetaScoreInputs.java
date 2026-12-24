/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** HTPv4 quantitative scores, REGENIE sets, and REMETA ld-deflate text in matching gene order. */
final class RemetaScoreInputs implements AutoCloseable {
    record Gene(String name, int chr, int pos, Map<String,String> annotations, List<String> adjust) {}
    record Stats(double score, double variance, double aaf, double aac, int n) {}
    record Study(String name, Map<String,Stats> scores, BufferedReader ld) {}
    record Data(double[] u, double[][] v, double[] aac, long[] an, double[] max, boolean[] within, int[] counts) {}
    private final List<Study> studies = new ArrayList<>();
    private final List<Pin> pins = new ArrayList<>();
    private final Map<String,Integer> wanted = new HashMap<>();
    private final Map<String,String> alleles = new HashMap<>();
    private final Map<String,String> identifiers = new HashMap<>();
    private final List<String> warnings;
    private final String trait;
    private String model;
    private long reoriented, corrected, unavailable, missing, unused;
    final List<Gene> genes = new ArrayList<>();
    final Map<String,Set<String>> masks = new LinkedHashMap<>(), groups = new LinkedHashMap<>();

    RemetaScoreInputs(String trait, List<String> warnings) {
        this.trait = trait;
        this.warnings = warnings;
    }

    private Path pin(Path path) throws IOException {
        var p = Pin.read(path.toAbsolutePath().normalize());
        pins.add(p);
        return p.path();
    }

    private Path pin(Map<String,String> opts, String key) throws IOException {
        return pin(Path.of(required(opts, key)));
    }

    private static int pos(String s) throws IOException {
        return positive(s, "position or chromosome");
    }

    private static String[] parts(String line, int n, String where) throws IOException {
        if (line == null) throw new IOException("Missing line in " + where);
        String[] fields = line.strip().split("\\s+");
        if (fields.length != n || fields[0].isEmpty()) throw new IOException("Malformed " + where + " line " + line);
        return fields;
    }

    private static Set<String> csv(String names) throws IOException {
        var ids = new LinkedHashSet<String>();
        for (String id : names.split(",", -1))
            if (id.isBlank() || !ids.add(id)) throw new IOException("Invalid or repeated identifier in " + names);
        return ids;
    }

    private void want(String id, int chr) throws IOException {
        Integer prev = wanted.putIfAbsent(id, chr);
        if (prev != null && prev != chr) throw new IOException("Conflicting chromosomes for " + id);
    }

    private static void definitions(Path file, Map<String,Set<String>> dest) throws IOException {
        try (var in = textReader(file)) {
            for (String line; (line = in.readLine()) != null;) {
                var f = parts(line, 2, "mask or group");
                if (f[0].contains(".") || dest.putIfAbsent(f[0], csv(f[1])) != null)
                    throw new IOException("Check mask/group name " + f[0] + " for repeats or periods");
            }
        }
    }

    void read(Map<String,String> opts, TableWriter audit) throws IOException {
        definitions(pin(opts, "mask-def"), masks);
        if (opts.containsKey("genep-def")) {
            definitions(pin(opts, "genep-def"), groups);
            for (var g : groups.entrySet())
                if (!masks.keySet().containsAll(g.getValue())) throw new IOException("Unknown mask in " + g.getKey());
        } else groups.put("ALL", Set.copyOf(masks.keySet()));
        var byName = new LinkedHashMap<String,Gene>();
        try (var in = textReader(pin(opts, "set-list"))) {
            for (String line; (line = in.readLine()) != null;) {
                var f = parts(line, 4, "set-list");
                var g = new Gene(f[0], pos(f[1]), pos(f[2]), new LinkedHashMap<>(), new ArrayList<>());
                if (g.chr > 22 || byName.putIfAbsent(g.name, g) != null)
                    throw new IOException("Use unique autosomal sets for " + g.name);
                for (String id : csv(f[3])) {
                    want(id, g.chr);
                    g.annotations.put(id, null);
                }
            }
        }
        genes.addAll(byName.values());
        var categories = new HashSet<String>();
        try (var in = textReader(pin(opts, "anno-file"))) {
            for (String line; (line = in.readLine()) != null;) {
                var f = parts(line, 3, "annotation");
                var g = byName.get(f[1]);
                if (g == null || !g.annotations.containsKey(f[0])) { unused++; continue; }
                if (g.annotations.put(f[0], f[2]) != null) throw new IOException("Duplicate annotation for " + f[0] + " in " + g.name);
                categories.add(f[2]);
            }
        }
        for (var g : genes) for (var e : g.annotations.entrySet())
            if (e.getValue() == null) throw new IOException("Supply annotation for " + e.getKey() + " in " + g.name);
        for (var e : masks.entrySet())
            if (Collections.disjoint(categories, e.getValue())) throw new IOException("No matching annotation for mask " + e.getKey());
        if (opts.containsKey("condition-map")) {
            try (var in = textReader(pin(opts, "condition-map"))) {
                for (String line; (line = in.readLine()) != null;) {
                    var f = parts(line, 2, "condition-map");
                    Gene g = byName.get(f[0]);
                    if (g == null || !g.adjust.isEmpty()) throw new IOException("Unknown or duplicate conditioning gene " + f[0]);
                    for (String id : csv(f[1])) {
                        if (g.annotations.containsKey(id)) throw new IOException("Remove conditioning variant from test set " + id);
                        want(id, g.chr);
                        g.adjust.add(id);
                    }
                }
            }
            for (Gene g : genes) if (g.adjust.isEmpty()) throw new IOException("Supply conditioning IDs for " + g.name);
        }
        Path index = pin(opts, "studies");
        var cohorts = new HashSet<String>();
        var sources = new HashSet<String>();
        try (var rows = open(index, "cohort", "htp", "ld")) {
            for (var row : rows) {
                String cohort = field(row, "cohort");
                if (!cohorts.add(cohort)) throw new IOException("Duplicate cohort " + cohort);
                Path htp = pin(index.resolveSibling(field(row, "htp")));
                if (!sources.add(pins.get(pins.size()-1).sha256())) throw new IOException("Repeated HTP input for " + cohort);
                Path ld = pin(index.resolveSibling(field(row, "ld")));
                var scores = scores(htp, cohort, audit);
                studies.add(new Study(cohort, scores, textReader(ld)));
            }
        }
        if (studies.isEmpty()) throw new IOException("Provide at least one cohort with HTP and LD files");
        for (String id : wanted.keySet()) if (!alleles.containsKey(id)) throw new IOException("No HTP record for " + id);
    }

    private Map<String,Stats> scores(Path file, String cohort, TableWriter audit) throws IOException {
        var result = new HashMap<String,Stats>();
        var seen = new HashSet<String>();
        try (var in = textReader(file)) {
            String header = in.readLine();
            if (!RemetaHtp.HEADER.equals(header) && !("#" + RemetaHtp.HEADER).equals(header))
                throw new IOException("Expected tab-separated HTPv4 header in " + file);
            for (String line; (line = in.readLine()) != null;) {
                var f = line.split("\t", -1);
                if (f.length != 22) throw new IOException("Expected 22 HTPv4 columns in " + file);
                String id = f[0];
                if (!wanted.containsKey(id)) { unused++; continue; }
                if (!seen.add(id)) throw new IOException("Duplicate HTP row for " + id + " in " + cohort);
                if (!trait.equals(f[5]) || !cohort.equals(f[6]) || !f[17].equals("NA"))
                    throw new IOException("Check quantitative trait and cohort for " + id + " in " + cohort);
                if (model == null) model = f[7];
                if (!model.equals(f[7]) || model.isBlank()) throw new IOException("Inconsistent HTP model at " + id);
                String key = f[1] + ":" + f[2] + ":" + f[3] + ":" + f[4];
                pos(f[2]);
                if (pos(f[1]) != wanted.get(id) || !f[3].matches("[ACGT]+") || !f[4].matches("[ACGT]+")
                        || f[3].equals(f[4]) || (id.matches("[0-9]+:[0-9]+:[^:]+:[^:]+") && !key.equals(id))
                        || !key.equals(alleles.computeIfAbsent(id, k -> key)))
                    throw new IOException("Mismatched position or REF/ALT for " + id + ". Harmonize alleles and LD before pooling");
                if (!id.equals(identifiers.computeIfAbsent(key, k -> id)))
                    throw new IOException("Multiple identifiers for allele " + key + ". Harmonize the variant IDs before pooling");
                var info = new HashMap<String,String>();
                for (String token : f[21].split(";")) {
                    String[] pair = token.split("=", 2);
                    if (pair.length == 2 && info.putIfAbsent(pair[0], pair[1]) != null)
                        throw new IOException("Duplicate HTP Info key " + pair[0] + " for " + id);
                }
                if (f[11].equals("NA") || "inf".equals(info.get("SKATV"))) {
                    audit.printRecord(cohort, id, key, "NA", "NA", "NA", "NA", "NA", "NA", "EXCLUDED_P_OR_SKATV");
                    unavailable++;
                    continue;
                }
                int n = positive(f[13], "Num_Cases");
                double ref = finite(f[14], "Cases_Ref"), het = finite(f[15], "Cases_Het"), alt = finite(f[16], "Cases_Alt");
                double aac = het + 2 * alt;
                double freq = finite(f[12], "AAF"), p = finite(f[11], "Pval");
                if (Math.min(ref, Math.min(het, alt)) < 0 || Math.abs(ref + het + alt - n) > .001 ||
                        freq < 0 || freq > 1 || p < 0 || p > 1 || !(aac > 0 && aac < 2.0*n))
                    throw new IOException("Check polymorphic counts, sample size, AAF and Pval for " + id);
                String effect = f[8];
                for (String field : List.of("REGENIE_BETA", "BETA", "EXTERNAL_GWAS_BETA", "INGENIE_BETA"))
                    if (info.containsKey(field)) { effect = info.get(field); break; }
                if (!info.containsKey("SCORE")) throw new IOException("Missing SCORE in HTP Info for " + id);
                double raw = finite(info.get("SCORE"), "SCORE");
                double score = Math.copySign(raw, finite(effect, "beta"));
                if (score != raw) reoriented++;
                double v = info.containsKey("SKATV") ? finite(info.get("SKATV"), "SKATV") : 0;
                if (v < 0) throw new IOException("Negative SKATV for " + id);
                String status = "SKATV";
                if (!info.containsKey("SKATV")) status = "DERIVED";
                else {
                    if (v < 1e-10) { v = 1e-10; status = "CLIPPED"; }
                    double logP = Normal.cumulative(-Math.abs(score)/Math.sqrt(v), 0, 1, true, true) + Math.log(2);
                    if (p > 1e-300 && logP < Math.log(p) - Math.log(100)) status = "RECOMPUTED";
                }
                if (status.equals("DERIVED") || status.equals("RECOMPUTED")) {
                    double z = Normal.quantile(Math.max(p/2, Double.MIN_NORMAL), 0, 1, true, false);
                    v = (score/z)*(score/z);
                }
                if (!status.equals("SKATV")) corrected++;
                if (!(v > 0 && Double.isFinite(v))) throw new IOException("Unusable score variance for " + id);
                result.put(id, new Stats(score, v, freq, aac, n));
                audit.printRecord(cohort, id, key, n, aac, freq, raw, score, v, status);
            }
        }
        return result;
    }

    /** Pool D R D per study. An absent variant contributes neither score nor variance. */
    Data pool(Gene gene) throws IOException {
        List<String> ids = new ArrayList<>(gene.annotations.keySet());
        ids.addAll(gene.adjust);
        int m = ids.size();
        if ((long)m * m > Runtime.getRuntime().maxMemory()/192)
            throw new IOException("Insufficient heap for dense LD at " + gene.name + ". Increase -Xmx or reduce the set");
        var a = new Data(new double[m], new double[m][m], new double[m], new long[m],
                new double[m], new boolean[m], new int[m]);
        Arrays.fill(a.within, true);
        for (var s : studies) addStudy(gene, ids, s, a);
        if (!gene.adjust.isEmpty()) condition(a, gene);
        return a;
    }

    private void addStudy(Gene gene, List<String> ids, Study s, Data a) throws IOException {
        String label = gene.name + " in " + s.name;
        String id = s.ld.readLine(), chromosome = s.ld.readLine();
        if (!gene.name.equals(id) || !Integer.toString(gene.chr).equals(chromosome))
            throw new IOException("LD block order or chromosome differs from set-list for " + label);
        String sites = s.ld.readLine();
        if (sites == null || sites.isBlank()) throw new IOException("Missing LD sites for " + label);
        String[] names = sites.strip().split("\\s+");
        String[] vars = parts(s.ld.readLine(), names.length, label);
        var index = new HashMap<String,Integer>();

        for (int i = 0; i < names.length; i++) {
            if (index.put(names[i], i) != null) throw new IOException("Duplicate LD ID " + names[i]);
            double value = finite(vars[i], "LD variance");
            if (!(value > 0)) throw new IOException("Invalid LD variance in " + label);
        }
        int[] dest = new int[names.length];
        Arrays.fill(dest, -1);
        int m = ids.size();
        double[] scale = new double[m];
        double[][] r = new double[m][m];
        for (int j = 0; j < m; j++) {
            String key = ids.get(j);
            Stats row = s.scores.get(key);
            if (row == null) {
                if (j >= gene.annotations.size()) throw new IOException("Missing conditioning score for " + key + " in " + label);
                missing++;
                continue;
            }
            Integer i = index.get(key);
            if (i == null) throw new IOException("No aligned LD entry for " + key + " in " + label);
            dest[i] = j;
            r[j][j] = 1;
            scale[j] = Math.sqrt(row.variance);
            a.u[j] += row.score;
            a.v[j][j] += row.variance;
            a.aac[j] += row.aac;
            a.an[j] += 2L * row.n;
            a.max[j] = Math.max(a.max[j], row.aaf);
            a.within[j] &= row.aac == 1;
            a.counts[j]++;
        }
        int pairs = Integer.parseInt(parts(s.ld.readLine(), 1, label)[0]);
        if (pairs < 0 || pairs > (long)names.length*(names.length-1)/2)
            throw new IOException("Invalid LD pair count for " + label);
        var seen = new HashSet<Long>();
        for (int i = 0; i < pairs; i++) {
            var f = parts(s.ld.readLine(), 3, label);
            int x = Integer.parseInt(f[0]), y = Integer.parseInt(f[1]);
            double cor = finite(f[2], "correlation");
            if (x < 0 || y < 0 || x >= names.length || y >= names.length || x == y || Math.abs(cor) > 1 ||
                    !seen.add((long)Math.min(x,y)*names.length + Math.max(x,y)))
                throw new IOException("Invalid or repeated 0-based LD pair for " + label);
            int j = dest[x], k = dest[y];
            if (j < 0 || k < 0) continue;
            // In the ld-deflate text, correlations are already standardized.
            // Scaling by the score SDs cancels both reference genotype SDs.
            r[j][k] = r[k][j] = cor;
            a.v[j][k] += cor * scale[j] * scale[k];
            a.v[k][j] = a.v[j][k];
        }
        if (r.length >= 3) {
            var ev = new EigenDecomposition(new Array2DRowRealMatrix(r, false)).getRealEigenvalues();
            for (double v : ev) if (!Double.isFinite(v) || v < -1e-9)
                throw new IOException("Indefinite LD in " + label + ". Check LD signs, indexing and sparsity");
        }
    }

    /** Conditional score projection after pooling across all studies. */
    private static void condition(Data a, Gene gene) throws IOException {
        int n = gene.annotations.size(), m = gene.adjust.size();
        var v = new Array2DRowRealMatrix(a.v, false);
        RealMatrix cross = v.getSubMatrix(0, n-1, n, n+m-1);
        RealMatrix block = v.getSubMatrix(n, n+m-1, n, n+m-1);
        DecompositionSolver solver;
        try {
            solver = new CholeskyDecomposition(block, 1e-12, 1e-12 * block.getNorm()).getSolver();
        } catch (NonPositiveDefiniteMatrixException ex) {
            throw new IOException("Singular conditioning block for " + gene.name + ". Check dependent conditioning variants");
        }
        RealMatrix projection = solver.solve(cross.transpose()).transpose();
        double[] correction = projection.operate(Arrays.copyOfRange(a.u, n, n+m));
        RealMatrix reduction = projection.multiply(cross.transpose());
        for (int j = 0; j < n; j++) {
            double original = a.v[j][j];
            a.u[j] -= correction[j];
            for (int k = 0; k <= j; k++) {
                a.v[j][k] -= reduction.getEntry(j, k);
                a.v[k][j] = a.v[j][k];
            }
            // A perfect LD projection may leave a few positive ulps after subtraction.
            if (a.counts[j] > 0 && !(Double.isFinite(a.v[j][j]) && a.v[j][j] > 1e-12 * original))
                throw new IOException("No conditional variance at " + gene.name + ". Check perfect LD");
        }
    }

    void finish(Map<String,Object> manifest) throws IOException {
        for (var s : studies) if (s.ld.readLine() != null)
            throw new IOException("Extra LD blocks for " + s.name + ". Match the set-list order");
        var hashes = new LinkedHashMap<String,String>();
        for (Pin p : pins) {
            p.check();
            hashes.put(p.path().toString(), p.sha256());
        }
        manifest.put("score_inputs_sha256", hashes);
        manifest.put("cohorts", studies.stream().map(Study::name).toList());
        manifest.put("htp_model", model);
        manifest.put("unused_rows", unused);
        manifest.put("missing_cohort_memberships", missing);
        manifest.put("htp_rows_excluded", unavailable);
        manifest.put("score_sign_changes", reoriented);
        manifest.put("variance_adjustments", corrected);
        if (missing + unavailable > 0)
            warnings.add("INCOMPLETE COHORT COVERAGE. " + unavailable + " HTP exclusions and " + missing
                    + " absent set-variant observations. Review scores.tsv and pooled.tsv before interpreting pooled frequencies.");
        if (reoriented + corrected > 0)
            warnings.add("SCORE CHECK. " + reoriented + " score signs aligned to beta and " + corrected
                    + " variances derived, clipped or recomputed. Review the original score and variance status in scores.tsv.");
    }

    public void close() throws IOException {
        IOException failure = null;
        for (Study s : studies) try { s.ld.close(); } catch (IOException e) { failure = e; }
        if (failure != null) throw failure;
    }
}
