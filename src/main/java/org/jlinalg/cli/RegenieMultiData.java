/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import org.jlinalg.genetics.RegenieTables;
import org.jlinalg.genetics.RegenieTables.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.RegenieToolsCli.names;
import static org.jlinalg.cli.RegenieToolsCli.strings;
import static org.jlinalg.cli.RegenieQtData.pin;

/** Matched BED rows, a common design and phenotype-specific observations in union order. */
record RegenieMultiData(int[] indices, int stratumSize, List<double[]> basis, List<Trait> traits) {
    record Trait(String name, int[] observed, double[] y, Map<Integer,double[]> predictions) {}

    static RegenieMultiData read(Map<String,String> o, RegenieInputs.Genotypes bed, Path dir,
            Map<Path,String> hashes, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var traits = names(required(o, "phenotype-columns"));
        var allowed = new HashSet<>(Set.of("method", "phenotype-columns", "genotypes", "out", "format",
                "min-mac", "allele-order", "sex-specific", "test", "genome-build"));
        boolean binary = RegenieQtData.binary(o);
        String type = binary ? "binary" : "quantitative";
        boolean sealed = o.containsKey("model");
        if (binary) {
            allowed.addAll(Set.of("correction", "p-threshold", "firth-se", "approx-carriers"));
            if (!sealed) allowed.add("binary-coding");
        }
        allowed.addAll(sealed ? Set.of("model") : Set.of("phenotypes", "covariates", "covariate-columns",
                "categorical", "missing", "rint", "pred-list"));
        if (binary) allowed.remove("rint");
        for (String key : o.keySet()) if (!allowed.contains(key))
            throw new IOException("--" + key + " does not apply to these multi-trait " + o.get("method") + " inputs");
        if (!bed.format().equals("bed") || !o.getOrDefault("test", "additive").equals("additive"))
            throw new IOException("Multi-trait " + o.get("method") + " requires additive autosomal BED. Use upstream test for other inputs");
        if ((sealed || o.containsKey("genome-build")) && !Set.of("b37", "b38").contains(required(o, "genome-build")))
            throw new IOException("Specify --genome-build b37 or b38");
        if (o.containsKey("genome-build")) manifest.put("genome_build", o.get("genome-build"));
        String sex = o.containsKey("sex-specific") ? required(o, "sex-specific") : "pooled";
        if (o.containsKey("sex-specific") && !Set.of("male", "female").contains(sex))
            throw new IOException("Specify --sex-specific male or female");
        manifest.put("sex_stratum", sex);
        if (sealed) {
            Path fit = Files.createDirectory(dir.resolve("fit"));
            try {
                var model = RegenieToolsCli.loadModel(o, fit, hashes);
                if (!type.equals(model.get("trait")) || !traits.equals(strings(model.get("phenotype_columns"))))
                    throw new IOException("Supply all " + type + " --phenotype-columns in fitted order");
                var columns = strings(model.get("covariate_columns"));
                var files = new HashSet<>(List.of("phenotypes.tsv", "predictions.list"));
                if (!columns.isEmpty()) files.add("covariates.tsv");
                for (int j = 0; j < traits.size(); j++) files.add("predictions/p" + j + ".loco");
                if (!files.equals(((Map<?,?>)model.get("files_sha256")).keySet()))
                    throw new IOException("Sealed file set differs from the selected model");
                return align(bed, sex, traits, fit.resolve("phenotypes.tsv"), fit.resolve("covariates.tsv"),
                        columns, strings(model.get("categorical")), (boolean)model.get("rint"),
                        (String)model.get("missing"), predictions(fit.resolve("predictions.list"), traits, null),
                        RegenieQtData.kind(binary, String.valueOf(model.get("binary_coding"))), manifest, warnings);
            } finally {
                removeTree(fit);
            }
        }
        if (o.containsKey("covariates") != o.containsKey("covariate-columns")
                || o.containsKey("categorical") && !o.containsKey("covariates"))
            throw new IOException("Supply --covariates and --covariate-columns together before --categorical");
        String missing = required(o, "missing");
        if (!Set.of("complete", "per-trait").contains(missing))
            throw new IOException("Specify --missing complete or per-trait to match the fitted predictions");
        var columns = o.containsKey("covariates") ? names(o.get("covariate-columns")) : List.<String>of();
        warnings.add("EXTERNAL LOCO. Verify every trait-to-file assignment, genome build, missingness policy, "
                + "step-1 scale, covariates and sample selection. Supply --model for a sealed fit.");
        return align(bed, sex, traits, pin(o, "phenotypes", hashes),
                columns.isEmpty() ? null : pin(o, "covariates", hashes), columns,
                o.containsKey("categorical") ? names(o.get("categorical")) : List.of(), bool(o, "rint", false),
                missing, predictions(pin(o, "pred-list", hashes), traits, hashes),
                RegenieQtData.kind(binary, o.getOrDefault("binary-coding", "0/1")), manifest, warnings);
    }

    private static Map<String,Path> predictions(Path list, List<String> traits, Map<Path,String> hashes)
            throws IOException {
        var paths = new LinkedHashMap<String,Path>();
        for (String line : Files.readAllLines(list)) {
            String[] fields = line.strip().split("\\s+");
            int j = traits.indexOf(fields[0]);
            if (fields.length != 2 || j < 0 || paths.containsKey(fields[0]))
                throw new IOException("Require one TRAIT PATH row per selected phenotype in " + list.getFileName());
            if (hashes == null && !fields[1].equals("predictions/p" + j + ".loco"))
                throw new IOException("Sealed prediction mapping differs for " + fields[0]);
            Path path = list.resolveSibling(fields[1]).toAbsolutePath().normalize();
            paths.put(fields[0], path);
        }
        if (paths.size() != traits.size() || new HashSet<>(paths.values()).size() != traits.size())
            throw new IOException("Require one distinct prediction path for each selected trait");
        if (hashes != null) {
            var seen = new ArrayList<Path>();
            for (Path path : paths.values()) {
                var file = AnalysisFileSupport.Pin.read(path);
                for (Path prior : seen)
                    if (Files.isSameFile(prior, path)) throw new IOException("Require distinct LOCO files per trait");
                hashes.put(file.path(), file.sha256());
                seen.add(path);
            }
        }
        return paths;
    }

    private static RegenieMultiData align(RegenieInputs.Genotypes bed, String sex, List<String> traits,
            Path phenotype, Path covariates, List<String> columns, List<String> categorical, boolean rint,
            String missing, Map<String,Path> paths, Kind kind, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        if (!columns.containsAll(categorical) || new HashSet<>(categorical).size() != categorical.size()
                || !Collections.disjoint(traits, columns))
            throw new IOException("Select distinct traits and covariates and unique categorical columns from the design");
        var y = RegenieQtData.index(RegenieTables.read(phenotype, traits, Set.of(), kind));
        int shift = kind == Kind.BINARY_ONE_TWO ? 1 : 0;
        int[] cases = kind == Kind.QUANTITATIVE ? null : new int[traits.size()];
        if (cases != null) manifest.put("binary_coding", shift == 1 ? "1/2" : "0/1");
        var x = columns.isEmpty() ? Map.<String,Row>of()
                : RegenieQtData.index(RegenieTables.read(covariates, columns, Set.copyOf(categorical), Kind.COVARIATES));
        var phenos = new ArrayList<Row>();
        var design = new ArrayList<Row>();
        int[] indices = new int[bed.sampleKeys().size()];
        int selected = 0, missingY = 0, missingX = 0;
        boolean strict = missing.equals("complete");
        try (var fam = Files.newBufferedReader(bed.files().get(2))) {
            for (int i = 0; i < indices.length; i++) {
                String[] f = fam.readLine().strip().split("\\s+", 6);
                var id = new Sample(f[0], f[1]);
                String key = bed.sampleKeys().get(i);
                Row ph = y.remove(key), cv = x.get(key);
                if (!key.equals(id.upstreamKey()) || ph != null && !ph.sample().equals(id)
                        || cv != null && !cv.sample().equals(id))
                    throw new IOException("Ambiguous FID_IID between FAM and tables at row " + (i + 1));
                if (!sex.equals("pooled")) {
                    if (!Set.of("0", "1", "2").contains(f[4])) throw new IOException("Invalid FAM sex at row " + (i + 1));
                    if (!f[4].equals(sex.equals("male") ? "1" : "2")) continue;
                }
                selected++;
                // REGENIE screens matched cases before complete-case or covariate filtering.
                if (cases != null && ph != null) {
                    for (int j = 0; j < cases.length; j++) {
                        String cell = ph.cells().get(j);
                        if (!cell.equals("NA") && Double.parseDouble(cell) == 1 + shift) cases[j]++;
                    }
                }
                if (ph == null || (strict ? ph.cells().contains("NA") : ph.cells().stream().allMatch("NA"::equals))) {
                    missingY++;
                    continue;
                }
                if (!columns.isEmpty()) {
                    if (cv == null || cv.cells().contains("NA")) { missingX++; continue; }
                    design.add(cv);
                }
                indices[phenos.size()] = i;
                phenos.add(ph);
            }
        }
        if (cases != null) {
            for (int j = 0; j < cases.length; j++)
                if (cases[j] < 10) throw new IOException("Require at least 10 matched cases for " + traits.get(j)
                        + " before complete-case filtering. Check binary coding and the selected traits");
        }
        int n = phenos.size();
        if (n < indices.length || !y.isEmpty() || !sex.equals("pooled"))
            warnings.add("SAMPLE SELECTION. Outside sex stratum=" + (indices.length - selected)
                    + ", excluded for missing traits=" + missingY + ", then incomplete covariates=" + missingX
                    + ", phenotype rows outside BED=" + y.size() + ". Verify the fitted cohort and traits.tsv.");
        var basis = RegenieQt.basis(RegenieQtData.design(design, columns, categorical, n), n);
        var data = new ArrayList<Trait>();
        for (int j = 0; j < traits.size(); j++) {
            String name = traits.get(j);
            var keys = new ArrayList<String>();
            int[] observed = new int[n];
            double[] values = new double[n];
            for (int i = 0; i < n; i++) {
                Row row = phenos.get(i);
                String value = row.cells().get(j);
                if (value.equals("NA")) continue;
                observed[keys.size()] = i;
                values[keys.size()] = Double.parseDouble(value) - shift;
                keys.add(row.sample().upstreamKey());
            }
            int count = keys.size();
            if (count < basis.size() + 2) throw new IOException("Need at least two residual degrees of freedom for " + name);
            data.add(new Trait(name, Arrays.copyOf(observed, count), Arrays.copyOf(values, count),
                    RegenieLoco.read(paths.get(name), keys)));
        }
        if (data.stream().anyMatch(t -> t.y.length < n))
            warnings.add("PER-TRAIT MISSINGNESS. " + (kind == Kind.QUANTITATIVE
                    ? "Covariate projection and genotype imputation use the sample union. "
                    : "Genotype imputation uses the union. Logistic fits use each trait's observed samples. ")
                    + "Review phenotype counts in traits.tsv and observed genotype N in results.tsv before comparing estimates.");
        manifest.put("missing_policy", missing);
        manifest.put("rint", rint);
        manifest.put("phenotype_columns", traits);
        manifest.put("covariate_columns", columns);
        manifest.put("categorical", categorical);
        manifest.put("union_samples", n);
        return new RegenieMultiData(Arrays.copyOf(indices, n), selected, basis, data);
    }
}
