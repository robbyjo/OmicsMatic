/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** Read one declared comparison design and match published results by their full identity. */
final class MagmaAssociationInputs {
    private static final String SMALL = "factor\tmode\tcell_type\ttest_direction\tp";
    static final String FULL = "factor\tmode\tcell_type\ttest_direction\ttested_genes\tbeta\tstandardized_beta\tse\tp";
    private static final String ARCHIVE = FULL + "\tbh_6_factors_x_10_cells\tbh_3_factors_x_10_cells\tpublished_magma_fdr";
    private static final String REPORT = "stage\tdataset\tregion\tcell_class\tcell_type\tfactor\t";
    private static final Set<String> CELLS = Set.of("Astrocyte", "Bergmann glia", "Committed oligodendrocyte precursor",
            "Oligodendrocyte precursor", "Oligodendrocyte", "Microglia", "Ependymal", "Fibroblast", "Vascular", "Choroid plexus");
    private static final Map<String,String> DIRECTIONS = Map.of(
            "linear_positive", "one-sided, positive (set), one-sided, positive (covar)",
            "linear_twosided", "two-sided (set), two-sided (covar)",
            "marker_default", "one-sided, positive (set), two-sided (covar)");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    record Key(String factor, String cell) {}
    record Test(Key key, String[] fields, double p) {}
    record Reported(String cellClass, double value) {}
    final Map<String,String> factors = new LinkedHashMap<>();
    final Map<String,Map<Key,Test>> models = new LinkedHashMap<>();
    final Map<String,String> directions = new LinkedHashMap<>();
    final Map<Key,Reported> magma, ewce, published;
    final boolean study, withMeans;
    final String stage, dataset, region;
    final double alpha;
    private final Map<String,Path> sources = new LinkedHashMap<>();
    private final Map<String,String> hashes;
    private final Set<String> cells = new LinkedHashSet<>();
    private final Set<String> focal = new LinkedHashSet<>();
    private int rows;

    MagmaAssociationInputs(Map<String,String> opts, Map<String,String> hashes) throws IOException {
        this.hashes = hashes;
        if (opts.containsKey("tests") == opts.containsKey("runs"))
            throw new IOException("Choose exactly one of --tests or --runs");
        withMeans = opts.containsKey("ewce");
        if (withMeans != opts.containsKey("published"))
            throw new IOException("Supply both --ewce and --published for the comparison of averages");
        alpha = probability(opts.getOrDefault("alpha","0.05"), "alpha");
        if (alpha == 0 || alpha == 1) throw new IOException("Choose an alpha strictly between zero and one");
        study = opts.containsKey("profile");
        if (study) {
            if (!"p035".equals(opts.get("profile")) ||
                    !Collections.disjoint(opts.keySet(), Set.of("design","stage","dataset","region")))
                throw new IOException("Use --profile p035 alone or supply a custom --design, --stage, --dataset and --region");
            stage = "adult";
            dataset = "Siletti et al.";
            region = "NonNeuronal";
            for (String factor : List.of("F1","F2","F3","F4","F5","P"))
                factors.put(factor,switch (factor) {
                    case "F2" -> "SB";
                    case "F4" -> "Int";
                    case "P" -> "P-factor";
                    default -> "NA";
                });
        } else {
            stage = label(FollowupSupport.required(opts,"stage"));
            dataset = label(FollowupSupport.required(opts,"dataset"));
            region = label(FollowupSupport.required(opts,"region"));
            read(source(opts,"design"),Set.of("factor\tpublished_factor"),f -> {
                String name = label(f[0]);
                if (factors.putIfAbsent(name,f[1].equals("NA") ? "NA" : label(f[1])) != null)
                    throw new IOException("Repeated design factor " + name);
            });
        }
        for (String name : factors.values())
            if (!name.equals("NA") && !focal.add(name)) throw new IOException("Repeated published factor " + name);
        if (focal.isEmpty()) throw new IOException("Declare at least one factor with a published name");
        if (opts.containsKey("runs")) MagmaAssociationRuns.read(source(opts,"runs"), hashes,
                study ? Map.of("linear_positive","Linear","linear_twosided","Linear","marker_default","Top 10%") : Map.of(),
                this::add);
        else read(source(opts,"tests"), study ? Set.of(SMALL,FULL,ARCHIVE) : Set.of(SMALL,FULL), this::add);
        if (models.isEmpty() || (study && (!cells.equals(CELLS) || !directions.equals(DIRECTIONS))))
            throw new IOException("Missing models or unexpected P035 cell types or test directions");
        long expected = (long)cells.size() * factors.size();
        for (var entry : models.entrySet())
            if (entry.getValue().size() != expected)
                throw new IOException("Incomplete factor by cell grid for " + entry.getKey() + ". Expected " + expected + " rows");
        magma = report(source(opts,"magma"),false);
        ewce = withMeans ? report(source(opts,"ewce"),false) : Map.of();
        published = withMeans ? report(source(opts,"published"),true) : Map.of();
        if (withMeans) for (var entry : magma.entrySet()) {
            var key = entry.getKey();
            var group = entry.getValue().cellClass();
            if (!group.equals(ewce.get(key).cellClass()) || !group.equals(published.get(key).cellClass()))
                throw new IOException("Different cell class across method tables for " + key);
        }
        for (var source : sources.entrySet())
            if (!hashes.get(source.getKey()).equals(FollowupSupport.hash(source.getValue())))
                throw new IOException("Input changed while reading --" + source.getKey());
    }

    private Path source(Map<String,String> opts, String name) throws IOException {
        Path p = MagmaCelltypingNative.input(opts,name,hashes);
        sources.put(name,p);
        return p;
    }

    private void add(String[] f) throws IOException {
        String factor = label(f[0]), mode = label(f[1]), cell = label(f[2]), direction = label(f[3]);
        if (!factors.containsKey(factor)) throw new IOException("Undeclared factor " + factor);
        if (!direction.equals(directions.computeIfAbsent(mode,k -> direction)))
            throw new IOException("Mixed test directions within mode " + mode);
        if (f.length != 5) {
            if (!f[4].matches("[1-9][0-9]*") || Long.parseLong(f[4]) > Integer.MAX_VALUE)
                throw new IOException("Invalid tested gene count for " + cell);
            finite(f[5],"beta");
            finite(f[6],"standardized beta");
            if (finite(f[7],"standard error") <= 0) throw new IOException("Expected positive SE for " + cell);
        }
        double p = probability(f[f.length == 5 ? 4 : 8],"raw P for " + cell);
        var key = new Key(factor,cell);
        var model = models.computeIfAbsent(mode,k -> new LinkedHashMap<>());
        if (model.putIfAbsent(key,new Test(key,f,p)) != null) throw new IOException("Duplicate test for " + mode + " " + key);
        if (model.size() > 1_000_000 || ++rows > 2_000_000) throw new IOException("Too many comparisons. Supply complete smaller models");
        cells.add(cell);
    }

    private Map<Key,Reported> report(Path file, boolean mean) throws IOException {
        var values = new LinkedHashMap<Key,Reported>();
        read(file,Set.of(REPORT + (mean ? "average_fdr" : "fdr")),f -> {
            if (!stage.equals(f[0]) || !dataset.equals(f[1]) || !region.equals(f[2])) return;
            String factor = label(f[5]), cell = label(f[4]);
            if (!focal.contains(factor)) return;
            if (!cells.contains(cell)) throw new IOException("Published cell missing in tests " + cell);
            Key key = new Key(factor,cell);
            Reported item = new Reported(label(f[3]),probability(f[6],"published result for " + key));
            if (values.putIfAbsent(key,item) != null) throw new IOException("Ambiguous published factor and cell " + key);
        });
        if (values.size() != (long)cells.size() * focal.size())
            throw new IOException("Incomplete published results for " + stage + ", " + dataset + ", " + region + " in " + file);
        return values;
    }

    private static void read(Path file, Set<String> headers, MagmaAssociationRuns.Sink action) throws IOException {
        try (var reader = FollowupSupport.textReader(file)) {
            var header = reader.readLine();
            if (header == null || !headers.contains(header)) throw new IOException("Unexpected TSV header in " + file);
            int width = header.split("\t",-1).length;
            int lineNo = 1;
            for (String line; (line = reader.readLine()) != null;) {
                lineNo++;
                String[] fields = line.split("\t",-1);
                if (fields.length != width) throw new IOException("Wrong field count in " + file + " line " + lineNo);
                try {
                    action.accept(fields);
                } catch (IOException | IllegalArgumentException e) {
                    throw new IOException(file + " line " + lineNo + ". " + e.getMessage(),e);
                }
            }
        }
    }

    private static String label(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.equals("NA") || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Expected an exact, nonblank identifier without surrounding whitespace");
        return s;
    }

    private static double finite(String token, String name) throws IOException {
        if (token.length() > 128 || !NUMBER.matcher(token).matches()) throw new IOException("Invalid " + name + " value " + token);
        double x = Double.parseDouble(token);
        if (!Double.isFinite(x) || (x == 0 && new java.math.BigDecimal(token).signum() != 0))
            throw new IOException("Out of range " + name + " value " + token);
        return x;
    }

    static double probability(String token, String name) throws IOException {
        double v = finite(token,name);
        if (v < 0 || v > 1 || (v == 1 && new java.math.BigDecimal(token).compareTo(java.math.BigDecimal.ONE) > 0))
            throw new IOException("Expected " + name + " in [0,1]");
        return v;
    }
}
