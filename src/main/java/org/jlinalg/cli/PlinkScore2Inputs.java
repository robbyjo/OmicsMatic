/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.PlinkProfileInputs.SPACE;

/** Order-sensitive R048 phenotype and PRS-CS file preparation. */
final class PlinkScore2Inputs {
    private PlinkScore2Inputs() {}
    private static final Pattern AUTOSOME = Pattern.compile("[1-9]|1[0-9]|2[0-2]");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static final class Predictor {
        final int part, line;
        final String allele;
        final double beta;
        long row = -1;
        String a1, a2, chromosome;
        long position;
        int matches;

        Predictor(int part, int line, String allele, double beta) {
            this.part = part;
            this.line = line;
            this.allele = allele;
            this.beta = beta;
        }

        String status() throws IOException {
            if (matches == 0) return "ABSENT";
            if (matches > 1) return "DUPLICATE_BIM";
            if (!AUTOSOME.matcher(chromosome).matches() || position < 0)
                throw new IOException("Use only diploid autosomes 1 through 22 at BIM row " + (row + 1));
            if (a1.equalsIgnoreCase(a2) || a1.equals(".") || a2.equals("."))
                throw new IOException("Resolve ambiguous alleles at BIM row " + (row + 1));
            return allele.equals(a1) || allele.equals(a2) ? "SCORED" : "ALLELE_MISMATCH";
        }
    }

    static void locate(Pin bim, Map<String,Predictor> predictors, long expected) throws IOException {
        long ordinal = 0;
        try (var in = textReader(bim.path())) {
            for (String s; (s = in.readLine()) != null;) {
                if (s.isBlank()) continue;
                String[] v = SPACE.split(s.strip());
                if (v.length != 6) throw new IOException("Expected six BIM fields at row " + (ordinal+1));
                var p = predictors.get(v[1]);
                if (p != null && ++p.matches == 1) {
                    p.row = ordinal;
                    p.chromosome = v[0];
                    p.position = Long.parseLong(v[3]);
                    p.a1 = v[4];
                    p.a2 = v[5];
                }
                ordinal++;
            }
        }
        bim.check();
        if (ordinal != expected) throw new IOException("BIM row count changed");
    }

    static List<Pin> sources(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        if (opts.containsKey("parts") == opts.containsKey("weights"))
            throw new IOException("Choose exactly one of --parts or --weights");
        if (opts.containsKey("weights")) return List.of(PhmTables.input(opts,"weights"));
        if (!opts.getOrDefault("layout","prs-cs").equals("prs-cs"))
            throw new IOException("--parts requires headerless PRS-CS weights");
        Pin list = PhmTables.input(opts,"parts");
        var files = new ArrayList<Pin>();
        var paths = new HashSet<Path>();
        try (var in = textReader(list.path())) {
            if (!"weights".equals(in.readLine())) throw new IOException("Expected one column headed weights");
            for (String s; (s = in.readLine()) != null;) {
                if (s.isBlank() || !s.equals(s.strip()) || s.contains("\t"))
                    throw new IOException("Expected one weight path at manifest row " + (files.size()+2));
                Path path = list.path().resolveSibling(s).toAbsolutePath().normalize();
                if (!paths.add(path)) throw new IOException("Repeated weight path " + path);
                files.add(Pin.read(path));
            }
        }
        list.check();
        manifest.put("parts_sha256", list.sha256());
        if (files.isEmpty()) throw new IOException("Empty weight manifest");
        return files;
    }

    static int addWeights(Map<String,Predictor> selected, Pin source, int part, boolean plain,
                          boolean concatenate, VariantScoreAnalysis.TableWriter audit) throws IOException {
        int dropped = 0, number = 0, count = 0;
        try (var in = textReader(source.path())) {
            for (String s; (s = in.readLine()) != null;) {
                number++;
                if (s.isBlank()) continue;
                count++;
                String where = "part " + part + " line " + number;
                String[] f = SPACE.split(s.strip());
                if (f.length != (plain ? 3 : 6)) throw new IOException("Wrong number of columns at " + where);
                String id = f[plain ? 0 : 1], allele = f[plain ? 1 : 3], text = f[plain ? 2 : 5];
                if (!plain && (!AUTOSOME.matcher(f[0]).matches() || !f[2].matches("[0-9]+")
                        || Long.parseLong(f[2]) < 1 || allele.equals(f[4])))
                    throw new IOException("Check chromosome, position and alleles at " + where);
                if (id.equals(".") || id.equals("0") || allele.equals(".") || allele.equals("0")
                        || s.indexOf('\uFFFD') >= 0 || !DECIMAL.matcher(text).matches())
                    throw new IOException("Invalid ID, allele or weight at " + where);
                double beta = PhmTables.number(text, where);
                if (beta == 0 && new java.math.BigDecimal(text).signum() != 0)
                    throw new IOException("Weight underflow at " + where);
                var p = new Predictor(part, number, allele, beta);
                var prior = selected.putIfAbsent(id, p);
                if (prior != null) {
                    if (!concatenate) throw new IOException("Repeated weight ID " + id + " at " + where);
                    audit.printRecord(part, number, id, allele, beta, "DUPLICATE_WEIGHT", prior.part, prior.line,
                            "", "", "", "", "");
                    dropped++;
                }
            }
        }
        source.check();
        if (count == 0) throw new IOException("No weight rows in part " + part);
        return dropped;
    }

    private static String[] next(BufferedReader in) throws IOException {
        for (String s; (s = in.readLine()) != null;) {
            if (s.isBlank()) continue;
            String[] f = SPACE.split(s.strip());
            if (f.length != 6) throw new IOException("Expected exactly six FAM columns");
            return f;
        }
        return null;
    }

    // In the revised analysis GWAS1 keys on the source IID before the first underscore.
    // Reject collisions instead of silently letting the last occurrence change an outcome.
    private static Map<String,String> mapping(Pin source, boolean prefix) throws IOException {
        var labels = new HashMap<String,String>();
        try (var in = textReader(source.path())) {
            for (String[] row; (row = next(in)) != null;) {
                String id = row[1];
                if (prefix && id.contains("_")) id = id.substring(0, id.indexOf('_'));
                if (id.isEmpty() || labels.putIfAbsent(id, row[5]) != null)
                    throw new IOException("Missing or ambiguous source phenotype key " + id);
            }
        }
        source.check();
        return labels;
    }

    static String[] phenotypes(Pin fam, Map<String,String> opts, int[] selected,
                               Map<String,Object> manifest) throws IOException {
        boolean map = opts.containsKey("phenotype-source");
        String mode = opts.getOrDefault("iid-mode","exact");
        if ((map && opts.containsKey("fam")) || (!map && opts.containsKey("iid-mode"))
                || !Set.of("exact","prefix").contains(mode))
            throw new IOException("Use --fam alone or --phenotype-source with --iid-mode exact or prefix");
        Pin extra = map ? PhmTables.input(opts, "phenotype-source")
                : opts.containsKey("fam") ? PhmTables.input(opts, "fam") : null;
        Map<String,String> labels = map ? mapping(extra, mode.equals("prefix")) : Map.of();
        var seen = new HashSet<String>();
        String[] y = new String[selected.length];
        int row = 0, idx = 0;
        try (var a = textReader(fam.path());
             var b = extra == null || map ? null : textReader(extra.path())) {
            for (String[] f; (f = next(a)) != null; row++) {
                String trait = f[5];
                if (b != null) {
                    var override = next(b);
                    if (override == null || !Arrays.equals(f, 0, 5, override, 0, 5))
                        throw new IOException("Override FAM must preserve fields 1-5 and order at row " + (row+1));
                    trait = override[5];
                }
                if (idx == selected.length || row != selected[idx]) continue;
                if (map) {
                    if (!seen.add(f[1]) || !labels.containsKey(f[1]))
                        throw new IOException("Ambiguous or unmatched target IID at FAM row " + (row+1));
                    trait = labels.get(f[1]);
                }
                y[idx++] = switch (trait) {
                    case "1", "2" -> trait;
                    case "NA", "-9", "0" -> "NA";
                    default -> throw new IOException("Use case/control codes 2/1 or missing 0, -9, NA at FAM row " + (row+1));
                };
            }
            if (b != null && next(b) != null) throw new IOException("Extra override FAM rows");
        }
        if (idx != selected.length) throw new IOException("FAM changed during score calculation");
        if (extra != null) {
            extra.check();
            manifest.put(map ? "phenotype_source_sha256" : "override_fam_sha256", extra.sha256());
        }
        return y;
    }
}
