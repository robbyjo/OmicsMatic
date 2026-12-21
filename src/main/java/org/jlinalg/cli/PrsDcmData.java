/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.PhmTables.*;
import static org.jlinalg.cli.Impute5Original.Pin;

/** Match P088 raw scores and attributes before any case or subgroup selection. */
final class PrsDcmData {
    private PrsDcmData() {}
    private record Id(String fid, String iid) {}
    record Person(String ancestry, boolean male, double age, int outcome, int carrier, double[] pcs) {}
    record Cohort(Person[] people, String[] models, double[][] scores, boolean aou) {}

    private static String value(CSVRecord r, String key) throws IOException {
        String s = field(r, key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl) || s.indexOf('\uFFFD') >= 0)
            throw new IOException("Invalid " + key + " at data row " + r.getRecordNumber());
        return s;
    }

    private static Id id(CSVRecord r) throws IOException {
        var key = new Id(value(r, "FID"), value(r, "IID"));
        if (key.iid.equals("0") || key.iid.equals("NA") || key.fid.equals("NA"))
            throw new IOException("Supply both identifiers at data row " + r.getRecordNumber());
        return key;
    }

    private static int code(CSVRecord row, String key) throws IOException {
        return switch (value(row, key)) {
            case "NA" -> -1;
            case "0" -> 0;
            case "1" -> 1;
            default -> throw new IOException("Use 0, 1 or NA for " + key + " at data row " + row.getRecordNumber());
        };
    }

    private static double[] join(Pin source, Map<Id,Integer> keys) throws IOException {
        var found = new BitSet();
        double[] scores = new double[keys.size()];
        try (var t = open(source.path(), "FID", "IID")) {
            var h = t.getHeaderNames();
            if (h.contains("SCORE1_SUM") == h.contains("BETA_SUM"))
                throw new IOException("Supply one raw sum column, SCORE1_SUM or BETA_SUM");
            String column = h.contains("SCORE1_SUM") ? "SCORE1_SUM" : "BETA_SUM";
            for (var row : t) {
                Integer i = keys.get(id(row));
                if (i == null || found.get(i)) throw new IOException("Unexpected or duplicate FID/IID in " + source.path());
                if (h.contains("status") && !value(row,"status").equals("SCORED"))
                    throw new IOException("Review fully imputed or unscored profiles before joining");
                found.set(i);
                scores[i] = number(row, column);
            }
        }
        if (found.cardinality() != scores.length) throw new IOException("Missing FID/IID in " + source.path());
        source.check();
        return scores;
    }

    static Cohort read(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        boolean aou = switch (FollowupSupport.required(opts, "cohort")) {
            case "aou" -> true;
            case "aumc" -> false;
            default -> throw new IOException("Use --cohort aou or aumc");
        };
        boolean sample = switch (FollowupSupport.required(opts, "standardize")) {
            case "sample" -> true;
            case "population" -> false;
            default -> throw new IOException("Specify --standardize sample or population");
        };
        String[] models = aou ? new String[]{"PGS004946","PGS004947"} : new String[]{"PGS004950","PGS004951"};
        boolean external = opts.containsKey("gwas") || opts.containsKey("mtag");
        if (external && !(opts.containsKey("gwas") && opts.containsKey("mtag")))
            throw new IOException("Supply both --gwas and --mtag as raw score tables");
        Pin file = input(opts,"input");
        var keys = new HashMap<Id,Integer>();
        var people = new ArrayList<Person>();
        var raw = new ArrayList<double[]>();
        int missing = 0;
        try (var table = open(file.path(), "FID","IID","ancestry","sex","outcome","carrier")) {
            var h = table.getHeaderNames();
            for (int i=1; i<=10; i++) if (!h.contains("PC"+i)) throw new IOException("Missing PC" + i);
            if (aou && !h.contains("age")) throw new IOException("Supply age for All of Us");
            for (String model : models) if (h.contains(model) == external)
                throw new IOException("Supply " + model + " in the participant table or use separate score files exclusively");
            for (var r : table) {
                if (keys.putIfAbsent(id(r), people.size()) != null)
                    throw new IOException("Duplicate FID/IID at data row " + r.getRecordNumber());
                String ancestry = value(r, "ancestry"), sex = value(r, "sex");
                if (!Set.of("EUR","AFR","AMR","OTHER","NA").contains(ancestry))
                    throw new IOException("Use EUR, AFR, AMR, OTHER or NA for ancestry");
                if (!sex.equals("F") && !sex.equals("M")) throw new IOException("Use genetic sex F or M");
                double age = aou ? number(r, "age") : 0;
                if (age < 0 || !Double.isFinite(age*age)) throw new IOException("Invalid age");
                int outcome = code(r, "outcome");
                if (outcome < 0) missing++;
                double[] pcs = new double[10];
                for (int i=0; i<10; i++) pcs[i] = number(r, "PC"+(i+1));
                people.add(new Person(ancestry, sex.equals("M"), age, outcome, code(r,"carrier"), pcs));
                if (!external) raw.add(new double[]{number(r, models[0]), number(r, models[1])});
            }
        }
        file.check();
        int n = people.size();
        if (n == 0 || people.stream().noneMatch(p -> p.outcome == 1) || people.stream().noneMatch(p -> p.outcome == 0))
            throw new VariantScoreAnalysis.Unavailable("Supply eligible cases and controls in the cohort");
        if (missing > 0) warnings.add(missing + " participants contribute to score adjustment only because outcome is NA.");
        manifest.put("input_sha256", file.sha256());
        manifest.put("pooled_n", n);
        manifest.put("missing_outcome", missing);
        double[][] z = new double[2][];
        double[][] pcs = people.stream().map(Person::pcs).toArray(double[][]::new);
        for (int j=0; j<2; j++) {
            double[] scores = new double[n];
            if (external) {
                Pin source = input(opts, j == 0 ? "gwas" : "mtag");
                scores = join(source, keys);
                manifest.put(models[j]+"_sha256", source.sha256());
            } else {
                for (int i=0; i<n; i++) scores[i] = raw.get(i)[j];
            }
            z[j] = PlinkScoreAdjustment.pooled(pcs, scores, sample);
        }
        if (Arrays.equals(z[0], z[1])) throw new IOException("The two adjusted scores are identical. Verify model identities");
        return new Cohort(people.toArray(Person[]::new), models, z, aou);
    }
}
