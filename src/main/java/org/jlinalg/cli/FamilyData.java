/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.pedigree.Pedigree;
import org.jlinalg.pedigree.PedigreeIndividual;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Family-scoped identifiers, with phenotype and pedigree order kept independent. */
final class FamilyData {
    static final List<String> TRAITS = List.of("bmi", "body_fat", "whr", "Glucose",
            "HDL_cholesterol", "Total_cholesterol");
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    record Id(String family, String person) {}
    record Subject(Id id, String sample, int sex, double age, double[] response) {}
    record Selected(Subject subject, double value) {}
    record Screen(List<Selected> retained, Map<Id,String> reasons) {}

    final Map<String,Pedigree> families = new LinkedHashMap<>();
    private final Map<Id,Integer> sexes = new HashMap<>();
    private final List<Subject> rows = new ArrayList<>();
    private final Set<Id> excluded = new HashSet<>();

    private static String id(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        if (s.equals("NA") || s.equals(".") || s.chars().anyMatch(c -> Character.isWhitespace(c)
                || Character.isISOControl(c)) || s.equals("0") && !name.equals("FID"))
            throw new IOException("Invalid " + name + " on row " + row.getRecordNumber());
        return s;
    }

    private static Id key(CSVRecord row) throws IOException {
        return new Id(id(row, "FID"), id(row, "IID"));
    }

    private static double numeric(CSVRecord row, String name) throws IOException {
        String s = field(row, name);
        return s.equals("NA") ? Double.NaN : number(s, name);
    }

    FamilyData(Path pedigree) throws IOException {
        Map<String,List<PedigreeIndividual>> members = new LinkedHashMap<>();
        try (var table = open(pedigree, TSV, "FID", "IID", "father", "mother", "sex")) {
            for (var row : table) {
                Id key = key(row);
                int sex = switch (field(row, "sex")) {
                    case "0" -> 0;
                    case "1" -> 1;
                    case "2" -> 2;
                    default -> throw new IOException("Pedigree sex must be 1, 2 or 0");
                };
                if (sexes.putIfAbsent(key, sex) != null) throw new IOException("Duplicate pedigree FID/IID " + key);
                String father = field(row, "father"), mother = field(row, "mother");
                if (father.equals("0") != mother.equals("0"))
                    throw new IOException("Provide both parents or two zeros for " + key);
                var person = father.equals("0") ? PedigreeIndividual.founder(key.person())
                        : new PedigreeIndividual(key.person(), id(row, "father"), id(row, "mother"));
                members.computeIfAbsent(key.family(), k -> new ArrayList<>()).add(person);
            }
        }
        if (members.isEmpty()) throw new IOException("Pedigree has no members");
        long cells = 0;
        for (var entry : members.entrySet()) {
            String f = entry.getKey();
            for (var member : entry.getValue()) {
                if (member.sireId() == null) continue;
                if (sexes.getOrDefault(new Id(f, member.sireId()), 0) != 1 ||
                        sexes.getOrDefault(new Id(f, member.damId()), 0) != 2)
                    throw new IOException("Check the father (1) and mother (2) in the same family for " + f + "/" + member.id());
            }
            int n = entry.getValue().size();
            cells += (long)n * n;
            if ((long)n * n > Integer.MAX_VALUE - 8 || cells > Runtime.getRuntime().maxMemory() / 128)
                throw new VariantScoreAnalysis.Unavailable("Pedigree blocks exceed memory. Check family IDs or increase Java heap");
            families.put(f, Pedigree.of(entry.getValue()));
        }
    }

    void load(Path phenotypes, List<String> traits, Path exclusions, List<String> warnings) throws IOException {
        Set<String> samples = new HashSet<>();
        Set<Id> observed = new HashSet<>();
        int absent = 0, incomplete = 0;
        try (var table = open(phenotypes, TSV, "FID", "IID", "sample", "age")) {
            if (!table.getHeaderNames().containsAll(traits)) throw new IOException("Required traits " + traits);
            for (var row : table) {
                Id key = key(row);
                String sample = id(row, "sample");
                if (!observed.add(key) || !samples.add(sample))
                    throw new IOException("Duplicate phenotype FID/IID or sample " + sample);
                int sex = sexes.getOrDefault(key, -1);
                double age = numeric(row, "age");
                if (sex < 0) absent++;
                else if (sex == 0 || Double.isNaN(age)) incomplete++;
                double[] values = new double[traits.size()];
                for (int j = 0; j < values.length; j++) values[j] = numeric(row, traits.get(j));
                rows.add(new Subject(key, sample, sex, age, values));
            }
        }
        if (rows.isEmpty()) throw new IOException("No phenotypes");
        if (absent > 0) warnings.add("Excluded " + absent + " samples without an exact pedigree FID/IID match.");
        if (incomplete > 0) warnings.add("Omitted " + incomplete + " samples with missing age or sex. Review screening.tsv.");
        if (exclusions != null) {
            try (var table = open(exclusions, TSV, "FID", "IID")) {
                for (var row : table) {
                    Id key = key(row);
                    if (!excluded.add(key) || !observed.contains(key) || !sexes.containsKey(key))
                        throw new IOException("Repeated or unmatched body-trait exclusion " + key);
                }
            }
        }
    }

    List<Subject> rows() { return Collections.unmodifiableList(rows); }

    Screen select(int index, boolean study) {
        var retained = new ArrayList<Selected>();
        var reasons = new LinkedHashMap<Id,String>();
        boolean blood = study && index >= 3;
        double mean = 0, ss = 0;
        int n = 0;
        // Blood measures are trimmed once, before removing missing model covariates.
        if (blood) for (var s : rows) {
            double y = s.response()[index];
            if (s.sex() >= 0 && Double.isFinite(y)) {
                double delta = y - mean;
                mean += delta / ++n;
                ss += delta * (y - mean);
            }
        }
        double limit = n > 1 ? 4 * Math.sqrt(ss / (n - 1)) : Double.NaN;
        for (var s : rows) {
            double[] x = s.response();
            double y = x[index];
            String reason;
            if (s.sex() < 0) reason = "NO_PEDIGREE";
            else if (study && !blood && excluded.contains(s.id())) reason = "MANUAL_BODY_EXCLUSION";
            else if (study && !blood && !(x[0] >= 17 && x[0] <= 50 && x[1] >= 8 && x[1] <= 50 && x[2] < 1.5))
                reason = "BODY_FILTER";
            else if (!Double.isFinite(y)) reason = "MISSING_TRAIT";
            else if (blood && !(y > mean - limit && y < mean + limit)) reason = "BLOOD_FILTER";
            else if (s.sex() == 0 || !Double.isFinite(s.age())) reason = "MISSING_COVARIATE";
            else {
                reason = "INCLUDED";
                retained.add(new Selected(s, study && index == 0 ? Math.log(y) : y));
            }
            reasons.put(s.id(), reason);
        }
        return new Screen(retained, reasons);
    }
}
