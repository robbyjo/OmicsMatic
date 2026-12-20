/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Linear-intensity measurements. The MaxQuant import uses unique groups only. */
final class MaxLfqInputs {
    private static final Pattern DECIMAL = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern GROUPS = Pattern.compile("[0-9]+(?:;[0-9]+)*");

    private record Ion(String species, String charge) {}
    private record Peptide(String groups, boolean unique, boolean excluded) {}
    private static final class Value {
        double intensity;
        boolean tandem;
    }

    private final SortedMap<String,String> design = new TreeMap<>();
    private final SortedMap<String,Map<Ion,Map<String,Value>>> proteins = new TreeMap<>();
    private long read, kept, excluded, ambiguous, missing, duplicates;
    private final boolean combine;

    private MaxLfqInputs(boolean combine) { this.combine = combine; }

    record Signal(double[] values, boolean[] tandem) {}
    record Table(List<String> runs, List<String> samples, int[] sampleOfRun,
                 Map<String,List<Signal>> groups, List<double[]> species) {}

    static Table parse(Path path, Path peptides, boolean combine, Map<String,Object> meta,
                       List<String> warnings) throws IOException {
        var data = new MaxLfqInputs(combine);
        if (peptides == null) data.prepared(path);
        else data.evidence(path, peptides);
        return data.table(meta, warnings);
    }

    private static IOException problem(CSVRecord r, String text) {
        return new IOException(text + " at data row " + r.getRecordNumber());
    }

    private static String token(CSVRecord r, String name) throws IOException {
        String s = field(r,name);
        if (s.isBlank() || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw problem(r,"Invalid " + name);
        return s;
    }

    private static String id(CSVRecord r, String name) throws IOException {
        String s = token(r,name);
        if (!s.matches("[0-9]+")) throw problem(r,"Expected an integer " + name);
        return s;
    }

    private static boolean flag(CSVRecord r, String name) throws IOException {
        return switch (r.get(name)) {
            case "" -> false;
            case "+" -> true;
            default -> throw problem(r,"Expected blank or + for " + name);
        };
    }

    private static double intensity(CSVRecord r, String name, boolean emptyAllowed) throws IOException {
        String s = r.get(name);
        if (emptyAllowed && s.isEmpty()) return 0;
        if (!DECIMAL.matcher(s).matches()) throw problem(r,"Supply nonnegative linear intensity");
        double x = Double.parseDouble(s);
        if (!Double.isFinite(x) || (x == 0 && new java.math.BigDecimal(s).signum() != 0))
            throw problem(r,"Intensity outside numeric range");
        return x;
    }

    private String run(CSVRecord r, String runKey, String sampleKey) throws IOException {
        String key = token(r,runKey);
        String sample = token(r,sampleKey);
        String prior = design.putIfAbsent(key,sample);
        if (prior != null && !prior.equals(sample))
            throw problem(r,"Each run must have one sample");
        return key;
    }

    private void add(CSVRecord row, String group, Ion ion, String run, double x, boolean tandem) throws IOException {
        var features = proteins.computeIfAbsent(group,k -> new LinkedHashMap<>());
        if (x == 0) {
            missing++;
            return;
        }
        var observations = features.computeIfAbsent(ion,k -> new HashMap<>());
        Value value = observations.get(run);
        if (value == null) {
            value = new Value();
            observations.put(run,value);
        } else {
            if (!combine) throw problem(row,"Duplicate positive feature and run within a group");
            duplicates++;
        }
        kept++;
        value.intensity += x;
        if (!Double.isFinite(value.intensity)) throw problem(row,"Combined intensity overflow");
        value.tandem |= tandem;
    }

    private void prepared(Path path) throws IOException {
        try (var file = open(path,"protein","feature","run","sample","intensity","msms")) {
            for (CSVRecord row : file) {
                read++;
                String run = run(row,"run","sample");
                String group = token(row,"protein");
                Ion feature = new Ion(token(row,"feature"),"");
                boolean tandem = switch (row.get("msms")) {
                    case "1" -> true;
                    case "0" -> false;
                    default -> throw problem(row,"Use 0 or 1 for msms");
                };
                add(row,group,feature,run,intensity(row,"intensity",false),tandem);
            }
        }
    }

    private static Map<String,Peptide> peptideIndex(Path path) throws IOException {
        Map<String,Peptide> index = new HashMap<>();
        try (var file = open(path,"id","Protein group IDs","Unique (Groups)","Reverse","Potential contaminant")) {
            for (CSVRecord row : file) {
                String key = id(row,"id");
                String groups = token(row,"Protein group IDs");
                boolean unique = switch (row.get("Unique (Groups)")) {
                    case "yes" -> true;
                    case "no" -> false;
                    default -> throw problem(row,"Use yes or no for Unique (Groups)");
                };
                if (!GROUPS.matcher(groups).matches() || (unique && groups.contains(";")))
                    throw problem(row,"Check protein group assignment in peptides");
                boolean excluded = flag(row,"Reverse") | flag(row,"Potential contaminant");
                if (index.put(key,new Peptide(groups,unique,excluded)) != null)
                    throw problem(row,"Duplicate peptide id");
            }
        }
        if (index.isEmpty()) throw new IOException("Empty peptide index");
        return index;
    }

    private void evidence(Path path, Path peptides) throws IOException {
        Map<String,Peptide> index = peptideIndex(peptides);
        Set<String> ids = new HashSet<>();
        try (var file = open(path,"id","Raw file","Experiment","Protein group IDs","Peptide ID",
                "Modified sequence","Charge","MS/MS Count","Intensity","Reverse","Potential contaminant")) {
            for (CSVRecord row : file) {
                read++;
                String run = run(row,"Raw file","Experiment");
                if (!ids.add(id(row,"id"))) throw problem(row,"Duplicate evidence id");
                Peptide peptide = index.get(id(row,"Peptide ID"));
                if (peptide == null) throw problem(row,"Peptide ID missing from peptide table");
                String group = token(row,"Protein group IDs");
                if (!GROUPS.matcher(group).matches() || !group.equals(peptide.groups))
                    throw problem(row,"Inconsistent protein group IDs across exports");
                boolean reject = flag(row,"Reverse") | flag(row,"Potential contaminant");
                if (peptide.excluded || reject) {
                    excluded++;
                    continue;
                }
                if (!peptide.unique) {
                    ambiguous++;
                    continue;
                }
                String charge = id(row,"Charge");
                if (!charge.matches("[1-9][0-9]*")) throw problem(row,"Check positive charge");
                Ion ion = new Ion(token(row,"Modified sequence"),charge);
                boolean tandem = !id(row,"MS/MS Count").matches("0+");
                add(row,group,ion,run,intensity(row,"Intensity",true),tandem);
            }
        }
    }

    private Table table(Map<String,Object> meta, List<String> warnings) throws IOException {
        var samples = List.copyOf(new TreeSet<>(design.values()));
        if (samples.size() < 2) throw new IOException("Require at least two different samples");
        var runs = List.copyOf(design.keySet());
        var columns = new HashMap<String,Integer>();
        int[] sampleOfRun = new int[runs.size()];
        for (int k=0;k<runs.size();k++) {
            columns.put(runs.get(k),k);
            sampleOfRun[k] = Collections.binarySearch(samples,design.get(runs.get(k)));
        }
        var groups = new LinkedHashMap<String,List<Signal>>();
        var species = new ArrayList<double[]>();
        for (var entry : proteins.entrySet()) {
            List<Signal> signals = new ArrayList<>();
            for (var observations : entry.getValue().values()) {
                double[] values = new double[runs.size()];
                boolean[] tandem = new boolean[runs.size()];
                for (var pair : observations.entrySet()) {
                    int k = columns.get(pair.getKey());
                    values[k] = pair.getValue().intensity;
                    tandem[k] = pair.getValue().tandem;
                }
                signals.add(new Signal(values,tandem));
                species.add(values);
            }
            groups.put(entry.getKey(),signals);
        }
        if (groups.isEmpty()) throw new IOException("No eligible protein groups. Check flags and unique assignments");
        meta.put("input_rows",read);
        meta.put("positive_rows",kept);
        meta.put("reverse_or_contaminant",excluded);
        meta.put("nonunique_rows",ambiguous);
        meta.put("absent_rows",missing);
        meta.put("additional_summed_rows",duplicates);
        meta.put("runs",runs.size());
        meta.put("samples",samples.size());
        meta.put("species",species.size());
        meta.put("protein_groups",groups.size());
        if (excluded + ambiguous > 0) warnings.add("Excluded " + excluded + " reverse or contaminant rows and "
                + ambiguous + " nonunique rows. Check the unique-group policy.");
        if (duplicates > 0) warnings.add("Added " + duplicates + " repeated positive measurements within runs. "
                + "Review peak splitting and the duplicate policy.");
        if (missing > 0) warnings.add(missing + " absent measurements. No imputation was performed.");
        return new Table(runs,samples,sampleOfRun,groups,species);
    }
}
