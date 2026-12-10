/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;

/** ID-checked matrices shared by native and original univariate MAPIT. */
record MvMapitData(List<String> variantIds, List<String> sampleIds, double[][] genotypes,
                   double[] phenotype, double[][] covariates, List<String> covariateNames,
                   boolean[] selected) {
    static MvMapitData read(Path input, Path phenotypes, String trait, String covariateCsv,
                            Path variants) throws IOException {
        List<String> samples;
        var variantIds = new ArrayList<String>();
        var unique = new HashSet<String>();
        var data = new ArrayList<double[]>();
        try (var reader = Files.newBufferedReader(input)) {
            List<String> header = header(reader.readLine(), "variant", input);
            samples = List.copyOf(header.subList(1, header.size()));
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = fields(line, header.size(), input);
                id(fields[0], input);
                if (!unique.add(fields[0])) throw new IOException("Duplicate variant: " + fields[0]);
                var row = new double[samples.size()];
                for (int i = 0; i < row.length; i++) row[i] = number(fields[i + 1], fields[0], samples.get(i));
                data.add(row);
                variantIds.add(fields[0]);
            }
        }
        if (variantIds.size() < 2) throw new IOException("Supply at least two genotype rows for the background kernel");
        List<String> covs = covariateCsv == null ? List.of() : Arrays.asList(covariateCsv.split(",", -1));
        if (new HashSet<>(covs).size() != covs.size() || covs.contains(trait) || covs.contains(""))
            throw new IOException("Covariate names must be unique and distinct from the phenotype");
        var y = new double[samples.size()];
        var z = new double[covs.size()][samples.size()];
        var sampleIndex = new HashMap<String,Integer>();
        for (int i = 0; i < samples.size(); i++) sampleIndex.put(samples.get(i), i);
        var seen = new HashSet<String>();
        try (var reader = Files.newBufferedReader(phenotypes)) {
            List<String> header = header(reader.readLine(), "sample", phenotypes);
            int phenotypeIndex = column(header, trait);
            int[] col = new int[covs.size()];
            for (int j = 0; j < col.length; j++) col[j] = column(header, covs.get(j));
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = fields(line, header.size(), phenotypes);
                Integer i = sampleIndex.get(fields[0]);
                if (i == null) throw new IOException("Phenotype sample absent from genotype header: " + fields[0]);
                if (!seen.add(fields[0])) throw new IOException("Duplicate phenotype sample: " + fields[0]);
                y[i] = number(fields[phenotypeIndex], fields[0], trait);
                for (int j = 0; j < col.length; j++) z[j][i] = number(fields[col[j]], fields[0], covs.get(j));
            }
        }
        if (seen.size() != samples.size()) throw new IOException("Phenotype file must include every genotype sample");
        boolean[] selected = new boolean[variantIds.size()];
        if (variants == null) Arrays.fill(selected, true);
        else {
            var requested = new HashSet<String>();
            for (String name : Files.readAllLines(variants)) {
                id(name, variants);
                if (!unique.contains(name)) throw new IOException("Requested variant absent from genotypes: " + name);
                if (!requested.add(name)) throw new IOException("Duplicate requested variant: " + name);
            }
            if (requested.isEmpty()) throw new IOException("Provide at least one focal variant in --variants");
            for (int i = 0; i < selected.length; i++) selected[i] = requested.contains(variantIds.get(i));
        }
        return new MvMapitData(List.copyOf(variantIds), samples, data.toArray(double[][]::new), y, z,
            List.copyOf(covs), selected);
    }

    private static List<String> header(String first, String leading, Path path) throws IOException {
        if (first == null) throw new IOException("Empty input table: " + path);
        List<String> names = Arrays.asList(first.split("\t", -1));
        if (names.size() < 2 || !names.get(0).equals(leading))
            throw new IOException("Expected a tab-delimited header beginning with " + leading + " in " + path);
        for (String name : names) id(name, path);
        if (new HashSet<>(names).size() != names.size()) throw new IOException("Duplicate header in " + path);
        return names;
    }

    private static void id(String name, Path path) throws IOException {
        if (name.isBlank() || !name.equals(name.strip()) || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Empty or invalid identifier in " + path);
    }

    private static int column(List<String> names, String name) throws IOException {
        int i = names.indexOf(name);
        if (i < 1) throw new IOException("Missing numeric phenotype/covariate column: " + name);
        return i;
    }

    private static String[] fields(String line, int size, Path path) throws IOException {
        var result = line.split("\t", -1);
        if (result.length != size) throw new IOException("Inconsistent number of tab-separated columns in " + path);
        return result;
    }

    private static double number(String field, String row, String column) throws IOException {
        try {
            double value = Double.parseDouble(field);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) { /* shared finite-value diagnostic */ }
        throw new IOException("Require a finite value at " + row + ", " + column + "; supply complete aligned data");
    }
}
