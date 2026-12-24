/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Join a supplied trait and covariates to the imported PLINK 2 sample axis. */
final class PlinkDosageCohort {
    private PlinkDosageCohort() {}

    record Info(int total, int used, int cases, List<String> covariates) {}
    private record Id(String fid, String iid) {}
    private record Values(double trait, double[] covariates, String missing) {}
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static Info prepare(Path psam, Path cohort, Path dir, String model, String coding,
                        String covariates, List<String> warnings) throws IOException {
        return prepare(samples(psam), cohort, dir, model, coding, covariates, warnings, null);
    }

    static PlinkStrata.Panel nativePanel(List<PlinkGlmInputs.Id> ids, Path cohort, Path dir, String model,
                                         String coding, String covariates, List<String> warnings) throws IOException {
        var samples = new LinkedHashMap<Id,Values>();
        for (var sample : ids) {
            var key = id(sample.fid(), sample.iid(), samples.size() + 1);
            if (samples.containsKey(key)) throw new IOException("Duplicate genotype FID/IID");
            samples.put(key, null);
        }
        var rows = new ArrayList<PlinkStrata.Row>();
        Info info = prepare(samples, cohort, dir, model, coding, covariates, warnings, rows);
        return new PlinkStrata.Panel("TRAIT", "TRAIT", info.covariates().size(), rows);
    }

    private static Info prepare(LinkedHashMap<Id,Values> samples, Path cohort, Path dir, String model,
                                String coding, String covariates, List<String> warnings,
                                List<PlinkStrata.Row> rows) throws IOException {
        if (!Set.of("linear","logistic","firth","firth-fallback").contains(model))
            throw new IOException("Choose linear, logistic, firth or firth-fallback");
        boolean binary = !model.equals("linear");
        if (binary ? !Set.of("0/1","1/2").contains(coding) : !"none".equals(coding))
            throw new IOException(binary ? "Declare binary coding 0/1 or 1/2" : "Use coding none for a linear trait");
        List<String> names = covariates.equals("none") ? List.of() : List.of(covariates.split(",",-1));
        if (new HashSet<>(names).size() != names.size())
            throw new IOException("Declare each covariate once");
        var aliases = new ArrayList<String>();
        for (int j = 0; j < names.size(); j++) aliases.add("C" + (j+1));

        join(cohort, samples, names, coding);
        int absent = 0, incomplete = 0, cases = 0;
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        int index = -1;
        for (Values v : samples.values()) {
            index++;
            if (v == null) absent++;
            else if (Double.isNaN(v.trait) || !v.missing.isEmpty()) incomplete++;
            else {
                min = Math.min(min, v.trait);
                max = Math.max(max, v.trait);
                if (binary && v.trait == 2) cases++;
                if (rows != null)
                    rows.add(new PlinkStrata.Row(index, "TRAIT", binary ? v.trait - 1 : v.trait, v.covariates));
            }
        }
        int used = samples.size() - absent - incomplete;
        if (used <= names.size()+2)
            throw new IOException("Require more complete samples than the covariate count plus two");
        if (!(max > min))
            throw new IOException(binary ? "Require both cases and controls among complete samples"
                                         : "Require variation in the linear trait among complete samples");
        write(dir, samples, aliases, binary, "NOT_IN_COHORT");
        if (absent + incomplete > 0)
            warnings.add("WARNING. Excluded " + absent + " genotype samples absent from the cohort and " + incomplete
                    + " samples missing a trait or selected covariate. Review sample-ledger.tsv and confirm eligibility.");
        return new Info(samples.size(), used, cases, List.copyOf(aliases));
    }

    static List<PlinkGlmInputs.Id> axis(Path psam) throws IOException {
        return samples(psam).keySet().stream().map(id -> new PlinkGlmInputs.Id(id.fid, id.iid)).toList();
    }

    /** Write one declared binary comparison in PSAM order with PLINK coding 1/2. */
    static Info writePanel(Path target, List<PlinkGlmInputs.Id> ids, PlinkStrata.Panel panel,
                           List<PlinkStrata.Row> assigned) throws IOException {
        var samples = new LinkedHashMap<Id,Values>();
        for (var sample : ids) samples.put(new Id(sample.fid(), sample.iid()), null);
        int cases = 0;
        for (var row : assigned) {
            var sample = ids.get(row.index());
            var missing = new java.util.StringJoiner(",");
            for (int j = 0; j < panel.terms(); j++)
                if (Double.isNaN(row.covariates()[j])) missing.add("C" + (j + 1));
            samples.put(new Id(sample.fid(), sample.iid()), new Values(1 + row.y(), row.covariates(), missing.toString()));
            if (row.y() == 1 && missing.length() == 0) cases++;
        }
        int used = panel.complete().size();
        if (used <= panel.terms() + 2 || cases == 0 || cases == used)
            throw new IOException("Check both outcome classes and residual degrees of freedom for " + panel.group());
        var aliases = new ArrayList<String>();
        for (int j = 1; j <= panel.terms(); j++) aliases.add("C" + j);
        write(target, samples, aliases, true, "OUTSIDE_CONTRAST");
        return new Info(ids.size(), used, cases, List.copyOf(aliases));
    }

    private static Id id(String fid, String iid, int line) throws IOException {
        for (String value : List.of(fid,iid)) {
            if (value.isEmpty() || value.startsWith("#") || value.indexOf('\ufffd') >= 0
                    || value.codePoints().anyMatch(c -> Character.isWhitespace(c)
                            || Character.isISOControl(c) || Character.isSpaceChar(c)))
                throw new IOException("Invalid FID or IID at line " + line + ". Check identifier spelling and whitespace");
        }
        return new Id(fid,iid);
    }

    private static LinkedHashMap<Id,Values> samples(Path psam) throws IOException {
        var rows = new LinkedHashMap<Id,Values>();
        try (var in = FollowupSupport.textReader(psam)) {
            String line = in.readLine();
            int number = 1;
            while (line != null && line.startsWith("##")) {
                line = in.readLine();
                number++;
            }
            if (line == null) throw new IOException("Missing PSAM sample header");
            String[] header = line.strip().split("[ \t]+");
            boolean family = header[0].equals("#FID");
            if (family ? header.length < 2 || !header[1].equals("IID") : !header[0].equals("#IID"))
                throw new IOException("Expected PSAM header beginning #IID or #FID IID");
            for (int i = family ? 2 : 1; i < header.length; ++i)
                if (header[i].equals("FID") || header[i].equals("IID"))
                    throw new IOException("Ambiguous PSAM sample columns");
            while ((line = in.readLine()) != null) {
                number++;
                String[] row = line.strip().split("[ \t]+");
                if (row.length != header.length) throw new IOException("PSAM row width differs at line " + number);
                Id key = id(family ? row[0] : "0", row[family ? 1 : 0], number);
                if (rows.containsKey(key)) throw new IOException("Duplicate PSAM FID/IID at line " + number);
                rows.put(key,null);
            }
        }
        if (rows.isEmpty()) throw new IOException("No PSAM samples");
        return rows;
    }

    private static double number(String s, int line, String column) throws IOException {
        if (s.equals("NA") || s.equals(".")) return Double.NaN;
        if (DECIMAL.matcher(s).matches()) {
            try {
                double value = Double.parseDouble(s);
                if (Double.isFinite(value) && (value != 0 || new BigDecimal(s).signum() == 0)) return value;
            } catch (NumberFormatException ignored) {
                // Retain the source line and column in the diagnostic.
            }
        }
        throw new IOException("Expected a finite decimal, NA or . in " + column + " at cohort line " + line);
    }

    private static void join(Path cohort, Map<Id,Values> samples, List<String> names, String coding) throws IOException {
        try (var in = FollowupSupport.textReader(cohort)) {
            String line = in.readLine();
            String[] header = line == null ? new String[0] : line.split("\t",-1);
            if (header.length < 3 || !(header[0].equals("#FID") || header[0].equals("FID"))
                    || !header[1].equals("IID") || !header[2].equals("TRAIT"))
                throw new IOException("Expected tab-separated FID, IID, TRAIT and named covariate columns");
            header[0] = "FID";
            Map<String,Integer> index = new HashMap<>();
            for (int i = 0; i < header.length; i++) {
                if (header[i].isBlank() || header[i].indexOf('\ufffd') >= 0 || index.put(header[i],i) != null)
                    throw new IOException("Use unique nonblank column names in the cohort header");
            }
            int[] fields = new int[names.size()];
            for (int j = 0; j < names.size(); j++) {
                fields[j] = index.getOrDefault(names.get(j),-1);
                if (fields[j] < 3)
                    throw new IOException("Unknown or reserved covariate column " + names.get(j));
            }
            int lineNumber = 1;
            while ((line = in.readLine()) != null) {
                lineNumber++;
                String[] row = line.split("\t",-1);
                if (row.length != header.length) throw new IOException("Cohort row width differs at line " + lineNumber);
                Id key = id(row[0],row[1],lineNumber);
                if (!samples.containsKey(key))
                    throw new IOException("Unknown cohort FID/IID at line " + lineNumber + ". Use FID 0 for an IID-only PSAM");
                if (samples.get(key) != null) throw new IOException("Duplicate cohort FID/IID at line " + lineNumber);
                double y = number(row[2],lineNumber,"TRAIT");
                if (!coding.equals("none") && !Double.isNaN(y)) {
                    int control = coding.equals("0/1") ? 0 : 1;
                    if ((y != control && y != control+1) || new BigDecimal(row[2]).compareTo(BigDecimal.valueOf((long)y)) != 0)
                        throw new IOException("TRAIT does not match " + coding + " coding at cohort line " + lineNumber);
                    y = y == control ? 1 : 2;
                }
                double[] x = new double[names.size()];
                StringBuilder missing = new StringBuilder();
                for (int j = 0; j < fields.length; j++) {
                    x[j] = number(row[fields[j]],lineNumber,names.get(j));
                    if (Double.isNaN(x[j])) {
                        if (missing.length() > 0) missing.append(',');
                        missing.append('C').append(j+1);
                    }
                }
                samples.put(key,new Values(y,x,missing.toString()));
            }
        }
    }

    private static void write(Path dir, Map<Id,Values> samples, List<String> aliases, boolean binary, String absent)
            throws IOException {
        var create = StandardOpenOption.CREATE_NEW;
        try (var keep = Files.newBufferedWriter(dir.resolve("keep.tsv"), create);
             var pheno = Files.newBufferedWriter(dir.resolve("phenotype.tsv"), create);
             var cov = aliases.isEmpty() ? null : Files.newBufferedWriter(dir.resolve("covariates.tsv"), create);
             var ledger = Files.newBufferedWriter(dir.resolve("sample-ledger.tsv"), create)) {
            keep.write("#FID\tIID\n");
            pheno.write("#FID\tIID\tTRAIT\n");
            if (cov != null) cov.write("#FID\tIID\t" + String.join("\t",aliases) + "\n");
            ledger.write("ordinal\tFID\tIID\tstatus\tmissing_covariates\n");
            int ordinal = 0;
            for (var entry : samples.entrySet()) {
                String ids = entry.getKey().fid + "\t" + entry.getKey().iid;
                Values v = entry.getValue();
                String status;
                if (v == null) status = absent;
                else if (Double.isNaN(v.trait))
                    status = v.missing.isEmpty() ? "MISSING_TRAIT" : "MISSING_TRAIT_AND_COVARIATE";
                else if (!v.missing.isEmpty()) status = "MISSING_COVARIATE";
                else {
                    status = "INCLUDED";
                    keep.write(ids + "\n");
                    pheno.write(ids + "\t" + (binary ? Integer.toString((int)v.trait) : Double.toString(v.trait)) + "\n");
                    if (cov != null) {
                        cov.write(ids);
                        for (double x : v.covariates) cov.write("\t" + Double.toString(x));
                        cov.write('\n');
                    }
                }
                ledger.write(++ordinal + "\t" + ids + "\t" + status + "\t"
                        + (v == null || v.missing.isEmpty() ? "." : v.missing) + "\n");
            }
        }
    }
}
