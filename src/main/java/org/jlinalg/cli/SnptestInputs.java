/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Oxford diploid GEN and typed SAMPLE input for a case/control scan. */
final class SnptestInputs {
    record Samples(double[] y, double[][] design, double[] carrier, List<String> columns,
                   int excluded, int missing, int unknownExclusions) {}
    record Variant(String chromosome, String snpid, String rsid, long position, String a, String b,
                   int[] indices, SnptestLikelihood.Data data, int cases, double frequency,
                   int lowMass, int partialMass) {}
    private SnptestInputs() {}

    static List<String> covariates(String input) throws IOException {
        if (input == null || input.isEmpty()) return List.of();
        List<String> names = Arrays.asList(input.split(",", -1));
        if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size()) {
            throw new IOException("Provide unique covariate names separated by commas.");
        }
        return List.copyOf(names);
    }

    static Set<String> excluded(Path path) throws IOException {
        Set<String> ids = new HashSet<>();
        if (path == null) return ids;
        try (var reader = FollowupSupport.textReader(path)) {
            String line;
            while ((line = reader.readLine()) != null) {
                String id = line.strip();
                if (id.isEmpty() || id.split("\\s+").length != 1 || !ids.add(id)) {
                    throw new IOException("The exclusion file needs one unique ID_1 per line.");
                }
            }
        }
        return ids;
    }

    static Samples samples(Path path, String pheno, List<String> covariates, String interaction,
                           Set<String> exclusions) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String first = reader.readLine(), second = reader.readLine();
            if (first == null || second == null) throw new IOException("Oxford SAMPLE needs name and type header rows.");
            String[] names = tokens(first), types = tokens(second);
            if (names.length < 4 || types.length != names.length || !names[0].equals("ID_1") || !names[1].equals("ID_2")
                    || !names[2].equals("missing") || !Arrays.equals(Arrays.copyOf(types, 3), new String[]{"0","0","0"})
                    || new HashSet<>(List.of(names)).size() != names.length) {
                throw new IOException("Supply unique Oxford SAMPLE columns starting ID_1 ID_2 missing with types 0 0 0.");
            }
            List<String> header = List.of(names);
            int outcome = header.indexOf(pheno), modifier = interaction == null ? -1 : header.indexOf(interaction);
            if (outcome < 3 || !types[outcome].equals("B")) throw new IOException("Select a type B binary phenotype.");
            if (interaction != null && (modifier < 3 || modifier == outcome || !Set.of("C","D","B").contains(types[modifier]))) {
                throw new IOException("Select a distinct measured 0/1 carrier column for --interaction.");
            }
            var selected = new ArrayList<>(covariates);
            if (interaction != null && !selected.contains(interaction)) selected.add(interaction);
            int[] features = new int[selected.size()];
            for (int j = 0; j < features.length; j++) {
                features[j] = header.indexOf(selected.get(j));
                int k = features[j];
                if (k < 3 || k == outcome || (k != modifier && !Set.of("C","D").contains(types[k]))) {
                    throw new IOException("Select type C or D covariates distinct from the outcome: " + selected.get(j));
                }
            }
            var rows = new ArrayList<String[]>();
            var seen = new HashSet<String>();
            int nExcluded = 0, nMissing = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                String[] f = tokens(line);
                if (f.length != names.length || !seen.add(f[0])) throw new IOException("SAMPLE width or duplicate ID_1 at row " + (rows.size()+3));
                if (exclusions.contains(f[0])) {
                    nExcluded++;
                    rows.add(null);
                    continue;
                }
                boolean missing = f[outcome].equals("NA");
                for (int k : features) missing |= f[k].equals("NA");
                if (missing) nMissing++;
                rows.add(missing ? null : f);
            }
            if (rows.isEmpty() || nExcluded+nMissing == rows.size()) throw new IOException("No complete eligible SAMPLE records remain.");
            var namesOut = new ArrayList<String>(List.of("intercept"));
            var levels = new ArrayList<List<String>>();
            double[] center = new double[features.length], scale = new double[features.length];
            for (int j = 0; j < features.length; j++) {
                int k = features[j];
                if (k != modifier && types[k].equals("D")) {
                    var classes = new TreeSet<String>();
                    for (String[] r : rows) if (r != null) classes.add(r[k]);
                    var labels = List.copyOf(classes);
                    levels.add(labels);
                    for (int l = 1; l < labels.size(); l++) namesOut.add(names[k]+"="+labels.get(l));
                } else {
                    levels.add(null);
                    namesOut.add(names[k]);
                    if (k == modifier) {
                        scale[j] = 1;
                    } else {
                        int n = 0;
                        double sumSquares = 0;
                        for (String[] row : rows) if (row != null) {
                            double v = finite(row[k], names[k]), delta = v-center[j];
                            center[j] += delta / ++n;
                            sumSquares += delta * (v-center[j]);
                        }
                        scale[j] = Math.sqrt(sumSquares/n);
                        if (!(scale[j] > 0) || !Double.isFinite(scale[j])) throw new IOException("Constant or unscalable covariate: "+names[k]);
                    }
                }
            }
            double[] y = new double[rows.size()];
            double[] carrier = interaction == null ? null : new double[rows.size()];
            double[][] design = new double[rows.size()][];
            for (int i = 0; i < rows.size(); i++) {
                String[] row = rows.get(i);
                if (row == null) continue;
                design[i] = new double[namesOut.size()];
                design[i][0] = 1;
                y[i] = binary(row[outcome], pheno);
                if (carrier != null) carrier[i] = binary(row[modifier], interaction);
                int col = 1;
                for (int j = 0; j < features.length; j++) {
                    int k = features[j];
                    List<String> labels = levels.get(j);
                    if (labels == null) {
                        design[i][col++] = (finite(row[k], names[k])-center[j])/scale[j];
                    } else {
                        for (int l = 1; l < labels.size(); l++) design[i][col++] = row[k].equals(labels.get(l)) ? 1 : 0;
                    }
                }
            }
            return new Samples(y, design, carrier, List.copyOf(namesOut), nExcluded, nMissing, exclusions.size()-nExcluded);
        }
    }

    static String chromosome(String input) throws IOException {
        String token = input.startsWith("chr") ? input.substring(3) : input;
        try {
            int n = Integer.parseInt(token);
            if (n >= 1 && n <= 22) return Integer.toString(n);
        } catch (NumberFormatException ignored) { }
        throw new IOException("Supply a diploid autosomal chromosome from 1 through 22.");
    }

    static Variant variant(String line, Samples samples, String assumedChr) throws IOException {
        String[] f = tokens(line);
        int nSamples = samples.y().length;
        int prefix = f.length - 3*nSamples;
        if (prefix != 5 && prefix != 6) throw new IOException("GEN row must have five or six identifier fields and exactly three probabilities per SAMPLE record.");
        int j = prefix - 5;
        String chr = prefix == 6 ? chromosome(f[0]) : assumedChr;
        if (chr == null || (assumedChr != null && !assumedChr.equals(chr))) {
            throw new IOException("Supply --chromosome for five-field GEN or check the chromosome in the six-field prefix.");
        }
        long position;
        try { position = Long.parseLong(f[j+2]); } catch (NumberFormatException e) { throw new IOException("Invalid GEN base-pair position."); }
        if (position < 1 || f[j+3].equals(f[j+4])) throw new IOException("GEN needs a positive position and two distinct alleles.");
        int[] index = new int[nSamples];
        double[][] gp = new double[nSamples][], design = new double[nSamples][];
        double[] y = new double[nSamples], carrier = samples.carrier() == null ? null : new double[nSamples];
        int n = 0, cases = 0, low = 0, partial = 0;
        double dosage = 0;
        for (int i = 0; i < nSamples; i++) {
            int at = prefix + 3*i;
            double a = probability(f[at]), h = probability(f[at+1]), b = probability(f[at+2]), sum = a+h+b;
            if (sum > 1.002) throw new IOException("GEN probability mass exceeds one beyond decimal rounding at sample "+(i+1));
            if (samples.design()[i] == null) continue;
            if (sum < 0.1) { low++; continue; }
            if (Math.abs(sum - 1) > 0.002) partial++;
            index[n] = i;
            gp[n] = new double[]{a/sum, h/sum, b/sum};
            design[n] = samples.design()[i];
            y[n] = samples.y()[i];
            if (carrier != null) carrier[n] = samples.carrier()[i];
            cases += (int)y[n];
            dosage += gp[n][1] + 2*gp[n][2];
            n++;
        }
        var data = new SnptestLikelihood.Data(Arrays.copyOf(design,n),Arrays.copyOf(y,n),Arrays.copyOf(gp,n),
                carrier == null ? null : Arrays.copyOf(carrier,n));
        return new Variant(chr,f[j],f[j+1],position,f[j+3],f[j+4],Arrays.copyOf(index,n),data,cases,
                n == 0 ? Double.NaN : dosage/(2*n),low,partial);
    }

    private static String[] tokens(String line) { return line.strip().split("\\s+"); }

    private static double finite(String token, String name) throws IOException {
        try {
            double value = Double.parseDouble(token);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite numeric value for "+name);
    }
    private static double probability(String token) throws IOException {
        double p = finite(token, "genotype probability");
        if (p < 0 || p > 1) throw new IOException("Genotype probabilities must be within [0,1].");
        return p;
    }
    private static double binary(String token, String name) throws IOException {
        double v = finite(token, name);
        if (v != 0 && v != 1) throw new IOException(name+" must be coded 0/1, with missing values marked NA.");
        return v;
    }
}
