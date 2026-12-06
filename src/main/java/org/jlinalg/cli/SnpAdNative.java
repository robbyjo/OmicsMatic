package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringTokenizer;

/** Diploid genotype calling using the error classes and fitted priors from snpAD. */
final class SnpAdNative {
    private SnpAdNative() {}

    static final String HELP = """
            snpad call --input SITES.snpAD[.gz] --errors PROFILE --priors FILE [--name NAME]
              [--ref-bias 0] [--set-zero-priors P] [--gl true|false] [--pplog true|false] --out NEW""";

    static Set<String> inputs(String op) {
        return op.equals("call") ? Set.of("input", "errors", "priors") : Set.of();
    }

    static Set<String> options(String op) {
        return op.equals("call") ? Set.of("input", "errors", "priors", "name", "ref-bias",
                "set-zero-priors", "gl", "pplog") : Set.of();
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path out) throws IOException {
        if (!op.equals("call")) throw new IOException("Unknown snpAD native operation " + op);
        String sample = opts.getOrDefault("name", "AncientSample");
        if (sample.isBlank() || sample.chars().anyMatch(Character::isWhitespace))
            throw new IOException("Supply a single VCF sample name without whitespace.");
        double bias = number(opts.getOrDefault("ref-bias", "0"), "reference bias", -0.5, 0.5);
        double replace = number(opts.getOrDefault("set-zero-priors", "0"), "zero-prior replacement", 0, 1);
        double[] priors = readPriors(path(opts, "priors"), replace);
        Model model = new Model(readErrors(path(opts, "errors")), bias);
        boolean gl = bool(opts, "gl"), log = bool(opts, "pplog");
        List<String> warnings = new ArrayList<>();
        if (gl) warnings.add("In snpAD 0.3.11 GL mode the AA likelihood has unit prior and the AA PP is unshifted. This can change the genotype relative to the default caller.");
        if (gl && log) warnings.add("The original GL mode takes precedence over --pplog.");
        long calls = 0, reads = 0, uncovered = 0;
        try (BufferedReader in = FollowupSupport.textReader(path(opts, "input"));
             BufferedWriter writer = Files.newBufferedWriter(out.resolve("calls.vcf"))) {
            SnpAdNativeVcf vcf = new SnpAdNativeVcf(writer, sample, gl, log);
            String line;
            long lineNo = 0;
            while ((line = in.readLine()) != null) {
                lineNo++;
                if (line.isEmpty()) {
                    warnings.add("An empty line at input line " + lineNo + " terminates snpADCall input.");
                    break;
                }
                StringTokenizer fields = new StringTokenizer(line);
                if (fields.countTokens() < 3) throw new IOException("Expected chromosome, position and reference at line " + lineNo);
                String chrom = fields.nextToken(), pos = fields.nextToken(), ref = fields.nextToken();
                if (ref.length() != 1 || "ACGTN".indexOf(ref.charAt(0)) < 0)
                    throw new IOException("Expected a single reference base (A,C,G,T,N) at line " + lineNo);
                long coordinate;
                try { coordinate = Long.parseLong(pos); }
                catch (NumberFormatException ex) { throw new IOException("Invalid position at line " + lineNo, ex); }
                if (coordinate < 1) throw new IOException("Positions are one-based at line " + lineNo);
                if (!fields.hasMoreTokens()) { uncovered++; continue; }
                Site site = new Site();
                while (fields.hasMoreTokens()) site.add(fields.nextToken(), ref.charAt(0), model, lineNo);
                vcf.write(chrom, coordinate, ref.charAt(0), site, priors);
                reads += site.depth;
                calls++;
            }
            if (vcf.nonfinite > 0) warnings.add(vcf.nonfinite + " site(s) had exactly impossible genotypes. The mathematical Phred value of an impossible genotype is infinite; see NATIVE.md for the integer-output convention.");
        }
        Map<String,Object> manifest = new LinkedHashMap<>();
        manifest.put("sites_called", calls);
        manifest.put("read_observations", reads);
        manifest.put("uncovered_sites_skipped", uncovered);
        manifest.put("gl", gl);
        manifest.put("pplog", log && !gl);
        manifest.put("reference_bias", bias);
        manifest.put("warnings", warnings);
        return manifest;
    }

    private static Path path(Map<String,String> opts, String name) {
        return Path.of(FollowupSupport.required(opts, name));
    }

    private static boolean bool(Map<String,String> opts, String name) throws IOException {
        return switch (opts.getOrDefault(name, "false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--" + name + " expects true or false.");
        };
    }

    private static double number(String token, String field, double min, double max) throws IOException {
        try {
            double v = Double.parseDouble(token);
            if (Double.isFinite(v) && v >= min && v <= max) return v;
        } catch (NumberFormatException ignored) {
            // Use the same diagnostic for syntax and range errors.
        }
        throw new IOException("Invalid " + field + " (expected " + min + " to " + max + "): " + token);
    }

    static double[] readPriors(Path path, double replace) throws IOException {
        try (BufferedReader in = FollowupSupport.textReader(path)) {
            String line = in.readLine();
            String[] fields = line == null ? new String[0] : line.split(",", -1);
            if (fields.length != 10) throw new IOException("Expected ten comma-separated snpAD genotype priors.");
            double[] priors = new double[fields.length];
            for (int i = 0; i < priors.length; i++) {
                double p = number(fields[i], "prior for " + GENOTYPES[i], 0, 1);
                if (p == 0 && replace == 0)
                    throw new IOException("Zero prior for " + GENOTYPES[i] + ". Supply --set-zero-priors with an explicit positive probability.");
                priors[i] = Math.log(p == 0 ? replace : p);
            }
            return priors;
        }
    }

    private static double[][] readErrors(Path path) throws IOException {
        double[][] profile = new double[256][16];
        try (BufferedReader in = FollowupSupport.textReader(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("\\s+");
                if (f.length != 4) throw new IOException("A snpAD error row requires: profile true_base observed_base probability.");
                int id = profileId(f[0]);
                if (f[1].length() != 1 || f[2].length() != 1) throw new IOException("Expected one true and one observed base.");
                int from = base(f[1].charAt(0)), to = base(f[2].charAt(0));
                profile[id][4 * from + to] = number(f[3], "emission probability", 0, 1);
            }
        }
        return profile;
    }

    private static int profileId(String value) throws IOException {
        try {
            int id = Integer.parseInt(value);
            if (id >= 0 && id < 256) return id;
        } catch (NumberFormatException ignored) {
            // Fall through to the domain-specific error.
        }
        throw new IOException("Expected a snpAD error profile ID in [0,255], got " + value);
    }

    static final String BASES = "ACGT";
    static final String[] GENOTYPES = {"AA","CC","GG","TT","AC","AG","AT","CG","CT","GT"};

    private static int base(char c) throws IOException {
        int i = BASES.indexOf(c);
        if (i < 0) throw new IOException("Invalid observation or matrix base: " + c);
        return i;
    }

    private static final class Model {
        private final double[][] profile;
        private final double bias;
        private final double[][] logEmissions = new double[5 * 256 * 8][];

        Model(double[][] profile, double bias) {
            this.profile = profile;
            this.bias = bias;
        }

        double[] emissions(char ref, int id, int observed, boolean reverse) {
            int key = ((bias == 0 ? 0 : BASES.indexOf(ref) + 1) * 256 + id) * 8 + observed * 2 + (reverse ? 1 : 0);
            if (logEmissions[key] != null) return logEmissions[key];
            double[] logs = new double[GENOTYPES.length];
            int to = reverse ? 3 - observed : observed;
            for (int i = 0; i < logs.length; i++) {
                String gt = GENOTYPES[i];
                int a = BASES.indexOf(gt.charAt(0)), b = BASES.indexOf(gt.charAt(1));
                double direction = gt.charAt(0) == ref ? bias : gt.charAt(1) == ref ? -bias : 0;
                if (reverse) { a = 3 - a; b = 3 - b; }
                logs[i] = Math.log((0.5 + direction) * profile[id][4*a + to] + (0.5 - direction) * profile[id][4*b + to]);
            }
            logEmissions[key] = logs;
            return logs;
        }
    }

    static final class Site {
        final int[] counts = new int[8];
        final double[] likelihood = new double[10];
        private final double[] correction = new double[10];
        int depth;

        void add(String token, char ref, Model model, long line) throws IOException {
            if (token.length() < 5 || token.charAt(1) != ':' || token.charAt(3) != ':' || "+-".indexOf(token.charAt(2)) < 0)
                throw new IOException("Expected base:+:profile or base:-:profile at line " + line);
            int observed = base(token.charAt(0));
            boolean reverse = token.charAt(2) == '-';
            counts[observed * 2 + (reverse ? 1 : 0)]++;
            depth++;
            double[] emission = model.emissions(ref, profileId(token.substring(4)), observed, reverse);
            for (int g = 0; g < emission.length; g++) {
                if (likelihood[g] == Double.NEGATIVE_INFINITY) continue;
                if (emission[g] == Double.NEGATIVE_INFINITY) { likelihood[g] = emission[g]; continue; }
                // Compensation retains accuracy across reads, including extended-depth sites.
                double value = emission[g] - correction[g];
                double total = likelihood[g] + value;
                correction[g] = (total - likelihood[g]) - value;
                likelihood[g] = total;
            }
        }
    }
}
