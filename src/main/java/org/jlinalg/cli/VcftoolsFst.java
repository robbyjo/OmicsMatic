/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class VcftoolsFst {
    private VcftoolsFst() {}

    private static final String HELP = """
            vcftools fst-sites --input FILE.vcf[.gz] --pop1 SAMPLES1.txt --pop2 SAMPLES2.txt --out NEW_DIR
            Calculates per-site Weir-Cockerham FST for two disjoint populations. Supply one unique
            VCF sample ID per line per population and biallelic sites with diploid GT calls.
            Either phase separator is accepted. Diploid calls with either allele missing are
            excluded. A single-dot genotype has unspecified ploidy; use an explicitly diploid
            missing genotype when diploidy is known. Outputs fst.tsv and summary.tsv.
            """;

    static final String WINDOW_HELP = """
            vcftools fst-windows --input FILE.vcf[.gz] --pop1 SAMPLES1.txt --pop2 SAMPLES2.txt
                                 --window BP [--step BP] [--min-sites N] --out NEW_DIR
            Group biallelic diploid VCF records by chromosome and sort by position within each group.
            windows.tsv reports weighted FST and the arithmetic mean over sites with defined estimates.
            --min-sites applies to these sites. summary.tsv describes the entire input before window filtering.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        return run(args, out, err, false);
    }

    static int run(String[] args, PrintStream out, PrintStream err, boolean windowed) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(windowed ? WINDOW_HELP : HELP);
            return 0;
        }
        try {
            Set<String> keys = windowed ? Set.of("input", "pop1", "pop2", "window", "step", "min-sites", "out")
                    : Set.of("input", "pop1", "pop2", "out");
            var opts = options(args, keys);
            var geometry = windowed ? VcftoolsWindows.fromOptions(opts) : null;
            int minimum = integer(opts, "min-sites", 1, 1, Integer.MAX_VALUE);
            String table = windowed ? "windows.tsv" : "fst.tsv";
            Path vcf = Path.of(required(opts, "input"));
            Path first = Path.of(required(opts, "pop1"));
            Path second = Path.of(required(opts, "pop2"));
            transaction(opts, windowed ? "vcftools-fst-windows" : "vcftools-fst-sites", (dir, manifest) -> {
                String firstHash = hash(first);
                String secondHash = hash(second);
                Set<String> group1 = readPopulation(first);
                Set<String> group2 = readPopulation(second);
                for (String id : group1) {
                    if (group2.contains(id)) throw new IOException("Sample belongs to both populations: " + id);
                }
                var windows = windowed ? new VcftoolsFstWindows(geometry, minimum) : null;
                Totals totals = analyze(vcf, group1, group2, dir.resolve(table), windows);
                if (windowed) {
                    manifest.put("window_bp", geometry.size());
                    manifest.put("effective_step_bp", geometry.step());
                    manifest.put("min_sites", minimum);
                    manifest.put("reported_windows", windows.rowsWritten());
                    manifest.put("populated_windows_below_min_sites", windows.windowsBelowMinimum());
                }
                if (!firstHash.equals(hash(first)) || !secondHash.equals(hash(second)))
                    throw new IOException("A population sample list changed during analysis");
                manifest.put("population_1_sha256", firstHash);
                manifest.put("population_2_sha256", secondHash);
                manifest.put("population_1_samples", group1.size());
                manifest.put("population_2_samples", group2.size());
                manifest.put("sites", totals.sites);
                manifest.put("defined_sites", totals.defined);
                try (BufferedWriter writer = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
                    writer.write("SITES\tDEFINED_SITES\tUNDEFINED_SITES\tMEAN_FST\tWEIGHTED_FST\n");
                    writer.write(totals.sites + "\t" + totals.defined + "\t" + (totals.sites - totals.defined)
                            + "\t" + totals.ratios / totals.defined + "\t" + totals.between / totals.total + "\n");
                }
                if (windowed && windows.rowsWritten() == 0) {
                    String warning = "WARNING. No FST windows passed. Check diploid calls, population sizes, allelic variation and --min-sites.";
                    Files.writeString(dir.resolve("WARNINGS.md"), warning + "\n");
                    err.println(warning);
                } else if (totals.sites == 0 || totals.defined < totals.sites) {
                    String warning = totals.sites == 0 ? "WARNING. The VCF contains no sites."
                            : "WARNING. FST is undefined for " + (totals.sites - totals.defined) + " of " + totals.sites + " sites.";
                    warning += " Check diploid call counts in each population and allelic variation. Summary estimates use defined sites.";
                    Files.writeString(dir.resolve("WARNINGS.md"), warning + "\n");
                    err.println(warning);
                }
            });
            out.println((windowed ? "Windowed FST output " : "Per-site FST output ") + Path.of(opts.get("out")).toAbsolutePath().resolve(table));
            return 0;
        } catch (NoSuchFileException missing) {
            err.println("SKIP3. Restore the missing input file " + missing.getFile() + " and retry.");
            return 3;
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". Check the inputs and retry in a new output directory.");
            return 2;
        }
    }

    private static Set<String> readPopulation(Path path) throws IOException {
        Set<String> ids = new HashSet<>();
        try (BufferedReader reader = textReader(path)) {
            String id;
            while ((id = reader.readLine()) != null) {
                if (id.isBlank() || !ids.add(id)) throw new IOException("Blank or duplicate sample ID in " + path);
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty population list " + path);
        return ids;
    }

    private static final class Totals {
        long sites, defined;
        double ratios, between, total;
    }

    private static Totals analyze(Path vcf, Set<String> group1, Set<String> group2, Path output,
                                  VcftoolsFstWindows windows) throws IOException {
        Totals totals = new Totals();
        try (BufferedReader reader = textReader(vcf); BufferedWriter writer = Files.newBufferedWriter(output)) {
            String line;
            do {
                line = reader.readLine();
            } while (line != null && line.startsWith("##"));
            if (line == null) throw new IOException("Missing #CHROM VCF header");
            String[] header = line.split("\t", -1);
            String[] expected = {"#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"};
            if (header.length < 10 || !Arrays.equals(header, 0, 9, expected, 0, 9))
                throw new IOException("Expected a #CHROM VCF header with FORMAT and genotype samples");
            int[] population = new int[header.length];
            Set<String> names = new HashSet<>();
            for (int i = 9; i < header.length; i++) {
                String name = header[i];
                if (name.isBlank() || !names.add(name)) throw new IOException("Blank or duplicate VCF sample ID: " + name);
                if (group1.contains(name)) population[i] = 1;
                if (group2.contains(name)) population[i] = 2;
            }
            for (Set<String> group : List.of(group1, group2)) {
                for (String name : group) {
                    if (!names.contains(name)) throw new IOException("Population sample absent from the VCF: " + name);
                }
            }
            // Scan each VCF record without allocating a String for every sample.
            int[] start = new int[header.length + 1];
            writer.write(windows == null ? "CHROM\tPOS\tID\tN_POP1\tN_POP2\tWEIR_AND_COCKERHAM_FST\n"
                    : "CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tWEIGHTED_FST\tMEAN_FST\n");
            while ((line = reader.readLine()) != null) {
                for (int i = 1; i < header.length; i++) {
                    int tab = line.indexOf('\t', start[i - 1]);
                    if (tab < 0) throw new IOException("Missing VCF field in record " + (totals.sites + 1));
                    start[i] = tab + 1;
                }
                if (line.indexOf('\t', start[header.length - 1]) >= 0)
                    throw new IOException("Extra VCF sample field in record " + (totals.sites + 1));
                start[header.length] = line.length() + 1;
                String locus = line.substring(0, start[2] - 1).replace('\t', ':');
                int position = Integer.parseInt(line, start[1], start[2] - 1, 10);
                if (start[1] == 1 || position < 1)
                    throw new IOException("Invalid chromosome or position at " + locus);
                String ref = line.substring(start[3], start[4] - 1);
                String alt = line.substring(start[4], start[5] - 1);
                if (ref.isBlank() || ref.equals(".") || alt.isBlank() || alt.equals(".") || alt.indexOf(',') >= 0)
                    throw new IOException("Expected one REF and one ALT at " + locus);
                int gt = genotypeIndex(line.substring(start[8], start[9] - 1), locus);
                int[] called = new int[3], alternate = new int[3], heterozygotes = new int[3];
                for (int i = 9; i < header.length; i++) {
                    int group = population[i];
                    if (group == 0) continue;
                    int dosage = dosage(line, start[i], start[i + 1] - 1, gt, locus, header[i]);
                    if (dosage >= 0) {
                        called[group]++;
                        alternate[group] += dosage;
                        if (dosage == 1) heterozygotes[group]++;
                    }
                }
                Components value = components(called, alternate, heterozygotes);
                double fst = value.between / value.total;
                totals.sites++;
                if (!Double.isNaN(fst)) {
                    totals.defined++;
                    totals.ratios += fst;
                    totals.between += value.between;
                    totals.total += value.total;
                }
                if (windows == null) {
                    writer.write(line, 0, start[3]);
                    writer.write(called[1] + "\t" + called[2] + "\t" + fst + "\n");
                } else {
                    windows.observe(writer, line.substring(0, start[1] - 1), position, value.between, value.total);
                }
            }
            if (windows != null) windows.finish(writer);
        }
        return totals;
    }

    private static int genotypeIndex(String format, String locus) throws IOException {
        if (format.equals("GT")) return 0;
        List<String> fields = Arrays.asList(format.split(":", -1));
        int gt = fields.indexOf("GT");
        if (gt < 0 || gt != fields.lastIndexOf("GT")) throw new IOException("Expected a single GT in FORMAT at " + locus);
        return gt;
    }

    private static int dosage(String line, int start, int end, int gt, String locus, String sample) throws IOException {
        int offset = start;
        for (int i = 0; i < gt; i++) {
            while (offset < end && line.charAt(offset) != ':') offset++;
            if (offset == end) throw new IOException("Missing GT field at " + locus + " for " + sample);
            offset++;
        }
        if (offset + 3 <= end && (offset + 3 == end || line.charAt(offset + 3) == ':')) {
            char first = line.charAt(offset), last = line.charAt(offset + 2), separator = line.charAt(offset + 1);
            if ((separator == '|' || separator == '/') && isAllele(first) && isAllele(last)) {
                if (first == '.' || last == '.') return -1;
                return (first - '0') + (last - '0');
            }
        }
        throw new IOException("Unsupported GT at " + locus + " for " + sample + ". Supply biallelic diploid hard calls");
    }

    private static boolean isAllele(char value) {
        return value == '0' || value == '1' || value == '.';
    }

    private record Components(double between, double total) {}

    // WC84 equation 2 as evaluated by VCFtools 0.1.16, summing both alleles before taking their ratio.
    private static Components components(int[] n, int[] alternate, int[] heterozygotes) {
        double totalSamples = (double)n[1] + n[2], meanN = totalSamples / 2;
        double effectiveN = totalSamples - ((double)n[1]*n[1] + (double)n[2]*n[2]) / totalSamples;
        double meanH = ((double)heterozygotes[1] + heterozygotes[2]) / totalSamples;
        double between = 0, total = 0;
        for (int allele = 0; allele < 2; allele++) {
            double copies1 = allele == 0 ? 2.0*n[1] - alternate[1] : alternate[1];
            double copies2 = allele == 0 ? 2.0*n[2] - alternate[2] : alternate[2];
            double p = (copies1 + copies2) / (2 * totalSamples);
            double d1 = copies1 / (2.0*n[1]) - p, d2 = copies2 / (2.0*n[2]) - p;
            double variance = (n[1]*d1*d1 + n[2]*d2*d2) / meanN;
            double within = p*(1-p) - variance/2;
            double a = (variance - (within - meanH/4) / (meanN-1)) * meanN / effectiveN;
            double b = (within - meanH*((2*meanN-1)/(4*meanN))) * meanN / (meanN-1);
            double c = meanH/2;
            if (!Double.isNaN(a) && !Double.isNaN(b) && !Double.isNaN(c)) {
                between += a;
                total += a+b+c;
            }
        }
        return new Components(between, total);
    }
}
