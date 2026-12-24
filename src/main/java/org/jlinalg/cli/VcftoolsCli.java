/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.DiploidPairLd;
import org.jlinalg.genetics.DiploidPairLd.Estimator;

import static org.jlinalg.cli.FollowupSupport.*;

final class VcftoolsCli {
    private VcftoolsCli() {}

    private record Pair(String left, String right) {}
    private record Site(String chromosome, int position, byte[] genotypes) {}

    private static final String HELP = """
            vcftools fst-sites --input FILE.vcf[.gz] --pop1 GROUP1.txt --pop2 GROUP2.txt --out NEW_DIRECTORY
            Reports per-site Weir–Cockerham FST for biallelic diploid calls, with mean and weighted FST.
            vcftools ld-pairs --input FILE.vcf[.gz] --pairs PAIRS.tsv --mode genotype|haplotype
                              [--keep SAMPLE_IDS.txt] --out NEW_DIRECTORY
            Computes native squared correlation for within-chromosome pairs of named diploid,
            biallelic VCF records. PAIRS.tsv begins with ID1 and ID2 separated by a tab.
            Genotype mode correlates allele dosages. Haplotype mode correlates alleles on
            corresponding phased chromosomes. Supply calls on a common phase across each pair.
            Missing diploid calls are excluded pairwise. Undefined correlations are written as NaN.
            vcftools fst-original|pi-original|filter-original|ld-original --help
            """ + VcftoolsLdScreen.HELP + VcftoolsFst.WINDOW_HELP + VcftoolsPiWindows.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("ld-screen"))
            return VcftoolsLdScreen.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length > 0 && args[0].equals("fst-windows"))
            return VcftoolsFst.run(Arrays.copyOfRange(args, 1, args.length), out, err, true);
        if (args.length > 0 && args[0].equals("pi-windows"))
            return VcftoolsPiWindows.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length > 0 && args[0].equals("fst-sites"))
            return VcftoolsFst.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length > 0 && Set.of("fst-original", "pi-original", "filter-original", "ld-original").contains(args[0]))
            return VcftoolsOriginal.run(args, out, err);
        if (args.length == 0 || args[0].equals("--help")
                || (args[0].equals("ld-pairs") && Arrays.asList(args).contains("--help"))) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("ld-pairs")) throw new IllegalArgumentException("Unknown operation " + args[0]);
            var opts = options(Arrays.copyOfRange(args, 1, args.length), Set.of("input", "pairs", "keep", "mode", "out"));
            Estimator estimator = switch (required(opts, "mode")) {
                case "genotype" -> Estimator.GENOTYPE;
                case "haplotype" -> Estimator.HAPLOTYPE;
                default -> throw new IllegalArgumentException("--mode must be genotype or haplotype");
            };
            transaction(opts, "vcftools-ld-pairs", (dir, manifest) -> {
                Path pairFile = Path.of(required(opts, "pairs"));
                String pairHash = hash(pairFile);
                Path keepFile = opts.containsKey("keep") ? Path.of(opts.get("keep")) : null;
                String keepHash = keepFile == null ? null : hash(keepFile);
                List<Pair> pairs = readPairs(pairFile);
                Set<String> wanted = new HashSet<>();
                for (Pair pair : pairs) {
                    wanted.add(pair.left);
                    wanted.add(pair.right);
                }
                Set<String> keep = keepFile == null ? null : readKeep(keepFile);
                Map<String, Site> sites = readSites(Path.of(required(opts, "input")), wanted, keep, estimator);
                if (!pairHash.equals(hash(pairFile)) || (keepFile != null && !keepHash.equals(hash(keepFile))))
                    throw new IOException("Marker-pair or sample file changed during analysis");
                manifest.put("pair_list_sha256", pairHash);
                if (keepFile != null) manifest.put("sample_list_sha256", keepHash);
                int undefined = 0;
                try (var writer = Files.newBufferedWriter(dir.resolve("ld.tsv"))) {
                    writer.write("ID1\tID2\tCHROM\tPOS1\tPOS2\tN_INDV\tN_OBS\tR2\n");
                    for (Pair pair : pairs) {
                        Site a = sites.get(pair.left), b = sites.get(pair.right);
                        if (!a.chromosome.equals(b.chromosome) || a.position == b.position)
                            throw new IOException("Expected distinct sites on one chromosome for " + pair);
                        var result = DiploidPairLd.compute(a.genotypes, b.genotypes, estimator);
                        if (Double.isNaN(result.rSquared())) undefined++;
                        row(writer, new String[]{pair.left, pair.right, a.chromosome, Integer.toString(a.position),
                                Integer.toString(b.position), Integer.toString(result.individuals()),
                                Long.toString(result.observations()), Double.toString(result.rSquared())});
                    }
                }
                manifest.put("estimator", opts.get("mode"));
                manifest.put("requested_pairs", pairs.size());
                manifest.put("undefined_pairs", undefined);
                manifest.put("selected_individuals", sites.values().iterator().next().genotypes.length);
                if (undefined > 0) {
                    String warning = "WARNING. R2 is undefined for " + undefined + " pair(s). Check missing calls and variation in the selected samples.";
                    Files.writeString(dir.resolve("WARNINGS.md"), warning + "\n");
                    err.println(warning);
                }
            });
            out.println("LD output " + Path.of(opts.get("out")).toAbsolutePath().resolve("ld.tsv"));
            return 0;
        } catch (NoSuchFileException missing) {
            err.println("SKIP3. Restore the missing input file " + missing.getFile() + " and retry.");
            return 3;
        } catch (Exception failure) {
            err.println("VCFTOOLS LD FAILED. " + failure.getMessage() + ". Check the input and options, then retry with a new output directory.");
            return 2;
        }
    }

    private static List<Pair> readPairs(Path path) throws IOException {
        List<Pair> pairs = new ArrayList<>();
        try (BufferedReader in = textReader(path)) {
            if (!"ID1\tID2".equals(in.readLine())) throw new IOException("Expected tab-separated ID1 and ID2 header");
            String line;
            while ((line = in.readLine()) != null) {
                String[] ids = line.split("\t", -1);
                if (ids.length != 2 || ids[0].isBlank() || ids[1].isBlank() || ids[0].equals(".")
                        || ids[1].equals(".") || ids[0].equals(ids[1]))
                    throw new IOException("Invalid marker pair on line " + (pairs.size() + 2));
                pairs.add(new Pair(ids[0], ids[1]));
            }
        }
        if (pairs.isEmpty()) throw new IOException("Provide at least one marker pair");
        return pairs;
    }

    static Set<String> readKeep(Path path) throws IOException {
        Set<String> ids = new LinkedHashSet<>();
        try (BufferedReader in = textReader(path)) {
            String id;
            while ((id = in.readLine()) != null) {
                if (id.isBlank() || !ids.add(id)) throw new IOException("Expected one unique sample ID per line in --keep");
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty --keep sample list");
        return ids;
    }

    static int[] sampleColumns(String[] header, Set<String> keep) throws IOException {
        if (header.length < 10 || !header[8].equals("FORMAT")) throw new IOException("Expected a VCF header with genotype samples");
        Set<String> names = new HashSet<>();
        List<Integer> selected = new ArrayList<>();
        for (int i = 9; i < header.length; i++) {
            if (header[i].isBlank() || !names.add(header[i])) throw new IOException("Invalid or duplicate VCF sample ID");
            if (keep == null || keep.contains(header[i])) selected.add(i);
        }
        if (keep != null && !names.containsAll(keep)) throw new IOException("A --keep sample is absent from the VCF");
        return selected.stream().mapToInt(Integer::intValue).toArray();
    }

    private static Map<String, Site> readSites(Path path, Set<String> wanted, Set<String> keep, Estimator mode) throws IOException {
        Map<String, Site> sites = new HashMap<>();
        try (BufferedReader in = textReader(path)) {
            String line;
            int[] columns = null;
            int width = 0;
            while ((line = in.readLine()) != null) {
                if (line.startsWith("##")) continue;
                if (line.startsWith("#CHROM\t")) {
                    if (columns != null) throw new IOException("Duplicate VCF header");
                    String[] header = line.split("\t", -1);
                    columns = sampleColumns(header, keep);
                    width = header.length;
                    continue;
                }
                if (columns == null) throw new IOException("Missing #CHROM VCF header");
                int first = line.indexOf('\t'), second = line.indexOf('\t', first + 1), third = line.indexOf('\t', second + 1);
                if (first < 1 || second < 0 || third < 0) throw new IOException("Malformed VCF record");
                String[] ids = line.substring(second + 1, third).split(";");
                if (Arrays.stream(ids).noneMatch(wanted::contains)) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != width || fields[4].isEmpty() || fields[4].equals(".") || fields[4].contains(","))
                    throw new IOException("Expected a biallelic VCF record and one genotype field per sample at " + ids[0]);
                int pos = Integer.parseInt(fields[1]);
                if (pos < 1) throw new IOException("Invalid VCF position at " + ids[0]);
                int gt = Arrays.asList(fields[8].split(":")).indexOf("GT");
                if (gt < 0) throw new IOException("Missing GT format at " + ids[0]);
                byte[] calls = new byte[columns.length];
                for (int i = 0; i < columns.length; i++) {
                    String[] values = fields[columns[i]].split(":", -1);
                    if (gt >= values.length) throw new IOException("Missing GT field at " + ids[0]);
                    calls[i] = parseGt(values[gt], mode, ids[0]);
                }
                Site site = new Site(fields[0], pos, calls);
                for (String id : ids) {
                    if (wanted.contains(id) && sites.putIfAbsent(id, site) != null)
                        throw new IOException("Requested marker occurs more than once in VCF: " + id);
                }
            }
        }
        if (sites.size() != wanted.size()) {
            var missing = new java.util.TreeSet<>(wanted);
            missing.removeAll(sites.keySet());
            throw new IOException("Requested marker absent from VCF: " + missing.first());
        }
        return sites;
    }

    static byte parseGt(String gt, Estimator mode, String id) throws IOException {
        if (gt.equals(".|.") || (mode == Estimator.GENOTYPE && gt.equals("./."))) return -1;
        if (gt.length() != 3 || (gt.charAt(0) != '0' && gt.charAt(0) != '1')
                || (gt.charAt(2) != '0' && gt.charAt(2) != '1')
                || (gt.charAt(1) != '|' && !(mode == Estimator.GENOTYPE && gt.charAt(1) == '/')))
            throw new IOException("Unsupported GT " + gt + " at " + id + ". Supply biallelic diploid calls and phase haplotype inputs");
        return (byte) (2 * (gt.charAt(0) - '0') + gt.charAt(2) - '0');
    }
}
