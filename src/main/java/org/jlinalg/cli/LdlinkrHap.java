/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.*;

final class LdlinkrHap {
    private LdlinkrHap() {}

    private static final Pattern MARKER = Pattern.compile("rs[0-9]+|chr(?:[0-9]+|X|Y|MT):[1-9][0-9]*");
    private static final Pattern BASES = Pattern.compile("[ACGTN]+");
    private static final String HELP = """
            ldlinkr hap --input REFERENCE.vcf[.gz] --panel IGSR.panel --snps MARKERS.txt
                        --population CEU[+YRI] --build grch37|grch38|grch38_high_coverage --out NEW_DIRECTORY
            Supply one to 30 rsIDs or chr:position markers, one per line. Use a phased reference
            VCF that matches the specified build and population panel. The reference alleles and
            homolog order define the haplotypes. Output contains every observed complete haplotype,
            its count and frequency, and the allele frequencies for each included reference site.
            """;

    private record Site(String query, String id, String chromosome, int position, String ref, String alt,
                        byte[] first, byte[] second, long refCount, long altCount, int unphasedOrPartial) {}
    private record Selection(List<Site> sites, int samples) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "panel", "snps", "population", "build", "out"));
            return VariantScoreAnalysis.execute("LDlinkR", "hap", opts, out, err, (products, manifest, warnings) -> {
                Path vcf = Path.of(required(opts, "input"));
                Path panel = Path.of(required(opts, "panel"));
                Path snps = Path.of(required(opts, "snps"));
                String population = required(opts, "population"), build = required(opts, "build");
                if (!Set.of("grch37", "grch38", "grch38_high_coverage").contains(build))
                    throw new IOException("Choose grch37, grch38 or grch38_high_coverage for the supplied VCF");
                String panelHash = hash(panel), snpHash = hash(snps);
                Set<String> wanted = readMarkers(snps);
                Selection selection = readSites(vcf, wanted, panel, population, build, warnings);
                if (!panelHash.equals(hash(panel)) || !snpHash.equals(hash(snps)))
                    throw new IOException("The panel or marker list changed during analysis");
                manifest.put("genome_build", build);
                manifest.put("population", population);
                manifest.put("panel_sha256", panelHash);
                manifest.put("marker_list_sha256", snpHash);
                manifest.put("requested_markers", wanted.size());
                manifest.put("included_markers", selection.sites.size());
                manifest.put("individuals", selection.samples);
                writeTables(products, selection, manifest, warnings);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ldlinkr hap --help.");
            return 2;
        }
    }

    private static Set<String> readMarkers(Path path) throws IOException {
        Set<String> wanted = new LinkedHashSet<>();
        try (BufferedReader in = textReader(path)) {
            String line;
            while ((line = in.readLine()) != null) {
                String query = line.strip();
                if (!MARKER.matcher(query).matches() || !wanted.add(query))
                    throw new IOException("Expected one unique rsID or chromosome coordinate per line in --snps");
                if (wanted.size() > 30) throw new IOException("LDhap accepts at most 30 markers");
            }
        }
        if (wanted.isEmpty()) throw new IOException("Supply at least one marker in --snps");
        return wanted;
    }

    private static Selection readSites(Path vcf, Set<String> wanted, Path panel, String population,
                                       String build, List<String> warnings) throws IOException {
        List<Site> sites = new ArrayList<>();
        Set<String> seen = new HashSet<>(), positions = new HashSet<>();
        String chromosome = null;
        int[] samples = null;
        try (BufferedReader in = textReader(vcf)) {
            String line;
            int width = 0;
            while ((line = in.readLine()) != null) {
                if (line.startsWith("##")) {
                    if (line.startsWith("##reference=")) checkBuild(line, build);
                    continue;
                }
                if (line.startsWith("#CHROM\t")) {
                    if (samples != null) throw new IOException("Duplicate VCF header");
                    String[] header = line.split("\t", -1);
                    if (header.length < 10 || !header[8].equals("FORMAT")) throw new IOException("Expected genotyped VCF samples");
                    width = header.length;
                    samples = LdlinkrPanel.select(panel, population, Arrays.copyOfRange(header, 9, width));
                    continue;
                }
                if (samples == null) throw new IOException("Missing VCF #CHROM header");
                int first = line.indexOf('\t'), second = line.indexOf('\t', first + 1), third = line.indexOf('\t', second + 1);
                if (first < 1 || second < 0 || third < 0) throw new IOException("Malformed VCF record");
                String chr = line.substring(0, first).replaceFirst("^chr", "");
                String coordinate = "chr" + chr + ":" + line.substring(first + 1, second);
                String[] ids = line.substring(second + 1, third).split(";");
                Set<String> matches = new LinkedHashSet<>();
                if (wanted.contains(coordinate)) matches.add(coordinate);
                for (String id : ids) if (wanted.contains(id)) matches.add(id);
                if (matches.isEmpty()) continue;
                String query = matches.iterator().next();
                if (matches.size() != 1 || !seen.add(query) || !positions.add(coordinate))
                    throw new IOException("Ambiguous or repeated requested site at " + coordinate);
                if (chromosome != null && !chromosome.equals(chr)) throw new IOException("All requested sites must share one chromosome");
                chromosome = chr;
                String[] f = line.split("\t", -1);
                if (f.length != width) throw new IOException("Incorrect number of VCF fields at " + coordinate);
                if (!BASES.matcher(f[3]).matches() || !BASES.matcher(f[4]).matches() || f[3].equals(f[4])) {
                    warnings.add("Excluded " + query + " at " + coordinate + ". Supply a biallelic sequence variant.");
                    continue;
                }
                if (chr.equals("Y") && !build.equals("grch37")) {
                    warnings.add("Excluded " + query + ". LDhap supports chromosome Y only in its GRCh37 reference.");
                    continue;
                }
                Site site = parseSite(query, query.startsWith("rs") ? query : ids[0], chr, samples, f);
                sites.add(site);
                if (site.unphasedOrPartial > 0) warnings.add("Excluded both haplotypes for " + site.unphasedOrPartial
                        + " unphased or partial calls at " + query + ". Supply phased GT calls to include these samples.");
            }
        }
        if (samples == null) throw new IOException("Missing VCF #CHROM header");
        for (String query : wanted) if (!seen.contains(query))
            warnings.add("Marker " + query + " is absent. Check its ID, build and reference coverage.");
        if (sites.isEmpty()) throw new IOException("No requested biallelic markers are present in this reference");
        sites.sort(Comparator.comparingInt(Site::position));
        if (sites.get(sites.size()-1).position - sites.get(0).position > 1_000_000)
            warnings.add("The markers span more than one megabase. Review phasing continuity across the interval.");
        return new Selection(sites, samples.length);
    }

    static void checkBuild(String reference, String build) throws IOException {
        String name = reference.toLowerCase(java.util.Locale.ROOT);
        boolean is37 = name.contains("grch37") || name.contains("hg19") || name.contains("human_g1k_v37");
        boolean is38 = name.contains("grch38") || name.contains("hg38");
        if ((build.equals("grch37") && is38) || (!build.equals("grch37") && is37))
            throw new IOException("The VCF reference header conflicts with --build " + build);
    }

    private static Site parseSite(String query, String id, String chr, int[] samples, String[] f) throws IOException {
        int gt = Arrays.asList(f[8].split(":", -1)).indexOf("GT");
        if (gt < 0) throw new IOException("Missing GT field at " + query);
        byte[] first = new byte[samples.length], second = new byte[samples.length];
        long refCount = 0, altCount = 0;
        int other = 0;
        for (int i = 0; i < samples.length; i++) {
            String[] data = f[9 + samples[i]].split(":", -1);
            if (gt >= data.length) throw new IOException("Absent GT field at " + query);
            String call = data[gt];
            first[i] = -1;
            second[i] = -1;
            if (call.equals("0") || call.equals("1")) first[i] = (byte)(call.charAt(0) - '0');
            else if (call.length() == 3 && call.charAt(1) == '|' && "01".indexOf(call.charAt(0)) >= 0
                    && "01".indexOf(call.charAt(2)) >= 0) {
                first[i] = (byte)(call.charAt(0) - '0');
                second[i] = (byte)(call.charAt(2) - '0');
            } else if (!Set.of(".", ".|.", "./.").contains(call)) other++;
            if (first[i] == 0) refCount++;
            if (first[i] == 1) altCount++;
            if (second[i] == 0) refCount++;
            if (second[i] == 1) altCount++;
        }
        if (refCount + altCount == 0) throw new IOException("No usable reference alleles at " + query + ". Check GT, population and phase.");
        String ref = f[3], alt = f[4];
        if (ref.length() > 1 || alt.length() > 1) {
            ref = ref.length() == 1 ? "-" : ref.substring(1);
            alt = alt.length() == 1 ? "-" : alt.substring(1);
        }
        int pos = Integer.parseInt(f[1]);
        if (pos < 1) throw new IOException("Invalid VCF position for " + query);
        return new Site(query, id, chr, pos, ref, alt, first, second, refCount, altCount, other);
    }

    private static void writeTables(Path dir, Selection data, Map<String,Object> manifest, List<String> warnings) throws IOException {
        List<Site> sites = data.sites;
        Map<String,Long> counts = new HashMap<>();
        long complete = 0;
        for (int i = 0; i < data.samples; i++) {
            for (int copy = 0; copy < 2; copy++) {
                StringBuilder hap = new StringBuilder();
                for (Site site : sites) {
                    byte allele = copy == 0 ? site.first[i] : site.second[i];
                    if (allele < 0) { hap.setLength(0); break; }
                    if (!hap.isEmpty()) hap.append('_');
                    hap.append(allele == 0 ? site.ref : site.alt);
                }
                if (!hap.isEmpty()) {
                    counts.merge(hap.toString(), 1L, Long::sum);
                    complete++;
                }
            }
        }
        try (var writer = Files.newBufferedWriter(dir.resolve("variants.tsv"))) {
            writer.write("Query\tID\tChromosome\tPosition\tAllele0\tAllele1\tCount0\tCount1\tFrequency0\tFrequency1\n");
            for (Site x : sites) {
                long total = x.refCount + x.altCount;
                row(writer, new String[]{x.query, x.id, x.chromosome, Integer.toString(x.position), x.ref, x.alt,
                        Long.toString(x.refCount), Long.toString(x.altCount), frequency(x.refCount, total), frequency(x.altCount, total)});
            }
        }
        try (var writer = Files.newBufferedWriter(dir.resolve("haplotypes.tsv"))) {
            writer.write(String.join("\t", sites.stream().map(Site::query).toList()) + "\tCount\tFrequency\n");
            var order = Map.Entry.<String,Long>comparingByValue(Comparator.reverseOrder()).thenComparing(Map.Entry.comparingByKey());
            for (var e : counts.entrySet().stream().sorted(order).toList()) {
                writer.write(e.getKey().replace('_', '\t') + "\t" + e.getValue() + "\t" + frequency(e.getValue(), complete) + "\n");
            }
        }
        if (complete == 0) warnings.add("No complete haplotypes remain. Review phase calls and missingness across the requested markers.");
        manifest.put("complete_haplotypes", complete);
        manifest.put("observed_haplotypes", counts.size());
    }

    private static String frequency(long count, long total) {
        return new BigDecimal((double)count / total).setScale(4, RoundingMode.HALF_EVEN).toPlainString();
    }
}
