/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class VerifyBamIdSites {
    private VerifyBamIdSites() {}

    static final class Site {
        final String chrom;
        final int position;
        final char ref, alt;
        final double[] hwe;
        final byte[] genotypes;
        short[] bases = new short[0];
        int depth;
        Set<String> seen;

        Site(String chrom, int position, char ref, char alt, double af, byte[] genotypes) {
            this.chrom = chrom;
            this.position = position;
            this.ref = ref;
            this.alt = alt;
            this.genotypes = genotypes;
            af = Math.max(0.001, Math.min(0.999, af));
            hwe = new double[]{(1 - af) * (1 - af), 2 * af * (1 - af), af * af};
        }

        void add(int base, int q) {
            if (depth == bases.length) bases = Arrays.copyOf(bases, Math.max(4, depth * 2));
            bases[depth++] = (short)(94 * base + q);
        }
    }

    record Panel(List<Site> sites, List<String> candidates) {}
    record Options(boolean legacy, String mode, int mapq, int minQ, int maxQ, int maxDepth,
                   double minAf, double callRate, boolean countOverlaps) {}

    static Panel read(Path path, String sample, Options options, List<String> warnings) throws IOException {
        List<Site> sites = new ArrayList<>();
        List<String> ids = null;
        List<String> candidates = new ArrayList<>();
        int[] selected = null;
        int nonSnps = 0, excludedChrom = 0, insufficient = 0, row = 0;
        try (BufferedReader in = FollowupSupport.textReader(path)) {
            for (String line; (line = in.readLine()) != null;) {
                row++;
                if (line.startsWith("##")) continue;
                String[] f = line.split("\t", -1);
                if (line.startsWith("#CHROM\t")) {
                    if (ids != null || f.length < 8 || f.length == 9) throw new IOException("Invalid VCF header");
                    ids = f.length > 9 ? Arrays.asList(f).subList(9, f.length) : List.of();
                    if (ids.contains("") || new HashSet<>(ids).size() != ids.size()) throw new IOException("Duplicate or blank VCF sample ID");
                    List<Integer> indices = new ArrayList<>();
                    for (int i = 0; i < ids.size(); i++) {
                        if (options.mode.equals("best") || options.mode.equals("self") && sample.equals(ids.get(i))) {
                            indices.add(i);
                            candidates.add(ids.get(i));
                        }
                    }
                    selected = indices.stream().mapToInt(Integer::intValue).toArray();
                    continue;
                }
                if (ids == null || f.length != (ids.isEmpty() ? 8 : 9 + ids.size())) {
                    throw new IOException("VCF header/column mismatch at row " + row);
                }
                if (!options.legacy && !numericChrom(f[0])) { excludedChrom++; continue; }
                if (f[3].length() != 1 || f[4].length() != 1 || "ACGT".indexOf(f[3]) < 0
                        || "ACGT".indexOf(f[4]) < 0 || f[3].equals(f[4])) { nonSnps++; continue; }
                int pos = Integer.parseInt(f[1]);
                if (pos < 1) throw new IOException("Invalid VCF position at row " + row);
                double af = -1, cr = 1;
                int ac = -1, an = -1;
                for (String info : f[7].split(";")) {
                    if (info.startsWith("AC=") && !info.equals("AC=.")) ac = Integer.parseInt(info.substring(3));
                    if (info.startsWith("AN=") && !info.equals("AN=.")) an = Integer.parseInt(info.substring(3));
                    if (info.startsWith("AF=") && !info.equals("AF=.")) af = Double.parseDouble(info.substring(3));
                }
                if (ac > 0 && an > 0) {
                    af = (double)ac / an;
                    if (!ids.isEmpty()) cr = an / (2.0 * ids.size());
                }
                byte[] calls = new byte[selected.length];
                if (!options.mode.equals("site") && !ids.isEmpty()) {
                    if (!f[8].equals("GT") && !f[8].startsWith("GT:")) throw new IOException("Require GT as first FORMAT field at row " + row);
                    int count = 0, called = 0, j = 0;
                    for (int i = 0; i < ids.size(); i++) {
                        byte dosage = dosage(f[i + 9], row);
                        if (dosage >= 0) { count += dosage; called += 2; }
                        if (j < selected.length && selected[j] == i) calls[j++] = dosage;
                    }
                    if (selected.length > 1 || af < 0) {
                        af = count / (called + 1e-6);
                        // Unrestricted stock --best divides its genotype call rate by the empty subset.
                        cr = selected.length > 1 ? Double.POSITIVE_INFINITY : called / (2.0 * ids.size());
                    }
                }
                if (!Double.isFinite(af) || af > 1) throw new IOException("Invalid population allele frequency at row " + row);
                if (af < options.minAf || cr < options.callRate) { insufficient++; continue; }
                sites.add(new Site(f[0], pos, f[3].charAt(0), f[4].charAt(0), af, calls));
            }
        }
        if (ids == null) throw new IOException("Missing VCF #CHROM header");
        if (nonSnps > 0) warnings.add(nonSnps + " unsupported or multiallelic VCF rows skipped. Supply normalized biallelic A/C/G/T SNPs.");
        if (excludedChrom > 0) warnings.add(excludedChrom + " VCF rows failed the 1.1.3 numeric chromosome test.");
        if (sites.isEmpty()) throw new IOException("No eligible SNPs. Check chromosomes, population ALT frequencies and call rates; " + insufficient + " frequency/call-rate exclusions");
        if (!options.mode.equals("site") && !candidates.contains(sample)) warnings.add("No VCF genotype for BAM sample " + sample + ". Self CHIPMIX is NA; check --sample-id and the VCF header.");
        return new Panel(sites, candidates);
    }

    private static boolean numericChrom(String chrom) {
        String s = chrom.startsWith("chr") ? chrom.substring(3) : chrom;
        int i = 0;
        while (i < s.length() && s.charAt(i) == '0') i++;
        return i < s.length() && s.charAt(i) >= '1' && s.charAt(i) <= '9';
    }

    private static byte dosage(String value, int row) throws IOException {
        int colon = value.indexOf(':');
        String gt = colon < 0 ? value : value.substring(0, colon);
        return switch (gt) {
            case ".", "./.", ".|." -> -1;
            case "0/0", "0|0" -> 0;
            case "0/1", "1/0", "0|1", "1|0" -> 1;
            case "1/1", "1|1" -> 2;
            default -> throw new IOException("Require diploid hard calls or fully missing genotypes at VCF row " + row);
        };
    }
    static void pileup(Panel panel, SamReader reader, Options o, List<String> warnings) throws IOException {
        Map<String,Integer> dictionary = new HashMap<>();
        for (SAMSequenceRecord seq : reader.getFileHeader().getSequenceDictionary().getSequences()) {
            String key = name(seq.getSequenceName(), o.legacy);
            if (dictionary.put(key, seq.getSequenceIndex()) != null) throw new IOException("Ambiguous BAM sequence after chromosome normalization: " + key);
        }
        Map<Integer,List<Site>> byChrom = new TreeMap<>();
        Set<String> missing = new TreeSet<>();
        for (Site site : panel.sites) {
            Integer ref = dictionary.get(name(site.chrom, o.legacy));
            if (ref == null) { missing.add(site.chrom); continue; }
            if (site.position > reader.getFileHeader().getSequenceDictionary().getSequence(ref).getSequenceLength())
                throw new IOException("VCF coordinate exceeds BAM sequence length: " + site.chrom + ":" + site.position);
            byChrom.computeIfAbsent(ref, k -> new ArrayList<>()).add(site);
        }
        if (!missing.isEmpty()) warnings.add("VCF sequences missing from BAM: " + String.join(", ", missing) + ". These eligible SNPs contribute zero depth; verify the assembly and naming.");
        for (var entry : byChrom.entrySet()) {
            List<Site> sites = entry.getValue();
            sites.sort(Comparator.comparingInt(s -> s.position));
            QueryInterval[] targets = sites.stream().map(s -> new QueryInterval(entry.getKey(), s.position, s.position)).toArray(QueryInterval[]::new);
            int start = 0;
            try (var records = reader.query(QueryInterval.optimizeIntervals(targets), false)) {
                while (records.hasNext()) {
                    SAMRecord r = records.next();
                    int left = r.getAlignmentStart(), right = r.getAlignmentEnd();
                    while (start < sites.size() && sites.get(start).position < left) sites.get(start++).seen = null;
                    if (r.getMappingQuality() < o.mapq || (r.getFlags() & 0x704) != 0) continue;
                    byte[] quals = r.getBaseQualities();
                    byte[] seq = r.getReadBases();
                    for (int i = start; i < sites.size() && sites.get(i).position <= right; i++) {
                        Site site = sites.get(i);
                        if (site.depth >= o.maxDepth) continue;
                        if (!o.countOverlaps) {
                            if (site.seen == null) site.seen = new HashSet<>();
                            if (!site.seen.add(r.getReadName())) continue;
                        }
                        int offset = r.getReadPositionAtReferencePosition(site.position) - 1;
                        if (offset < 0 || offset >= quals.length || offset >= seq.length || seq[offset] == 'N') continue;
                        int q = Byte.toUnsignedInt(quals[offset]);
                        if (q < o.minQ || q > 93) continue;
                        int base = seq[offset] == site.ref ? 0 : seq[offset] == site.alt ? 1 : 2;
                        site.add(base, Math.min(o.maxQ, q));
                    }
                }
            }
            for (Site site : sites) site.seen = null;
        }
    }

    private static String name(String chrom, boolean legacy) {
        return !legacy && chrom.startsWith("chr") ? chrom.substring(3) : chrom;
    }
}
