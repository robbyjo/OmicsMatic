/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Fixed P144 human mtDNA sites. Read orientation is already represented in SAM. */
final class MgatkCounts {
    static final int[] SITES = {1227,9369,1230,1233};
    static final String BASES = "ACGT";
    private static final String REFS = "GTCC", ALTS = "ACTT";
    private static final String[] HEADER = {"barcode","position","A_forward","A_reverse",
            "C_forward","C_reverse","G_forward","G_reverse","T_forward","T_reverse"};

    enum Profile {
        METHODS, HEK293, B143;

        static Profile parse(String name) throws IOException {
            return switch (name) {
                case "methods" -> METHODS;
                case "hek293" -> HEK293;
                case "143b" -> B143;
                default -> throw new IOException("Select methods, 143b or hek293 for --profile");
            };
        }

        String status(int features, double percent, long depth) {
            if (this == METHODS) {
                if (features < 1000 || features > 7000) return "FEATURES";
                if (percent > 5) return "MITO_PERCENT";
                if (depth <= 25 || depth >= 250) return "DEPTH";
            } else {
                if (features <= 1000 || features >= 7000) return "FEATURES";
                if (percent >= (this == HEK293 ? 15 : 5)) return "MITO_PERCENT";
                if (depth < 25 || depth >= 250) return "DEPTH";
            }
            return "PASS";
        }
    }

    final class Cell {
        final int features;
        final double percent;
        final long[][] counts = new long[SITES.length][8];
        Cell(int features, double percent) {
            this.features = features;
            this.percent = percent;
        }
        long allele(int site, char base) {
            int i = 2 * BASES.indexOf(base);
            return counts[site][i] + counts[site][i+1];
        }
        long depth(int site) {
            return Arrays.stream(counts[site]).sum();
        }
        double fraction(int site) {
            long alt = allele(site, ALTS.charAt(site));
            if (profile != Profile.METHODS) return (double)alt / depth(site);
            return (double)alt / (alt + allele(site, REFS.charAt(site)));
        }
        String status() {
            String status = profile.status(features,percent,depth(0));
            return status.equals("PASS") && Double.isNaN(fraction(0)) ? "NO_REF_ALT" : status;
        }
    }

    private final Map<String, Cell> cells = new LinkedHashMap<>();
    private long untagged, excludedPairs;

    private static int integer(String value) throws IOException {
        try {
            int count = Integer.parseInt(value);
            if (count >= 0) return count;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Supply nonnegative integer counts up to 2147483647");
    }

    private final Profile profile;

    MgatkCounts(Path metrics, Profile profile) throws IOException {
        this.profile = profile;
        try (var table = open(metrics,"barcode","features","mitochondrial_percent")) {
            for (var row : table) {
                String id = field(row,"barcode");
                if (!id.matches("[A-Za-z0-9._:+-]+") || id.equals("NA") || cells.containsKey(id))
                    throw new IOException("Use unique nonmissing cell barcodes at row " + row.getRecordNumber());
                double pct = number(field(row,"mitochondrial_percent"),"mitochondrial_percent");
                if (pct < 0 || pct > 100) throw new IOException("Mitochondrial percent must be in [0,100]");
                cells.put(id,new Cell(integer(field(row,"features")),pct));
            }
        }
        if (cells.isEmpty()) throw new IOException("Supply at least one cell");
    }

    private Cell lookup(String id) throws IOException {
        Cell c = cells.get(id);
        if (c == null) throw new IOException("Restrict the input to the barcodes in --cells");
        return c;
    }

    void importCounts(Path file) throws IOException {
        var seen = new HashSet<String>();
        try (var table = open(file,HEADER)) {
            for (var row : table) {
                String id = field(row,"barcode");
                int pos = integer(field(row,"position"));
                int site = 0;
                while (site < SITES.length && SITES[site] != pos) site++;
                if (site == SITES.length || !seen.add(id + "/" + pos))
                    throw new IOException("Supply each supported position once per cell at most");
                long[] data = lookup(id).counts[site];
                for (int j = 0; j < data.length; j++) data[j] = integer(field(row, HEADER[j+2]));
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply nonempty count rows");
    }

    /** Processed measurements have no identifiable strand counts. Never reconstruct them. */
    Map<String,double[]> frequencies(Path file, Path out, List<String> warnings) throws IOException {
        var seen = new HashSet<String>();
        Map<String,double[]> doses = new LinkedHashMap<>();
        try (var table = open(file,"barcode","depth","h1227");
             var qc = output(out,"cells.tsv","barcode","features","mitochondrial_percent","depth","h1227","status")) {
            for (var row : table) {
                String id = field(row,"barcode");
                Cell c = lookup(id);
                if (!seen.add(id)) throw new IOException("Repeated frequency barcode");
                int depth = integer(field(row,"depth"));
                String raw = field(row,"h1227");
                double h = raw.equals("NA") ? Double.NaN : number(raw,"h1227");
                if (h < 0 || h > 1 || (depth == 0 && Double.isFinite(h)))
                    throw new IOException("Supply fractions in [0,1] or NA for unavailable values");
                String status = profile.status(c.features,c.percent,depth);
                if (status.equals("PASS") && Double.isNaN(h)) status = "MISSING";
                if (status.equals("PASS")) doses.put(id,new double[]{h});
                qc.printRecord(id,c.features,c.percent,depth,raw,status);
            }
        }
        if (seen.size() != cells.size()) throw new IOException("Supply one frequency row per cell");
        if (doses.size() < seen.size()) warnings.add("Excluded " + (seen.size()-doses.size()) + " cells. Review cells.tsv.");
        if (doses.isEmpty()) warnings.add("No cells passed. Check depth and QC units. No association results.");
        warnings.add("Using supplied fractions. Verify the original denominator and rounding before interpreting correlations.");
        return doses;
    }

    // mgatk uses strict quality gates and chooses overlap indices BEFORE filtering bases.
    private static void add(Cell cell, SAMRecord read, int baseQ, BitSet discard) throws IOException {
        byte[] bases = read.getReadBases(), qualities = read.getBaseQualities();
        if (bases.length == 0 || qualities.length != bases.length)
            throw new IOException("Include bases and qualities for all counted alignments");
        int strand = read.getReadNegativeStrandFlag() ? 1 : 0;
        for (AlignmentBlock block : read.getAlignmentBlocks()) {
            for (int site = 0; site < SITES.length; site++) {
                int offset = SITES[site] - block.getReferenceStart();
                if (offset < 0 || offset >= block.getLength()) continue;
                int q = block.getReadStart() - 1 + offset;
                if (discard != null && discard.get(q)) continue;
                int letter = BASES.indexOf(bases[q]);
                if (letter >= 0 && qualities[q] > baseQ) cell.counts[site][2*letter+strand]++;
            }
        }
    }

    private void flush(Map<Cell,List<SAMRecord>> groups, int baseQ, int mapQ) throws IOException {
        for (var e : groups.entrySet()) {
            var pair = e.getValue();
            if (pair.size() != 2 || pair.get(0).getReadNegativeStrandFlag() == pair.get(1).getReadNegativeStrandFlag()) {
                excludedPairs++;
                continue;
            }
            int first = pair.get(0).getReadNegativeStrandFlag() ? 1 : 0;
            SAMRecord f = pair.get(first), r = pair.get(1-first);
            boolean useF = f.getMappingQuality() > mapQ, useR = r.getMappingQuality() > mapQ;
            BitSet dropF = new BitSet(), dropR = new BitSet();
            if (useF && useR) {
                // Match the original forward aligned overlap length, then suffix vs prefix rule.
                int n = 0;
                for (AlignmentBlock block : f.getAlignmentBlocks()) {
                    int left = Math.max(block.getReferenceStart(),r.getAlignmentStart());
                    int right = Math.min(block.getReferenceStart()+block.getLength()-1,r.getAlignmentEnd());
                    n += Math.max(0,right-left+1);
                }
                byte[] fq = f.getBaseQualities(), rq = r.getBaseQualities();
                int start = fq.length-n;
                if (start < 0 || n > rq.length)
                    throw new IOException("Check pair geometry and base qualities before overlap counting");
                int ties = 0;
                for (int i = 0; i < n; i++) if (fq[start+i] == rq[i]) ties++;
                int keepForward = ties/2;
                for (int i = 0; i < n; i++) {
                    int d = fq[start+i]-rq[i];
                    if (d > 0 || (d == 0 && keepForward-- > 0)) dropR.set(i);
                    else dropF.set(start+i);
                }
            }
            if (useF) add(e.getKey(),f,baseQ,dropF);
            if (useR) add(e.getKey(),r,baseQ,dropR);
        }
        groups.clear();
    }

    void alignments(Path file, int baseQ, int mapQ, boolean overlap, String tag) throws IOException {
        Map<Cell,List<SAMRecord>> groups = new HashMap<>();
        String previous = null;
        long tagged = 0;
        try (SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .open(file)) {
            var dict = reader.getFileHeader().getSequenceDictionary();
            var mt = dict.getSequences().stream().filter(s ->
                    Set.of("MT","chrM","NC_012920.1").contains(s.getSequenceName())).toList();
            if (mt.size() != 1 || mt.get(0).getSequenceLength() != 16569)
                throw new IOException("Supply one rCRS-coordinate mitochondrial contig (MT, chrM or NC_012920.1, length 16569)");
            for (SAMRecord record : reader) {
                if (record.getReadUnmappedFlag() || !mt.get(0).getSequenceName().equals(record.getReferenceName()))
                    throw new IOException("Supply prefiltered mitochondrial alignments only");
                String id = record.getStringAttribute(tag);
                if (id == null || id.equals("NA")) {
                    untagged++;
                    continue;
                }
                Cell cell = lookup(id);
                tagged++;
                if (!overlap) {
                    if (record.getMappingQuality() > mapQ) add(cell,record,baseQ,null);
                    continue;
                }
                String name = record.getReadName();
                if (name.equals("*") || previous != null && previous.compareTo(name) > 0)
                    throw new IOException("Use lexical query-name order with named reads for --overlap true");
                if (!name.equals(previous)) flush(groups,baseQ,mapQ);
                previous = name;
                var reads = groups.computeIfAbsent(cell,k -> new ArrayList<>(3));
                if (reads.size() < 3) reads.add(record);
            }
            flush(groups,baseQ,mapQ);
        } catch (RuntimeException malformed) {
            throw new IOException("Check SAM/BAM records, header, CIGAR and barcode tag type");
        }
        if (tagged == 0) throw new IOException("No tagged alignments. Check the barcode tag and input");
    }

    Map<String,double[]> write(Path out, boolean adjust, List<String> warnings) throws IOException {
        Map<String,double[]> doses = new LinkedHashMap<>();
        int thirdAllele = 0;
        try (var counts = output(out,"counts.tsv",HEADER);
             var qc = output(out,"cells.tsv","barcode","features","mitochondrial_percent","depth",
                     "ref","alt","other","h1227","h9369","h1230","h1233","status")) {
            for (var e : cells.entrySet()) {
                Cell c = e.getValue();
                for (int i = 0; i < SITES.length; i++) {
                    Object[] fields = new Object[HEADER.length];
                    fields[0] = e.getKey();
                    fields[1] = SITES[i];
                    for (int j = 0; j < 8; j++) fields[j+2] = c.counts[i][j];
                    counts.printRecord(fields);
                }
                long ref = c.allele(0,'G'), alt = c.allele(0,'A'), other = c.depth(0)-ref-alt;
                if (other != 0) thirdAllele++;
                qc.printRecord(e.getKey(),c.features,c.percent,c.depth(0),ref,alt,other,
                        fraction(c,0),fraction(c,1),fraction(c,2),fraction(c,3),c.status());
                if (c.status().equals("PASS")) {
                    double[] values = new double[adjust ? 4 : 1];
                    for (int i = 0; i < values.length; i++)
                        values[i] = profile == Profile.B143 && i > 0 && c.depth(i) <= 10
                                ? Double.NaN : c.fraction(i);
                    doses.put(e.getKey(),values);
                }
            }
        }
        try (var summary = output(out,"summary.tsv","metric","count")) {
            summary.printRecord("cells",cells.size());
            summary.printRecord("retained",doses.size());
            summary.printRecord("untagged_reads",untagged);
            summary.printRecord("excluded_groups",excludedPairs);
            summary.printRecord("other_allele_cells",thirdAllele);
        }
        if (untagged > 0) warnings.add("Skipped " + untagged + " reads without a usable barcode. Check --tag.");
        if (excludedPairs > 0) warnings.add("Excluded " + excludedPairs + " groups. Overlap mode needs two opposite strands.");
        if (thirdAllele > 0) warnings.add("Review " + thirdAllele + " cells with other alleles. Check the selected fraction denominator.");
        if (cells.size() > doses.size()) warnings.add("Excluded " + (cells.size()-doses.size()) + " cells. Check cells.tsv and QC units.");
        if (doses.isEmpty()) warnings.add("No cells passed. Check coverage and QC. No expression associations can be reported.");
        return doses;
    }

    private static String fraction(Cell cell, int site) {
        double d = cell.fraction(site);
        return Double.isNaN(d) ? "NA" : Double.toString(d);
    }
}
