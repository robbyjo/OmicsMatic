/* SPDX-License-Identifier: GPL-3.0-or-later
 * Based on contamMix sam2mn.pl, Copyright 2012, 2013 Philip Johnson. */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;

final class ContamMixCounts {
    private ContamMixCounts() {}
    private static final int GAP = 1, FIXED = 2, TRANSVERSION = 3;
    private record Genome(String id, StringBuilder bases) {}
    private static final class Panel {
        final List<Genome> genomes = new ArrayList<>();
        final byte[] sites;
        int[] coordinate;
        Panel(Path fasta) throws IOException {
            var ids = new HashSet<String>();
            try (var reader = FollowupSupport.textReader(fasta)) {
                String line;
                StringBuilder current = null;
                while ((line = reader.readLine()) != null) {
                    if (line.startsWith(">")) {
                        String id = line.substring(1).strip().split("\\s+", 2)[0];
                        for (String part : id.split("\\|"))
                            if (part.length() > 2 && part.matches("\\w.*")) id = part;
                        if (id.isEmpty() || !ids.add(id)) throw new IOException("Empty or duplicate FASTA identifier " + id);
                        current = new StringBuilder();
                        genomes.add(new Genome(id, current));
                    } else {
                        if (current == null) throw new IOException("FASTA sequence precedes its header");
                        for (int i = 0; i < line.length(); i++) {
                            char base = Character.toUpperCase(line.charAt(i));
                            current.append("ACGT-".indexOf(base) >= 0 ? base : 'N');
                        }
                    }
                }
            }
            if (genomes.size() < 2) throw new IOException("Supply the consensus and at least one aligned contaminant genome");
            int length = genomes.get(0).bases.length();
            if (length == 0 || genomes.stream().anyMatch(g -> g.bases.length() != length))
                throw new IOException("All aligned genomes must have the same positive length");
            sites = new byte[length];
            for (int i = 0; i < length; i++) {
                int mask = 0;
                boolean ambiguous = false, gap = false;
                for (Genome genome : genomes) {
                    char c = genome.bases.charAt(i);
                    if (c == 'N') ambiguous = true;
                    else if (c == '-') gap = true;
                    else mask |= 1 << "ACGT".indexOf(c);
                }
                if (ambiguous)
                    for (Genome genome : genomes)
                        if (genome.bases.charAt(i) != '-') genome.bases.setCharAt(i, 'N');
                if (gap) sites[i] = GAP;
                else if (!ambiguous && Integer.bitCount(mask) == 1) sites[i] = FIXED;
                else if (!ambiguous && Integer.bitCount(mask) == 2 && mask != 5 && mask != 10)
                    sites[i] = TRANSVERSION;
            }
        }
        void select(String id) throws IOException {
            Genome consensus = genomes.stream().filter(g -> g.id.equals(id)).findFirst().orElseThrow(
                    () -> new IOException("Consensus ID " + id + " absent from FASTA. Check the assembly and --consensus"));
            genomes.remove(consensus);
            genomes.add(0, consensus);
            coordinate = java.util.stream.IntStream.range(0, sites.length)
                    .filter(i -> consensus.bases.charAt(i) != '-').toArray();
            if (coordinate.length == 0) throw new IOException("The consensus contains only gaps");
        }
    }
    private static final class Metrics {
        long total, mappingFiltered, indels, pastEnd, trimmed, overlapTrim, gap, missingQ, emitted, errBases, errMismatches, highMismatch;
    }
    static void run(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        int mapq = FollowupSupport.integer(o, "min-mapq", 30, 0, 255);
        int baseq = FollowupSupport.integer(o, "min-baseq", 30, 0, 255);
        int trim = FollowupSupport.integer(o, "trim-bases", 0, 0, Integer.MAX_VALUE);
        boolean tv = FollowupSupport.bool(o, "transversions-only", false);
        var panel = new Panel(ContamMixCli.input(o, "alignment"));
        String contig = null;
        var m = new Metrics();
        if (o.containsKey("consensus")) panel.select(FollowupSupport.required(o, "consensus"));
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                     .open(ContamMixCli.input(o, "bam"));
             var output = Files.newBufferedWriter(dir.resolve("counts.mn"))) {
            if (reader.type() != SamReader.Type.SAM_TYPE && reader.type() != SamReader.Type.BAM_TYPE)
                throw new IOException("Supply mitochondrial SAM or BAM");
            for (SAMRecord row : reader) {
                m.total++;
                if (row.getReadUnmappedFlag() || row.getMappingQuality() < mapq) {
                    m.mappingFiltered++;
                    continue;
                }
                if (contig == null) {
                    contig = row.getReferenceName();
                    if (panel.coordinate == null) panel.select(contig);
                    if (!panel.genomes.get(0).id.equals(contig))
                        warnings.add("Explicit --consensus differs from the SAM reference name. Verify that the sequences use identical coordinates.");
                } else if (!contig.equals(row.getReferenceName())) {
                    throw new IOException("Multiple mapped contigs. Extract only the mitochondrial consensus from the SAM/BAM");
                }
                countRead(row, panel, baseq, trim, tv, output, m);
            }
            String rate = m.errBases == 0 ? "0" : new BigDecimal((double)m.errMismatches / m.errBases)
                    .setScale(4, RoundingMode.HALF_EVEN).toPlainString();
            output.write("#error:\t" + rate + "\t" + m.errBases + "\n");
        }
        if (m.missingQ > 0) warnings.add(m.missingQ + " reads lacked base qualities. Their bases were retained. Supply qualities to apply the requested threshold to these reads.");
        if (m.overlapTrim > 0) warnings.add(m.overlapTrim + " reads had overlapping end trims. Original Perl splice semantics were applied. Inspect read lengths and choose a shorter trim if appropriate.");
        if (m.pastEnd > 0) warnings.add(m.pastEnd + " reads extended beyond the ungapped consensus and were discarded. Check the reference length and circular-coordinate handling.");
        if (m.highMismatch > 0) warnings.add(m.highMismatch + " excluded fixed-site reads exceeded 50% mismatches over more than 30 bases. Verify consensus alignment.");
        if (m.errBases == 0) warnings.add("No callable fixed sites for error calibration. The source footer records zero and estimation will use 1e-6. Check panel coverage.");
        if (m.emitted == 0) warnings.add("No informative reads. Inspect the consensus, panel variation, quality filters and alignment coverage before estimation.");
        manifest.put("genome_order", panel.genomes.stream().map(Genome::id).toList());
        manifest.put("retained_reads", m.emitted);
        manifest.put("min_mapq", mapq);
        manifest.put("min_baseq", baseq);
        manifest.put("trim_bases", trim);
        manifest.put("transversions_only", tv);
        try (var out = VariantScoreAnalysis.output(dir, "metrics.tsv", "reads", "filtered_mapping", "indel_reads",
                "off_end_reads", "fully_trimmed", "panel_gap_reads", "reads_missing_qualities", "emitted_reads",
                "fixed_mismatches", "fixed_bases")) {
            out.printRecord(m.total, m.mappingFiltered, m.indels, m.pastEnd, m.trimmed, m.gap, m.missingQ, m.emitted, m.errMismatches, m.errBases);
        }
    }
    private static void countRead(SAMRecord row, Panel panel, int baseq, int trim, boolean tv,
                                  Writer out, Metrics m) throws IOException {
        int sequence = 0, reference = row.getAlignmentStart() - 1;
        if (reference < 0) throw new IOException("Mapped read has no alignment start");
        byte[] bases = row.getReadBases(), qualities = row.getBaseQualities();
        boolean missing = qualities.length == 0;
        StringBuilder aligned = new StringBuilder();
        for (CigarElement e : row.getCigar()) {
            int len = e.getLength();
            switch (e.getOperator()) {
                case I, D -> { m.indels++; return; }
                case H, P -> {}
                case S -> sequence += len;
                case M -> {
                    if (reference >= panel.coordinate.length) throw new IOException("Read starts beyond the mitochondrial consensus");
                    if (len > panel.coordinate.length - reference) { m.pastEnd++; return; }
                    if (len > bases.length - sequence || (!missing && len > qualities.length - sequence))
                        throw new IOException("CIGAR exceeds sequence or quality length");
                    int column = panel.coordinate[reference];
                    for (int k = 0; k < len; k++) {
                        int next = panel.coordinate[reference++];
                        while (column < next) { aligned.append('-'); column++; }
                        boolean masked = !missing && (qualities[sequence] & 255) < baseq;
                        aligned.append(masked ? 'N' : (char)bases[sequence]);
                        sequence++;
                        column++;
                    }
                }
                default -> throw new IOException("Unsupported CIGAR " + e.getOperator() + ". Supply genomic mitochondrial reads using M for aligned bases");
            }
        }
        if (missing && baseq > 0) {
            if (row.getAttributes().isEmpty())
                throw new IOException("QUAL=* with no optional SAM fields makes source quality masking depend on the textual line ending. Restore observed base qualities or explicitly choose --min-baseq 0");
            m.missingQ++;
        }
        int left = 0, right = aligned.length();
        for (int n = 0; n < trim && left < aligned.length(); ) if (aligned.charAt(left++) != '-') n++;
        for (int n = 0; n < trim && right > 0; ) if (aligned.charAt(--right) != '-') n++;
        if (left == aligned.length() || right == 0) { m.trimmed++; return; }
        if (right < left) {
            // Perl splice with a negative length leaves that many elements at the end.
            right = Math.max(left, aligned.length() + (right - left));
            m.overlapTrim++;
        }
        if (left == right) { m.trimmed++; return; }
        int start = panel.coordinate[row.getAlignmentStart() - 1];
        int genomes = panel.genomes.size();
        int[] matches = new int[genomes], mismatches = new int[genomes];
        long callable = 0, errors = 0;
        boolean allFixed = true;
        for (int i = left; i < right; i++) {
            int column = start + i;
            if (panel.sites[column] == GAP) { m.gap++; return; }
            char observed = aligned.charAt(i);
            if (panel.sites[column] != FIXED) allFixed = false;
            else if (observed != 'N') {
                callable++;
                if (observed != panel.genomes.get(0).bases.charAt(column)) errors++;
            }
            if (observed == 'N' || tv && panel.sites[column] != TRANSVERSION) continue;
            for (int j = 0; j < genomes; j++) {
                char allele = panel.genomes.get(j).bases.charAt(column);
                if (allele == observed) matches[j]++;
                else if (allele != 'N') mismatches[j]++;
            }
        }
        m.errBases += callable;
        m.errMismatches += errors;
        if (!allFixed && matches[0] + mismatches[0] > 0) {
            out.write(row.getReadName());
            out.write('\t');
            for (int j = 0; j < genomes; j++) out.write(matches[j] + " " + mismatches[j] + " ");
            out.write('\n');
            m.emitted++;
        } else if (matches[0] + mismatches[0] > 30 && mismatches[0] > matches[0]) m.highMismatch++;
    }
}
