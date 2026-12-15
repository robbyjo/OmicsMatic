/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamFiles;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Human read-to-haplotype nucleotide frequencies, following NucPlot v0.1. */
final class NucfreqNative {
    static final int CHUNK = 65_536;
    private NucfreqNative() { }

    static Set<String> options(String op) {
        return Set.of("input","index","regions","bed","minobed","all","freey","ylim","zerostart");
    }

    static void run(String op, Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        if (!op.equals("count")) throw new IOException("Use nucfreq count for native per-position nucleotide counts");
        int minimum;
        try { minimum = Integer.parseInt(options.getOrDefault("minobed","2")); }
        catch (NumberFormatException e) { throw new IOException("--minobed requires an integer",e); }
        boolean all = flag(options,"all");
        boolean freey = flag(options,"freey");
        boolean zerostart = flag(options,"zerostart");
        double ylim = Double.NaN;
        if (options.containsKey("ylim")) {
            try { ylim = Double.parseDouble(options.get("ylim")); }
            catch (NumberFormatException e) { throw new IOException("--ylim requires a finite positive number",e); }
            if (!(ylim > 0) || !Double.isFinite(ylim)) throw new IOException("--ylim requires a finite positive number");
        }
        Path input = GgdistData.file(options,"input",manifest);
        Path index = options.containsKey("index") ? GgdistData.file(options,"index",manifest) : SamFiles.findIndex(input);
        if (index == null || !Files.isRegularFile(index))
            throw new VariantScoreAnalysis.Unavailable("Supply a coordinate-sorted BAM and its BAI/CSI (--index), or create the index using samtools index.");
        if (!options.containsKey("index")) manifest.put("index_sha256",FollowupSupport.hash(index));
        Path bed = options.containsKey("bed") ? GgdistData.file(options,"bed",manifest) : null;
        manifest.put("index",index.toAbsolutePath().toString());
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
        long positions = 0, accepted = 0;
        long[] peaks;
        List<NucfreqNativeRegions.Region> regions;
        try (SamReader bam = factory.open(SamInputResource.of(input).index(index))) {
            if (!"bam".equals(bam.type().fileExtension()) || !bam.hasIndex())
                throw new IOException("Supply an indexed coordinate-sorted BAM with the matching reference dictionary");
            regions = NucfreqNativeRegions.select(bam,options.get("regions"),bed,all,warnings);
            peaks = new long[regions.size()];
            try (BufferedWriter counts = Files.newBufferedWriter(dir.resolve("counts.tsv"));
                 BufferedWriter outputBed = Files.newBufferedWriter(dir.resolve("discordant.bed"))) {
                counts.write("group\tcontig\tposition\tA\tC\tG\tT\tfirst\tsecond\tthird\tfourth\n");
                outputBed.write("#contig\tstart\tend\tfirst\tsecond\n");
                long[] ranks = new long[4];
                for (int group = 0; group < regions.size(); group++) {
                    var region = regions.get(group);
                    int start = region.start();
                    while (start < region.end()) {
                        int end = (int) Math.min((long) start + CHUNK,region.end());
                        long[][] bases = chunk(bam,region.contig(),start,end);
                        for (int i = 0; i < end-start; i++) {
                            int position = start + i;
                            for (int b = 0; b < 4; b++) ranks[b] = bases[b][i];
                            Arrays.sort(ranks);
                            counts.write(group+"\t"+region.contig()+"\t"+position+"\t"+bases[0][i]+"\t"+bases[1][i]+"\t"+bases[2][i]+"\t"+bases[3][i]
                                    +"\t"+ranks[3]+"\t"+ranks[2]+"\t"+ranks[1]+"\t"+ranks[0]+"\n");
                            if (ranks[2] >= minimum) {
                                outputBed.write(region.contig()+"\t"+position+"\t"+position+"\t"+ranks[3]+"\t"+ranks[2]+"\n");
                                accepted++;
                            }
                            peaks[group] = Math.max(peaks[group],ranks[3]);
                        }
                        positions += end - start;
                        start = end;
                    }
                }
            }
        }
        NucfreqNativeFigure.write(dir,regions,peaks,freey,ylim,zerostart);
        verify(input,"input",manifest);
        verify(index,"index",manifest);
        if (bed != null) verify(bed,"bed",manifest);
        manifest.put("regions",regions.size());
        manifest.put("positions",positions);
        manifest.put("discordant_rows",accepted);
        manifest.put("minobed",minimum);
        manifest.put("highest_count",Arrays.stream(peaks).max().orElse(0));
        manifest.put("coordinates","zero-based, end-exclusive input; NucPlot output BED repeats position as start and end");
        if (accepted == 0) warnings.add("No position met the requested second-base count. discordant.bed contains only the header; counts.tsv includes all requested positions.");
    }

    private static void verify(Path path,String key,Map<String,Object> manifest) throws IOException {
        if (!FollowupSupport.hash(path).equals(manifest.get(key+"_sha256")))
            throw new IOException("--"+key+" changed during counting; rerun on a stable file");
    }

    private static boolean flag(Map<String,String> o,String key) throws IOException {
        return switch (o.getOrDefault(key,"false")) {
            case "false" -> false;
            case "true" -> true;
            default -> throw new IOException("--"+key+" accepts true or false");
        };
    }

    private static long[][] chunk(SamReader bam,String contig,int start,int end) throws IOException {
        long[][] counts = new long[4][end - start];
        try (var reads = bam.queryOverlapping(contig,start + 1,end)) {
            while (reads.hasNext()) add(reads.next(),start,end,counts);
        }
        return counts;
    }

    static void add(SAMRecord read,int start,int end,long[][] counts) throws IOException {
        byte[] bases = read.getReadBases();
        if (bases.length == 0) return;
        long ref = read.getAlignmentStart() - 1L;
        long query = 0;
        boolean padded = false;
        for (var element : read.getCigar().getCigarElements()) {
            CigarOperator op = element.getOperator();
            int length = element.getLength();
            if (op == CigarOperator.M || op == CigarOperator.EQ || op == CigarOperator.X) {
                long left = Math.max(start,ref), right = Math.min(end,ref + length);
                for (long pos = left; pos < right; pos++) {
                    long q = query + (pos - ref);
                    // At the first offset past SEQ, pysam 0.23.3 reads the terminal NUL,
                    // which contributes no nucleotide. Further offsets have no defined base.
                    if (q == bases.length && padded) continue;
                    if (q >= bases.length) throw new IOException("Alignment "+read.getReadName()
                            +" maps past its SEQ under pysam aligned-pair semantics. Check its CIGAR and any padding before using this interval.");
                    int base = switch (bases[(int) q]) {
                        case 'A' -> 0; case 'C' -> 1; case 'G' -> 2; case 'T' -> 3;
                        default -> -1;
                    };
                    if (base >= 0) counts[base][(int)(pos-start)]++;
                }
            }
            if (op.consumesReferenceBases()) ref += length;
            // Pysam's get_aligned_pairs advances the query cursor for padding, as for an insertion.
            if (op == CigarOperator.P) padded = true;
            if (op.consumesReadBases() || op == CigarOperator.P) query += length;
            if (ref >= end) break;
        }
    }
}
