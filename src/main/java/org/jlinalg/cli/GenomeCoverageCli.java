/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.IOUtil;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.GenomeDepth;
import org.jlinalg.genetics.GenomeDepth.Report;
import static org.jlinalg.cli.FollowupSupport.*;

final class GenomeCoverageCli {
    private GenomeCoverageCli() {}
    static final Set<String> OPTIONS = Set.of("method","input","out","genome-build","sizes","reference","report","scale","split",
            "count-deletions","strand","end","paired-fragment","fragment-size","flip-mate2-strand","max-depth","timeout");

    static int run(Map<String,String> options, PrintStream out, PrintStream err) {
        int status = NativeToolSupport.run(options,"intervals-genomecov",(dir,manifest) -> {
            for (String key : options.keySet()) if (!OPTIONS.contains(key)) throw new IOException("Option does not apply to genomecov: --"+key);
            String assembly = required(options,"genome-build");
            Path file = Path.of(required(options,"input")).toAbsolutePath().normalize();
            String name = file.getFileName().toString().toLowerCase(Locale.ROOT);
            boolean cram = name.endsWith(".cram");
            boolean alignment = cram || name.endsWith(".bam") || name.endsWith(".sam") || name.endsWith(".sam.gz");
            Settings settings = new Settings(options, alignment);
            Report report = Report.valueOf(options.getOrDefault("report","hist").toUpperCase(Locale.ROOT));
            if (report == Report.HIST && options.containsKey("scale")) throw new IOException("Use --scale with bg, bga, d or dz");
            float scale = (float)number(options,"scale",1);
            int maximum = integer(options,"max-depth",Integer.MAX_VALUE,0,Integer.MAX_VALUE);
            String result = switch(report) {
                case BG, BGA -> "coverage.bedgraph";
                case D, DZ -> "depth.tsv";
                case HIST -> "histogram.tsv";
            };
            var hashes = new LinkedHashMap<Path,String>();
            hashes.put(file,hash(file));
            if (cram != options.containsKey("reference")) throw new IOException("Supply --reference LOCAL.fa with its .fai for CRAM input only");
            long records;
            long covered;
            try (var writer = Files.newBufferedWriter(dir.resolve(result))) {
                if (alignment) {
                    if (options.containsKey("sizes")) throw new IOException("Alignment input obtains chromosome sizes from its sequence dictionary. Omit --sizes.");
                    var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT);
                    if (cram) {
                        Path reference = Path.of(required(options,"reference")).toAbsolutePath().normalize();
                        Path fai = Path.of(reference+".fai");
                        hashes.put(reference,hash(reference)); hashes.put(fai,hash(fai));
                        org.jlinalg.sequence.FastaIndexes.validate(reference,fai);
                        factory.referenceSequence(reference);
                    }
                    try (var reader = factory.open(file)) {
                        var sizes = new LinkedHashMap<String,Long>();
                        for (var seq : reader.getFileHeader().getSequenceDictionary().getSequences())
                            sizes.put(seq.getSequenceName(),(long)seq.getSequenceLength());
                        GenomeDepth depth = new GenomeDepth(sizes,report,scale,maximum,writer,NativeToolSupport::check);
                        records = 0;
                        for (var record : reader) {
                            if ((records++ & 16383)==0) NativeToolSupport.check();
                            addAlignment(depth,record,settings);
                        }
                        covered = depth.finish();
                    }
                } else {
                    Path sizesFile = Path.of(required(options,"sizes")).toAbsolutePath().normalize();
                    hashes.put(sizesFile,hash(sizesFile));
                    GenomeDepth depth = new GenomeDepth(readSizes(sizesFile),report,scale,maximum,writer,NativeToolSupport::check);
                    records = readBed(file,depth,settings);
                    covered = depth.finish();
                }
            }
            var provenance = new LinkedHashMap<String,String>();
            for (var e : hashes.entrySet()) {
                if (!hash(e.getKey()).equals(e.getValue())) throw new IOException("Input changed during coverage calculation: "+e.getKey());
                provenance.put(e.getKey().toString(),e.getValue());
            }
            manifest.put("input_hashes",provenance);
            manifest.put("genome_build",assembly);
            manifest.put("input_records",records);
            manifest.put("bases_with_positive_raw_depth",covered);
            manifest.put("report",report.name().toLowerCase(Locale.ROOT));
            if (covered == 0) Files.writeString(dir.resolve("WARNINGS.md"),"# No covered bases\n\nCheck the input records, reference sizes, selected strand and fragment filters before using this coverage report.\n");
        },out,err);
        if (status == 0 && Files.isRegularFile(Path.of(options.get("out"),"WARNINGS.md")))
            err.println("COVERAGE WARNING: see "+Path.of(options.get("out"),"WARNINGS.md"));
        return status;
    }

    private static final class Settings {
        final String strand, end;
        final boolean split, deletions, paired, flip;
        final int fragment;
        Settings(Map<String,String> options, boolean alignment) throws IOException {
            strand=options.get("strand");
            end=options.get("end");
            if (strand!=null && !Set.of("+","-").contains(strand)) throw new IOException("--strand must be + or -");
            if (end!=null && !Set.of("3","5").contains(end)) throw new IOException("--end must be 3 or 5");
            split=bool(options,"split",false);
            if (end!=null && split) throw new IOException("Choose split blocks or an end position");
            deletions=bool(options,"count-deletions",false);
            paired=bool(options,"paired-fragment",false);
            flip=bool(options,"flip-mate2-strand",false);
            fragment=options.containsKey("fragment-size")?integer(options,"fragment-size",0,1,Integer.MAX_VALUE):0;
            if (!alignment && (deletions||paired||flip||fragment>0)) throw new IOException("The selected fragment or alignment flag requires SAM, BAM or CRAM");
            if (paired && fragment>0) throw new IOException("Choose paired fragments or a fixed fragment size");
        }
    }

    private static Map<String,Long> readSizes(Path file) throws IOException {
        var sizes = new LinkedHashMap<String,Long>();
        try (var reader = IOUtil.openFileForBufferedReading(file.toFile())) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f=line.split("\t",-1);
                if (f.length<2 || f[0].isEmpty() || sizes.putIfAbsent(f[0],Long.parseLong(f[1]))!=null)
                    throw new IOException("Invalid or duplicate chromosome in "+file+": "+line);
            }
        }
        return sizes;
    }

    private static long readBed(Path file, GenomeDepth depth, Settings settings) throws IOException {
        long number=0, records=0;
        try (var reader = IOUtil.openFileForBufferedReading(file.toFile())) {
            String line;
            while ((line=reader.readLine())!=null) {
                number++;
                if ((number & 16383)==0) NativeToolSupport.check();
                if (line.isBlank()||line.startsWith("#")||line.startsWith("track ")||line.startsWith("browser ")) continue;
                String[] f=line.split("\t",-1);
                try {
                    if (f.length<3) throw new IllegalArgumentException("Expected tab-separated BED columns");
                    long start=Long.parseLong(f[1]), end=Long.parseLong(f[2]);
                    if (start<0 || end<start) throw new IllegalArgumentException("Invalid BED coordinates");
                    if (start==end) { start--; end=Math.incrementExact(end); }
                    String strand=f.length>=6?f[5]:".";
                    records++;
                    if (settings.strand!=null) {
                        if (!strand.equals("+") && !strand.equals("-")) throw new IllegalArgumentException("BED strand selection requires + or - in column 6");
                        if (!strand.equals(settings.strand)) continue;
                    }
                    depth.chromosome(f[0]);
                    if (settings.split && f.length==12) {
                        String[] sizes=f[10].split(","), offsets=f[11].split(",");
                        int blocks=Integer.parseInt(f[9]);
                        if (blocks<=0 || blocks!=sizes.length || blocks!=offsets.length) throw new IllegalArgumentException("Inconsistent BED12 block count");
                        for (int i=0;i<blocks;i++) {
                            long offset=Long.parseLong(offsets[i]), length=Long.parseLong(sizes[i]);
                            long a=Math.addExact(start,offset), b=Math.addExact(a,length);
                            if (offset<0 || length<=0 || b>end) throw new IllegalArgumentException("Invalid BED12 block");
                            depth.add(a,b);
                        }
                    } else if (settings.end!=null) {
                        boolean left=settings.end.equals("5")?strand.equals("+"):strand.equals("-");
                        long pos=left?start:end-1;
                        depth.add(pos,pos+1);
                    } else depth.add(start,end);
                } catch (RuntimeException ex) { throw new IOException(file+" line "+number+": "+ex.getMessage(),ex); }
            }
        }
        return records;
    }

    private static void addAlignment(GenomeDepth depth, SAMRecord read, Settings s) throws IOException {
        if (read.getReadUnmappedFlag()) return;
        boolean reverse=read.getReadNegativeStrandFlag();
        boolean selectedReverse=reverse;
        boolean paired=read.getReadPairedFlag();
        if (s.flip && paired && !read.getMateUnmappedFlag() && read.getSecondOfPairFlag()) selectedReverse=!reverse;
        if (s.strand!=null && s.strand.equals("-")!=selectedReverse) return;
        depth.chromosome(read.getReferenceName());
        long start=(long)read.getAlignmentStart()-1, end=read.getAlignmentEnd();
        if (s.paired) {
            if (!paired || !read.getProperPairFlag() || read.getMateUnmappedFlag() || !read.getFirstOfPairFlag()) return;
            long mate=(long)read.getMateAlignmentStart()-1;
            if ((start<mate && reverse) || (mate<start && read.getMateNegativeStrandFlag())) return;
            if (reverse) depth.add(mate,end);
            else if (read.getMateNegativeStrandFlag()) depth.add(start,start+Math.abs((long)read.getInferredInsertSize()));
        } else if (s.fragment>0) {
            depth.add(reverse?end-s.fragment:start,reverse?end:start+s.fragment);
        } else if (s.end!=null) {
            long pos=s.end.equals("5")!=reverse?start:end-1;
            depth.add(pos,pos+1);
        } else {
            long pos=start;
            for (var element : read.getCigar().getCigarElements()) {
                CigarOperator op=element.getOperator();
                if (!op.consumesReferenceBases()) continue;
                long next=pos+element.getLength();
                if ((op!=CigarOperator.D || s.deletions) && (op!=CigarOperator.N || !s.split)) depth.add(pos,next);
                pos=next;
            }
        }
    }
}
