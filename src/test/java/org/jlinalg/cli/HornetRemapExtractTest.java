/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HornetRemapExtractTest {
    @TempDir Path tmp;
    private static final String HEAD="@HD\tVN:1.0\tSO:unsorted\n@SQ\tSN:one\tLN:1000\n@SQ\tSN:two\tLN:1000\n";
    private Path run(String name,String records,String variants,String... args) throws IOException {
        Path root=Files.createDirectory(tmp.resolve(name)),dir=Files.createDirectory(root.resolve("out"));
        Files.writeString(root.resolve("in.sam"),HEAD+records);
        Path snps=Files.createDirectory(root.resolve("snps"));
        try(var out=new GZIPOutputStream(Files.newOutputStream(snps.resolve("all.txt.gz")))){out.write(variants.getBytes());}
        var opts=new HashMap<>(Map.of("input",root.resolve("in.sam").toString(),"snp-dir",snps.toString()));
        for(int i=0;i<args.length;i+=2)opts.put(args[i],args[i+1]);
        HornetRemapExtract.run(opts,dir,new LinkedHashMap<>(),new ArrayList<>());return dir;
    }
    private static List<String> names(Path dir,String name) throws IOException {
        try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(dir.resolve("input."+name+".bam"))){
            assertEquals("1.0",reader.getFileHeader().getVersion());
            return reader.iterator().stream().map(SAMRecord::getReadName).toList();
        }
    }
    private static String fastq(Path dir,String name) throws IOException {
        try(var in=new GZIPInputStream(Files.newInputStream(dir.resolve("input.remap."+name+".gz")))) {return new String(in.readAllBytes());}
    }
    @Test void preservesSerialSourceCoordinatesReverseQualityAndControls() throws IOException {
        String sam="rev\t16\tone\t11\t60\t4M\t*\t0\t0\tACGT\t!#+1\n"+
                   "none\t0\tone\t31\t60\t4M\t*\t0\t0\tAAAA\tIIII\n"+
                   "indel\t0\tone\t51\t60\t4M\t*\t0\t0\tAAAA\tIIII\n";
        Path dir=run("single",sam,"one 51 - A\none 11 A C\none 11 A T\n");
        assertEquals("@1:one:10:10:1\nACGA\n+1:one:10:10:1\n!#+1\n",fastq(dir,"fq"));
        assertEquals(List.of("rev"),names(dir,"to.remap"));assertEquals(List.of("none"),names(dir,"keep"));assertEquals(List.of("indel"),names(dir,"dropped"));
    }
    @Test void properPairsAreMatchedInEncounterOrderAndOrphansAreOmitted() throws IOException {
        String r="pair\t147\tone\t21\t60\t4M\t=\t11\t-14\tCCCC\t!ABC\n"+
            "bad\t65\tone\t51\t60\t4M\t=\t61\t14\tAAAA\tIIII\n"+
            "orphan\t99\tone\t71\t60\t4M\t=\t81\t14\tAAAA\tIIII\n"+
            "pair\t99\tone\t11\t60\t4M\t=\t21\t14\tAAAA\tABCD\n";
        var dir=run("paired",r,"one 12 A T\n","paired","true");
        assertEquals(List.of("pair","pair"),names(dir,"to.remap"));assertEquals(List.of(),names(dir,"dropped"));
        assertEquals("@1:one:10:20:1\nATAA\n+1:one:10:20:1\nABCD\n",fastq(dir,"fq1"));
        assertEquals("@1:one:10:20:1\nGGGG\n+1:one:10:20:1\n!ABC\n",fastq(dir,"fq2"));
        String stats=Files.readString(dir.resolve("extract-counts.tsv"));
        assertTrue(stats.contains("not_proper_pair\t1"));assertTrue(stats.contains("orphan_records\t1"));
    }
    @Test void p007PhasedPairsSwapAllSixSitesButUpstreamDropsTheFragment() throws IOException {
        String sam="p\t99\tone\t11\t60\t8M\t=\t31\t28\tAAAAAAAA\tIIIIIIII\n"+
              "p\t147\tone\t31\t60\t4M\t=\t11\t-28\tAAAA\tIIII\n";
        StringBuilder variants=new StringBuilder();for(int i=11;i<=16;i++)variants.append("one "+i+" A C\n");
        Path original=run("stock",sam,variants.toString(),"paired","true","phased","true");
        assertEquals(2,names(original,"dropped").size());
        Path fork=run("fork",sam,variants.toString(),"paired","true","phased","true","profile","p007-paired");
        assertEquals(2,names(fork,"to.remap").size());assertTrue(fastq(fork,"fq1").contains("\nCCCCCCAA\n"));
    }
    @Test void studyChromosomeLimitOnlyRestrictsVariantLoad() throws IOException {
        String sam="p\t99\ttwo\t11\t60\t4M\t=\t31\t24\tAAAA\tIIII\n"+
                "p\t147\ttwo\t31\t60\t4M\t=\t11\t-24\tAAAA\tIIII\n";
        assertEquals(0,names(run("normal",sam,"one 11 A C\n","paired","true","chrom","one"),"keep").size());
        assertEquals(2,names(run("study",sam,"one 11 A C\n","paired","true","chrom","one","profile","p007-paired"),"keep").size());
    }
    @Test void singleNamedP007ScriptSupportsPairedLayoutAndFiltersOtherChromosomes() throws IOException {
        String sam="p\t99\tone\t11\t60\t4M\t=\t31\t24\tAAAA\tIIII\n"+
                   "p\t147\tone\t31\t60\t4M\t=\t11\t-24\tAAAA\tIIII\n"+
                   "q\t99\ttwo\t11\t60\t4M\t=\t31\t24\tAAAA\tIIII\n"+
                   "q\t147\ttwo\t31\t60\t4M\t=\t11\t-24\tAAAA\tIIII\n";
        Path dir=run("p007pairedlayout",sam,"one 11 A C\n","paired","true","chrom","one","profile","p007-single");
        assertEquals(List.of("p","p"),names(dir,"to.remap"));
        assertTrue(names(dir,"keep").isEmpty());
        assertTrue(fastq(dir,"fq1").contains("\nCAAA\n"));
    }
    @Test void distinguishesObservedPhredNineFromMissingBinaryQuality() throws IOException {
        Path snps=Files.createDirectory(tmp.resolve("quality-snps"));
        try(var gzip=new GZIPOutputStream(Files.newOutputStream(snps.resolve("one.snps.txt.gz")))) {
            gzip.write("11 A C\n".getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        }
        for(String profile:List.of("upstream","p007-single","p007-paired")) {
            for(boolean paired:List.of(false,true)) {
                if(profile.equals("p007-paired")&&!paired) continue;
                for(boolean missing:List.of(false,true)) {
                    Path dir=Files.createDirectory(tmp.resolve(profile+"-"+paired+"-"+missing));
                    Path input=dir.resolve("reads.bam");
                    writeOneBaseQualityBam(input,paired,missing);
                    var opts=Map.of("input",input.toString(),"snp-dir",snps.toString(),
                            "profile",profile,"paired",Boolean.toString(paired));
                    var warnings=new ArrayList<String>();
                    if(missing&&profile.equals("p007-paired")) {
                        var error=assertThrows(IOException.class,
                                ()->HornetRemapExtract.run(opts,dir,new LinkedHashMap<>(),warnings));
                        assertTrue(error.getMessage().contains("requires base quality"));
                        continue;
                    }
                    HornetRemapExtract.run(opts,dir,new LinkedHashMap<>(),warnings);
                    String id=paired?"1:one:10:20:1":"1:one:10:10:1";
                    String quality=missing?"None":"*";
                    assertEquals("@"+id+"\nC\n+"+id+"\n"+quality+"\n",fastq(dir,paired?"fq1":"fq"));
                    assertEquals(missing,warnings.stream().anyMatch(w->w.contains("missing BAM quality")));
                    if(paired) assertEquals("@"+id+"\nT\n+"+id+"\nI\n",fastq(dir,"fq2"));
                }
            }
        }
    }

    private static void writeOneBaseQualityBam(Path input,boolean paired,boolean missing) {
        var header=new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("one",1000));
        try(var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,input.toFile())) {
            for(int mate=0;mate<(paired?2:1);mate++) {
                var read=new SAMRecord(header);
                read.setReadName("q");
                read.setReferenceName("one");
                read.setAlignmentStart(mate==0?11:21);
                read.setMappingQuality(60);
                read.setCigarString("1M");
                read.setReadString("A");
                read.setBaseQualities(mate==0?(missing?SAMRecord.NULL_QUALS:new byte[]{9}):new byte[]{40});
                if(paired) {
                    read.setFlags(mate==0?99:147);
                    read.setMateReferenceName("one");
                    read.setMateAlignmentStart(mate==0?21:11);
                    read.setInferredInsertSize(mate==0?11:-11);
                }
                writer.addAlignment(read);
            }
        }
    }

    @Test void requiresRealPairedReadsForPhasedMode() {
        assertThrows(IOException.class,()->run("unsupported","","one 11 A C\n","phased","true"));
    }
}
