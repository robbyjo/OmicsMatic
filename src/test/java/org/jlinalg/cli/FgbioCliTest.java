/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.jar.Attributes;
import java.util.jar.JarOutputStream;
import java.util.jar.Manifest;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class FgbioCliTest {
    @TempDir Path tmp;

    private List<String> args(String op, boolean duplex, Map<String,String> options) {
        return FgbioCli.arguments(op,duplex,options,tmp,tmp.resolve("tmp"));
    }
    private int invoke(String... args) {
        var text = new PrintStream(new ByteArrayOutputStream());
        return FgbioCli.run(args,text,text);
    }
    private static List<String> after(List<String> args, String option, int count) {
        int pos = args.indexOf(option);
        assertTrue(pos >= 0, option);
        return args.subList(pos+1,pos+1+count);
    }
    @Test void extractionPreservesThreeFastqOrderAndRequiresUnreportedP137Layouts() {
        var o = new LinkedHashMap<>(Map.of("read1","left.fq","read2","right.fq","sample","sample one","library","flowcell"));
        assertEquals(List.of("8M1S142T","8M1S142T"),after(args("fastq-to-bam",true,o),"--read-structures",2));
        assertThrows(IllegalArgumentException.class,()->args("fastq-to-bam",false,o));
        o.put("read3","index file.fq"); o.put("read-structure1","+T"); o.put("read-structure2","+T"); o.put("read-structure3","+M");
        var actual = args("fastq-to-bam",false,o);
        assertEquals(List.of(Path.of("left.fq").toAbsolutePath().toString(),Path.of("right.fq").toAbsolutePath().toString(),
                Path.of("index file.fq").toAbsolutePath().toString()),after(actual,"--input",3));
        assertEquals(List.of("+T","+T","+M"),after(actual,"--read-structures",3));
        assertEquals(List.of("sample one"),after(actual,"--sample",1));
        assertThrows(IllegalArgumentException.class,()->args("fastq-to-bam",true,o));
        o.remove("read3");
        assertThrows(IllegalArgumentException.class,()->args("fastq-to-bam",false,o));
    }
    @Test void groupingAndMolecularCallingRetainProfileSpecificOptions() {
        var o = new HashMap<>(Map.of("input","tagged.bam"));
        var ffpe=args("group",false,o); var duplex=args("group",true,o);
        assertEquals(List.of("adjacency"),after(ffpe,"--strategy",1)); assertEquals(List.of("30"),after(ffpe,"--min-map-q",1));
        assertEquals(List.of("paired"),after(duplex,"--strategy",1)); assertEquals(List.of("10"),after(duplex,"--min-map-q",1));
        assertEquals(List.of("1"),after(ffpe,"--edits",1)); assertEquals(List.of("1"),after(duplex,"--edits",1));
        assertThrows(IllegalArgumentException.class,()->args("call-molecular",false,o));
        o.put("min-reads","1");
        assertEquals(List.of("1"),after(args("call-molecular",false,o),"--min-reads",1));
        o.put("threads","2");
        var call=args("call-duplex",true,o);
        assertEquals(List.of("4","2","2"),after(call,"--min-reads",3));
        assertEquals(List.of("45"),after(call,"--error-rate-pre-umi",1)); assertEquals(List.of("40"),after(call,"--error-rate-post-umi",1));
        assertEquals(List.of("20"),after(call,"--min-input-base-quality",1)); assertEquals(List.of("2"),after(call,"--threads",1));
        assertEquals(List.of("1000000"),after(call,"--max-reads-per-strand",1));
    }
    @Test void filtersZipperClippingAndMetricsMatchReleasedStages() {
        var o=new HashMap<>(Map.of("input","aligned.sam","reference","ref.fa","unmapped","umi.bam","zip-stage","raw"));
        var ffpe=args("filter-consensus",false,o); var duplex=args("filter-consensus",true,o);
        assertEquals(List.of("2"),after(ffpe,"--min-reads",1)); assertEquals(List.of("30"),after(ffpe,"--min-base-quality",1));
        assertEquals(List.of("0.05"),after(ffpe,"--max-read-error-rate",1)); assertEquals(List.of("0.1"),after(ffpe,"--max-base-error-rate",1));
        assertFalse(ffpe.contains("--require-single-strand-agreement"));
        assertEquals(List.of("4","2","2"),after(duplex,"--min-reads",3)); assertEquals(List.of("50"),after(duplex,"--min-mean-base-quality",1));
        assertEquals(List.of("60"),after(duplex,"--min-base-quality",1)); assertEquals(List.of("0.025"),after(duplex,"--max-read-error-rate",1));
        assertEquals(List.of("0.05"),after(duplex,"--max-base-error-rate",1)); assertEquals(List.of("0.2"),after(duplex,"--max-no-call-fraction",1));
        assertEquals(List.of("true"),after(duplex,"--require-single-strand-agreement",1));
        var raw=args("zipper",true,o);
        assertTrue(raw.contains("--compression=0")); assertEquals(List.of("Consensus"),after(raw,"--tags-to-reverse",1));
        assertEquals(List.of("Consensus"),after(raw,"--tags-to-revcomp",1));
        o.put("zip-stage","consensus");
        assertTrue(args("zipper",true,o).contains("--compression=1"));
        var clip=args("clip",true,o);
        assertEquals(List.of("Hard"),after(clip,"--clipping-mode",1)); assertTrue(clip.contains("--clip-overlapping-reads=true"));
        assertEquals(List.of("Coordinate"),after(clip,"--sort-order",1)); assertEquals(List.of("7"),after(clip,"--read-one-five-prime",1));
        assertEquals(List.of("7"),after(clip,"--read-two-five-prime",1)); assertTrue(args("duplex-metrics",true,o).contains("--duplex-umi-counts"));
    }
    @Test void missingInputsAndRuntimeReturnActionableSkipAndProtectExistingOutput() throws Exception {
        Path out=tmp.resolve("attempt"), sam=Files.writeString(tmp.resolve("input.sam"),"@HD\tVN:1.6\n");
        String[] request={"group","--profile","P137","--input",sam.toString(),"--out",out.toString()};
        assertEquals(3,invoke(request));
        String first=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(first.contains("SKIP3")); assertTrue(first.contains("1.3.0")); assertTrue(first.contains("releases/download"));
        assertFalse(Files.exists(out.resolve("output.bam"))); assertFalse(Files.exists(out.resolve("work")));
        assertEquals(2,invoke(request)); assertEquals(first,Files.readString(out.resolve("WARNINGS.md")));
        Path retry=tmp.resolve("retry");
        assertEquals(3,invoke("group","--profile","P036","--input",tmp.resolve("missing.bam").toString(),
            "--jar",sam.toString(),"--out",retry.toString()));
        assertTrue(Files.readString(retry.resolve("WARNINGS.md")).contains("Cannot read input"));
        assertFalse(Files.exists(retry.resolve("output.bam")));
    }
    @Test void wrongEditionAndUnsupportedProfileDoNotLaunch() throws Exception {
        Path jar=tmp.resolve("1.3.jar"), input=Files.writeString(tmp.resolve("input.sam"),"@HD\tVN:1.6\n");
        Manifest manifest=new Manifest();
        var a=manifest.getMainAttributes();
        a.put(Attributes.Name.MANIFEST_VERSION,"1.0");
        a.put(Attributes.Name.MAIN_CLASS,"com.fulcrumgenomics.cmdline.FgBioMain");
        a.put(Attributes.Name.IMPLEMENTATION_TITLE,"fgbio"); a.put(Attributes.Name.IMPLEMENTATION_VERSION,"1.3.0");
        try (var file=new JarOutputStream(Files.newOutputStream(jar),manifest)) { file.finish(); }
        Path out=tmp.resolve("wrong");
        assertEquals(2,invoke("group","--profile","P036","--input",input.toString(),"--jar",jar.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Expected fgbio 2.2.1"));
        assertFalse(Files.exists(out.resolve("runtime.log")));
        Path unsupported=tmp.resolve("wrong-stage");
        assertEquals(2,invoke("clip","--profile","P137","--input",input.toString(),"--reference","ref.fa","--out",unsupported.toString()));
        assertTrue(Files.readString(unsupported.resolve("WARNINGS.md")).contains("not an operation"));
    }
    @Test void fullFingerprintsDetectSameSizedContentAndReferenceSidecarChanges() throws Exception {
        Path bam=Files.writeString(tmp.resolve("data.bam"),"AAA");
        Path ref=Files.writeString(tmp.resolve("hg.fa"),"ACGT");
        Path jar=Files.writeString(tmp.resolve("runtime.jar"),"JAR");
        var inputs=Map.of("input",bam,"reference",ref,"jar",jar);
        var first=FgbioCli.fingerprints(inputs,Map.of());
        Files.writeString(bam,"BBB");
        var mutated=FgbioCli.fingerprints(inputs,Map.of());
        assertNotEquals(first.get("input"),mutated.get("input")); assertEquals(first.get("jar"),mutated.get("jar"));
        Path dict=Files.writeString(tmp.resolve("hg.dict"),"DICT");
        var added=FgbioCli.fingerprints(inputs,Map.of());
        assertTrue(added.containsKey("sidecar:hg.dict")); assertNotEquals(mutated,added);
        Files.writeString(dict,"TEXT"); assertNotEquals(added,FgbioCli.fingerprints(inputs,Map.of()));
        Files.delete(dict); assertEquals(mutated,FgbioCli.fingerprints(inputs,Map.of()));
        Files.writeString(jar,"NEW"); assertNotEquals(mutated,FgbioCli.fingerprints(inputs,Map.of()));
    }
    @Test void preservesAnUpstreamIndexAndSurfacesOrderWarningOnlyForZipper() throws Exception {
        Path work=Files.createDirectory(tmp.resolve("work")), stage=Files.createDirectory(tmp.resolve("stage"));
        var header=new htsjdk.samtools.SAMFileHeader();
        header.setSortOrder(htsjdk.samtools.SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new htsjdk.samtools.SAMSequenceRecord("chr1",100));
        var rec=new htsjdk.samtools.SAMRecord(header);
        rec.setReadName("read1"); rec.setReadString("AA"); rec.setBaseQualityString("II");
        rec.setReferenceName("chr1"); rec.setAlignmentStart(5); rec.setCigarString("2M");
        try (var writer=new htsjdk.samtools.SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header,true,work.resolve("output.bam").toFile())) {
            writer.addAlignment(rec);
        }
        var m=new LinkedHashMap<String,Object>();
        Files.writeString(stage.resolve("runtime.log"),"[ZipperBams | Warning] input file A does not appear to be queryname sorted or grouped per the SAM header.\n");
        var output=FgbioCli.audit("zipper",work,stage,m);
        assertEquals(2,output.size()); assertTrue(output.contains(work.resolve(m.get("bam_index").toString())));
        assertEquals(1L,m.get("bam_records")); assertTrue(Files.readString(stage.resolve("WARNINGS.md")).contains("matching read names"));
        Files.delete(stage.resolve("WARNINGS.md"));
        FgbioCli.audit("clip",work,stage,m); assertFalse(Files.exists(stage.resolve("WARNINGS.md")));
    }
    @Test void missingZipperDictionaryHasSpecificRecovery() {
        String original="htsjdk.samtools.SAMException: Could not find dictionary next to reference file file:///data/ref.fa";
        assertTrue(FgbioCli.upstreamFailure("zipper",1,original).getMessage().contains("samtools dict"));
        assertEquals(java.io.IOException.class,FgbioCli.upstreamFailure("zipper",1,"Mismatched read names").getClass());
        assertEquals(java.io.IOException.class,FgbioCli.upstreamFailure("filter-consensus",1,original).getClass());
    }
}
