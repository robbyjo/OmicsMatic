/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DropEstOriginalTest {
    @TempDir Path dir;

    @Test void familyHelpAndMissingOriginalAreActionable() throws Exception {
        var messages=new ByteArrayOutputStream();
        try(var p=new PrintStream(messages)) {
            assertEquals(0,DropEstOriginal.run(new String[]{"--help"},p,p));
            for (String s:List.of("count-original","dropest count ","matrix-qc","eiEIBA")) assertTrue(messages.toString().contains(s),s);
            Path result=dir.resolve("missing");
            assertEquals(3,DropEstOriginal.run(new String[]{"count-original","--exe",dir.resolve("missing-bin").toString(),"--out",result.toString()},p,p));
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("DROPEST_BINARY"));
            assertFalse(Files.exists(result.resolve("result.rds")));
            assertEquals(2,DropEstOriginal.run(new String[]{"unsupported"},p,p));
        }
    }

    @Test void normalCliPreservesTheUpstreamXmlOption() throws Exception {
        Path destination=dir.resolve("normal");
        var bytes=new ByteArrayOutputStream();
        try (var text=new PrintStream(bytes)) {
            assertEquals(3,JLinAlgCli.run(new String[]{"dropest","count-original","--config-xml",
                    dir.resolve("example.xml").toString(),"--exe",dir.resolve("absent").toString(),
                    "--out",destination.toString(),"--no-config","--no-log"},text,text));
            assertTrue(Files.readString(destination.resolve("WARNINGS.md")).contains("DROPEST_BINARY"));
        }
    }

    @Test void xmlUsesExactEstimationTagsAndRejectsEntities() throws Exception {
        Path xml=dir.resolve("config.xml");
        Files.writeString(xml,"<config><Estimation><BamTags><cb>XC</cb><umi>XM</umi><Type><tag>XF</tag></Type></BamTags></Estimation></config>");
        assertEquals(new DropEstInput.Tags("XC","XM","GX",true),DropEstInput.tags(xml));
        Files.writeString(xml,"<!DOCTYPE config [<!ENTITY f SYSTEM 'file:///denied'>]><config>&f;</config>");
        assertThrows(org.xml.sax.SAXException.class,()->DropEstInput.tags(xml));
        Files.writeString(xml,"<config/>");
        assertEquals(new DropEstInput.Tags("CB","UB","GX",false),DropEstInput.tags(xml));
    }

    @Test void bamListUsesRelativeOrderedUniquePaths() throws Exception {
        Path a=Files.createFile(dir.resolve("a.bam")),b=Files.createFile(dir.resolve("b.bam"));
        Path list=Files.writeString(dir.resolve("list"),"b.bam\na.bam\n");
        assertEquals(List.of(b.toRealPath(),a.toRealPath()),DropEstOriginal.inputs(Map.of("bam-list",list.toString())));
        Files.writeString(list,"a.bam\na.bam\n");
        assertThrows(IOException.class,()->DropEstOriginal.inputs(Map.of("bam-list",list.toString())));
        assertThrows(IOException.class,()->DropEstOriginal.inputs(Map.of("bam-list",list.toString(),"bam",a.toString())));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->DropEstOriginal.inputs(Map.of("bam",dir.resolve("absent").toString())));
    }

    @Test void verifiesTagsOnMappedBinaryRecords() throws Exception {
        var header=new SAMFileHeader(); header.addSequence(new SAMSequenceRecord("one",500));
        var read=new SAMRecord(header);read.setReadName("x");read.setReferenceName("one");read.setAlignmentStart(2);
        read.setCigarString("4M");read.setReadString("ACGT");read.setBaseQualityString("IIII");
        read.setAttribute("CB","cell");read.setAttribute("UB","ACGA");
        Path bam=dir.resolve("reads.bam");
        try(var out=new SAMFileWriterFactory().makeBAMWriter(header,true,bam.toFile())) {out.addAlignment(read);}
        var tags=new DropEstInput.Tags("CB","UB","GX",false);
        assertDoesNotThrow(()->DropEstInput.check(List.of(bam),tags,false));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->DropEstInput.check(List.of(bam),tags,true));
    }

    @Test void acceptsThePublishedUmiLocationClasses() throws Exception {
        assertEquals("eiEIBA",DropEstOriginal.locations("eiEIBA"));
        assertEquals("eEBA",DropEstOriginal.locations("eEBA"));
        for (String x:List.of("Z","ee","e i","")) assertThrows(IOException.class,()->DropEstOriginal.locations(x));
    }
}