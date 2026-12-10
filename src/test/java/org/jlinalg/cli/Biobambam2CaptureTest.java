/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Biobambam2CaptureTest {
    @TempDir Path root;

    private Path input(String name,int records,boolean tagged) {
        Path path=root.resolve(name+".bam");
        var header=new SAMFileHeader();
        try (var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,path.toFile())) {
            for (int i=0;i<records;i++) {
                var row=new SAMRecord(header);
                row.setReadName("pair"); row.setFlags(i==0?77:141);
                row.setReadString("ACGTACGT"); row.setBaseQualityString("IIIIIIII");
                if (tagged) row.setAttribute("a3",2);
                writer.addAlignment(row);
            }
        }
        return path;
    }

    private int run(Path bam,String output,String... extra) {
        var args=new ArrayList<>(List.of("capture-pairs","--bam",bam.toString(),"--reference",root.resolve("reference").toString(),
                "--bin-dir",root.resolve("absent-bins").toString(),"--out",root.resolve(output).toString()));
        args.addAll(List.of(extra));
        return Biobambam2Cli.run(args.toArray(String[]::new),System.out,System.err);
    }

    @Test void missingIndex() throws Exception {
        assertEquals(3,run(input("unaligned",2,false),"skip"));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("bwa index"));
        assertFalse(Files.exists(root.resolve("skip/reads.bam")));
    }

    @Test void missingExecutable() throws Exception {
        for (String ext:List.of(".amb",".ann",".bwt",".pac",".sa")) Files.writeString(root.resolve("reference"+ext),"fixture");
        assertEquals(3,run(input("tagged",2,true),"skip","--input-stage","tagged"));
        assertTrue(Files.readString(root.resolve("skip/WARNINGS.md")).contains("biobambam2"));
        assertFalse(Files.exists(root.resolve("skip/scratch")));
        assertFalse(Files.exists(root.resolve("skip/metrics.txt")));
    }

    @Test void orphanAndDuplicateTagging() throws Exception {
        assertEquals(2,run(input("orphan",1,false),"incomplete"));
        assertTrue(Files.readString(root.resolve("incomplete/WARNINGS.md")).contains("complete read pair"));
        assertEquals(2,run(input("tagged",2,true),"wrong-stage"));
        assertTrue(Files.readString(root.resolve("wrong-stage/WARNINGS.md")).contains("--input-stage tagged"));
    }

    @Test void fingerprintsEffectiveIndexAndOptionalAltMap() throws Exception {
        Path hint=root.resolve("ref");
        for (String variant:List.of("",".64"))
            for (String ext:List.of(".amb",".ann",".bwt",".pac",".sa"))
                Files.writeString(Path.of(hint+variant+ext),variant+ext);
        Files.writeString(Path.of(hint+".alt"),"ordinary");
        var hashes=Biobambam2Capture.indexHashes(hint);
        assertEquals(5,hashes.size());
        assertTrue(hashes.containsKey(".64.bwt"));
        Files.writeString(Path.of(hint+".64.alt"),"");
        assertEquals(6,Biobambam2Capture.indexHashes(hint).size());
        Files.delete(Path.of(hint+".64.bwt"));
        assertTrue(Biobambam2Capture.indexHashes(hint).containsKey(".alt"));
    }

    @Test void invalidTaggedClipWithholdsProducts() throws Exception {
        Path bad=root.resolve("bad-tag.bam");
        var header=new SAMFileHeader();
        try (var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,bad.toFile())) {
            for (int flag:List.of(77,141)) {
                var row=new SAMRecord(header);
                row.setReadName("pair"); row.setFlags(flag); row.setReadString("ACGT");
                row.setBaseQualityString("IIII"); row.setAttribute("a3",10);
                writer.addAlignment(row);
            }
        }
        assertEquals(2,run(bad,"invalid-tag","--input-stage","tagged"));
        assertTrue(Files.readString(root.resolve("invalid-tag/WARNINGS.md")).contains("clip length"));
        assertFalse(Files.exists(root.resolve("invalid-tag/reads.bam")));
    }
}
