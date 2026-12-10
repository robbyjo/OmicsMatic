/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DupRadarOriginalTest {
    @TempDir Path temp;
    private int run(String... args) {
        try (var dev = new PrintStream(new ByteArrayOutputStream())) {
            return DupRadarOriginal.run("analyze-original", args, dev, dev);
        }
    }
    @Test void helpAndDuplicatedSwitch() {
        assertEquals(0, run("--help"));
        assertTrue(DupRadarOriginal.HELP.contains("density.png"));
        assertEquals(2, run("--fit", "--fit"));
    }
    @Test void missingBamSkipsWithNoData() throws Exception {
        Path out=temp.resolve("missing");
        assertEquals(3, run("--bam",temp.resolve("absent.bam").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Missing --bam"));
        assertFalse(Files.exists(out.resolve("rates.tsv")));
    }
    @Test void libraryLayoutAndReleaseErrors() throws Exception {
        for (String[] opt : List.of(new String[]{"--stranded","3"},new String[]{"--paired","yes"},new String[]{"--version","1.0.1"})) {
            Path out=temp.resolve(opt[0]);
            assertEquals(2,run(opt[0],opt[1],"--out",out.toString()));
            assertFalse(Files.exists(out.resolve("rates.tsv")));
        }
    }
    private Path bamMagic() throws IOException {
        Path p=temp.resolve("magic.bam");
        try (var gz=new GZIPOutputStream(Files.newOutputStream(p))) {gz.write(new byte[]{'B','A','M',1});}
        return p;
    }
    @Test void damagedBamIsInputFailure() throws Exception {
        Path bad=Files.writeString(temp.resolve("bad.bam"),"not BAM");
        Path gtf=Files.writeString(temp.resolve("genes.gtf"),"bad");
        Path out=temp.resolve("bad");
        assertEquals(2,run("--bam",bad.toString(),"--gtf",gtf.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Invalid BAM"));
    }
    @Test void absentGtfExonIsActionable() throws Exception {
        Path gtf=Files.writeString(temp.resolve("genes.gtf"),"chr1\tt\tgene\t1\t40\t.\t+\t.\tgene_id \"a\";\n");
        Path out=temp.resolve("no-exons");
        assertEquals(2,run("--bam",bamMagic().toString(),"--gtf",gtf.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no exon"));
    }
    @Test void missingRuntimeHasSetupGuidance() throws Exception {
        Path gtf=Files.writeString(temp.resolve("genes.gtf"),"chr1\tt\texon\t1\t40\t.\t+\t.\tgene_id \"gene\";\n");
        Path out=temp.resolve("no-r");
        assertEquals(3,run("--bam",bamMagic().toString(),"--gtf",gtf.toString(),"--rscript",
                temp.resolve("missing-Rscript").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(out.resolve("rates.tsv")));
    }
}
