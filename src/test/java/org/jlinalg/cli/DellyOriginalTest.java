/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DellyOriginalTest {
    @TempDir Path tmp;

    @Test void somaticInputAcceptsUnpopulatedAnnotations() throws Exception {
        try (var rows = new BufferedReader(new StringReader("chr21\t100\t.\t.\nchr21\t200\t.\t.\n"))) {
            assertDoesNotThrow(() -> DellyOriginal.checkUnfilteredSomaticRecords(rows));
        }
    }

    @Test void somaticInputIdentifiesEachPopulatedOutputAnnotation() {
        for (String[] example : new String[][]{{"1", ".", "INFO/SOMATIC"}, {".", "0", "INFO/RDRATIO"}, {"1", "1.05", "INFO/SOMATIC and INFO/RDRATIO"}}) {
            try (var rows = new BufferedReader(new StringReader("chr21\t100\t.\t.\nchr21\t200\t" + example[0] + "\t" + example[1] + "\n"))) {
                IOException error = assertThrows(IOException.class, () -> DellyOriginal.checkUnfilteredSomaticRecords(rows));
                assertTrue(error.getMessage().contains("chr21:200"));
                assertTrue(error.getMessage().contains(example[2]));
                assertTrue(error.getMessage().contains("unfiltered discovery or genotyping BCF"));
            } catch (IOException error) { throw new AssertionError(error); }
        }
    }

    @Test void multipleRoleControlsAndStrictMembership() throws Exception {
        Path p=tmp.resolve("roles.tsv");
        Files.writeString(p,"sample_id\trole\nt\ttumor\nn1\tcontrol\nn2\tcontrol\n");
        assertEquals(List.of("t","n1","n2"),List.copyOf(DellyOriginal.roles(p).keySet()));
        Files.writeString(p,"t\ttumor\nn\tcontrol\nn\ttumor\n");
        assertThrows(IOException.class,()->DellyOriginal.roles(p));
        Files.writeString(p,"t\ttumour\nn\tcontrol\n");
        assertThrows(IOException.class,()->DellyOriginal.roles(p));
    }
    @Test void relativeManifestOrderAndDuplicatePaths() throws Exception {
        Path p=tmp.resolve("bams.tsv");Files.createFile(tmp.resolve("a.bam"));Files.createFile(tmp.resolve("b.bam"));
        Files.writeString(p,"sample_id\tbam\nn\tb.bam\nt\ta.bam\n");
        assertEquals(List.of("n","t"),List.copyOf(DellyOriginal.bams(p).keySet()));
        Files.writeString(p,"sample_id\tbam\na\ta.bam\nb\t./a.bam\n");
        assertThrows(IOException.class,()->DellyOriginal.bams(p));
        Files.writeString(p,"path\na.bam\nb.bam\n");
        assertEquals(2,DellyOriginal.listFiles(p).size());
        Files.writeString(p,"path\na.bam\n./a.bam\n");
        assertThrows(IOException.class,()->DellyOriginal.listFiles(p));
    }
    @Test void onlyCompletedZeroCallDiagnosisIsReportable() throws Exception {
        Path log=tmp.resolve("log");
        Files.writeString(log,"No structural variants found!\n");
        assertFalse(DellyOriginal.noDiscovery(log));
        Files.writeString(log,"No structural variants found!\nDone.\n");
        assertTrue(DellyOriginal.noDiscovery(log));
        Files.writeString(log,"[date] Done.\n");
        assertFalse(DellyOriginal.noDiscovery(log));
    }
    @Test void absentOriginalProvidesProminentActionableSkip() throws Exception {
        var errors=new ByteArrayOutputStream();Path target=tmp.resolve("absent");
        int status=DellyOriginal.run("original-filter",new String[]{"--executable",tmp.resolve("missing").toString(),"--input","some.bcf","--out",target.toString()},System.out,new PrintStream(errors));
        assertEquals(3,status);assertTrue(errors.toString().contains("SKIP3."));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(target.resolve("original.bcf")));
    }
}
