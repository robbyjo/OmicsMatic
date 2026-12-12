/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HpRepAnchorsTest {
    @TempDir Path root;

    private int run(Path peaks,String resolution,String n,String out) {
        return HpRepCli.run(new String[]{"anchors","--peaks",peaks.toString(),"--resolution",resolution,
                "--chromosomes",n,"--out",root.resolve(out).toString(),"--no-config","--no-log"},System.out,System.err);
    }

    @Test void inclusiveBoundaryBinsDuplicatesNonautosomesAndSinglePositionPeaks() throws Exception {
        Path source=root.resolve("peaks.bed.gz");
        try(var stream=new GZIPOutputStream(Files.newOutputStream(source))) {
            stream.write(("# original peak coordinates\nchr2\t20\t25\nchr1\t8\t10\nchr1\t8\t10\n"
                    +"chr1\t11\t14\nchr1\t0\t5\textra\nchr1\t25\t25\nchr2\t5\t5\n"
                    +"chrX\t0\t100\nchr01\t0\t100\nCHR1\t0\t100\nchr22\t0\t100\n")
                    .getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0,run(source,"5","2","out"));
        assertEquals(List.of("chr\tstart\tend","chr1\t0\t5","chr1\t5\t10","chr1\t10\t15","chr1\t25\t30",
                "chr2\t5\t10","chr2\t20\t25","chr2\t25\t30"),Files.readAllLines(root.resolve("out/anchors.txt")));
        String manifest=Files.readString(root.resolve("out/manifest.yaml"));
        assertTrue(manifest.contains("ignored_other_chromosome_rows: 4"));
        assertTrue(manifest.contains("unique_anchor_bins: 7"));
    }

    @Test void ordersChromosomesNumericallyAndMergesBroadOverlappingPeaks() throws Exception {
        StringBuilder data=new StringBuilder();
        for(int i=12;i>0;i--) data.append("chr").append(i).append("\t8\t20\nchr").append(i).append("\t0\t10\n");
        Path source=Files.writeString(root.resolve("all.bed"),data);
        assertEquals(0,run(source,"10","12","sorted"));
        var expected=new ArrayList<String>(List.of("chr\tstart\tend"));
        for(int i=1;i<=12;i++) for(int bin=0;bin<=2;bin++) expected.add("chr"+i+"\t"+10*bin+"\t"+10*(bin+1));
        assertEquals(expected,Files.readAllLines(root.resolve("sorted/anchors.txt")));
    }

    @Test void reportsOriginalEmptyMultiBinSubsetEvenWhenSingleBinPeaksExist() throws Exception {
        Path peaks=Files.writeString(root.resolve("single.bed"),"chr1 0 10\nchr2 2 3\n");
        assertEquals(2,run(peaks,"10","2","empty"));
        assertTrue(Files.readString(root.resolve("empty/WARNINGS.md")).contains("chr2 has no peak spanning"));
        assertFalse(Files.exists(root.resolve("empty/anchors.txt")));
        assertEquals(3,run(root.resolve("missing"),"10","2","missing-input"));
        assertTrue(Files.readString(root.resolve("missing-input/WARNINGS.md")).contains("Restore"));
    }

    @Test void malformedCoordinatesAndUnrepresentableBinEndsFailWithoutPartialOutput() throws Exception {
        List<String> invalid=List.of("chr1 9 2","chr1 -1 3","chr1 NA 4","chr1 0 null","chr1 0",
                "chr1 9007199254740992 9007199254740993","chr1 9007199254740991 9007199254740991",". 1 4","chr1 0 4.5");
        int i=0;
        for(String row:invalid) {
            Path input=Files.writeString(root.resolve("bad"+i+".bed"),"chr1 0 10\n"+row+"\n");
            String out="bad"+i++;
            assertEquals(2,run(input,"10","1",out),row);
            assertFalse(Files.exists(root.resolve(out).resolve("anchors.txt")),row);
        }
        Path peaks=Files.writeString(root.resolve("valid.bed"),"chr1 0 10\n");
        assertEquals(2,run(peaks,"0","1","invalid-resolution"));
        assertEquals(2,run(peaks,"10","-1","invalid-autosomes"));
    }

    @Test void wideExactCoordinatesRoundTripAndFlagJavaScorerLimit() throws Exception {
        Path source=Files.writeString(root.resolve("wide.bed"),"chr1 2999999999 3000000000\n");
        assertEquals(0,run(source,"10","1","wide"));
        assertEquals(List.of("chr\tstart\tend","chr1\t2999999990\t3000000000","chr1\t3000000000\t3000000010"),
                Files.readAllLines(root.resolve("wide/anchors.txt")));
        assertTrue(Files.readString(root.resolve("wide/WARNINGS.md")).contains("signed 32-bit"));
        Files.writeString(source,"chr1 9007199254740988 9007199254740989\n");
        assertEquals(0,run(source,"1","1","near-equal"));
        assertEquals(List.of("chr\tstart\tend","chr1\t9007199254740988\t9007199254740989"),
                Files.readAllLines(root.resolve("near-equal/anchors.txt")));
        assertTrue(Files.readString(root.resolve("near-equal/WARNINGS.md")).contains("only the first bin"));
        Files.writeString(source,"chr1 9007199254740991 9007199254740992\n");
        assertEquals(0,run(source,"1","1","exact"));
        assertTrue(Files.readString(root.resolve("exact/anchors.txt")).endsWith("9007199254740991\t9007199254740992\n"));
        Files.writeString(source,"chr1 0 1\nchr1 9007199254740992 9007199254740992\n");
        assertEquals(2,run(source,"1","1","too-wide"));
    }

    @Test void rejectsAnIndividualPeakBeyondRSequenceLimitBeforeEmittingAnyRows() throws Exception {
        Path in=Files.writeString(root.resolve("impossible.bed"),"chr1 0 2147483648\n");
        assertEquals(2,run(in,"1","1","sequence-limit"));
        assertTrue(Files.readString(root.resolve("sequence-limit/WARNINGS.md")).contains("2^31 - 1"));
        assertFalse(Files.exists(root.resolve("sequence-limit/anchors.txt")));
    }

    @Test void familyAndOperationHelpExposeInputRoleAndEndpointBehavior() throws Exception {
        var text=new ByteArrayOutputStream();
        try(var out=new PrintStream(text,true,StandardCharsets.UTF_8)) {
            assertEquals(0,HpRepCli.run(new String[]{"--help"},out,out));
            assertEquals(0,HpRepCli.run(new String[]{"anchors","--help"},out,out));
        }
        assertTrue(text.toString(StandardCharsets.UTF_8).contains("hprep anchors --help"));
        assertTrue(text.toString(StandardCharsets.UTF_8).contains("exact bin boundary"));
    }
}
