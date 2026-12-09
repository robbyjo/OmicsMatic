/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ContamMixNativeTest {
    @TempDir Path stage;
    static final String PANEL = ">other1\nACCATTAGCGTT\n>ref|chrMT| mitochondrial consensus\nAACGTNA-CGTT\n>other2\nACCATNAGCGTT\n";
    static final String HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrMT\tLN:11\n@SQ\tSN:chr1\tLN:300\n";
    static final String MN = "r1\t3 0 2 1 1 2\nr2\t2 1 3 0 2 1\nr3\t3 0 2 1 3 0\nr4\t0 3 1 2 3 0\nr5\t2 0 2 0 1 1\n#error:\t0.02\t50\n";
    static final String FULL = "auth\t5 0 3 2 3 2 \ndup\t3 2 5 0 5 0 \nmask\t4 0 3 1 3 1 \nns\t1 0 1 0 1 0 \nmissing\t1 1 2 0 2 0 \n#error:\t0.0000\t14\n";
    static final String TV = "auth\t1 0 0 1 0 1 \ndup\t0 1 1 0 1 0 \nmissing\t0 1 1 0 1 0 \n#error:\t0.0000\t14\n";
    static final String TRIM = "auth\t3 0 1 2 1 2 \ndup\t1 2 3 0 3 0 \nmask\t2 0 1 1 1 1 \n#error:\t0.0000\t4\n";
    Path file(String name, String text) throws Exception { return Files.writeString(stage.resolve(name),text); }
    static String row(String name, int flag, int pos, int mapq, String cigar, String seq, String qual) {
        return name + "\t" + flag + "\tchrMT\t" + pos + "\t" + mapq + "\t" + cigar + "\t*\t0\t0\t" + seq + "\t" + qual + "\tNM:i:0\n";
    }
    Path reads() throws Exception {
        return file("reads.sam", HEADER + row("auth",0,1,30,"5M","AACGT","IIIII") + row("dup",1024,1,30,"5M","ACCAT","IIIII")
                + row("fixed",0,9,50,"3M","GTT","III") + row("mask",16,1,30,"1S5M1S","CAACGTA","II!IIII")
                + row("gap",0,7,40,"3M","ACG","III") + row("indel",0,1,40,"2M1I2M","AACGT","IIIII")
                + row("bad",0,1,29,"5M","AACGT","IIIII") + row("ns",0,5,30,"2M","TT","II")
                + row("missing",0,1,40,"2M","AC","*"));
    }
    int counts(Path bam, String name, String... more) throws Exception {
        var args = new ArrayList<>(List.of("counts","--bam",bam.toString(),"--alignment",file("panel.fa",PANEL).toString(),
                "--out",stage.resolve(name).toString()));
        args.addAll(List.of(more));
        return ContamMixCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    int estimate(String name, String input, String... more) throws Exception {
        var args = new ArrayList<>(List.of("estimate","--mn",file(name+".mn",input).toString(),"--out",stage.resolve(name).toString()));
        args.addAll(List.of(more));
        return ContamMixCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void sourcePerReadCountsAndFilters() throws Exception {
        Path sam = reads();
        assertEquals(0, counts(sam,"full"));
        assertEquals(FULL, Files.readString(stage.resolve("full/counts.mn")));
        assertTrue(Files.readString(stage.resolve("full/WARNINGS.md")).contains("lacked base qualities"));
        assertEquals(0, counts(sam,"tv","--transversions-only","true"));
        assertEquals(TV, Files.readString(stage.resolve("tv/counts.mn")));
        assertEquals(0, counts(sam,"trim","--trim-bases","1"));
        assertEquals(TRIM, Files.readString(stage.resolve("trim/counts.mn")));
    }
    @Test void acceptsMitochondrialBamWithFullReferenceDictionary() throws Exception {
        Path bam = stage.resolve("reads.bam");
        try (var reader = SamReaderFactory.makeDefault().open(reads());
             var writer = new SAMFileWriterFactory().makeBAMWriter(reader.getFileHeader(),false,bam)) {
            for (var record : reader) writer.addAlignment(record);
        }
        assertEquals(0, counts(bam,"bam"));
        assertEquals(FULL, Files.readString(stage.resolve("bam/counts.mn")));
    }
    @Test void mixedContigsAndUnusableReferenceFailWithoutPartialCounts() throws Exception {
        String first = row("a",0,1,30,"2M","AC","II");
        Path sam = file("mixed.sam", HEADER + first + first.replace("chrMT","chr1"));
        assertEquals(2, counts(sam,"mixed"));
        assertFalse(Files.exists(stage.resolve("mixed/counts.mn")));
        assertTrue(Files.readString(stage.resolve("mixed/WARNINGS.md")).contains("Multiple mapped contigs"));
        assertEquals(2, counts(reads(),"unknown","--consensus","absent"));
        assertEquals(3, counts(stage.resolve("absent.bam"),"absent"));
    }
    @Test void seededSerialChainsAndRDiagnostics() throws Exception {
        assertEquals(0, estimate("chain",MN,"--iterations","64","--chains","2","--seed","11","--record-all","true"));
        var rows = Files.readAllLines(stage.resolve("chain/trace.tsv"));
        assertEquals(129, rows.size());
        assertArrayEquals(new double[]{1,1,.0022226273093790055,-15.6516907688017675,.997777353276886,1.9413735102192473e-8},nums(rows.get(1)),2e-13);
        assertArrayEquals(new double[]{1,64,.4709086645683538963,-4.2511670875396339,.29664022315076977,.23245111228087639},nums(rows.get(64)),2e-13);
        assertArrayEquals(new double[]{2,64,.34390379879372340,-4.7204046927650802,.13660590467856068,.51949029652771583},nums(rows.get(128)),2e-13);
        double[] result = nums(Files.readAllLines(stage.resolve("chain/summary.tsv")).get(1));
        assertArrayEquals(new double[]{.02,12,52,.38305691236880335,.11421410623234171,.93127055234257461,
                1-.38305691236880335,1-.93127055234257461,1-.11421410623234171,1.10548635079880486,1.38819208689135642},result,2e-12);
    }
    static double[] nums(String row) { return Arrays.stream(row.split("\t")).mapToDouble(Double::parseDouble).toArray(); }
    @Test void invalidOrAbsentEvidenceCannotYieldAPosterior() throws Exception {
        assertEquals(3, estimate("empty","#error:\t0\t0\n"));
        assertEquals(2, estimate("high",MN.replace("0.02","0.16")));
        assertEquals(2, estimate("negative",MN.replace("3 0","3 -1")));
        assertEquals(2, estimate("footer",MN+"other 2 1 1 2\n"));
        assertEquals(2, estimate("nofooter","r1 0 1 2 3\n"));
        for (String name : List.of("empty","high","negative","footer","nofooter")) {
            assertTrue(Files.exists(stage.resolve(name+"/WARNINGS.md")));
            assertFalse(Files.exists(stage.resolve(name+"/summary.tsv")));
        }
    }
    @Test void identicalPanelLikelihoodsAreExplicitlyUninformative() throws Exception {
        assertEquals(0, estimate("identical","x 5 1 5 1\n#error: 0 0\n","--iterations","64","--chains","1"));
        String warnings = Files.readString(stage.resolve("identical/WARNINGS.md"));
        assertTrue(warnings.contains("cannot distinguish"));
        assertTrue(warnings.contains("no fixed bases"));
        assertTrue(warnings.contains("One chain"));
        assertTrue(Files.readString(stage.resolve("identical/summary.tsv")).contains("1.0E-6"));
    }
    @Test void preservesPerlOverlappingTrimAndReportsAmbiguousMissingQuality() throws Exception {
        Path one = file("short.sam", HEADER + row("trim",0,1,40,"5M","ACCAT","IIIII"));
        assertEquals(0, counts(one,"overlap","--trim-bases","3"));
        assertEquals("trim\t0 1 1 0 1 0 \n#error:\t0\t0\n",Files.readString(stage.resolve("overlap/counts.mn")));
        assertTrue(Files.readString(stage.resolve("overlap/WARNINGS.md")).contains("overlapping end trims"));
        Path missing = file("tagless.sam", HEADER + row("missing",0,1,40,"5M","ACCAT","*").replace("\tNM:i:0",""));
        assertEquals(2, counts(missing,"tagless"));
        assertTrue(Files.readString(stage.resolve("tagless/WARNINGS.md")).contains("--min-baseq 0"));
        assertEquals(0, counts(missing,"unfiltered","--min-baseq","0"));
    }
    @Test void sourceFooterRoundingAndCoordinateBoundaries() throws Exception {
        StringBuilder fixed = new StringBuilder(HEADER);
        for (int i = 0; i < 32; i++)
            fixed.append(row("f" + i,0,9,40,"1M",i == 0 ? "T" : "G","I"));
        assertEquals(0, counts(file("fixed.sam",fixed.toString()),"rounded"));
        assertEquals("#error:\t0.0312\t32\n",Files.readString(stage.resolve("rounded/counts.mn")));
        assertEquals(0, counts(file("overrun.sam",HEADER + row("tail",0,10,40,"4M","GGTT","IIII")),"overrun"));
        assertTrue(Files.readString(stage.resolve("overrun/WARNINGS.md")).contains("extended beyond"));
        assertEquals(2, counts(file("offstart.sam",HEADER + row("outside",0,12,40,"1M","G","I")),"offstart"));
        assertEquals(2, counts(file("extended.sam",HEADER + row("eq",0,1,40,"2=","AA","II")),"extended"));
        assertTrue(Files.readString(stage.resolve("extended/WARNINGS.md")).contains("using M"));
    }
}
