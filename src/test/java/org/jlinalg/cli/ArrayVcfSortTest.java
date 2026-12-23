/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static htsjdk.samtools.util.BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ArrayVcfSortTest {
    @TempDir Path tmp;
    private static final String HEADER = "##fileformat=VCFv4.2\n##source=étude\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String SAMPLES = HEADER.stripTrailing() + "\tFORMAT\tA\tB\n";
    private static final String SORT = "--sort";
    private static final String METHOD = "vcftools";

    private static String site(String chrom, int pos, String id) {
        return chrom + "\t" + pos + "\t" + id + "\tA\tC\t.\tPASS\t.";
    }

    private Path run(Path input, int expected, String... flags) throws IOException {
        Path out = Files.createTempDirectory(tmp,"run").resolve("result");
        var args = new ArrayList<>(List.of("--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,UkbArrayIndexCli.run(args.toArray(String[]::new),console,console),log.toString(UTF_8));
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker),log.toString(UTF_8));
            // Option validation can reject an invocation before starting the transaction.
            if (expected == 2 && !Files.exists(out)) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var paths = Files.list(out)) {
                assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                        paths.map(p -> p.getFileName().toString()).sorted().toList());
            }
        } else {
            assertTrue(Files.isRegularFile(out.resolve("sort.tsv")));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        return out;
    }

    private static Path verifyPair(Path out, String name, String expected, String... contigs) throws IOException {
        Path data = out.resolve(name + ".vcf.gz"), index = out.resolve(name + ".vcf.gz.tbi");
        for (Path file : List.of(data,index))
            assertEquals(HAS_TERMINATOR_BLOCK,BlockCompressedInputStream.checkTermination(file));
        try (var stream = new BlockCompressedInputStream(data)) {
            stream.setCheckCrcs(true);
            assertArrayEquals(expected.getBytes(UTF_8),stream.readAllBytes());
        }
        assertEquals(List.of(contigs),new TabixIndex(index).getSequenceNames());
        return data;
    }

    @Test void versionOrderNumericPositionsAndTiesWithDeletionsAcrossBins() throws IOException {
        String first = site("chr1",9,"Z");
        String deletion = "chr2\t16384\ta\tACT\tA\t.\tPASS\t.";
        String equal = site("chr2",16384,"z");
        String lower = site("chr2",2,"z");
        String higher = site("chr2",10,"a");
        String last = site("chr10",1,"X");
        String original = HEADER + String.join("\n",last,equal,higher,deletion,first,equal,lower);
        Path input = Files.writeString(tmp.resolve("mixed.vcf"),original);
        Path out = run(input,0,SORT,METHOD);
        String expected = HEADER + String.join("\n",first,lower,higher,deletion,equal,equal,last) + "\n";
        Path data = verifyPair(out,"array",expected,"chr1","chr2","chr10");
        assertEquals(original,Files.readString(input));
        try (var reader = new TabixReader(data.toString())) {
            var ties = reader.query("chr2",16383,16384);
            assertEquals(deletion,ties.next());
            assertEquals(equal,ties.next());
            assertEquals(equal,ties.next());
            assertNull(ties.next());
            assertEquals(deletion,reader.query("chr2",16385,16386).next());
            assertEquals(last,reader.query("chr10",0,1).next());
        }
    }

    @Test void equalKeysUseUnsignedWholeLineBytesInsteadOfInputOrderOrUtf16() throws IOException {
        String ascii = site("1",42,"z");
        String bmp = site("1",42,"\ue000");
        String supplementary = site("1",42,"\ud800\udc00");
        String before = site("1",42,"z").replace("\t42\t","\t042\t");
        Path input = Files.writeString(tmp.resolve("ties.vcf"),
                HEADER + String.join("\n",supplementary,bmp,ascii,before) + "\n");
        verifyPair(run(input,0,SORT,METHOD),"array",
                HEADER + String.join("\n",before,ascii,bmp,supplementary) + "\n","1");
    }

    @Test void mergeRetainsWideRowsAndTiesAcrossMemoryRuns() throws IOException {
        String padding = "x".repeat(70_000);
        var rows = new ArrayList<String>();
        for (int i=0;i<36;i++)
            rows.add("chr2\t" + (i/3+1) + "\t" + (100+i) + "\tA\tC\t.\tPASS\tDATA=" + padding);
        String expected = HEADER + String.join("\n",rows) + "\n";
        var shuffled = new ArrayList<String>();
        for (int offset=2;offset>=0;offset--)
            for (int i=33+offset;i>=0;i-=3) shuffled.add(rows.get(i));
        Path input = Files.writeString(tmp.resolve("wide.vcf"),HEADER + String.join("\n",shuffled) + "\n");
        assertTrue(Files.size(input) > 2 * 1024 * 1024);
        Path data = verifyPair(run(input,0,SORT,METHOD,"--memory-mb","1"),"array",expected,"chr2");
        try (var reader = new TabixReader(data.toString())) {
            var matches = reader.query("chr2",11,12);
            for (int i=33;i<36;i++) assertEquals(rows.get(i),matches.next());
            assertNull(matches.next());
        }
    }

    @Test void batchOrdersFilenamesBySourceAndRecordsByDestination() throws IOException {
        Path batch = Files.createDirectory(tmp.resolve("mapped"));
        String left = site("chr2",8,"one") + "\tGT\t0|1\t1/1\n";
        String right = site("chr10",4,"two") + "\tGT\t1/1\t./.\n";
        for (String label : List.of("M","10","Y","2","X","1"))
            Files.writeString(batch.resolve("chr"+label+".vcf"),SAMPLES + right + left);
        Path out = run(batch,0,SORT,METHOD);
        try (var report = AnalysisFileSupport.open(out.resolve("sort.tsv"),"input","output")) {
            var records = report.getRecords();
            var labels = List.of("1","2","10","X","Y","M");
            assertEquals(labels.size(),records.size());
            for (int i=0;i<labels.size();i++) {
                String name = "chr" + labels.get(i);
                assertEquals(name + ".vcf",records.get(i).get("input"));
                assertEquals(name + ".vcf.gz",records.get(i).get("output"));
                verifyPair(out,name,SAMPLES + left + right,"chr2","chr10");
            }
        }
    }

    @Test void headerOnlyProducesAnEmptyIndexAndWarning() throws IOException {
        Path input = Files.writeString(tmp.resolve("header.vcf"),HEADER);
        Path out = run(input,0,SORT,METHOD);
        verifyPair(out,"array",HEADER);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void invalidLaterChromosomePublishesNoEarlierPair() throws IOException {
        Path batch = Files.createDirectory(tmp.resolve("mapped"));
        String row = site("2",1,"a") + "\tGT\t1/1\t0/0\n";
        Files.writeString(batch.resolve("chr1.vcf"),SAMPLES + row);
        Files.writeString(batch.resolve("chr2.vcf"),SAMPLES + row + row.replace("1/1","1/2"));
        run(batch,2,SORT,METHOD);
    }

    @Test void swappedSamplesFailEvenWithEqualColumnCounts() throws IOException {
        Path batch = Files.createDirectory(tmp.resolve("mapped"));
        String row = site("2",1,"a") + "\tGT\t1/1\t0/0\n";
        Files.writeString(batch.resolve("chr2.vcf"),SAMPLES + row);
        Files.writeString(batch.resolve("chr10.vcf"),SAMPLES.replace("\tA\tB\n","\tB\tA\n") + row);
        run(batch,2,SORT,METHOD);
    }

    @Test void invalidOrUnspecifiedSortPolicyCannotSilentlySort() throws IOException {
        Path input = Files.writeString(tmp.resolve("unsorted.vcf"),HEADER + site("1",5,"a") + "\n"
                + site("1",2,"b") + "\n");
        run(input,2);
        run(input,2,SORT,"other");
        run(input,2,SORT,METHOD,"--memory-mb","0");
        run(input,2,"--memory-mb","1");
    }

    @Test void zeroBytesIsNotAHeaderOnlyVcf() throws IOException {
        run(Files.createFile(tmp.resolve("zero.vcf")),2,SORT,METHOD);
    }

    @Test void missingInputSkips() throws IOException {
        run(tmp.resolve("gone.vcf"),3,SORT,METHOD);
    }

    @Test void emptySplitDirectorySkips() throws IOException {
        run(Files.createDirectory(tmp.resolve("empty")),3,SORT,METHOD);
    }

    @Test void gnuNineUsesLiteralChromosomeBeforePosForEquivalentVersions() throws IOException {
        String a = site("chr01",50,"A");
        String b = site("chr1",1,"B");
        String c = site("chr1.A",7,"C");
        String d = site("chr1.A0",1,"D");
        String e = site("chr1_1.B._K1810",1,"E");
        String f = site("chr1_1..K1285",1,"F");
        Path file = Files.writeString(tmp.resolve("version.vcf"),HEADER+String.join("\n",f,b,d,c,a,e)+"\n");
        verifyPair(run(file,0,SORT,METHOD),"array",HEADER+String.join("\n",a,b,c,d,e,f)+"\n",
                "chr01","chr1","chr1.A","chr1.A0","chr1_1.B._K1810","chr1_1..K1285");
    }

    @Test void multiPassMergeRetainsWideRecordsAndTies() throws IOException {
        String header = HEADER.replace("\n","\r\n");
        String padding = "B".repeat(890_000);
        StringBuilder input = new StringBuilder(header);
        for (int i=17; i>=0; i--)
            input.append(site("7",1,"id"+(100+i)).replace("PASS\t.","PASS\tDP=4")).append(";DATA=").append(padding).append("\r\n");
        Path file = Files.writeString(tmp.resolve("merge.vcf"),input);
        Path out = run(file,0,SORT,METHOD,"--memory-mb","1");
        try (var reader = new BufferedReader(new InputStreamReader(
                new BlockCompressedInputStream(out.resolve("array.vcf.gz").toFile()),UTF_8))) {
            for (String line : HEADER.lines().toList()) assertEquals(line,reader.readLine());
            for (int i=0; i<18; i++) assertEquals(site("7",1,"id"+(100+i)).replace("PASS\t.","PASS\tDP=4")+";DATA="+padding,reader.readLine());
            assertNull(reader.readLine());
        }
        try (var report = AnalysisFileSupport.open(out.resolve("sort.tsv"),"runs","ties")) {
            var record = report.getRecords().get(0);
            assertEquals(18,Integer.parseInt(record.get("runs")));
            assertEquals(17,Integer.parseInt(record.get("ties")));
        }
    }

    @Test void batchRechecksEarlierFilesEvenIfSizeAndTimestampAreRestored() throws IOException {
        Path batch = Files.createDirectory(tmp.resolve("snapshot"));
        Path first = Files.writeString(batch.resolve("chr1.vcf"),HEADER+site("1",1,"a")+"\n");
        Files.writeString(batch.resolve("chr2.vcf"),HEADER+site("2",1,"b")+"\n");
        var pins = ArrayVcfSort.snapshot(batch);
        ArrayVcfSort.verifySnapshot(batch,pins);
        var modified = Files.getLastModifiedTime(first);
        Files.writeString(first,HEADER+site("1",1,"x")+"\n");
        Files.setLastModifiedTime(first,modified);
        assertThrows(IOException.class,() -> ArrayVcfSort.verifySnapshot(batch,pins));
    }

    @Test void batchRejectsAnAdditionalChromosomeAfterTheInitialSnapshot() throws IOException {
        Path batch = Files.createDirectory(tmp.resolve("snapshot"));
        Files.writeString(batch.resolve("chr1.vcf"),HEADER);
        var pins = ArrayVcfSort.snapshot(batch);
        Files.writeString(batch.resolve("chrY.vcf"),HEADER);
        assertThrows(IOException.class,() -> ArrayVcfSort.verifySnapshot(batch,pins));
    }
}
