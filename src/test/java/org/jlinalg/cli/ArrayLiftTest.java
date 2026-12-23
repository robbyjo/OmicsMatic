/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ArrayLiftTest {
    @TempDir Path tmp;
    private Path chain, target, index;
    private int runs;
    private static final String META = "##fileformat=VCFv4.2\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    private static final String HEADER = META + COLUMNS + "\tS1\tS2\n";
    private static final String INDEX = "chr8\t20\t6\t20\t21\n";
    private static final String GT = "\t.\tPASS\t.\tGT\t1/1\t0/1";
    private static final String FIRST = "chr1\t1\trs1\tT\tA" + GT;
    private static final String LIFTED = "chr8\t3\trs1\tG\tA" + GT;
    private static final String REVERSE = "chr2\t1\trs1\tC\tG" + GT;
    private static final String REVERSED = "chr8\t16\trs1\tT\tG" + GT;
    private static final String GAP = "chr1\t5\tgap\tC\tA" + GT;

    @BeforeEach void prepare() throws IOException {
        chain = Files.writeString(tmp.resolve("map.chain"), """
                chain 100 chr1 20 + 0 11 chr8 20 + 2 13 1
                4 2 2
                5

                chain 90 chr2 20 + 0 8 chr8 20 - 4 12 2
                8

                chain 20 chr3 20 + 0 4 chr8 20 + 0 4 3
                4

                chain 80 chr3 20 + 0 4 chr8 20 + 4 8 4
                4
                """);
        target = Files.writeString(tmp.resolve("target.fa"), ">chr8\nacgtacgtacgtacgtacgt\n");
        index = Files.writeString(tmp.resolve("target.fa.fai"), INDEX);
    }

    private Path run(Path input, int expected) throws IOException {
        Path out = tmp.resolve("result-" + ++runs);
        String[] args = {"array-vcf","--input",input.toString(),"--target",target.toString(),
                "--chain",chain.toString(),"--out",out.toString()};
        var err = new ByteArrayOutputStream();
        assertEquals(expected, GwasLiftoverCli.run(args,System.out,new PrintStream(err)),err::toString);
        if (expected != 0) {
            String signal = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(err.toString().contains(signal),err::toString);
            try (var files = Files.list(out)) {
                assertEquals(List.of("WARNINGS.md","analysis-status.json","manifest.yaml"),
                        files.map(p -> p.getFileName().toString()).sorted().toList());
            }
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(signal));
            assertTrue(Files.readString(out.resolve("analysis-status.json"))
                    .contains(expected == 3 ? "\"skipped\"" : "\"failed\""));
        }
        return out;
    }

    private Path vcf(String... rows) throws IOException {
        return Files.writeString(tmp.resolve("input.vcf"), HEADER + String.join("\n",rows) + "\n");
    }

    private static void records(Path file, String... expected) throws IOException {
        var lines = Files.readAllLines(file);
        assertEquals(HEADER.lines().filter(s -> s.startsWith("#CHROM")).toList(),
                lines.stream().filter(s -> s.startsWith("#CHROM")).toList());
        assertEquals(List.of(expected),lines.stream().filter(s -> !s.startsWith("#")).toList());
    }

    private static void statuses(Path out, String... expected) throws IOException {
        try (var rows = AnalysisFileSupport.open(out.resolve("records.tsv"),"status")) {
            assertEquals(List.of(expected),rows.getRecords().stream().map(r -> r.get("status")).toList());
        }
    }

    @Test void originalVcfRulesKeepAltGenotypesAndRepeatedMarkerIds() throws IOException {
        String clipped = "chr1\t4\tclip\tAAA\tT" + GT;
        String split = "chr1\t4\tsplit\tAAAA\tT" + GT;
        String overlap = "chr3\t2\ttwo\tA\tC" + GT;
        String equal = "chr1\t2\tequal\tG\tT" + GT;
        Path out = run(vcf(FIRST,REVERSE,clipped,GAP,split,overlap,equal),0);
        records(out.resolve("mapped.vcf"),LIFTED,REVERSED,"chr8\t6\tclip\tC\tT" + GT);
        records(out.resolve("unmapped.vcf"),GAP,split,overlap,equal);
        statuses(out,"MAPPED","MAPPED","MAPPED","NO_HIT","MULTIPLE_BLOCKS","MULTIPLE_BLOCKS","REF_EQUALS_ALT");
    }

    @Test void prefixSwitchPersistsAfterAnUnmappedPrefixedRecord() throws IOException {
        Path out = run(vcf(FIRST.substring(3),GAP,REVERSE.substring(3)),0);
        records(out.resolve("mapped.vcf"),LIFTED.substring(3),REVERSED);
        records(out.resolve("unmapped.vcf"),GAP);
        statuses(out,"MAPPED","NO_HIT","MAPPED");
    }

    private Path directory() throws IOException {
        Path dir = Files.createDirectory(tmp.resolve("chromosomes"));
        Files.writeString(dir.resolve("chr1.vcf"),HEADER + FIRST + "\n" + GAP + "\n");
        return dir;
    }

    private static void gzip(Path dest, String text) throws IOException {
        try (var out = new GZIPOutputStream(Files.newOutputStream(dest))) {
            out.write(text.getBytes(StandardCharsets.UTF_8));
        }
    }

    @Test void orderedSplitFilesHaveOneAuditAndSeparateProducts() throws IOException {
        Path dir = directory();
        gzip(dir.resolve("chr2.vcf.gz"),HEADER + REVERSE + "\n");
        Files.writeString(dir.resolve("notes.txt"),"not a VCF");
        Path out = run(dir,0);
        records(out.resolve("mapped/chr1.vcf"),LIFTED);
        records(out.resolve("unmapped/chr1.vcf"),GAP);
        records(out.resolve("mapped/chr2.vcf"),REVERSED);
        records(out.resolve("unmapped/chr2.vcf"));
        statuses(out,"MAPPED","NO_HIT","MAPPED");
    }

    @Test void splitSampleOrderMustMatch() throws IOException {
        Path dir = directory();
        Files.writeString(dir.resolve("chr2.vcf"),HEADER.replace("S1\tS2","S2\tS1") + REVERSE + "\n");
        run(dir,2);
    }

    @Test void wrongChromosomeFailsAfterValidFile() throws IOException {
        Path dir = directory();
        Files.writeString(dir.resolve("chr2.vcf"),HEADER + FIRST + "\n");
        run(dir,2);
    }

    @Test void rejectDuplicateChromosomeEvenWithDifferentCompression() throws IOException {
        Path dir = directory();
        gzip(dir.resolve("chr1.vcf.gz"),HEADER + FIRST + "\n");
        run(dir,2);
    }

    @Test void extraVcfMustHaveARecognizedName() throws IOException {
        Path dir = directory();
        Files.writeString(dir.resolve("extra.vcf"),HEADER + REVERSE + "\n");
        run(dir,2);
    }

    @Test void invalidLateRecordsLeaveOnlyDiagnostics() throws IOException {
        for (String invalid : List.of(FIRST.replace("0/1","0/2"),FIRST.replace("0/1","-1/1"),
                FIRST + "\t0/0", FIRST.substring(0,FIRST.lastIndexOf('\t')),
                FIRST.replace("\tGT\t1/1\t0/1","\tGT:DP\t1/1:7\t0/1:8"))) {
            run(vcf(FIRST,GAP,invalid),2);
        }
    }

    @Test void requireVersionColumnHeaderAndUniqueSamples() throws IOException {
        for (String malformed : List.of(META,HEADER.substring(HEADER.indexOf('\n') + 1),
                HEADER.replace("VCFv4.2","VCFv3.3"),HEADER.replace("S2","S1"),
                HEADER.replace("#CHROM","#CONTIG"))) {
            run(Files.writeString(tmp.resolve("input.vcf"),malformed + FIRST + "\n"),2);
        }
        run(Files.writeString(tmp.resolve("input.vcf"),META + COLUMNS + "\n"
                + FIRST.substring(0,FIRST.indexOf("\t1/1")) + "\n"),2);
    }

    @Test void mitochondrialCheckCannotRescueOrChangeTheHistoricalProjection() throws IOException {
        Files.writeString(chain,"chain 100 chrM 16571 + 0 2 chrM 16569 + 1 3 1\n2\n");
        Files.writeString(target,">chrM\nACG"+"A".repeat(16566)+"\n");
        Files.writeString(index,"chrM\t16569\t6\t16569\t16570\n");
        String same = "chrM\t1\trs1\tA\tC"+GT;
        String mapped = "chrM\t2\trs2\tC\tA"+GT;
        String gap = "chrM\t3\trs3\tG\tC"+GT;
        Path out=run(vcf(same,mapped,gap),0);
        records(out.resolve("unmapped.vcf"),same,gap);
        records(out.resolve("mapped.vcf"),"chrM\t3\trs2\tG\tA"+GT);
        var checks = Files.readAllLines(out.resolve("mitochondrial.tsv"));
        assertEquals(4,checks.size());
        assertTrue(checks.get(1).endsWith("\tREF_EQUALS_ALT\tA\tMATCH"));
        assertTrue(checks.get(2).endsWith("\tMAPPED\tC\tMATCH"));
        assertTrue(checks.get(3).endsWith("\tNO_HIT\tG\tMATCH"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("16,571-base"));
        var summary = Files.readString(out.resolve("summary.tsv"));
        assertTrue(summary.contains("MITOCHONDRIAL_REJECTED\t2\n"));
        assertTrue(summary.contains("MITOCHONDRIAL_UNCHANGED_REF_MATCH\t3\n"));
        assertTrue(summary.contains("NON_MITOCHONDRIAL_REJECTED\t0\n"));
    }

    @Test void staleIndexAndWrongTargetAssemblyFail() throws IOException {
        Path input = vcf(FIRST);
        Files.writeString(index,INDEX.replace("\t6\t","\t7\t"));
        run(input,2);
        Files.writeString(target,">chr8\nacgtacgtacgtacgtacg\n");
        Files.writeString(index,"chr8\t19\t6\t19\t20\n");
        run(input,2);
    }

    @Test void hitOnMissingTargetContigFails() throws IOException {
        Files.writeString(target,Files.readString(target).replace("chr8","chr9"));
        Files.writeString(index,INDEX.replace("chr8","chr9"));
        run(vcf(FIRST),2);
    }

    @Test void missingInputAndMissingIndexAreSkipped() throws IOException {
        run(tmp.resolve("missing.vcf"),3);
        target = Files.writeString(tmp.resolve("unindexed.fa"),Files.readString(target));
        run(vcf(FIRST),3);
    }
}
