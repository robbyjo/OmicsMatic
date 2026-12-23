/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.FileTime;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BcfConcordanceTest {
    @TempDir Path tmp;

    private Path file(String name, String contents) throws IOException {
        return Files.writeString(tmp.resolve(name),contents);
    }

    @Test void standaloneCommandHonorsNoLoggingAndReportsMissingTool() throws IOException {
        Path dir=tmp.resolve("standalone");
        var messages=new ByteArrayOutputStream();
        try (var printer=new PrintStream(messages)) {
            int code=JLinAlgCli.run(new String[]{"bcftools-study","--method","stats","--version","1.9",
                    "--inputs","pairs.tsv","--reference","ref.fa","--executable",tmp.resolve("absent").toString(),
                    "--out",dir.toString(),"--no-config","--no-log"},printer,printer);
            assertEquals(3,code,messages::toString);
            assertTrue(messages.toString().contains("SKIP3"));
        }
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("--executable"));
    }

    @Test void allSamplesRequiresIdenticalNonemptyMembership() throws IOException {
        var names=new LinkedHashSet<>(List.of("first","second"));
        var reversed=new LinkedHashSet<>(List.of("second","first"));
        assertEquals(names,BcfConcordance.select("-",names,reversed));
        for (Set<String> other:List.of(Set.of("first"),Set.of("first","third"),Set.of("first","second","third")))
            assertThrows(IOException.class,()->BcfConcordance.select("-",names,other));
        assertThrows(IOException.class,()->BcfConcordance.select("-",Set.of(),Set.of()));
    }

    @Test void aSpecificSampleMustBePresentInBothHeaders() throws IOException {
        var a=Set.of("a","both.1");
        var b=Set.of("b","both.1");
        assertEquals(Set.of("both.1"),BcfConcordance.select("both.1",a,b));
        for (String id:List.of("a","b","missing","Both.1"))
            assertThrows(IOException.class,()->BcfConcordance.select(id,a,b),id);
    }

    @Test void aSampleSelectorCannotBeAnExpressionEvenWhenPresentLiterally() {
        for (String id:List.of(""," ","a,b","^a","first second","a\tb"))
            assertThrows(IOException.class,()->BcfConcordance.select(id,Set.of(id),Set.of(id)),id);
    }

    @Test void fastaIndexKeepsContigSpellingsAndLengths() throws IOException {
        Path fai=file("reference.fa.fai","chr1\t10\t6\t10\t11\nchrX\t25\t23\t10\t11\n");
        assertEquals(Map.of("chr1",10L,"chrX",25L),BcfConcordance.dictionary(fai));
    }

    @Test void fastaIndexRejectsDuplicateNamesAndMalformedLengthsOrRows() throws IOException {
        String row="1\t10\t3\t10\t11\n";
        for (String text:List.of(row+"1\t20\t17\t10\t11\n","1\t0\t3\t10\t11\n","1\t-1\t3\t10\t11\n",
                "1\t1.5\t3\t10\t11\n","1\t10\t3\t10\n","1\t10\t3\t10\t11\t12\n")) {
            Path fai=file("reference.fa.fai",text);
            assertThrows(IOException.class,()->BcfConcordance.dictionary(fai),text);
        }
    }

    private static final Map<String,Long> CONTIGS=Map.of("1",10L,"2",20L,"3",30L);
    private static final Set<String> PAIRS=Set.of("1","2");

    @Test void targetsAllowAdjacentIntervalsAndBothReferenceBoundaries() throws IOException {
        Path bed=file("sites.bed","1\t0\t1\n1\t1\t10\n2\t19\t20\n");
        BcfConcordance.targets(bed,CONTIGS,PAIRS);
    }

    @Test void targetsRequireThreeColumnsOfValidHalfOpenCoordinates() throws IOException {
        for (String row:List.of("chrom\tstart\tend","1\t0","1\t0\t2\tsite","1\t-1\t3","1\t1\t1","1\t4\t3",
                "1\t9\t11","1\t0.5\t3","1\t0\t2e0","1\t\t1","1\t0\t9223372036854775808")) {
            Path bed=file("sites.bed",row+"\n2\t0\t1\n");
            assertThrows(IOException.class,()->BcfConcordance.targets(bed,CONTIGS,PAIRS),row);
        }
    }

    @Test void targetsRequireOneSortedNonoverlappingBlockPerChromosome() throws IOException {
        for (String data:List.of("1\t0\t3\n1\t2\t4\n2\t0\t1\n","1\t7\t9\n1\t0\t2\n2\t0\t1\n",
                "1\t0\t2\n2\t0\t1\n1\t4\t6\n")) {
            Path bed=file("sites.bed",data);
            assertThrows(IOException.class,()->BcfConcordance.targets(bed,CONTIGS,PAIRS),data);
        }
    }

    @Test void targetsMustCoverExactlyTheManifestChromosomes() throws IOException {
        for (String data:List.of("","1\t0\t1\n","1\t0\t1\n2\t0\t1\n3\t0\t1\n","1\t0\t1\nchr2\t0\t1\n")) {
            Path bed=file("sites.bed",data);
            assertThrows(IOException.class,()->BcfConcordance.targets(bed,CONTIGS,PAIRS),data);
        }
    }

    private static String stats(String records,String snps,String indels) {
        return "SN\t2\tnumber of records:\t"+records+"\nSN\t2\tnumber of SNPs:\t"+snps
                +"\nSN\t2\tnumber of indels:\t"+indels+"\n";
    }

    @Test void sharedCountsOnlySetTwoAndAllowsMixedVariantClasses() throws IOException {
        String unrelated=stats("40","30","10").replace("\t2\t","\t0\t")
                +stats("9","8","1").replace("\t2\t","\t1\t");
        String data="# SN\n"+unrelated+"SN\t2\tnumber of samples:\t12\n"+stats("3","3","1");
        assertEquals(3L,BcfConcordance.shared(file("both.stats",data)));
        assertEquals(0L,BcfConcordance.shared(file("empty.stats",stats("0","0","0"))));
    }

    @Test void sharedRequiresExactlyOneOfEachCount() throws IOException {
        String data=stats("4","3","1");
        for (String row:data.lines().toList()) {
            String missing=data.replace(row+"\n",row.replace("\t2\t","\t1\t")+"\n");
            for (String bad:List.of(missing,data+row+"\n")) {
                Path report=file("pair.stats",bad);
                assertThrows(IOException.class,()->BcfConcordance.shared(report),bad);
            }
        }
    }

    @Test void sharedRejectsImpossibleOrNonintegerCounts() throws IOException {
        for (String data:List.of(stats("2","3","0"),stats("2","0","3"),stats("-1","0","0"),
                stats("4","-1","1"),stats("4","1","-1"),stats("4","1.5","1"),stats("4","1","NA"),
                stats("9223372036854775808","0","0"))) {
            Path report=file("pair.stats",data);
            assertThrows(IOException.class,()->BcfConcordance.shared(report),data);
        }
    }

    @Test void sidecarSelectionAcceptsSingleMatchingIndexesIncludingEqualTimestamps() throws IOException {
        for (String entry:List.of("a.vcf.gz.tbi","b.vcf.gz.csi","c.bcf.csi")) {
            Path source=file(entry.substring(0,entry.lastIndexOf('.')),"data");
            Path index=file(entry,"index");
            Files.setLastModifiedTime(index,Files.getLastModifiedTime(source));
            assertEquals(index.toRealPath(),BcfConcordance.index(source).toRealPath());
        }
    }

    @Test void absentSidecarSkipsAndTabixDoesNotIndexBcf() throws IOException {
        Path vcf=file("a.vcf.gz","data");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->BcfConcordance.index(vcf));
        Path bcf=file("a.bcf","data");
        file("a.bcf.tbi","index");
        assertThrows(IOException.class,()->BcfConcordance.index(bcf));
    }

    @Test void ambiguousOrStaleIndexesAreRejected() throws IOException {
        Path vcf=file("a.vcf.gz","data");
        file("a.vcf.gz.tbi","index");
        file("a.vcf.gz.csi","index");
        assertThrows(IOException.class,()->BcfConcordance.index(vcf));
        Path bcf=file("b.bcf","data");
        Path stale=file("b.bcf.csi","index");
        Files.setLastModifiedTime(stale,FileTime.fromMillis(Files.getLastModifiedTime(bcf).toMillis()-60000));
        assertThrows(IOException.class,()->BcfConcordance.index(bcf));
    }

    private int run(Path out,String version,PrintStream log) throws IOException {
        Path pairs=file("pairs.tsv","chromosome\tfirst\tsecond\tsample\n1\tleft.vcf.gz\tright.vcf.gz\t-\n");
        Path reference=file("reference.fa",">1\nACGT\n");
        file("reference.fa.fai","1\t4\t3\t4\t5\n");
        return BcfStudyCli.run(new String[]{"--method","stats","--version",version,
                "--inputs",pairs.toString(),"--reference",reference.toString(),"--out",out.toString(),
                "--executable",tmp.resolve("absent-bcftools").toString()},log,log);
    }

    @Test void missingExecutableSkipsWithActionAndNoResultFiles() throws IOException {
        Path dir=tmp.resolve("comparison");
        var messages=new ByteArrayOutputStream();
        try (var log=new PrintStream(messages)) {
            assertEquals(3,run(dir,"1.9",log),messages::toString);
        }
        String warnings=Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("SKIP3"),warnings);
        assertTrue(warnings.toLowerCase(Locale.ROOT).contains("bcftools"),warnings);
        assertTrue(messages.toString().contains("SKIP3"),messages::toString);
        String status=Files.readString(dir.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(status.contains("\"exit_code\":3"),status);
        try (var files=Files.walk(dir)) {
            assertTrue(files.noneMatch(p->p.toString().endsWith(".tsv") || p.toString().endsWith(".stats")));
        }
    }

    @Test void anotherSupportedReleaseCannotStandInForTheStudyVersion() throws IOException {
        var messages=new ByteArrayOutputStream();
        try (var log=new PrintStream(messages)) {
            assertEquals(2,run(tmp.resolve("comparison"),"1.21",log),messages::toString);
        }
    }

    @Test void existingOutputIsPreservedEvenWhenTheRuntimeIsMissing() throws IOException {
        Path dir=Files.createDirectory(tmp.resolve("comparison"));
        Path original=Files.writeString(dir.resolve("WARNINGS.md"),"Keep this file");
        var messages=new ByteArrayOutputStream();
        try (var log=new PrintStream(messages)) {
            assertEquals(2,run(dir,"1.9",log),messages::toString);
        }
        assertEquals("Keep this file",Files.readString(original));
        try (var files=Files.list(dir)) {
            assertEquals(List.of(original),files.toList());
        }
    }
}
