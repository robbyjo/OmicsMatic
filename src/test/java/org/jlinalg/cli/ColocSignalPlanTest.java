/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ColocSignalPlanTest {
    @TempDir Path dir;
    private static final String TRAITS = "trait\ttype\tn\tsdY\ts\tstats\tld\n";
    private static final String PAIRS = "comparison\tgroup\ttrait1\ttrait2\n";
    private static final String A = "a\tquant\t3\t1.5e-1\tNA\tx.tsv\tNA\n";
    private static final String B = "b\tcc\t600\tNA\t.25\tb.tsv\tNA\n";
    private static final String AB = "ab\tgene:1\ta\tb\n";

    private List<ColocSignalPlan.Job> read(String traits, String pairs, String method) throws IOException {
        return ColocSignalPlan.read(Files.writeString(dir.resolve("traits.tsv"), TRAITS + traits),
                Files.writeString(dir.resolve("pairs.tsv"), PAIRS + pairs), method);
    }

    @Test void abfKeepsCaseOrderAndRepeatedPairsAcrossGroups() throws IOException {
        var jobs = read(A + B + "A\tquant\t400\t1\tNA\tother\tNA\n",
                "2.c\tgene:1\tb\tA\n" + AB + "ab_2\tgene-2\tb\ta\n", "abf");
        assertEquals(List.of("2.c","ab","ab_2"), jobs.stream().map(ColocSignalPlan.Job::comparison).toList());
        assertEquals("A", jobs.get(0).second().id());
        var left = new ColocSignalPlan.Trait("a","quant",3,.15,Double.NaN,dir.resolve("x.tsv"),null);
        var right = new ColocSignalPlan.Trait("b","cc",600,Double.NaN,.25,dir.resolve("b.tsv"),null);
        assertEquals(new ColocSignalPlan.Job("ab","gene:1",left,right), jobs.get(1));
        assertEquals(new ColocSignalPlan.Job("ab_2","gene-2",right,left), jobs.get(2));
    }

    @Test void susieResolvesMissingInputsFromTraitsDirectoryWithoutOpeningThem() throws IOException {
        var data = Files.createDirectory(dir.resolve("data"));
        var traits = Files.writeString(data.resolve("traits.tsv"), TRAITS
                + "a\tquant\t5\t2\tNA\t./missing/../α stats.tsv\t../a.ld\n"
                + "b\tcc\t6\tNA\t0.3\t" + dir.resolve("b.tsv") + "\tb.ld\n");
        var pairs = Files.writeString(dir.resolve("pairs.tsv"), PAIRS + AB);
        var job = ColocSignalPlan.read(traits,pairs,"susie").get(0);
        assertEquals(data.resolve("α stats.tsv"),job.first().stats());
        assertEquals(dir.resolve("a.ld"),job.first().ld());
        assertEquals(dir.resolve("b.tsv"),job.second().stats());
        assertEquals(data.resolve("b.ld"),job.second().ld());
    }

    @Test void methodAndFileFieldsAreExplicit() {
        assertThrows(IOException.class, () -> read(A + B, AB, "other"));
        assertThrows(IOException.class, () -> read(A + B, AB, "susie"));
        assertThrows(IOException.class, () -> read(A.replace("x.tsv\tNA","x.tsv\tx.ld") + B, AB, "abf"));
        for (String path : List.of("NA",""," x.tsv","x.tsv ","a\u000Bb","a\u007Fb"))
            assertThrows(IOException.class, () -> read(A.replace("x.tsv",path) + B, AB, "abf"), path);
        assertThrows(IOException.class, () -> read(A + B.replace("b.tsv","sub/../x.tsv"), AB, "abf"));
    }

    @Test void rejectsInvalidTraitFieldsEvenInUnusedRows() {
        for (String field : List.of("n", "0", "2", "2147483648", "4.5", " 3", "-5", "3e1"))
            assertThrows(IOException.class, () -> read(A.replace("\t3\t","\t" + field + "\t") + B, AB, "abf"), field);
        for (String field : List.of("NA", "NaN", "Infinity", "-1", "0", "1e309", "1e-400", "1.0d", "0x1p-2", ""))
            assertThrows(IOException.class, () -> read(A.replace("1.5e-1",field) + B, AB, "abf"), field);
        for (String field : List.of("0", "1", "2", "-.2", "NaN", "NA", ""))
            assertThrows(IOException.class, () -> read(A + B.replace(".25",field), AB, "abf"), field);
        assertThrows(IOException.class, () -> read(A.replace("\tNA\t","\t0.2\t") + B, AB, "abf"));
        assertThrows(IOException.class, () -> read(A + B.replace("\tNA\t","\t1\t"), AB, "abf"));
        assertThrows(IOException.class, () -> read(A + B + "unused\tother\t99\tNA\tNA\tz\tNA\n", AB, "abf"));
    }

    @Test void rejectsRepeatedUnknownAndInvalidIdentities() {
        assertThrows(IOException.class, () -> read(A + B + A, AB, "abf"));
        assertThrows(IOException.class, () -> read(A, AB, "abf"));
        for (String bad : List.of("c\tg\ta\ta\n", "c\tg\ta\tunknown\n", "c\tg\tA\tb\n",
                "ab\tother\ta\tb\n", "c\tgene:1\tb\ta\n", "c\tgene:1\ta\tb\n"))
            assertThrows(IOException.class, () -> read(A + B, AB + bad, "abf"), bad);
        for (String id : List.of("", "_bad", "a b", "bad/", "a".repeat(129))) {
            assertThrows(IOException.class, () -> read(id + A.substring(1) + B, AB, "abf"), id);
            assertThrows(IOException.class, () -> read(A + B, AB.replace("ab",id), "abf"), id);
            assertThrows(IOException.class, () -> read(A + B, AB.replace("gene:1",id), "abf"), id);
        }
    }

    @Test void requiresExactHeadersWidthsAndNonemptyPlans() throws IOException {
        var traits = Files.writeString(dir.resolve("bad-traits"), TRAITS.replace("sdY","sdy") + A + B);
        var pairs = Files.writeString(dir.resolve("bad-pairs"), PAIRS.replace("trait1","trait") + AB);
        assertThrows(IOException.class, () -> ColocSignalPlan.read(traits, pairs, "abf"));
        Files.writeString(traits, TRAITS + A + B);
        assertThrows(IOException.class, () -> ColocSignalPlan.read(traits, pairs, "abf"));
        for (String bad : List.of("", "\n", "x\tg\ta\n", "x\tg\ta\tb\t\n", AB + "\n"))
            assertThrows(IOException.class, () -> read(A + B,bad,"abf"), bad);
        assertThrows(IOException.class, () -> read(A + B + "\n",AB,"abf"));
        assertThrows(IOException.class, () -> read(A + B.stripTrailing() + "\t\n",AB,"abf"));
    }

    @Test void distinguishesMissingPlanFilesFromMalformedUtf8() throws IOException {
        var traits = dir.resolve("traits.tsv");
        var pairs = dir.resolve("pairs.tsv");
        assertThrows(NoSuchFileException.class, () -> ColocSignalPlan.read(traits,pairs,"abf"));
        Files.writeString(traits, TRAITS + A + B);
        assertThrows(NoSuchFileException.class, () -> ColocSignalPlan.read(traits,pairs,"abf"));
        Files.write(pairs,new byte[]{(byte)0xC3,0x28});
        assertThrows(java.nio.charset.MalformedInputException.class, () -> ColocSignalPlan.read(traits,pairs,"abf"));
    }
}
