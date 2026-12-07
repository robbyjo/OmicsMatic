/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.FineStructurePosterior;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.io.StringReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class FineStructurePosteriorTest {
    @TempDir Path dir;

    private Path counts() throws IOException {
        return Files.writeString(dir.resolve("chunks.out"), "#Cfactor 0.25\nRecipient A B C\nA 0 12 9\nB 6 0 3\nC 3 1 0\n");
    }

    private static String chain(String... draws) {
        var xml = new StringBuilder("<outputFile><header><burnin>100</burnin><skip>10</skip></header>");
        for (String draw : draws) xml.append("<Iteration><Pop>").append(draw).append("</Pop></Iteration>");
        return xml.append("</outputFile>").toString();
    }

    private int run(String op, String destination, String... options) {
        var args = new ArrayList<>(List.of(op,"--out",dir.resolve(destination).toString()));
        args.addAll(List.of(options));
        try (var out = new PrintStream(new ByteArrayOutputStream())) {
            return FineStructureNativeCli.run(args.toArray(String[]::new),out,out);
        }
    }

    @Test void averagesSavedRecordsAndPreservesOptionalDisplayOrder() throws Exception {
        var counts = counts();
        var draws = Files.writeString(dir.resolve("draws.xml"), chain("(A,B)(C)","(C)(B,A)","(C,A)(B)"));
        var tree = Files.writeString(dir.resolve("tree.xml"), chain("(C)(B,A)"));
        assertEquals(0,run("coincidence","result","--counts",counts.toString(),"--mcmc",draws.toString(),
                "--order-state",tree.toString()));
        var rows = Files.readAllLines(dir.resolve("result/results.tsv"));
        assertEquals("coincidence\tC\tB\tA",rows.get(0));
        assertEquals("C\t1.0\t0.0\t" + (1.0/3), rows.get(1));
        assertEquals("A\t" + (1.0/3) + "\t" + (2.0/3) + "\t1.0",rows.get(3));
        assertTrue(Files.readString(dir.resolve("result/summary.json")).contains("\"saved_records\":3"));
        assertEquals(2,run("coincidence","result","--counts",counts.toString(),"--mcmc",draws.toString()));
    }

    @Test void computesOriginalX2AvailableDonorsIncludingSingleton() throws Exception {
        var counts = counts();
        var tree = Files.writeString(dir.resolve("tree.xml"),chain("(B,A)(C)"));
        assertEquals(0,run("copying-matrix","fit","--counts",counts.toString(),"--state",tree.toString()));
        assertEquals(List.of("relXmat\t0\t1","0\t0.6\t0.4","1\t0.5\t0.0"),
                Files.readAllLines(dir.resolve("fit/results.tsv")));
        assertEquals(List.of("group\tindividual","0\tB","0\tA","1\tC"),
                Files.readAllLines(dir.resolve("fit/groups.tsv")));
    }

    @Test void requiresExplicitMultiStateSelectionAndAcceptsRequestedRecord() throws Exception {
        var counts = counts();
        var states = Files.writeString(dir.resolve("chain.xml"), chain("(C)(A,B)","(A,B)(C)"));
        assertEquals(2,run("copying-matrix","ambiguous","--counts",counts.toString(),"--state",states.toString()));
        assertFalse(Files.exists(dir.resolve("ambiguous/results.tsv")));
        assertEquals(0,run("copying-matrix","selected","--counts",counts.toString(),"--state",states.toString(),"--record","2"));
        assertEquals("0\t0.6\t0.4",Files.readAllLines(dir.resolve("selected/results.tsv")).get(1));
        assertEquals(2,run("copying-matrix","outside","--counts",counts.toString(),"--state",states.toString(),"--record","3"));
    }

    @Test void dropsAllProductsForMalformedOrMissingInputs() throws Exception {
        var counts = counts();
        var broken = Files.writeString(dir.resolve("bad.xml"),chain("(A,B)(C)","(A,B)(A)"));
        assertEquals(2,run("coincidence","invalid","--counts",counts.toString(),"--mcmc",broken.toString()));
        assertFalse(Files.exists(dir.resolve("invalid/results.tsv")));
        assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.md")).contains("Repeated individual"));
        assertEquals(3,run("copying-matrix","missing","--counts",counts.toString(),"--state",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        for (String bad : List.of("(A)(B)","(A,B,C","(A,B)(x)","(A)(B)()","(A)(B)(C)trailing")) {
            assertThrows(IOException.class, () -> FineStructurePosterior.coincidence(new StringReader(chain(bad)),List.of("A","B","C")));
        }
        var unsafe = "<!DOCTYPE outputFile [<!ENTITY x SYSTEM 'file:/missing'>]>" + chain("(A,B)(C)");
        assertThrows(IOException.class, () -> FineStructurePosterior.coincidence(new StringReader(unsafe),List.of("A","B","C")));
    }

    @Test void rejectsMismatchedCountsAndTruncatedXml() throws Exception {
        var wrong = Files.writeString(dir.resolve("wrong.out"),"Recipient A B\nB 0 3\nA 2 0\n");
        var xml = Files.writeString(dir.resolve("in.xml"),chain("(B)(A)"));
        assertEquals(2,run("coincidence","wrong","--counts",wrong.toString(),"--mcmc",xml.toString()));
        assertFalse(Files.exists(dir.resolve("wrong/results.tsv")));
        assertThrows(IOException.class, () -> FineStructurePosterior.coincidence(
                new StringReader("<outputFile><Iteration><Pop>(A)</Pop>"),List.of("A")));
    }
}
