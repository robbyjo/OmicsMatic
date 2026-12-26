/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenMutPanningFilterTest {
    @TempDir Path root;
    private Path raw, mask, reference, products;
    private final List<String> warnings = new ArrayList<>();
    private static final String HEADER = "Name\tTargetSize\tTargetSizeSyn\tCount\tCountSyn\tSignificanceSyn\tFDRSyn\tSignificance\tFDR\n";
    private static final String OUT = "Name\tTargetSize\tTargetSizeSyn\tCount\tCountSyn\tSignificance\tFDR\n";

    @BeforeEach void fixture() throws IOException {
        products = Files.createDirectory(root.resolve("out"));
        reference = Files.createDirectory(root.resolve("SignificanceFilter"));
        Files.writeString(reference.resolve("ApprovedSymbols.txt"),
                "Gene\tID\tName\tPrevious\tAliases\n"
                + "A\t1\talpha\tOldA, Shared\tAliasA\n"
                + "B\t2\tbeta\tOldB\tAliasB, A, Shared\n"
                + "C\t3\tgamma\t\tAliasC\n");
        Files.writeString(reference.resolve("BlackList.txt"), "AliasA\tdesc\nAliasC\n");
        Files.writeString(reference.resolve("census.csv"), "Symbol,Name\nOldA,alpha\n");
        raw = Files.writeString(root.resolve("raw"), HEADER + row("OldA", 4, ".1", ".3"));
        mask = Files.writeString(root.resolve("mask"), "A\t1\t120\t0\n");
    }

    private static String row(String gene, int count, String syn, String q) {
        return gene + "\t1.25e2\t50\t" + count + "\t2\t0.02\t" + syn + "\t0.01\t" + q + "\n";
    }

    private Map<String,Object> run() throws IOException {
        return IntogenMutPanningFilter.run(raw, mask, reference, products, warnings);
    }

    private void rejects(String message) throws IOException {
        IOException e = assertThrows(IOException.class, this::run);
        assertTrue(e.getMessage().contains(message), e::getMessage);
        try (var files = Files.list(products)) { assertEquals(0, files.count()); }
    }

    @Test void resolvesAliasesAndRescuesAfterAllThreeFilters() throws IOException {
        Files.writeString(raw, row("C", 1, ".8", ".16") + row("Shared", 3, ".25", ".13")
                + row("Unknown", 3, ".24999", ".1"), StandardOpenOption.APPEND);
        var summary = run();
        assertEquals(4, summary.get("raw_rows"));
        assertEquals(2, summary.get("passed"));
        assertEquals(2, summary.get("removed"));
        assertEquals(2, summary.get("renamed"));
        assertEquals(2, summary.get("synonymous"));
        assertEquals(2, summary.get("blacklisted"));
        assertEquals(1, summary.get("masked"));
        assertEquals(1, summary.get("rescued"));
        assertTrue(warnings.isEmpty());
        assertEquals(OUT + "B\t125.0\t50.0\t3\t2\t0.01\t0.13\nA\t125.0\t50.0\t4\t2\t0.01\t0.3\n",
                Files.readString(products.resolve("mutpanning.tsv")));
        assertEquals(List.of("OldA\tA\ttrue\ttrue\ttrue\ttrue\tRESCUED", "C\tC\tfalse\tfalse\ttrue\tfalse\tREMOVED",
                "Shared\tB\tfalse\tfalse\tfalse\tfalse\tPASS", "Unknown\tUnknown\ttrue\tfalse\tfalse\tfalse\tREMOVED"),
                Files.readAllLines(products.resolve("filter-audit.tsv")).subList(1, 5));
    }

    @Test void masksOnlyFirstOccurrenceEvenForRepeatedPositions() throws IOException {
        Files.writeString(raw, HEADER + row("OldB", 8, ".7", ".2") + row("B", 6, ".8", ".5"));
        Files.writeString(mask, "AliasB\tX\t100\t1\nB\tX\t101\t2\n");
        var summary = run();
        assertEquals(1, summary.get("duplicate_symbols"));
        assertEquals(1, summary.get("masked"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("repeated")));
        assertEquals(OUT + "B\t125.0\t50.0\t6\t2\t0.01\t0.5\n", Files.readString(products.resolve("mutpanning.tsv")));
    }

    @Test void keepsUnknownSymbolsAndSortsTiesByCountThenInputOrder() throws IOException {
        Files.writeString(mask, "");
        Files.writeString(raw, HEADER + row("Z", 2, ".4", "0") + row("Y", 5, ".7", "0")
                + row("X", 5, "1", "-0.0") + row("W", 9, ".3", "1"));
        run();
        assertTrue(warnings.stream().anyMatch(w -> w.contains("empty")));
        assertEquals(List.of("Name", "Y", "X", "Z", "W"), Files.readAllLines(products.resolve("mutpanning.tsv"))
                .stream().map(s -> s.split("\t")[0]).toList());
    }

    @Test void acceptsReorderedColumnsAndFlagsNoPassingRows() throws IOException {
        Files.writeString(raw, "Extra\t" + HEADER.replace("Name\tTargetSize\t", "TargetSize\tName\t")
                + "x\t" + row("B", 4, ".6", ".2").replace("B\t1.25e2", "1.25e2\tB"));
        Files.writeString(mask, "B\n");
        assertEquals(0, run().get("passed"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("header-only")));
        assertEquals(OUT, Files.readString(products.resolve("mutpanning.tsv")));
    }

    @Test void requiresMatchingExplicitMask() throws IOException {
        Files.delete(mask);
        rejects("regular");
        Files.writeString(mask, "NoSuchGene\n");
        rejects("absent");
        Files.writeString(mask, "A\tX\t0\t2\n");
        rejects("mask");
        Files.writeString(mask, "A\tX\t123\t-1\n");
        rejects("alternate");
    }

    @Test void rejectsInvalidNumbersInAllColumnsEvenForRescuedGenes() throws IOException {
        String[] labels = HEADER.strip().split("\t");
        for (int i = 1; i < labels.length; i++) {
            String[] fields = row("OldA", 3, ".5", ".3").strip().split("\t");
            fields[i] = switch (i) {
                case 1 -> "1e999";
                case 2, 3 -> "-1";
                case 4 -> "1.5";
                case 5 -> "NaN";
                default -> "1.01";
            };
            Files.writeString(raw, HEADER + String.join("\t", fields) + "\n");
            rejects(labels[i]);
        }
    }

    @Test void failsBeforeWritingOnMalformedTables() throws IOException {
        Files.writeString(raw, HEADER);
        rejects("Empty");
        Files.writeString(raw, HEADER + "A\t1\n");
        rejects("Ragged");
        Files.writeString(raw, "FDR\t" + HEADER);
        rejects("FDR");
        Files.writeString(raw, HEADER.replace("FDRSyn", "Unexpected"));
        rejects("FDRSyn");
        Files.writeString(reference.resolve("ApprovedSymbols.txt"), "Gene\nA\n");
        rejects("five");
    }
}
