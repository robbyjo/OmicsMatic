/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.junit.jupiter.api.Assertions.*;

class OmicsCatalogMethodsTest {
    @TempDir Path tmp;
    private int sequence;

    private Path search(int expected, String... filters) throws IOException {
        Path target = tmp.resolve("result-" + sequence++);
        var args = new ArrayList<>(List.of("search", "--out", target.toString()));
        args.addAll(List.of(filters));
        var log = new ByteArrayOutputStream();
        try (var out = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = OmicsCatalogCli.run(args.toArray(String[]::new), out, out);
            assertEquals(expected, code, () -> args + "\n" + log.toString(StandardCharsets.UTF_8));
        }
        return target;
    }

    private static List<String> column(Path dir, String table, String name) throws IOException {
        var lines = Files.readAllLines(dir.resolve(table + ".tsv"));
        var header = Arrays.asList(lines.get(0).split("\t", -1));
        if (table.equals("methods")) {
            assertEquals("observation_row", header.get(0));
            assertTrue(header.containsAll(List.of("paper_id", "tool_id", "method", "command", "limits")));
        }
        int index = header.indexOf(name);
        assertTrue(index >= 0, table + " needs column " + name);
        return lines.stream().skip(1).map(line -> line.split("\t", -1)[index]).toList();
    }

    private static List<String> methods(Path dir, String row, String paper, String id) throws IOException {
        assertEquals(List.of(row), column(dir, "observations", "observation_row"));
        assertEquals(List.of(paper), column(dir, "observations", "paper_id"));
        assertEquals(List.of(id), column(dir, "tools", "tool_id"));
        var names = column(dir, "methods", "method");
        assertFalse(names.isEmpty());
        assertEquals(names.size(), new HashSet<>(names).size(), "Duplicate method on one observation");
        assertEquals(Collections.nCopies(names.size(), row), column(dir, "methods", "observation_row"));
        assertEquals(Collections.nCopies(names.size(), paper), column(dir, "methods", "paper_id"));
        assertEquals(Collections.nCopies(names.size(), id), column(dir, "methods", "tool_id"));
        return names;
    }

    private static void noMatches(Path dir) throws IOException {
        assertTrue(column(dir, "observations", "observation_row").isEmpty());
        assertTrue(column(dir, "tools", "tool_id").isEmpty());
        assertTrue(column(dir, "methods", "method").isEmpty());
    }

    @Test void partialSearchReturnsAllMethodsOnOneIntogenObservation() throws IOException {
        Path result = search(0, "--snapshot", "20261225-r16", "--paper", "P042", "--search", "DrIvEf");
        var names = methods(result, "506", "P042", "intogen");
        assertTrue(names.containsAll(List.of("dNdSCV", "OncodriveFML", "OncodriveCLUSTL",
                "cBaSE", "MutPanning", "HotMaps3D", "smRegions")), names.toString());
        assertTrue(names.size() > 7, "The component names are only part of the reviewed methods");
    }

    @Test void exactMethodNarrowsTheExportAndKeepsTheParentRelease() throws IOException {
        Path result = search(0, "--id", "intogen", "--release", "2023", "--method", "oNcoDRIVEfml");
        assertEquals(List.of("OncodriveFML"), methods(result, "506", "P042", "intogen"));
        noMatches(search(0, "--id", "intogen", "--method", "Oncodrive"));
    }

    @Test void intogenLookupDoesNotInheritMethodsFromAnotherPaper() throws IOException {
        Path lookup = search(0, "--paper", "P169", "--id", "intogen");
        assertFalse(column(lookup, "observations", "observation_row").isEmpty());
        assertTrue(column(lookup, "methods", "method").isEmpty());
        noMatches(search(0, "--paper", "P169", "--id", "intogen", "--method", "OncodriveFML"));
    }

    @ParameterizedTest
    @CsvSource({"--id,oncodrivefml", "--tool,OncodriveFML"})
    void componentsAreNotToolLabels(String flag, String value) throws IOException {
        noMatches(search(0, "--paper", "P042", flag, value));
    }

    @Test void clusterProfilerGseaMatchesTheReviewedP032Observation() throws IOException {
        Path result = search(0, "--paper", "P032", "--id", "clusterprofiler", "--method", "GSEA");
        assertEquals(List.of("GSEA"), methods(result, "391", "P032", "clusterprofiler"));
    }

    @Test void clusterProfilerGseaFiltersOnItsOwnReleaseOnly() throws IOException {
        Path result = search(0, "--id", "clusterprofiler", "--method", "GSEA", "--release", "4.10.1");
        assertEquals(List.of("GSEA"), methods(result, "391", "P032", "clusterprofiler"));
        noMatches(search(0, "--id", "clusterprofiler", "--method", "GSEA", "--release", "7.5.1"));
    }

    @ParameterizedTest
    @CsvSource({"aBf,4332,coloc.abf", "coloc.abf,4332,coloc.abf",
            "SuSiE,4333,coloc.susie", "COLOC.SUSIE,4333,coloc.susie"})
    void colocAliasesAndFullNamesSelectDistinctObservations(String query, String row, String name)
            throws IOException {
        Path result = search(0, "--paper", "R053", "--id", "coloc", "--method", query);
        assertEquals(List.of(name), methods(result, row, "R053", "coloc"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"20261215", "20261225-r15"})
    void olderSnapshotsRejectMethodFilters(String snapshot) throws IOException {
        search(2, "--snapshot", snapshot, "--method", "GSEA");
    }

    @Test void externalCatalogRejectsMethodFilterBeforeReadingFiles() throws IOException {
        search(2, "--catalog", tmp.toString(), "--method", "GSEA");
    }

    @Test void acrossPapersTheSameMethodDoesNotImplyTheSameVersion() throws IOException {
        Path gsea = search(0, "--method", "GSEA");
        assertEquals(10, column(gsea, "methods", "method").size());
        assertTrue(column(gsea, "methods", "reported_version").containsAll(List.of("4.10.1","4.3.3","")));
        Path both = search(0, "--paper", "P018", "--id", "clusterprofiler");
        assertEquals(List.of("4.10.0","4.10.0","4.12.6"), column(both, "methods", "reported_version"));
        assertEquals(List.of("202"), column(both, "observations", "observation_row"));
    }

    @Test void doNotCorrectAnAmbiguousFunctionNameOrPromoteItToAnImplementation() throws IOException {
        var dir = search(0, "--paper", "P182", "--method", "enrichr");
        assertEquals(List.of("unresolved"), column(dir, "methods", "kind"));
        assertEquals(List.of("SKIP"), column(dir, "methods", "command"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("enrichr"));
        noMatches(search(0, "--paper", "P182", "--method", "enricher"));
    }
}
