/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.cli.ClusterProfiler410Input.Gene;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

/** Offline input and admission checks. No R executable is needed. */
class ClusterProfiler410Test {
    @TempDir Path root;

    private static final String RANK = "gene\tstatistic\n";
    private static final String SETS = "term\tgene\n";
    private static final String STUDY = "KO,cell_type,stimulation,gene_name,log2FoldChange\n";

    private Path file(String content) throws IOException {
        return Files.writeString(Files.createTempFile(root, "table", ".txt"), content);
    }

    private Path gzip(String content) throws IOException {
        Path path = Files.createTempFile(root, "compressed", ".data");
        try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write(content.getBytes(StandardCharsets.UTF_8));
        }
        return path;
    }

    @Test void directRanksAndMembershipRowsRetainDuplicatesButSetsAreUnique() throws IOException {
        Path ranking = gzip("\ufeff" + RANK + "B\t3e0\nA\t3\nB\t-.5\nC\t-1\n");
        Path terms = file(SETS + "Z\tB\nZ\tB\nY\tB\nZ\tA\nZ\tB\n");
        var warnings = new ArrayList<String>();
        var data = ClusterProfiler410Input.prepare(
                Map.of("ranking", ranking.toString(), "memberships", terms.toString()), root, warnings);
        assertEquals(List.of("ranked"), List.copyOf(data.rankings().keySet()));
        assertEquals(List.of(new Gene("B", 3), new Gene("A", 3), new Gene("B", -.5), new Gene("C", -1)),
                data.rankings().get("ranked"));
        assertEquals(List.of("Z", "Y"), List.copyOf(data.sets().keySet()));
        assertEquals(List.of("B", "A"), data.sets().get("Z"));
        assertEquals(List.of("B"), data.sets().get("Y"));
        assertEquals(RANK + "B\t3.0\nA\t3.0\nB\t-0.5\nC\t-1.0\n", Files.readString(root.resolve("ranked.tsv")));
        assertEquals(-1L, Files.mismatch(terms, root.resolve("memberships.tsv")));
        var audit = Files.readAllLines(root.resolve("inputs.tsv"));
        assertTrue(audit.contains("ranked\t4\t3\t1\t0\t2"));
        assertTrue(audit.contains("memberships\t5\t3\t2\tNA\tNA"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("duplicate ranked")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("tied statistics")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("2 repeated term/gene")));
    }

    @Test void script10SelectsOnlyTeffAndSortsEachConditionStablyWithoutFilteringByPadj() throws IOException {
        Path study = gzip("\ufeff\"\",KO,cell_type,stimulation,gene_name,log2FoldChange,padj,other\n"
                + "1,MED12,Teff,Stimulated,B,-0,0.2,x\n"
                + "2,MED12,Treg,Resting,C,not-used,0.1,x\n"
                + "3,other,Teff,Resting,E,not-used,0.1,x\n"
                + "4,MED12,Teff,Resting,X,-3,0.01,\"x,y\"\n"
                + "5,MED12,Teff,Resting,X,2,0.9,x\n"
                + "6,MED12,Teff,Resting,A,2,NA,x\n"
                + "7,MED12,Teff,Resting,Y,NA,0.5,x\n"
                + "8,MED12,Teff,Stimulated,A,0,1,x\n"
                + "9,MED12,Teff,Stimulated,Z,,0.8,x\n"
                + "10,MED12,Teff,Stimulated,Z,NaN,0.8,x\n"
                + "11,MED12,Teff,Stimulated,É,1.25,1,x\n"
                + "12,MED12,Teff,Other,Y,not-used,0.3,x\n");
        Path terms = gzip("extra\tgene_symbol\tgs_name\n1\tX\tZ\n2\tÉ\tY\n3\tB\tZ\n");
        var warnings = new ArrayList<String>();
        var data = ClusterProfiler410Input.prepare(
                Map.of("p032", study.toString(), "memberships", terms.toString()), root, warnings);
        assertEquals(List.of("Resting", "Stimulated"), List.copyOf(data.rankings().keySet()));
        assertEquals(RANK + "X\t2.0\nA\t2.0\nX\t-3.0\n", Files.readString(root.resolve("Resting.tsv")));
        assertEquals(RANK + "É\t1.25\nB\t-0.0\nA\t0.0\n", Files.readString(root.resolve("Stimulated.tsv")));
        assertFalse(Files.exists(root.resolve("ranked.tsv")));
        assertEquals(SETS + "Z\tX\nY\tÉ\nZ\tB\n", Files.readString(root.resolve("memberships.tsv")));
        var audit = Files.readAllLines(root.resolve("inputs.tsv"));
        assertTrue(audit.contains("Resting\t3\t2\t1\t1\t2"));
        assertTrue(audit.contains("Stimulated\t3\t3\t0\t2\t2"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Resting omitted 1")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Stimulated omitted 2")));
    }

    @Test void nativeMsigdbrDescriptionsUseEscapedTsvAndMayStartWithLiteralQuotes() throws IOException {
        Path terms = file("gs_cat\tgs_subcat\tgs_name\tgene_symbol\tentrez_gene\tensembl_gene"
                + "\thuman_gene_symbol\thuman_entrez_gene\thuman_ensembl_gene\tgs_id\tgs_pmid\tgs_geoid"
                + "\tgs_exact_source\tgs_url\tgs_description\n"
                + "C\t\tSET\tB\t1\tE1\tB\t1\tE1\tID1\t\\N\t\\N\t\\N\t\\N\t\"example\" description\n"
                + "C\t\tSET\tA\t2\tE2\tA\t2\tE2\tID1\t\\N\t\\N\t\\N\t\\N\twith\\ttab\n");
        var data = ClusterProfiler410Input.prepare(Map.of("memberships", terms.toString(),
                "ranking", file(RANK + "A\t1\nB\t0\n").toString()), root, new ArrayList<>());
        assertEquals(List.of("B", "A"), data.sets().get("SET"));
        assertEquals(SETS + "SET\tB\nSET\tA\n", Files.readString(root.resolve("memberships.tsv")));
    }

    private void reject(Map<String,String> options, String description) throws IOException {
        Path dir = Files.createTempDirectory(root, "invalid");
        assertThrows(IOException.class, () -> ClusterProfiler410Input.prepare(options, dir, new ArrayList<>()),
                description);
        assertFalse(Files.exists(dir.resolve("inputs.tsv")), description);
    }

    @Test void rejectsUnsortedDirectRanksAndMalformedValuesOrIdentifiers() throws IOException {
        String sets = file(SETS + "S\tA\n").toString();
        for (String rows : List.of("", "A\t-1\nB\t1", "A\tNA", "A\tNaN", "A\tInfinity", "A\t1e999",
                "A\t1f", "A\t0x1p0", "A\t2\textra", "A", "\t1", "NA\t1", "A/B\t1", "\"A\tB\"\t1")) {
            reject(Map.of("ranking", file(RANK + rows + "\n").toString(), "memberships", sets), rows);
        }
        String ranking = file(RANK + "A\t1\nB\t-1\n").toString();
        reject(Map.of("ranking", ranking, "p032", ranking, "memberships", sets), "both modes");
        reject(Map.of("memberships", sets), "neither mode");
        reject(Map.of("ranking", ranking), "missing memberships");
    }

    @Test void rejectsAmbiguousHeadersAndInvalidMemberships() throws IOException {
        String ranking = file(RANK + "A\t1\nB\t-1\n").toString();
        for (String rows : List.of(SETS, "term\tgene\tgene\nS\tA\tB\n",
                "term\tgene\tgs_name\tgene_symbol\nS\tA\tT\tB\n", "term\tgene_symbol\nS\tA\n",
                SETS + "S\tA/B\n", SETS + "\tB\n", SETS + "S\t\\N\n", SETS + "S\tB\textra\n")) {
            reject(Map.of("ranking", ranking, "memberships", file(rows).toString()), rows);
        }
    }

    @Test void studyRequiresBothConditionsAndExactColumnNames() throws IOException {
        String sets = file(SETS + "S\tA\n").toString();
        String resting = "MED12,Teff,Resting,A,2\n";
        String both = resting + "MED12,Teff,Stimulated,B,-1\n";
        for (String csv : List.of(STUDY + resting, STUDY + resting + "MED12,Teff,Stimulated,B,NA\n",
                STUDY + both + "MED12,Teff,Resting,C,Inf\n",
                STUDY.replace("cell_type", "Cell_Type") + both,
                STUDY.replace("gene_name", "gene_id") + both,
                STUDY.replace("log2FoldChange", "statistic") + both)) {
            reject(Map.of("p032", file(csv).toString(), "memberships", sets), csv);
        }
    }

    private String cli(int expected, String... args) {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, EnrichmentToolsCli.run(args, stream, stream), bytes::toString);
        }
        return bytes.toString(StandardCharsets.UTF_8);
    }

    @Test void helpDescribesBothInputModesWithoutStartingR() {
        String help = cli(0, "gsea-410", "--help");
        for (String token : List.of("gsea-410", "--ranking", "--p032", "--memberships"))
            assertTrue(help.contains(token), help);
    }

    @Test void missingRuntimeSkipsValidInputsButDoesNotMaskInvalidData() throws IOException {
        var ranking = new StringBuilder(RANK);
        var memberships = new StringBuilder(SETS);
        for (int i = 1; i <= 24; i++) {
            ranking.append("G").append(i).append('\t').append(13 - i).append('\n');
            if (i <= 12) memberships.append("S\tG").append(i).append('\n');
        }
        Path sets = file(memberships.toString());
        Path library = Files.createDirectory(root.resolve("library"));
        Path rscript = root.resolve("absent-Rscript.exe");
        for (int exit : List.of(3, 2)) {
            Path out = root.resolve("exit-" + exit);
            Path ranks = file(exit == 3 ? ranking.toString() : RANK + "A\t2\nB\tinvalid\n");
            cli(exit, "gsea-410", "--ranking", ranks.toString(), "--memberships", sets.toString(),
                    "--seed", "71", "--rscript", rscript.toString(), "--r-library", library.toString(),
                    "--out", out.toString());
            String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
            if (exit == 3) {
                assertTrue(warning.contains("skip"), warning);
                assertTrue(warning.contains("rscript") || warning.contains("install"), warning);
            } else {
                assertTrue(warning.contains("statistic"), warning);
            }
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
    }

    @Test void auditRejectsAlteredScoresDirectionsCoreAndCutoffs() throws IOException {
        var genes = new ArrayList<Gene>();
        var members = new ArrayList<String>();
        for (int i = 1; i <= 20; i++) {
            genes.add(new Gene("g" + i, 10.5 - i));
            if (i <= 10) members.add("g" + i);
        }
        var input = new ClusterProfiler410Input.Input(Map.of("ranked", genes), Map.of("TOP", members));
        String header = "ID\tDescription\tsetSize\tenrichmentScore\tNES\tpvalue\tp.adjust"
                + "\tqvalue\trank\tleading_edge\tcore_enrichment\tcondition\n";
        String row = "TOP\tTOP\t10\t1\t2.1\t0.001\t0.003\tNA\t10\ttags=100%, list=50%, signal=100%\t"
                + String.join("/", members) + "\tranked\n";
        assertEquals(0, ClusterProfiler410Audit.check(input, file(header)));
        assertEquals(1, ClusterProfiler410Audit.check(input, file(header + row)));
        for (String bad : List.of(row + row, row.replace("ranked", "Resting"), row.replace("g3/", ""),
                row.replace("0.003", "0.051"), row.replace("0.003", "0.0009"), row.replace("2.1", "-2.1"),
                row.replace("\t1\t", "\t0.95\t"), row.replace("50%", "55%"), row.replace("\t10\t", "\t11\t")))
            assertThrows(IOException.class, () -> ClusterProfiler410Audit.check(input, file(header + bad)), bad);
    }
}
