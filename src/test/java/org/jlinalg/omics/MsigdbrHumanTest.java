package org.jlinalg.omics;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.StringReader;
import java.io.StringWriter;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class MsigdbrHumanTest {
    private static final String SETS = "gs_name\tgs_id\tgs_cat\tgs_subcat\tgs_pmid\tgs_geoid\tgs_exact_source\tgs_url\tgs_description\n"
            + "Same\ts1\tA\tX:Y\t\t\\N\tliteral\\\\N\t\tline\\nwith\\ttab\\r\n"
            + "Same\ts2\tA\tY\tp\t\t\t\tsecond\n"
            + "Other\ts3\tB\tQ:Y\tp\t\t\t\tother\n"
            + "No members\ts4\tC\t\t\t\t\t\t\n";
    private static final String EDGES = "gs_id\tgene_id\ns1\t2\ns1\t1\ns1\t1\ns2\t3\ns3\t4\ns4\tmissing\n";
    private static final String GENES = "gene_id\thuman_gene_symbol\thuman_entrez_gene\thuman_ensembl_gene\n"
            + "1\tZ\t1\tE\n2\tA\t2\tE\n3\tB\t3\tF\n4\tA\t2\tE\n99\tUnselected\t4\tE\n";

    private static BufferedReader reader(String text) { return new BufferedReader(new StringReader(text)); }

    private static List<String[]> execute(String sets, String edges, String genes, String cat, String sub) throws IOException {
        StringWriter out = new StringWriter();
        long count = MsigdbrHuman.query(reader(sets), reader(edges), reader(genes), cat, sub, out);
        List<String> lines = out.toString().lines().toList();
        assertEquals(MsigdbrHuman.HEADER, lines.get(0));
        assertEquals(count + 1, lines.size());
        return lines.stream().skip(1).map(line -> line.split("\t", -1)).toList();
    }

    @Test void exactSubcategoryHasPriorityAndFallbackIsCategoryLocal() throws IOException {
        assertEquals("s2", execute(SETS, EDGES, GENES, "A", "Y").get(0)[9]);
        assertEquals("s2", execute(SETS, EDGES, GENES, null, "Y").get(0)[9]);
        assertEquals("s3", execute(SETS, EDGES, GENES, "B", "Y").get(0)[9]);
        assertEquals(0, execute(SETS, EDGES, GENES, "C", "").size());
        assertThrows(IOException.class, () -> execute(SETS, EDGES, GENES, "unknown", null));
        assertThrows(IOException.class, () -> execute(SETS, EDGES, GENES, "B", "X:Y"));
    }

    @Test void selectedDistinctProjectionPreservesDuplicateMembershipsAndMetadata() throws IOException {
        var rows = execute(SETS, EDGES, GENES, "A", "X:Y");
        assertEquals(List.of("AA", "AZ", "ZA", "ZA", "ZZ", "ZZ"),
                rows.stream().map(row -> row[6] + row[3]).toList());
        assertEquals(List.of("A", "X:Y", "Same", "A", "2", "E", "A", "2", "E", "s1",
                "", "\\N", "literal\\\\N", "", "line\\nwith\\ttab\\r"), Arrays.asList(rows.get(0)));
        var narrow = execute(SETS, EDGES, GENES, "B", null);
        assertEquals(1, narrow.size());
        assertEquals("A", narrow.get(0)[3]);
    }

    @Test void equalSetNamesGroupAcrossSourceRecordsAndIdentityTriplesAreDistinct() throws IOException {
        var rows = execute(SETS, EDGES, GENES, null, null);
        assertEquals(List.of("Other/A/A", "Other/A/Z", "Same/A/A", "Same/A/Z", "Same/B/B",
                "Same/Z/A", "Same/Z/A", "Same/Z/Z", "Same/Z/Z"),
                rows.stream().map(row -> row[2] + "/" + row[6] + "/" + row[3]).toList());
        String genes = GENES.replace("3\tB\t3\tF", "3\tA\t8\tE");
        var tied = execute(SETS, EDGES, genes, "A", null);
        assertEquals(List.of("2/2", "2/8", "8/2", "8/8"),
                tied.stream().filter(row -> row[6].equals("A") && row[3].equals("A"))
                        .map(row -> row[7] + "/" + row[4]).toList());
    }

    @Test void unmatchedIdsDropAndMissingEnsemblKeysJoin() throws IOException {
        var rows = execute(SETS, EDGES, GENES.replace("\tE\n", "\t\\N\n"), "A", "X:Y");
        assertEquals(6, rows.size());
        assertTrue(rows.stream().allMatch(row -> row[5].equals("\\N") && row[8].equals("\\N")));
        assertThrows(IOException.class, () -> execute(SETS, "gs_id\tbad\n", GENES, null, null));
    }
}
