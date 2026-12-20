/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SylphClustersTest {
    @TempDir Path dir;
    private static final String PREFIX = "/projects/microflora_danica/data/sequencing/data_flat/trimmed/";
    private static final String H = "clade_name\t" + PREFIX + "Z_R1.fastq.gz\t" + PREFIX + "A_R1.fastq.gz\n";
    private static final String P = "d__Bacteria|p__A|c__B|o__C|f__D|g__E|s__";
    private static final String A = P + "|t__LIB-A.1.fa\t0.0\t0.1\n";
    private static final String MAP = "bin\tprimary_cluster\tsecondary_cluster\nLIB-A.1\t2\t2_1\n";
    private static final String OUT = "secondary_cluster\tSeqId\tdrep_abundance\n";
    private final List<String> warnings = new ArrayList<>();

    private long run(String matrix, String mapping) throws IOException {
        return SylphClusters.aggregate(Files.writeString(dir.resolve("matrix"), matrix),
                Files.writeString(dir.resolve("mapping"), mapping), dir, warnings);
    }

    @Test void sumsOnlyLeavesBySecondaryClusterAndSortsKeys() throws Exception {
        String table = H + P + "\t0.2\t0.4000000000000001\n" + A
                + P + "|t__LIB-B.2.fa\t0.0001\t0.2\n"
                + P + "|t__LIB-C.3.fa\t0.1999\t0.0\n"
                + P + "|t__LIB-D.4.fa\t0.0\t0.1\n";
        assertEquals(4, run(table, MAP + "LIB-B.2\t2\t2_1\nLIB-C.3\t10\t10_1\nLIB-D.4\t2\t2_2\n"));
        assertEquals(OUT + "10_1\tZ\t0.1999\n2_1\tA\t0.3000\n2_1\tZ\t0.0001\n2_2\tA\t0.1000\n",
                Files.readString(dir.resolve("clusters.tsv")));
        assertEquals("metric\tvalue\nsamples\t2\nmapping_genomes\t4\nmapping_clusters\t3\nclades\t5\n"
                + "parent_clades\t1\nleaf_genomes\t4\nunused_genomes\t0\npositive_leaf_cells\t5\n"
                + "positive_clusters\t3\npositive_cluster_cells\t4\nempty_samples\t0\n",
                Files.readString(dir.resolve("summary.tsv")));
    }

    @Test void zeroOnlyMatrixRetainsHeaderAndWarnsAboutMissingProfiles() throws Exception {
        assertEquals(0, run(H + A.replace("0.1", "0"), MAP + "unused\t7\t7_1\n"));
        assertEquals(OUT, Files.readString(dir.resolve("clusters.tsv")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("1 mapped genomes")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("2 samples")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "-1", "0.00001", "NaN", "1e7", "Infinity", "100.1", ".", "4.", " 5", "1\t1"})
    void malformedLeafFailsBeforePublication(String bad) {
        assertThrows(IOException.class, () -> run(H + A.replace("0.1", bad), MAP));
        assertFalse(Files.exists(dir.resolve("clusters.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"LIB-A.1\t2\t2_1\n", "LIB-B\t1\t2_1\n", "LIB-B\t1\n", "LIB-B\t1\t\n"})
    void rejectsAmbiguousOrBrokenMappings(String extra) {
        assertThrows(IOException.class, () -> run(H + A, MAP + extra));
    }

    @Test void rejectsDroppedOrDuplicatedKeys() {
        assertThrows(IOException.class, () -> run(H + A, MAP.replace("LIB-A.1", "LIB-A.2")));
        assertThrows(IOException.class, () -> run(H + A + A, MAP));
        assertThrows(IOException.class, () -> run(H + A + A.replace("g__E", "g__K"), MAP));
        assertThrows(IOException.class, () -> run(H.replace("Z_R1", "A_R1") + A, MAP));
        assertThrows(IOException.class, () -> run(H.replace("Z_R1", "Z_R2") + A, MAP));
        assertThrows(IOException.class, () -> run(H + A.replace(".fa", ".fasta"), MAP));
        assertThrows(IOException.class, () -> run(H + A.replace("|p__A", ""), MAP));
        assertThrows(IOException.class, () -> run(H + P + "\t1\t1\n", MAP));
        assertThrows(IOException.class, () -> run(H + P + "\t1\tNaN\n" + A, MAP));
        assertThrows(IOException.class, () -> run(H + A.replace("\t0.1", ""), MAP));
    }
}
