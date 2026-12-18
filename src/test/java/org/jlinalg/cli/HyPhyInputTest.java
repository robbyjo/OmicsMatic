/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class HyPhyInputTest {
    @TempDir Path root;
    private Path stage;
    private final List<String> warnings = new ArrayList<>();
    private static final String ALIGNMENT = ">A\nGCTAAA\n>B\nGCCAAA\n>C\nGCGAAG\n";
    private static final String TREE = "(C,A,B);";

    @BeforeEach void setup() throws IOException {
        stage = Files.createDirectory(root.resolve("stage"));
    }

    private HyPhyInput.Prepared prepare(String fasta, String nwk) throws IOException {
        return HyPhyInput.prepare(Files.writeString(root.resolve("family.fa"), fasta),
                Files.writeString(root.resolve("family.nwk"), nwk), stage, warnings);
    }

    private IOException reject(String fasta, String nwk) {
        var error = assertThrows(IOException.class, () -> prepare(fasta, nwk));
        for (String name : List.of("input.fa","tree.nwk","id-map.tsv"))
            assertFalse(Files.exists(stage.resolve(name)), name);
        return error;
    }

    @Test void preservesExactSafeIdentifiersAndOrderWithOptionalLengths() throws IOException {
        String fasta = ">Phy004O1E0_APTFO\nATGAAC\n>B\nATGAAA\n>C\nATGACC\n";
        String tree = "((C:0.0001,B:0.0)95:1.23e-4,Phy004O1E0_APTFO);\n";
        assertEquals(new HyPhyInput.Prepared(3, 2, 0, 0), prepare(fasta, tree));
        assertEquals(fasta, Files.readString(stage.resolve("input.fa")));
        assertEquals(tree, Files.readString(stage.resolve("tree.nwk")));
        assertEquals("original_id\thyphy_id\nPhy004O1E0_APTFO\tPhy004O1E0_APTFO\nB\tB\nC\tC\n",
                Files.readString(stage.resolve("id-map.tsv")));
        assertTrue(warnings.isEmpty());
    }

    @Test void handlesGzipTripletGapsAndAmbiguityWithoutDeletingSites() throws IOException {
        Path input = root.resolve("compressed");
        String text = ">A\natg...NNN\n>B\n---ACTGCR\n>C\nGGTNCA---\n";
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write(text.getBytes(StandardCharsets.UTF_8));
        }
        var result = HyPhyInput.prepare(input, Files.writeString(root.resolve("t"), TREE), stage, warnings);
        assertEquals(new HyPhyInput.Prepared(3, 3, 3, 3), result);
        assertEquals(">A\nATG---NNN\n>B\n---ACTGCR\n>C\nGGTNCA---\n",Files.readString(stage.resolve("input.fa")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("3 ambiguous codons")));
    }

    @Test void aliasMapIsReversibleEvenForCaseAndPrefixCollisions() throws IOException {
        String fa = ">Ocean@sample.1|family-a\nATG\n>A\nACC\n>a\nAAC\n>42\nGAG\n>hyphy_tip_1\nGAA\n";
        String nwk = "((42:1.000e-04,a:2).95:3,(A:4,hyphy_tip_1:5):6,Ocean@sample.1|family-a:7);";
        assertEquals(new HyPhyInput.Prepared(5, 1, 0, 0), prepare(fa, nwk));
        assertEquals("original_id\thyphy_id\nOcean@sample.1|family-a\tHYPHY_TIP_2\nA\tA\na\tHYPHY_TIP_3\n"
                + "42\tHYPHY_TIP_4\nhyphy_tip_1\thyphy_tip_1\n", Files.readString(stage.resolve("id-map.tsv")));
        assertEquals(">HYPHY_TIP_2\nATG\n>A\nACC\n>HYPHY_TIP_3\nAAC\n>HYPHY_TIP_4\nGAG\n>hyphy_tip_1\nGAA\n",
                Files.readString(stage.resolve("input.fa")));
        assertEquals("((HYPHY_TIP_4:1.000e-04,HYPHY_TIP_3:2).95:3,(A:4,hyphy_tip_1:5):6,HYPHY_TIP_2:7);",
                Files.readString(stage.resolve("tree.nwk")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("id-map.tsv") && s.contains("3 reversible")));
    }

    @Test void exactTaxonMatchPrecedesAliasing() {
        String fa = ALIGNMENT.replace(">A", ">Ocean@1");
        assertTrue(reject(fa, "(C,HYPHY_TIP_1,B);").getMessage().contains("exactly"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"TAA","tag","TGA","TAR","TRA","GC-","G-A","-CA","..T"})
    void rejectsDefiniteStopsAndOutOfFrameGaps(String triplet) {
        String message = reject(ALIGNMENT.replace("GCTAAA", "GCT" + triplet), TREE).getMessage();
        assertTrue(message.contains("codon 2"), message);
    }

    @ParameterizedTest
    @ValueSource(strings = {"(a,B,C);", "(A,B,B);", "(A,B,C,D);", "(A,B);", "(A,B,C)", "(A,B,C);(A,B,C);",
            "((A),B,C);", "(A{FG},B,C);", "((A,B){FG},C);", "((A,B)branch,C);", "((A,B)NaN,C);",
            "((A,B)1e999,C);", "(A:NaN,B,C);", "(A:-1,B,C);", "(A[&label=test],B,C);", "(A,B,C);[note]"})
    void rejectsMalformedOrAnnotatedTreeAndTaxonMismatch(String tree) {
        reject(ALIGNMENT, tree);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", ">A\nATG\n", ">A\nATGA\n>B\nAAAA\n>C\nGAGC\n",
            ">A\nATG\n>B\nAAAAAA\n>C\nGAG\n", ">A\nAGT\n>A\nAAA\n>C\nGAG\n",
            ">A description\nATG\n>B\nAAA\n>C\nGAG\n", ">A\n---\n>B\nAAA\n>C\nGAG\n",
            ">A\nA TG\n>B\nAAA\n>C\nGAG\n", ">A\nA*T\n>B\nAAA\n>C\nGAG\n"})
    void rejectsBadAlignmentWithoutStaging(String fasta) {
        reject(fasta, TREE);
    }

    @ParameterizedTest
    @ValueSource(strings = {"input.fa", "tree.nwk", "id-map.tsv"})
    void refusesStagingCollisionsBeforeWriting(String name) throws IOException {
        var existing = Files.writeString(stage.resolve(name), "keep");
        assertThrows(IOException.class, () -> prepare(ALIGNMENT,TREE));
        assertEquals("keep", Files.readString(existing));
        try (var files = Files.list(stage)) {
            assertEquals(List.of(existing), files.toList());
        }
    }
}
