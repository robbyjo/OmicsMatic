/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.phylogeny.NewickTree;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TreeAnnotatorNativeTest {
    @TempDir Path temp;
    private static final String[] TREES = {"((A:1,B:1):1,C:2);", "((B:3,A:3):1,C:4);",
            "((A:8,B:8):2,C:10);", "((C:9,A:9):2,B:11);"};

    private static String[] row(Path file, String column, String key) throws IOException {
        List<String> lines = Files.readAllLines(file);
        int index = Arrays.asList(lines.get(0).split("\t")).indexOf(column);
        return lines.stream().skip(1).map(s -> s.split("\t",-1)).filter(r -> r[index].equals(key)).findFirst().orElseThrow();
    }

    @Test void distinguishesConditionalHeightsFromCommonAncestorHeights() throws Exception {
        Path input = Files.write(temp.resolve("samples.trees"), List.of(TREES));
        for (String mode : List.of("keep","mean","median","ca")) {
            Path out = Files.createDirectory(temp.resolve(mode));
            Map<String,Object> result = TreeAnnotatorNative.run(input, Map.of("heights",mode), out);
            assertEquals(1,result.get("selected_input_tree"));
            assertEquals(3,result.get("exact_score_ties_at_maximum"));
            assertEquals(Math.log(0.75),(double)result.get("maximum_log_clade_credibility"),1e-15);
            String[] ab = row(out.resolve("target-nodes.tsv"),"taxa_json","[\"A\",\"B\"]");
            assertEquals(0.75,Double.parseDouble(ab[3]),0);
            double expected = Map.of("keep",1.0,"mean",4.0,"median",3.0,"ca",5.75).get(mode);
            assertEquals(expected,Double.parseDouble(ab[5]),1e-13);
            assertEquals("3",ab[6]);
            assertEquals(Set.of("A","B","C"), NewickTree.parse(Files.readString(out.resolve("target.nwk"))).taxa());
        }
    }

    @Test void translatedNexusSupportsGzipQuotedTokensAndSemicolons() throws Exception {
        String input = "#NEXUS\nBegin taxa; Dimensions ntax=3; End;\nBegin trees;\n"
                + "Translate 1 'Homo; sapiens', 2 'A, B', 3 'O''Brien';\n"
                + "tree STATE_0 = [&R] ((1:1,2:1):1,3:2);\n"
                + "tree STATE_50 = [&R] ((3:1,2[&x=\"a;b\"]:1):1,1:2);\n"
                + "tree STATE_100 = [&R] ((1:1,3:1):1,2:2);\nend;\n";
        Path src = temp.resolve("source");
        try (GZIPOutputStream gz = new GZIPOutputStream(Files.newOutputStream(src))) {
            gz.write(input.getBytes(StandardCharsets.UTF_8));
        }
        var info = TreeAnnotatorNative.run(src,Map.of("burnin-percent","50","heights","keep"),temp);
        assertEquals(1,info.get("discarded_trees"));
        assertEquals(2,info.get("exact_score_ties_at_maximum"));
        assertEquals("STATE_50",info.get("selected_tree_name"));
        assertEquals(Set.of("Homo; sapiens","A, B","O'Brien"),NewickTree.parse(Files.readString(temp.resolve("target.nwk"))).taxa());
    }

    @Test void selectsFirstMinimumWidthIntervalWithRoundedSampleCount() throws Exception {
        Path src = temp.resolve("hpd.trees");
        StringBuilder text = new StringBuilder();
        for (int i = 1; i <= 20; i++) text.append("(A:").append(i).append(",B:").append(i).append("):0;\n");
        Files.writeString(src,text);
        TreeAnnotatorNative.run(src,Map.of("heights","mean"),temp);
        String[] root = row(temp.resolve("clades.tsv"),"taxon_count","2");
        assertEquals("10.5",root[5]); assertEquals("1.0",root[6]); assertEquals("19.0",root[7]);
    }

    @Test void preservesNoncontemporaneousTipHeightsAndMissingEdgeDefault() throws Exception {
        Path src = Files.writeString(temp.resolve("dated.trees"),"(young:2,old:1);\n(young:2,old);");
        TreeAnnotatorNative.run(src,Map.of("heights","mean"),temp);
        String[] old = row(temp.resolve("target-nodes.tsv"),"taxa_json","[\"old\"]");
        assertEquals((3.0 - (double)0.001f)/2.0,Double.parseDouble(old[5]),1e-13);
    }

    @Test void rejectsIncompatibleTaxaUnrootedAndSampledAncestors() throws Exception {
        for (String invalid : List.of("(A:1,B:1);\n(A:1,C:1);", "(A:0,B:1);",
                "[&U] (A:1,B:1);", "(A:1,B:1,C:1);", "#NEXUS\nbegin trees; end;")) {
            Path src = Files.writeString(temp.resolve("badtrees"),invalid);
            assertThrows(IOException.class, ()->TreeAnnotatorNative.run(src,Map.of(),temp));
        }
    }
}
