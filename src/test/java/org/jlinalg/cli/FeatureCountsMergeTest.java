/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FeatureCountsMergeTest {
    @TempDir Path root;
    private static final String BASE="Geneid\tChr\tStart\tEnd\tStrand\tLength\t";
    private static final String A="a\t1\t1\t10\t+\t10\t", B="b\t1\t20\t24\t-\t5\t";
    @Test void mergesReorderedFeaturesAndSelectsExactSampleColumns() throws Exception {
        Files.writeString(root.resolve("samples"),"sample\ttable\tcolumn\nfirst\tone\tfileB\nsecond\ttwo\tfileB\nthird\tone\tfileA\n");
        Files.writeString(root.resolve("one"),"# Program:featureCounts\n"+BASE+"fileA\tfileB\n"+A+"1.50\t0\n"+B+"7\t9\n");
        Files.writeString(root.resolve("two"),BASE+"fileB\n"+B+"3\n"+A+"4\n");
        var output=Files.createDirectory(root.resolve("out"));
        FeatureCountsMerge.run(root.resolve("samples"),output,new LinkedHashMap<>());
        assertEquals(List.of("feature_id\tlength\tfirst\tsecond\tthird","a\t10\t0\t4\t1.50","b\t5\t9\t3\t7"),
                Files.readAllLines(output.resolve("counts.tsv")));
    }
    @Test void refusesConflictingCoordinatesAndNeverFillsMissingGenes() throws Exception {
        Files.writeString(root.resolve("samples"),"sample\ttable\tcolumn\ns\tone\tx\nt\ttwo\ty\n");
        Files.writeString(root.resolve("one"),BASE+"x\n"+A+"2\n"+B+"0\n");
        for (String second:List.of(B+"0\n",A.replace("1\t10\t+","2\t11\t+")+"2\n"+B+"0\n",A+"0\n"+A+"1\n")) {
            Files.writeString(root.resolve("two"),BASE+"y\n"+second);
            assertThrows(java.io.IOException.class,()->FeatureCountsMerge.run(root.resolve("samples"),root,new LinkedHashMap<>()));
            assertFalse(Files.exists(root.resolve("counts.tsv")));
        }
    }
}
