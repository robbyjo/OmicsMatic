/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class Drug2CellOriginalTest {
    @TempDir Path temp;

    @Test void defaultsPreserveMeanScoringAndOriginalRandomState() {
        var args = Drug2CellOriginal.arguments(Map.of("expression","matrix.tsv"));
        assertEquals(List.of("--edition","0.1.0","--method","mean","--n-bins","25","--ctrl-size","50"),args);
    }

    @Test void supportsSparseLayerCategoryOrderControlsAndFullLibraryExport() {
        var args = Drug2CellOriginal.arguments(Map.of("h5ad","matrix.h5ad","edition","0.1.1",
                "layer","counts","method","seurat","seed","4294967295","n-bins","3","ctrl-size","0",
                "categories","second, first","export-sets","true"));
        assertEquals("second,first",args.get(args.indexOf("--categories")+1));
        assertEquals("counts",args.get(args.indexOf("--layer")+1));
        assertEquals("4294967295",args.get(args.indexOf("--seed")+1));
        assertEquals("0",args.get(args.indexOf("--ctrl-size")+1));
        assertTrue(args.contains("--export-sets"));
        assertTrue(Drug2CellOriginal.arguments(Map.of("h5ad","x","use-raw","true")).contains("--use-raw"));
    }

    @Test void rejectsInvalidEditionSimultaneousMatricesAndAmbiguousRequests() {
        for (var opts : List.of(Map.of("h5ad","x","expression","y"),Map.of("edition","2"),
                Map.of("h5ad","x","use-raw","true","layer","counts"),Map.of("expression","x","layer","counts"),
                Map.of("categories","a,a"),Map.of("categories","a,"),Map.of("seed","4294967296"),
                Map.of("seed","-1"),Map.of("method","med"),Map.of("ctrl-size","-1"),Map.of("n-bins","1")))
            assertThrows(IllegalArgumentException.class,()->Drug2CellOriginal.arguments(opts));
    }

    @Test void missingOriginalRuntimeSkipsAndLeavesNoPartialProducts() throws Exception {
        var dir=Files.createDirectory(temp.resolve("result"));
        var expression=Files.writeString(temp.resolve("x.tsv"),"cell\tG1\nc1\t1\n");
        var flags=Map.of("expression",expression.toString(),"python",temp.resolve("absent").toString());
        var error=assertThrows(VariantScoreAnalysis.Unavailable.class,()->
                Drug2CellOriginal.run(flags,dir,new HashMap<>(),new ArrayList<>()));
        assertTrue(error.getMessage().contains("--python"));
        try(var files=Files.list(dir)) { assertEquals(0,files.count()); }
    }
}
