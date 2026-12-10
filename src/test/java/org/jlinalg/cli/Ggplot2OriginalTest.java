/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Ggplot2OriginalTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private int run(String... args) {
        try (var out=new PrintStream(messages)) { return Ggplot2Original.run(args,out,out); }
    }
    @Test void helpListsLayerSpecificationAndAvailableScales() {
        assertEquals(0,run("--help"));
        assertTrue(messages.toString().contains("--layers"));
        assertTrue(messages.toString().contains("--y-limits"));
    }
    @Test void missingExecutableIsASkipWithRecovery() throws Exception {
        Path f=root.resolve("data.tsv"), output=root.resolve("output");
        Files.writeString(f,"age\thgb\n65\t14\n");
        assertEquals(3,run("--input",f.toString(),"--geom","point","--x","age","--y","hgb",
                "--rscript",root.resolve("absent-Rscript").toString(),"--out",output.toString()));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--library"));
        assertFalse(Files.exists(output.resolve("figure.png")));
    }
    @Test void rejectsInvalidMappingBeforeRunningR() {
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("input","x","x","age","geom","bar","y","hgb")));
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("input","x","x","age","geom","point","y","hgb","xmin","lo")));
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("layers","a","x","age")));
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("input","x","x","age","geom","density","x-limits","5,1")));
        assertDoesNotThrow(()->Ggplot2Original.validate(Map.of("input","x","x","age","geom","bar","position","fill")));
    }
    @Test void requiresCompleteLayerSpecAndSkipsMissingLayerData() throws Exception {
        Path spec=root.resolve("layers.tsv"), output=root.resolve("bad");
        Files.writeString(spec,"geom\tinput\nbar\tdata.tsv\n");
        assertEquals(2,run("--layers",spec.toString(),"--out",output.toString()));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Layer header"));
        Files.writeString(spec,"geom\tinput\tx\ty\tcolour\tfill\tgroup\tposition\nbar\tabsent.tsv\tage\t\t\tsex\t\tfill\n");
        Path skipped=root.resolve("skipped");
        assertEquals(3,run("--layers",spec.toString(),"--out",skipped.toString()));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("absent.tsv"));
        assertFalse(Files.exists(skipped.resolve("layer.tsv")));
    }
    @Test void checksSecondaryAxisAndRawLog1pSettings() {
        assertDoesNotThrow(()->Ggplot2Original.validate(Map.of("input","f","geom","point","x","x","y","y",
                "x-transform","log1p","secondary-y-factor","12","secondary-y-label","Cell count","secondary-y-breaks","0,3,6")));
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("layers","s","secondary-y-label","Cell count")));
        for (String n:new String[]{"0","-1","NaN","Infinity"})
            assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("layers","s","secondary-y-factor",n)));
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("layers","s","secondary-y-factor","2","y-type","factor")));
        assertThrows(IllegalArgumentException.class,()->Ggplot2Original.validate(Map.of("layers","s","secondary-y-factor","2","secondary-y-breaks","4,4")));
    }
    @Test void preservesExistingOutputs() throws Exception {
        Path out=Files.createDirectory(root.resolve("prior"));
        Files.writeString(out.resolve("marker"),"existing result");
        assertEquals(2,run("--layers","absent","--out",out.toString()));
        assertEquals("existing result",Files.readString(out.resolve("marker")));
    }
}
