/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatplotlibOriginalTest {
    @TempDir Path dir;

    static Map<String,String> base(String kind) {
        return new HashMap<>(Map.of("kind",kind,"x","estimate","y","group"));
    }

    @Test void acceptsLiteralNamedColumnsAndAbsoluteHorizontalBounds() throws Exception {
        var opts=base("errorbar");
        opts.putAll(Map.of("error-axis","x","lower","ci low","upper","ci high","y-type","category","format","pdf"));
        var req=MatplotlibOriginal.settings(opts);
        assertEquals("ci low",req.get("lower"));
        assertEquals("category",req.get("y-type"));
        assertEquals("pdf",req.get("format"));
        assertEquals(100,req.get("dpi"));
        assertEquals(false,req.get("legend"));
        opts.put("series","group");
        assertEquals(true,MatplotlibOriginal.settings(opts).get("legend"));
    }

    @Test void validatesStudySpecificModesAndInapplicableFlags() throws Exception {
        var bar=base("bar");
        bar.putAll(Map.of("orientation","horizontal","bar-mode","stacked","y-type","category"));
        assertEquals("stacked",MatplotlibOriginal.settings(bar).get("bar-mode"));
        var interval=base("interval");
        interval.put("end","end-position");
        assertEquals("end-position",MatplotlibOriginal.settings(interval).get("end"));
        for (var wrong:List.of(Map.of("end","last"),Map.of("orientation","horizontal"),Map.of("lower","lo"),
                Map.of("width","1e6"),Map.of("height","0"),Map.of("format","pdf","svg-fonttype","none"))) {
            var opts=base("line"); opts.putAll(wrong);
            assertThrows(Exception.class,()->MatplotlibOriginal.settings(opts));
        }
        bar.put("x-type","category");
        assertThrows(IOException.class,()->MatplotlibOriginal.settings(bar));
        interval.put("x-type","category");
        assertThrows(IOException.class,()->MatplotlibOriginal.settings(interval));
    }

    @Test void missingSelectedPythonProducesSkipAndRemovesWorkingFiles() throws Exception {
        var opts=base("scatter");
        opts.put("input",Files.writeString(dir.resolve("points.tsv"),"estimate\tgroup\n2\t3\n").toString());
        opts.put("python",dir.resolve("absent-python").toString());
        var ex=assertThrows(VariantScoreAnalysis.Unavailable.class,()->MatplotlibOriginal.run(opts,dir,
                new HashMap<>(),new ArrayList<>()));
        assertTrue(ex.getMessage().contains("Cannot start"));
        assertFalse(Files.exists(dir.resolve("plot.svg")));
        try (var files=Files.list(dir)) {assertFalse(files.anyMatch(p->p.getFileName().toString().startsWith("original-work-")));}
    }
}

