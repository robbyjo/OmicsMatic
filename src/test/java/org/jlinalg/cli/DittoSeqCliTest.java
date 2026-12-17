/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class DittoSeqCliTest {
    @TempDir Path tmp;
    private static final String DATA="cell\tGroup\tLocation\tUMAP1\tUMAP2\n"
            +"01\tA\tX\t-2\t3\n02\tA\tX\t1\t5\n03\tB\tX\t2\t7\n04\tA\tY\t3\t0\n";

    private Path run(int expected,String cells,String... args) throws Exception {
        Path input=tmp.resolve("cells.tsv");
        if (cells!=null) Files.writeString(input,cells);
        Path out=tmp.resolve("result");
        var options=new ArrayList<>(List.of(args));
        options.addAll(List.of("--input",input.toString(),"--out",out.toString()));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(expected,DittoSeqCli.run(options.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3?"SKIP3":"FAIL2"));
            try (var list=Files.list(out)) {
                assertFalse(list.anyMatch(f->f.toString().endsWith(".svg") || f.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void includesEmptyPairsAndUsesWithinGroupFractions() throws Exception {
        Path out=run(0,DATA,"bars","--label","Group","--group","Location");
        var rows=Files.readAllLines(out.resolve("bars.tsv"));
        assertEquals(5,rows.size());
        assertEquals("A\tX\t2\t3\t0.6666666666666666",rows.get(1));
        assertEquals("B\tY\t0\t1\t0.0",rows.get(4));
    }

    @Test void handlesEscapedLabelsAndCustomPalette() throws Exception {
        Path colors=Files.writeString(tmp.resolve("palette.tsv"),"label\thex\nA&B\t#112233\nB\t#AABBCC\n");
        Path out=run(0,DATA.replace("\tA\t","\tA&B\t"),"embedding","--label","Group",
                "--palette",colors.toString(),"--opacity","0.3");
        assertEquals("01\t-2.0\t3.0\tA&B",Files.readAllLines(out.resolve("points.tsv")).get(1));
        String svg=Files.readString(out.resolve("embedding.svg"));
        assertTrue(svg.contains("A&amp;B"));
        assertTrue(svg.contains("fill='#112233'"));
        assertTrue(svg.contains("fill-opacity='0.3'"));
    }

    @Test void duplicateCellFails() throws Exception {
        run(2,DATA.replace("04","01"),"bars","--label","Group","--group","Location");
    }

    @Test void invalidCoordinatesFail() throws Exception {
        run(2,DATA.replace("-2","NaN"),"embedding","--label","Group");
    }

    @Test void missingPaletteSkips() throws Exception {
        run(3,DATA,"embedding","--label","Group","--palette",tmp.resolve("absent.tsv").toString());
    }

    @Test void malformedPaletteFails() throws Exception {
        Path file=Files.writeString(tmp.resolve("bad.tsv"),"label\thex\nA\tred\nB\t#0072B2\n");
        run(2,DATA,"bars","--label","Group","--group","Location","--palette",file.toString());
    }
}
