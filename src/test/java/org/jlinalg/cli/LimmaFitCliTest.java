/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LimmaFitCliTest {
    @TempDir Path root;

    private String file(String name, String contents) throws IOException {
        return Files.writeString(root.resolve(name),contents).toString();
    }

    private Path run(int code, String name, String... args) throws IOException {
        Path dir = root.resolve(name);
        var report = new ByteArrayOutputStream();
        var text = new PrintStream(report);
        var a = new ArrayList<>(List.of(args));
        a.addAll(List.of("--out", dir.toString()));
        assertEquals(code, LimmaWorkflowCli.run(a.toArray(String[]::new),text,text),report::toString);
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code != 0) {
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(code==2?"FAIL2":"SKIP3"));
            try (var files=Files.list(dir)) { assertTrue(files.noneMatch(p->p.toString().endsWith(".tsv"))); }
        }
        return dir;
    }

    private String y() throws IOException {
        return file("y.tsv","feature\ta\tb\tc\td\none\t-3\t-1\t5\t4\ntwo\t4\t5\t8\t4\nthree\t4\t1\t7\t3\n");
    }
    private String x() throws IOException {
        return file("x.tsv","sample\tconstant\tcase\na\t1\t0\nb\t1\t0\nc\t1\t1\nd\t1\t1\n");
    }

    @Test void expressionAndContrast() throws IOException {
        var dir = run(0,"fit","fit","--expression",y(),"--design",x(),"--contrasts",
                file("c.tsv","term\tchange\nconstant\t0\ncase\t1\n"));
        var rows = Files.readAllLines(dir.resolve("results.tsv"));
        assertEquals(4,rows.size());
        String[] first = rows.get(1).split("\t");
        assertEquals("change",first[1]);
        assertEquals(6.5,Double.parseDouble(first[2]),1e-10);
        assertTrue(Double.isFinite(Double.parseDouble(first[8])));
        assertEquals(4,Files.readAllLines(dir.resolve("joint.tsv")).size());
    }

    @Test void thresholdAndExplainFilter() throws IOException {
        var dir = run(0,"treat","fit","--expression",y(),"--design",x(),"--test","treat","--lfc","0.5");
        assertTrue(Files.readString(dir.resolve("results.tsv")).contains("\tNA\tNA"));
        assertFalse(Files.exists(dir.resolve("joint.tsv")));
        run(2,"bad","fit","--expression",y(),"--design",x(),"--lfc","0.5");
        run(2,"missingThreshold","fit","--expression",y(),"--design",x(),"--test","treat");
    }

    @Test void strictInputAlignmentAndNoPartialResults() throws IOException {
        run(3,"skip","fit","--expression",y(),"--design",root.resolve("absent").toString());
        run(2,"order","fit","--expression",y(),"--design",file("bad","sample\tone\nb\t1\na\t1\nc\t1\nd\t1\n"));
        run(2,"wrong","fit","--expression",y(),"--design",x(),"--contrasts",file("bad","term\tone\ncase\t1\nconstant\t0\n"));
        run(2,"negative","fit","--expression",y(),"--design",x(),"--weights",y());
        run(2,"weight_id","fit","--expression",y(),"--design",x(),"--weights",file("bad",
                "feature\tc\tb\ta\td\none\t1\t1\t1\t1\ntwo\t1\t1\t1\t1\nthree\t1\t1\t1\t1\n"));
        run(2,"trend","fit","--expression",y(),"--design",x(),"--trend","maybe");
    }

    @Test void classifySummaries() throws IOException {
        String p = file("p","feature\tcase\tvisit\nf1\t0.001\t0.6\nf2\t0.2\t0.5\n");
        String b = file("b","feature\tcase\tvisit\nf1\t-2\t2\nf2\t1\t1\n");
        var dir = run(0,"hier","decide","--p-values",p,"--effects",b,"--family","hierarchical");
        assertTrue(Files.readAllLines(dir.resolve("decisions.tsv")).get(1).endsWith("\t-1"));
        run(2,"badP","decide","--p-values",b,"--effects",b);
        run(2,"badCols","decide","--p-values",p,"--effects",file("eff","feature\tvisit\tcase\nf1\t1\t1\nf2\t2\t2\n"));
    }
}
