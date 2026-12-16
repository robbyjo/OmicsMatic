/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class RrscaleCliTest {
    @TempDir Path directory;

    private Path run(int status, String op, String... more) throws Exception {
        Path input = Files.writeString(directory.resolve("in.tsv"),
                "marker\t001\t002\t003\nA\t0\t2\tNA\nB\t-1\t1\t1e-12\n");
        Path dest = directory.resolve("out");
        var args = new ArrayList<>(List.of(op,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(more));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(status,RrscaleCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        if (status!=0) {
            assertTrue(bytes.toString().contains(status==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(dest.resolve("transformed.tsv")));
        }
        return dest;
    }

    @Test void meanBeforeTransform() throws Exception {
        Path img = Files.writeString(directory.resolve("cells.tsv"),"cell\tsample_id\n002\tX\n003\tY\n001\tX\n");
        Path out = run(0,"asinh","--images",img.toString());
        String[] x = Files.readAllLines(out.resolve("image-transformed.tsv")).get(1).split("\t");
        assertEquals(Math.log(1+Math.sqrt(2)),Double.parseDouble(x[1]),1e-15);
        assertEquals("NA",x[2]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("nonfinite"));
    }

    @Test void derivativeAtZeroLambda() throws Exception {
        Path out = run(0,"derivative","--lambda","0");
        assertEquals("A\t1.0\t1.0\t1.0",Files.readAllLines(out.resolve("transformed.tsv")).get(1));
    }

    @Test void inverse() throws Exception {
        Path out = run(0,"inverse","--lambda","-2");
        String[] x = Files.readAllLines(out.resolve("transformed.tsv")).get(1).split("\t");
        assertEquals(Math.sinh(4)/2,Double.parseDouble(x[2]),1e-15);
        assertEquals("NA",x[3]);
    }

    @Test void missingMap() throws Exception { run(3,"asinh","--images",directory.resolve("absent").toString()); }
    @Test void incompleteMap() throws Exception {
        Path file = Files.writeString(directory.resolve("cells.tsv"),"cell\tsample_id\n001\tX\n");
        run(2,"asinh","--images",file.toString());
    }
    @Test void nonfiniteLambda() throws Exception { run(2,"asinh","--lambda","NaN"); }
}
