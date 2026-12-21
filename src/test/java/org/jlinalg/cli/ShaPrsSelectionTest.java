/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ShaPrsSelectionTest {
    @TempDir Path root;

    private Path run(int expected, String op, String... options) {
        Path output = root.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of(op,"--out",output.toString()));
        args.addAll(Arrays.asList(options));
        var bytes = new ByteArrayOutputStream();
        var log = new PrintStream(bytes);
        assertEquals(expected,ShaPrsCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        return output;
    }

    @Test void binaryThresholdsAndInfoBoundary() {
        assertEquals("",ShaPrsCli.ibdFilter(.8,.5,10000,.04));
        assertEquals("low-info",ShaPrsCli.ibdFilter(Math.nextDown(.8),.5,10000,.04));
        assertEquals("low-genotype-sd",ShaPrsCli.ibdFilter(1,0,10000,.2));
        assertEquals("inconsistent-summary-sd",ShaPrsCli.ibdFilter(1,.5,10000,.02));
        assertEquals("inconsistent-summary-sd",ShaPrsCli.ibdFilter(1,.5,10000,.08));
        assertEquals("inconsistent-summary-sd",ShaPrsCli.ibdFilter(1,.004,10000,.21));
    }

    @Test void sharedControlCountCannotExceedEitherStudy() {
        run(2,"rho","--cases-a","4","--controls-a","10","--cases-b","9","--controls-b","11","--shared-controls","11");
    }

    @Test void completeOverlapOfControls() throws IOException {
        var path = run(0,"rho","--cases-a","5400","--controls-a","10308","--cases-b","4647",
                "--controls-b","10308","--shared-controls","10308");
        String value = Files.readAllLines(path.resolve("rho.tsv")).get(1).split("\t")[0];
        assertEquals(.32683575499805106,Double.parseDouble(value),1e-12);
    }

    @Test void oneInvalidChromosomeMustNotPublishTheOthers() throws IOException {
        String header = "chr pos SNP A1 A2 Freq1.Hapmap b se p N INFO AF\n";
        StringBuilder a = new StringBuilder(header), b = new StringBuilder(header);
        for (int i=1;i<=31;i++) {
            String start = (i==31?2:1)+" "+i+" rs"+i+" A C .4 ";
            a.append(start).append("0 .04 .7 10000 .9 .4\n");
            b.append(start).append(i*.001).append(" .04 .7 10000 .9 .4\n");
        }
        Path outcome = run(2,"ibd","--rho","0","--pi0",".9",
                "--proximal",Files.writeString(root.resolve("a"),a).toString(),
                "--adjunct",Files.writeString(root.resolve("b"),b).toString(),
                "--hapmap3",Files.writeString(root.resolve("panel"),"rs1\nrs31\n").toString());
        assertTrue(Files.readString(outcome.resolve("WARNINGS.md")).contains("chr:2"));
        for (String table : List.of("fits","weights","selection","shaprs","audit"))
            assertFalse(Files.exists(outcome.resolve(table+".tsv")));
    }
}
