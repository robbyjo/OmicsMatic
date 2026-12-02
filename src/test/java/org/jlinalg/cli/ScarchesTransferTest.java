/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import org.jlinalg.singlecell.ScarchesTransfer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScarchesTransferTest {
    @Test void equalDistanceBoundaryAndThreshold() {
        var model = new ScarchesTransfer(new double[][]{{1},{-1},{1}});
        var n = model.neighbors(new double[]{0},2);
        assertTrue(n.boundaryTie());
        assertTrue(n.zeroSpread());
        assertArrayEquals(new double[]{0.5,0.5},n.weights());
        String[] labels = {"\uD800\uDC00","\uE000","x"};
        assertEquals("\uE000",ScarchesTransfer.predict(n,labels,0.5).label());
        assertEquals("Unknown",ScarchesTransfer.predict(n,labels,Math.nextUp(0.5)).label());
    }

    @Test void undefinedVotesKeepOriginalUncertainty() {
        var model = new ScarchesTransfer(new double[][]{{1000},{2000}});
        var n = model.neighbors(new double[]{0},2);
        assertTrue(n.undefinedWeights());
        var vote = ScarchesTransfer.predict(n,new String[]{"A","B"},null);
        assertNull(vote.label());
        assertEquals(1,vote.uncertainty());
        assertEquals(0,vote.probability());
    }

    @Test void commandAlignsIdsAndRejectsAxisMismatch(@TempDir Path root) throws Exception {
        Path ref = root.resolve("ref.tsv"), query = root.resolve("query.tsv"), labels = root.resolve("meta.tsv");
        Files.writeString(ref,"cell\tx\ny\t0\nz\t5\n");
        Files.writeString(query,"cell\tx\nq\t0\n");
        Files.writeString(labels,"cell\ttype\ttype_detail\nz\tB\tb\ny\tA\ta\n");
        Path output = root.resolve("out");
        String[] args = {"--reference",ref.toString(),"--query",query.toString(),"--labels",labels.toString(),
                "--label-prefix","type","--neighbors","1","--out",output.toString()};
        var msg = new ByteArrayOutputStream();
        try (var log = new PrintStream(msg)) {
            assertEquals(0,ScarchesTransferCli.run(args,log,log),msg.toString());
            String text = Files.readString(output.resolve("predictions.tsv"));
            assertTrue(text.contains("q\ttype\tA\t1.0\t0.0"));
            assertTrue(text.contains("q\ttype_detail\ta\t1.0\t0.0"));
            assertEquals(2,ScarchesTransferCli.run(args,log,log));
            Files.writeString(query,"cell\tdifferent\nq\t0\n");
            args[args.length-1] = root.resolve("bad").toString();
            assertEquals(2,ScarchesTransferCli.run(args,log,log));
            assertFalse(Files.exists(root.resolve("bad")));
        }
    }
}
