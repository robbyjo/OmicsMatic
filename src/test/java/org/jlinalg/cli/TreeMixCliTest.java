/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TreeMixCliTest {
    @TempDir Path dir;
    @Test void actualReleaseHelpReturnsOneAndIdentifiesRevision() throws Exception {
        var banner=List.of("", "TreeMix v. 1.13", "$Revision: 231 $", "Options:");
        assertTrue(TreeMixCli.versionMatches(1,banner));assertFalse(TreeMixCli.versionMatches(2,banner));
        assertFalse(TreeMixCli.versionMatches(1,List.of("TreeMix v. 1.13")));
        assertThrows(IOException.class,()->TreeMixProducts.validate(dir,List.of("A","B","C"),true));
    }
    @Test void historicalControlsBecomeTypedStockArguments() throws Exception {
        var opts=Map.of("block-size","500","migrations","2","root","Mbuti","seed","8","global","true","bootstrap","true","sample-correction","false");
        assertEquals(List.of("-k","500","-m","2","-root","Mbuti","-seed","8","-bootstrap","-global","-noss"),
                TreeMixCli.flags(opts,List.of("Han","Mbuti","Sardinian")));
        assertEquals(List.of("-k","1","-m","0"),TreeMixCli.flags(Map.of(),List.of("A","B","C")));
    }
    @Test void rejectsUnknownDuplicateOrCompleteOutgroup() throws Exception {
        for (String v:List.of("D","A,A","A,B,C"))
            assertThrows(IOException.class,()->TreeMixCli.flags(Map.of("root",v),List.of("A","B","C")));
        assertEquals(List.of("-k","1","-m","0","-root","A,B"),TreeMixCli.flags(Map.of("root","A,B"),List.of("A","B","C")));
    }
    @Test void nonfiniteOrAbsentEndingLikelihoodFails() throws Exception {
        Path f=dir.resolve("fit.llik"); String start="Starting ln(likelihood) with 0 migration events: 34.4\n";
        Files.writeString(f,start);assertThrows(IOException.class,()->TreeMixProducts.likelihood(f));
        Files.writeString(f,start+"Exiting ln(likelihood) with 2 migration events: nan \n");
        assertThrows(IOException.class,()->TreeMixProducts.likelihood(f));
        Files.writeString(f,start+"Exiting ln(likelihood) with 2 migration events: 41.6 \n");
        assertEquals(new TreeMixProducts.Fit(2,41.6),TreeMixProducts.likelihood(f));
    }
    @Test void matrixAxesMustMatchAndEveryValueMustBeFinite() throws Exception {
        Path matrix=dir.resolve("fit.cov.gz");
        for (String bad:List.of("A B\nA 1 2\nA 2 3\n","A B\nA 1 2\nB 2 -nan\n","A B\nA 2 3\n")) {
            gzip(matrix,bad);assertThrows(IOException.class,()->TreeMixProducts.matrix(matrix,Set.of("A","B")));
        }
        gzip(matrix,"B A\nB 1 2\nA 2 3\n");TreeMixProducts.matrix(matrix,Set.of("A","B"));
    }
    @Test void normalEntryProducesActionableSkipOrFailure() throws Exception {
        var sink=new PrintStream(new ByteArrayOutputStream());
        Path f=Files.writeString(dir.resolve("in.tsv"),"A B C\n1,3 3,1 2,2\n2,4 0,6 3,3\n");
        for (var pair:List.of(List.of("--block-size","4","3"),List.of("--root","UNKNOWN","2"),
                List.of("--executable",dir.resolve("missing").toString(),"3"))) {
            Path out=dir.resolve(pair.get(0).substring(2));
            assertEquals(Integer.parseInt(pair.get(2)),TreeMixCli.run(new String[]{"fit-original","--counts",f.toString(),
                    "--out",out.toString(),pair.get(0),pair.get(1)},sink,sink));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        }
    }
    private static void gzip(Path p,String text) throws IOException {
        try (var out=new GZIPOutputStream(Files.newOutputStream(p))) {
            out.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
    }
}
