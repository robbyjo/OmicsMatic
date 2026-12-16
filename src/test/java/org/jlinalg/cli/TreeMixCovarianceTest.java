/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TreeMixCovarianceTest {
    @TempDir Path tmp;
    private static final String INPUT="B A\n4,0 0,4\n2,2 2,2\n0,0 1,0\n4,0 4,0\n1,1 1,1\n";
    private record Run(int status,String messages,Path out) {}
    private Path file(String name,String text) throws IOException {
        Path p=tmp.resolve(name);
        if (name.endsWith(".gz")) {
            try(var o=new GZIPOutputStream(Files.newOutputStream(p))) {o.write(text.getBytes(StandardCharsets.UTF_8));}
        } else Files.writeString(p,text);
        return p;
    }
    private Run run(String matrix,String... extra) throws IOException {
        String id=UUID.randomUUID().toString();
        Path output=tmp.resolve(id);
        var args=new ArrayList<>(List.of("covariance","--counts",file(id+".gz",matrix).toString(),"--out",output.toString()));
        args.addAll(List.of(extra));
        var buf=new ByteArrayOutputStream();
        try(var p=new PrintStream(buf)) {
            return new Run(TreeMixCovariance.run(args.toArray(String[]::new),p,p),buf.toString(StandardCharsets.UTF_8),output);
        }
    }
    private static List<String[]> table(Run r,String file) throws IOException {
        assertEquals(0,r.status,r.messages);
        return Files.readAllLines(r.out.resolve(file+".tsv")).stream().map(x->x.split("\\t")).toList();
    }
    private static double cell(Run r,String matrix,int row,int col) throws IOException {
        return Double.parseDouble(table(r,matrix).get(row+1)[col+1]);
    }
    @Test void completeBlocksAndMissingCenteredSitesKeepFullBlockDivisor() throws Exception {
        Run r=run(INPUT,"--block-size","2","--sample-correction","false");
        assertArrayEquals(new String[]{"population","A","B"},table(r,"covariance").get(0));
        assertEquals(.0625,cell(r,"covariance",0,0),1e-15);
        assertEquals(-.0625,cell(r,"covariance",1,0),1e-15);
        assertEquals(.0625,cell(r,"covariance-se",0,1),1e-15);
        assertTrue(r.messages.contains("trailing sites"));
        assertTrue(r.messages.contains("0,0"));
        var counts=TreeMixCovariance.validateCounts(file("preflight",INPUT));
        assertEquals(List.of("B","A"),counts.populations());assertEquals(5,counts.sites());
    }
    @Test void sampleCorrectionUsesObservedDataFromTheTailAndHaploidSite() throws Exception {
        Run r=run(INPUT,"--block-size","2");
        double correction=(5d/84+1d/18)/4;
        assertEquals(.0625-correction,cell(r,"covariance",0,0),1e-15);
        assertEquals(-.0625+correction,cell(r,"covariance",1,0),1e-15);
        assertEquals(.0625,cell(r,"covariance-se",0,1),1e-15);
        List<String[]> pops=table(r,"populations");
        assertEquals(1.5,Double.parseDouble(pops.get(1)[3]),0);
        assertEquals(1d/3,Double.parseDouble(pops.get(1)[4]),1e-15);
        assertEquals("1",pops.get(2)[2]);
    }
    @Test void standardizedOnlyChangesCompleteInformativeSites() throws Exception {
        Run r=run(INPUT,"--block-size","2","--sample-correction","false","--scale","true");
        assertEquals(.25,cell(r,"covariance",0,0),1e-15);
        assertEquals(.25,cell(r,"covariance-se",0,0),1e-15);
        assertTrue(r.messages.contains("all-first-allele"));
    }
    @Test void subtractsNamedModelFromStockPrintedObservedPrecision() throws Exception {
        String input="B A C\n1,0 0,1 0,1\n1,0 0,1 0,1\n";
        Path model=file("model.gz","C B A\nA 0 0 .03\nC .05 0 0\nB 0 .01 0\n");
        Run r=run(input,"--sample-correction","false","--model-cov",model.toString());
        assertEquals(4d/9,cell(r,"covariance",1,1),1e-15);
        assertEquals(.444444-.01,cell(r,"residuals",1,1),1e-15);
        assertEquals(.111111-.03,cell(r,"residuals",0,0),1e-15);
        assertEquals(-.222222,cell(r,"residuals",1,2),1e-15);
    }
    @Test void noCompleteBlockAndOneBlockHaveDifferentOutcomes() throws Exception {
        assertEquals(2,run(INPUT,"--block-size","6").status);
        Run one=run(INPUT,"--block-size","5");
        assertTrue(Double.isNaN(cell(one,"covariance-se",1,1)));
        assertTrue(one.messages.contains("One complete block"));
        Run bad=run("A B\n1,1 0,0\n2,0 0,0\n");
        assertEquals(0,cell(bad,"covariance",0,1),0);
        assertTrue(bad.messages.contains("no observed alleles"));
    }
    @Test void rejectsInvalidCountsAndModelMembershipWithoutPartialMatrices() throws Exception {
        for(String s:List.of("A B\n0,1 -1,2\n","A A\n0,1 0,1\n","A B\n2 0,1\n","A B\n0,1\n",
                "A B\n2147483647,1 0,0\n","A B\n0,1,3 0,1\n")) {
            Run r=run(s);assertEquals(2,r.status);assertFalse(Files.isRegularFile(r.out.resolve("covariance.tsv")));
        }
        for(String s:List.of("A C\nA 1 0\nC 0 1\n","A B\nA 0 2\nB 3 0\n","A B\nA 0 0\nA 0 0\n",
                "A B\nA NaN 0\nB 0 0\n")) {
            Run r=run(INPUT,"--model-cov",file(UUID.randomUUID()+".tsv",s).toString());
            assertEquals(2,r.status);assertFalse(Files.isRegularFile(r.out.resolve("covariance.tsv")));
        }
    }
}
