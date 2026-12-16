/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BedopsCliTest {
    @TempDir Path tmp;
    private Path file(String name,String text) throws Exception { return Files.writeString(tmp.resolve(name),text); }
    private int run(String op,String result,String... options) throws Exception {
        var args=new ArrayList<>(List.of(op,"--out",tmp.resolve(result).toString()));
        args.addAll(Arrays.asList(options));
        try (var stream=new PrintStream(OutputStream.nullOutputStream())) {
            return BedopsCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
    private String read(String path) throws Exception { return Files.readString(tmp.resolve(path)); }

    @Test void mixedStepsBedGraphAndStableSignalIds() throws Exception {
        Path path=file("track","#bedGraph section chr10\nchr10 2 5 0\n"+
                "variableStep chrom=chr1 span=2\n8 -0.0\n8 1.2345678\n"+
                "fixedStep chrom=chr2 start=1 step=3 span=2\n3\n2\n");
        assertEquals(0,run("wig2bed","sort","--input",path.toString()));
        assertEquals("chr1\t7\t9\tid-2\t-0.000000\nchr1\t7\t9\tid-3\t1.234568\n"+
                "chr10\t1\t5\tid-1\t0.000000\nchr2\t0\t2\tid-4\t3.000000\n"+
                "chr2\t3\t5\tid-5\t2.000000\n",read("sort/converted.bed"));
        assertEquals(0,run("wig2bed","unsort","--input",path.toString(),"--do-not-sort","true","--zero-indexed","true"));
        assertTrue(read("unsort/converted.bed").startsWith("chr10\t2\t5\tid-1\t0.000000\nchr1\t8\t10"));
    }

    @Test void zeroStartMustBeDeclaredAndInvalidDataDoNotPublishPartialResults() throws Exception {
        Path path=file("track","chr1 2 4 3\nchr1 0 2 1\n");
        assertEquals(2,run("wig2bed","fail","--input",path.toString(),"--do-not-sort","true"));
        assertFalse(Files.exists(tmp.resolve("fail/converted.bed")));
        assertEquals(0,run("wig2bed","pass","--input",path.toString(),"--zero-indexed","true"));
        assertTrue(read("pass/converted.bed").startsWith("chr1\t0\t2\tid-2\t1.000000\n"));
        assertEquals(3,run("wig2bed","absent","--input",tmp.resolve("absent.wig").toString()));
    }

    @Test void externalMergeSortsDuplicateCoordinatesAcrossChunks() throws Exception {
        Path path=tmp.resolve("many.wig");
        try (var out=Files.newBufferedWriter(path)) {
            for (int i=0;i<65_535;i++) out.write("chr2 1 3 1\n");
            out.write("chr3 3 5 3\nchr1 1 2 2\n");
        }
        assertEquals(0,run("wig2bed","sorted","--input",path.toString()));
        try (var r=new BedopsRecords.Reader(tmp.resolve("sorted/converted.bed"))) {
            assertEquals("chr1",r.next().chrom());
            long n=1;
            while (r.next()!=null) n++;
            assertEquals(65_537,n);
        }
    }

    @Test void weightedMeanUsesOverlappingBaseMultiplicityAndSummitRangePreservesEcho() throws Exception {
        Path ref=file("r.bed","chr1\t10\t12\tref\nchr2\t1\t2\tnone\n");
        Path map=file("m.bed","chr1\t6\t8\ta\t1\nchr1\t8\t10\tb\t3\n"+
                "chr1\t10\t11\tc\t2\nchr1\t10\t12\td\t6\nchr1\t14\t15\te\t100\n");
        assertEquals(0,run("bedmap","stats","--reference",ref.toString(),"--map",map.toString(),"--range","2",
                "--operations","echo,echo-map-id,count,indicator,bases,bases-uniq,bases-uniq-f,mean,wmean,sum,min,max,median"));
        assertEquals("chr1\t10\t12\tref|b;c;d|3|1|3|2|1.000000|3.666667|4.666667|11.000000|2.000000|6.000000|3.000000\n"+
                "chr2\t1\t2\tnone||0|0|0|0|0.000000|NAN|NAN|NAN|NAN|NAN|NAN\n",read("stats/mapped.tsv"));
        assertEquals(0,run("bedmap","strict","--reference",ref.toString(),"--map",map.toString(),"--bp-ovr","2",
                "--operations","echo,sum","--delimiter","tab","--skip-unmapped","true","--precision","0"));
        assertEquals("chr1\t10\t12\tref\t6\n",read("strict/mapped.tsv"));
    }

    @Test void nestedReferencesAndRangeOnlyMatchesAndUnsortedTail() throws Exception {
        Path ref=file("r","chr1\t0\t80\nchr1\t1\t5\nchr1\t6\t7\n");
        Path map=file("m","chr1\t3\t5\tx\t4\nchr1\t12\t18\ty\t6\n");
        assertEquals(0,run("bedmap","hits","--reference",ref.toString(),"--map",map.toString(),"--range","2",
                "--operations","count,echo-map-id,sum,wmean,bases"));
        assertEquals("2|x;y|10.000000|5.500000|8\n1|x|4.000000|4.000000|2\n1|x|4.000000|-nan|0\n",read("hits/mapped.tsv"));
        Files.writeString(map,"chr2\t4\t6\nchr2\t1\t3\n");
        assertEquals(2,run("bedmap","bad","--reference",ref.toString(),"--map",map.toString(),"--operations","count"));
        assertFalse(Files.exists(tmp.resolve("bad/mapped.tsv")));
        assertEquals(2,run("bedmap","conflict","--reference",ref.toString(),"--map",map.toString(),"--operations","count",
                "--bp-ovr","1","--range","0"));
    }
    @Test void nestedReferencePreservesOriginalRunningSumCancellation() throws Exception {
        Path refs=file("cancel-ref","chr1\t0\t5\nchr1\t2\t3\n");
        Path map=file("cancel-map","chr1\t1\t2\ta\t1e16\nchr1\t2\t3\tb\t1\nchr1\t3\t4\tc\t-1e16\n");
        assertEquals(0,run("bedmap","cancel","--reference",refs.toString(),"--map",map.toString(),"--operations","sum,mean,wmean"));
        assertTrue(read("cancel/mapped.tsv").startsWith("0.000000|0.000000|"));
        assertTrue(read("cancel/mapped.tsv").endsWith("\n0.000000|0.000000|1.000000\n"));
    }
}
