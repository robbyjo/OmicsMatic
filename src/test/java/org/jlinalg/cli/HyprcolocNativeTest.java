/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HyprcolocNativeTest {
    @TempDir Path temp;
    static final String B = "variant\tA\tB\tC\nv1\t.42\t.35\t.038\nv2\t.14\t.29\t.023\nv3\t.025\t.10\t.30\nv4\t.04\t.03\t.02\n";
    static final String S = "variant\tA\tB\tC\nv1\t.05\t.05\t.05\nv2\t.05\t.05\t.05\nv3\t.05\t.05\t.05\nv4\t.05\t.05\t.05\n";

    Path file(String name,String data) throws IOException {
        return Files.writeString(temp.resolve(name),data);
    }
    HyprcolocNative.Input fixture() throws IOException {
        return HyprcolocNative.read(file("b",B),file("s",S),"B");
    }
    int run(String name,Path b,Path s,String... more) {
        var args=new ArrayList<>(List.of("--betas",b.toString(),"--ses",s.toString(),"--out",temp.resolve(name).toString()));
        args.addAll(Arrays.asList(more));
        try (var stream=new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return HyprcolocNative.run(args.toArray(String[]::new),stream,stream);
        }
    }
    HyprcolocNative.Evidence score(HyprcolocNative.Input input,List<Integer> group,boolean unif) throws IOException {
        return HyprcolocNative.evaluate(input,group,new HyprcolocNative.Settings(.0001,.98,unif,false,.5,.5));
    }
    @Test void threeTraitPriorAndBinaryWidthAgreeWithGenuineRelease() throws IOException {
        var e=score(fixture(),List.of(0,1,2),false);
        assertEquals(.01598015055356241,e.regional(),2e-15);
        assertEquals(7.560780526087722e-7,e.regional()*e.alignment(),2e-17);
        assertEquals(3.40221331145251e-16,e.scores()[1],1e-28);
        assertEquals(0,e.lead());
        assertEquals(2,e.regionalDrop());
    }
    @Test void uniformAndTwoTraitAlignmentConstantsFollowOriginal() throws IOException {
        var input=fixture();
        var three=score(input,List.of(0,1,2),true);
        assertEquals(3.127428506445644e-7,three.regional()*three.alignment(),2e-17);
        var two=score(input,List.of(0,1),true);
        assertEquals(.9998790473474456,two.regional()*two.alignment(),2e-14);
        var twoDefault=score(input,List.of(0,1),false);
        assertEquals(.9999981655506237,twoDefault.regional()*twoDefault.alignment(),2e-14);
    }
    @Test void clusteringAndFixedSetHaveDifferentResults() throws IOException {
        var b=file("b",B); var s=file("s",S);
        assertEquals(0,run("bb",b,s,"--binary-traits","B"));
        var bb=Files.readAllLines(temp.resolve("bb/results.tsv"));
        assertEquals(2,bb.size());
        assertTrue(bb.get(1).startsWith("1\tA, B\t"));
        assertEquals(0,run("all",b,s,"--binary-traits","B","--branch-bound","false"));
        assertTrue(Files.readAllLines(temp.resolve("all/results.tsv")).get(1).startsWith("1\tA, B, C\t"));
        var scores=Files.readAllLines(temp.resolve("all/snp-scores.tsv"));
        assertEquals("iteration\tvariant\tprobability",scores.get(0));
        assertEquals(5,scores.size());
    }
    @Test void indistinguishableVariantsKeepSourceOrderAndNoSignalIsReported() throws IOException {
        Path b=file("b","variant\tA\tB\nz\t0\t0\na\t0\t0\n");
        Path s=file("s","variant\tA\tB\nz\t1\t1\na\t1\t1\n");
        assertEquals(0,run("none",b,s));
        assertTrue(Files.readAllLines(temp.resolve("none/results.tsv")).get(1).startsWith("1\tNone\tNA\t"));
        assertEquals(1,Files.readAllLines(temp.resolve("none/snp-scores.tsv")).size());
        assertEquals(0,run("fixed",b,s,"--branch-bound","false"));
        assertEquals("z",Files.readAllLines(temp.resolve("fixed/results.tsv")).get(1).split("\t")[4]);
        assertEquals("1\tz\t0.5",Files.readAllLines(temp.resolve("fixed/snp-scores.tsv")).get(1));
    }
    @Test void rejectsMisalignmentMissingZeroAndUnknownTraits() throws IOException {
        Path b=file("b",B), s=file("s",S);
        assertEquals(2,run("zero",b,file("bad",S.replaceFirst("0?\\.05","0"))));
        assertEquals(2,run("dup",b,file("bad",S.replace("v2","v1"))));
        assertEquals(2,run("missing",file("bad",B.replace(".42","NA")),s));
        assertEquals(2,run("unknown",b,s,"--binary-traits","wrong"));
        assertEquals(2,run("p",b,s,"--prior-2","1"));
        assertEquals(2,run("thresh",b,s,"--uniform-priors","true","--reg-threshold",".5"));
    }
    @Test void supportsGzipMatricesAndStrictThresholdEquality() throws IOException {
        Path b=temp.resolve("b.gz"),s=temp.resolve("s.gz");
        try(var z=new GZIPOutputStream(Files.newOutputStream(b))){z.write(B.getBytes(java.nio.charset.StandardCharsets.UTF_8));}
        try(var z=new GZIPOutputStream(Files.newOutputStream(s))){z.write(S.getBytes(java.nio.charset.StandardCharsets.UTF_8));}
        assertEquals(0,run("gzip",b,s,"--reg-threshold","1","--align-threshold","1"));
        assertTrue(Files.readAllLines(temp.resolve("gzip/results.tsv")).stream().skip(1)
            .allMatch(row->row.split("\t")[1].equals("None")));
    }
}
