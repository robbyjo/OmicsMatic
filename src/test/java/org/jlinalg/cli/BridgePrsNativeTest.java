/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BridgePrsNativeTest {
    @TempDir Path dir;
    private final PrintStream quiet = new PrintStream(OutputStream.nullOutputStream());
    private Path file(String n,String s) throws Exception {Path f=dir.resolve(n);Files.writeString(f,s);return f;}
    private int run(String op,String dest,String... options) {
        var a=new ArrayList<>(List.of(op,"--out",dir.resolve(dest).toString()));a.addAll(List.of(options));
        return BridgePrsNative.run(a.toArray(String[]::new),quiet,quiet);
    }
    private Path variants(String n,String body) throws Exception {
        return file(n,"snp\teffect.allele\tref.allele\taf\tbeta\n"+body);
    }
    private double[] means(String n) throws Exception {
        return Files.readAllLines(dir.resolve(n+"/weights.tsv")).stream().skip(1)
                .mapToDouble(s->Double.parseDouble(s.split("\t")[5])).toArray();
    }
    private Path fit() throws Exception {
        Path a=variants("source.tsv","v1 A G .2 .1\nv2 T C .3 -.2\n");
        Path m=file("ld.tsv","snp v2 v1\nv2 .4 .06\nv1 .06 .25\n");
        assertEquals(0,run("fit-locus","fit","--variants",a.toString(),"--ld",m.toString(),"--lambda",".5"));
        assertArrayEquals(new double[]{.099634888438133895,-.14750507099391480},means("fit"),1e-14);
        return m;
    }

    @Test void labeledCovarianceAndActualRTransfer() throws Exception {
        Path ld=fit(), t=variants("target.tsv","v1 A G .2 .15\nv2 T C .3 -.11\n");
        assertEquals(0,run("transfer-locus","transfer","--prior",dir.resolve("fit").toString(),"--variants",
                t.toString(),"--ld",ld.toString(),"--prior-weight","1.7"));
        assertArrayEquals(new double[]{.13319906038910684,-.14654018634866756},means("transfer"),1e-14);
    }

    @Test void partialPriorProjectsFullInformationBeforeSubsettingAndFlipsAlleles() throws Exception {
        fit();
        Path t=variants("target.tsv","v1 G A .8 -.15\nv2 T C .995 .5\n");
        Path ld=file("target-ld","snp v1 v2\nv1 .25 -.06\nv2 -.06 .4\n");
        assertEquals(0,run("transfer-locus","sub","--prior",dir.resolve("fit").toString(),
                "--variants",t.toString(),"--ld",ld.toString(),"--prior-weight","1.7"));
        assertArrayEquals(new double[]{(.15*.32+1.7*(.1*.32))/(.25+1.7*.41)},means("sub"),1e-14);
        assertTrue(Files.readString(dir.resolve("sub/weights.tsv")).contains("v1\tA\tG"));
    }

    @Test void rejectsSingularSourceAndMisalignedCovariance() throws Exception {
        Path t=variants("v","q A C .3 .2\nr G T .4 .4\n"),ld=file("sing","snp q r\nq .4 .4\nr .4 .4\n");
        assertEquals(2,run("fit-locus","bad","--variants",t.toString(),"--ld",ld.toString(),"--lambda","0"));
        assertFalse(Files.exists(dir.resolve("bad/weights.tsv")));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("singular"));
        assertEquals(3,run("fit-locus","missing","--variants",t.toString(),"--ld",dir.resolve("absent").toString()));
    }

    private Path genotypes() throws Exception {
        Path root=dir.resolve("panel");
        StringBuilder fam=new StringBuilder();
        for(int i=0;i<12;i++)fam.append("F i").append(i).append(i<10?" 0 0":" i0 i1").append(" 2 -9\n");
        file("panel.fam",fam.toString());
        file("panel.bim","1 a 0 10 A G\n1 b 0 20 C T\n");
        // A1 calls for a: missing,1,2,0,1,1,1,1,1,1,0,0. For b every call is two copies of C.
        Files.write(dir.resolve("panel.bed"),new byte[]{108,27,1,(byte)201,(byte)170,(byte)250,0,0,0});
        return root;
    }

    @Test void scoringMatchesFounderMeanAndPublishedObservedAlleleMultiplier() throws Exception {
        Path bed=genotypes(), w=file("weights","snp effect.allele ref.allele effect\na A G 2\nb T C -.5\nabsent A C 1\n");
        assertEquals(0,run("score-weights","scores","--bfile",bed.toString(),"--weights",w.toString()));
        String[] first=Files.readAllLines(dir.resolve("scores/scores.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"score","F","i0","2","4","0"},java.util.Arrays.copyOf(first,6));
        assertEquals(.5,Double.parseDouble(first[6]),1e-14);
        assertEquals(2,Double.parseDouble(first[7]),1e-14);
        assertEquals(1,Double.parseDouble(first[8]),1e-14);
        assertTrue(Files.readString(dir.resolve("scores/model-coverage.tsv")).contains("score\t3\t1\t0\t0\t0\t2"));
    }

    @Test void referenceFitUsesPairwiseCovarianceAndFilteredReferenceIds() throws Exception {
        Path bed=genotypes(),v=file("v","snp effect.allele ref.allele beta\na G A -.12\n");
        var keep=new StringBuilder("FID IID\n");
        for(int i=0;i<10;i++) keep.append("F i").append(i).append('\n');
        Path ids=file("ld.ids",keep.toString());
        assertEquals(0,run("fit-locus","gfit","--variants",v.toString(),"--bfile",bed.toString(),"--keep",ids.toString()));
        // Nine nonmissing calls; their mean count is one, and their sample variance is 2/8.
        assertArrayEquals(new double[]{-.12*.5/(.25+.5)},means("gfit"),1e-14);
    }

    @Test void multipleModelsAreEvaluatedSeparatelyAndReportOtherAlleleMismatch() throws Exception {
        Path bed=genotypes();
        file("a","snp effect.allele ref.allele effect\na G T -.1\n");
        file("b","snp effect.allele ref.allele effect\nb C T .3\n");
        Path manifest=file("models","model\tfile\nm1\ta\nm2\tb\n");
        assertEquals(0,run("score-weights","both","--bfile",bed.toString(),"--models",manifest.toString()));
        var rows=Files.readAllLines(dir.resolve("both/scores.tsv"));
        assertEquals(25,rows.size());
        assertTrue(rows.get(13).startsWith("m2\tF\ti0\t2\t2\t2\t"));
        assertTrue(Files.readString(dir.resolve("both/WARNINGS.md")).contains("other-allele"));
    }
}
