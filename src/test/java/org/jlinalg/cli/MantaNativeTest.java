/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MantaNativeTest {
    @TempDir Path temp;
    Path file(String name,String data) throws IOException {
        Path p=temp.resolve(name);Files.writeString(p,data);return p;
    }
    int run(String op,String out,String... args) {
        List<String> opts=new ArrayList<>(List.of(op,"--out",temp.resolve(out).toString()));
        opts.addAll(List.of(args));return MantaCli.run(opts.toArray(String[]::new),System.out,System.err);
    }
    static final String HEADER="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    static final String A="8\t100\tA\tG\tG]11:202]\t.\tPASS\tSVTYPE=BND;MATEID=B;CIPOS=0,2";
    static final String B="11\t200\tB\tG\tG]8:102]\t.\tPASS\tSVTYPE=BND;MATEID=A;CIPOS=0,2";
    Path vcf(String header,String... rows)throws IOException {
        return file("in.vcf","##fileformat=VCFv4.1\n"+header+"\n"+String.join("\n",rows)+"\n");
    }
    String read(String name)throws IOException {return Files.readString(temp.resolve(name));}
    @Test void reciprocalConfidencePairsAndOriginalSampleEvidence() throws Exception {
        String gt="\tPR:SR\t16,0:.\t10,4:2,3";
        Path input=vcf(HEADER+"\tFORMAT\tN\tT",A+gt,B+gt);
        Path bed=file("loci.bed","11\t201\t202\tright_ci\n8\t100\t101\tleft_ci\n");
        assertEquals(0,run("review-loci","point","--vcf",input.toString(),"--targets",bed.toString()));
        assertTrue(read("point/evidence.tsv").contains("reciprocal_confidence\tOUTSIDE"));
        assertEquals(0,run("review-loci","ci","--vcf",input.toString(),"--targets",bed.toString(),"--coordinates","confidence"));
        String results=read("ci/candidates.vcf");
        assertTrue(results.endsWith(A+gt+"\n"+B+gt+"\n"));
        assertTrue(read("ci/support.tsv").contains("A\tT\t10\t4\t2\t3\t."));
        assertTrue(read("ci/support.tsv").contains("B\tN\t16\t0\t.\t.\t."));
        assertTrue(read("ci/summary.tsv").contains("2\t1\t1\t0\t0\t0\t2\t2"));
        assertTrue(read("ci/matches.tsv").contains("right_ci\t11\t201\t202\tend2"));
    }
    @Test void mixedMateFiltersAndUnsetFilterAreNotPass() throws Exception {
        Path input=vcf(HEADER,A,B.replace("PASS","LowQ"),
            "8\t100\tS\tA\t<INS>\t.\t.\tSVTYPE=INS;END=100");
        Path bed=file("loci.bed","8\t99\t100\tanchor\n");
        assertEquals(0,run("review-loci","pass","--vcf",input.toString(),"--targets",bed.toString()));
        assertTrue(read("pass/summary.tsv").contains("3\t2\t0\t0\t2\t0\t0"));
        assertEquals(0,run("review-loci","all","--vcf",input.toString(),"--targets",bed.toString(),"--filter","all"));
        assertTrue(read("all/summary.tsv").contains("3\t2\t2\t0\t0\t0\t3"));
    }
    @Test void qualifiedIntervalSpansKeepTwoInversionJunctionsSeparate() throws Exception {
        Path input=vcf(HEADER,
            "11\t100\tI3\tG\t<INV>\t.\tPASS\tSVTYPE=INV;END=300;INV3;EVENT=E",
            "11\t105\tI5\tT\t<INV>\t.\tPASS\tSVTYPE=INV;END=305;INV5;EVENT=E",
            "11\t100\tD\tTGG\tT\t.\tPASS\tSVTYPE=DEL");
        Path targets=file("genes.bed","11\t199\t200\tgene\n11\t101\t102\tdeletion_end\n");
        assertEquals(0,run("review-loci","span","--vcf",input.toString(),"--targets",targets.toString(),"--match","span"));
        assertTrue(read("span/summary.tsv").contains("3\t3\t3\t0\t0\t0\t3"));
        assertTrue(read("span/matches.tsv").contains("I5\t.\tgene\t11\t199\t200\tspan"));
        assertTrue(read("span/matches.tsv").contains("D\t.\tdeletion_end\t11\t101\t102\tend2"));
    }
    @Test void incompletePairsAreVisibleAndNeverReconstructed() throws Exception {
        Path input=vcf(HEADER,A,B.replace("G]8:102]","[8:102[G"),
                "11\t120\tno-mate\tA\tA[8:12[\t.\tPASS\tSVTYPE=BND;MATEID=gone");
        Path bed=file("t.bed","8\t0\t9999\tall\n");
        assertEquals(0,run("review-loci","bad","--vcf",input.toString(),"--targets",bed.toString()));
        assertTrue(read("bad/evidence.tsv").contains("discordant_mate_coordinates_or_sides\tUNRESOLVED"));
        assertTrue(read("bad/evidence.tsv").contains("missing_mate_record\tUNRESOLVED"));
        assertTrue(read("bad/summary.tsv").contains("3\t2\t0\t0\t0\t2\t0"));
    }
    @Test void erroneousGenotypeHeaderFailsAtomically() throws Exception {
        Path input=vcf(HEADER+"\tFORMAT\tT",A+"\tPR\t10,5\t8,0");
        Path bed=file("loci.bed","8\t99\t100\tanchor\n");
        assertEquals(2,run("review-loci","bad","--vcf",input.toString(),"--targets",bed.toString()));
        assertFalse(Files.exists(temp.resolve("bad/candidates.vcf")));
        assertTrue(read("bad/WARNINGS.md").contains("Verify sample identities"));
    }
    @Test void originalFrequencyHeaderRoundingAndUndefinedCounts() throws Exception {
        Path counts=file("counts.tsv","id\tS\ta\tb\tpub\t\t\t\t\n"+
                "x\t14\t19\t15\t0.451612903\ny\t0\t2\t0\t0\nz\t0\t0\t0\t.\nw\tNA\t3\t2\t.\n");
        assertEquals(0,run("read-frequency","freq","--input",counts.toString(),"--support-column","S",
                "--ref-a-column","a","--ref-b-column","b","--reported-column","pub"));
        String[] lines=read("freq/results.tsv").split("\n");
        assertEquals(14.0/31,Double.parseDouble(lines[1].split("\t")[5]));
        assertTrue(lines[2].endsWith("0.0\t0.0\tESTIMATED"));
        assertTrue(lines[3].endsWith("ZERO_DENOMINATOR"));
        assertTrue(lines[4].endsWith("MISSING_COUNTS"));
        assertTrue(read("freq/summary.tsv").contains("4\t2\t2\t2\t"));
    }
    @Test void repeatedPatientRowsRemainDistinctAndBedEndsAreExclusive() throws Exception {
        Path input=file("in.bedpe","CHROM_A\tSTART_A\tEND_A\tCHROM_B\tSTART_B\tEND_B\tID\tGENE_A\n"+
                "chr18\t9\t10\tchr14\t50\t51\tP1\tBCL2\n"+
                "chr18\t10\t11\tchr8\t99\t100\tP1\tMYC\n");
        Path bed=file("t.bed","chr18\t10\t11\tB\nchr8\t99\t100\tM\n");
        assertEquals(0,run("review-bedpe","intervals","--input",input.toString(),"--targets",bed.toString()));
        assertTrue(read("intervals/evidence.tsv").contains("1\tP1\tchr18\t9\t10\tchr14\t50\t51\tOUTSIDE\t0"));
        assertTrue(read("intervals/evidence.tsv").contains("2\tP1\tchr18\t10\t11\tchr8\t99\t100\tSELECTED\t2"));
        assertEquals(2,read("intervals/candidates.bedpe").lines().count());
    }
}
