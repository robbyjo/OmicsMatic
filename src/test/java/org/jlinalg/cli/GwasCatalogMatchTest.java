/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GwasCatalogMatchTest {
    @TempDir Path dir;
    private static final String INPUT="id\ttrait\tchrom\tstart\tend\tp\n";
    // Deliberately reorder CHR_ID and CHR_POS relative to the raw EBI release.
    private static final String HEAD="STUDY ACCESSION\tCHR_POS\tSNPS\tCHR_ID\tP-VALUE\tMAPPED_TRAIT\t"
            +"MAPPED_TRAIT_URI\tDISEASE/TRAIT\tCNV\n";
    private static String ref(String study,int pos,String snp,String p) {
        return study+"\t"+pos+"\t"+snp+"\t1\t"+p+"\tBMI, weight\tu, v\tQuoted \"trait\tN\n";
    }
    private Path file(String key) { return dir.resolve(key+".tsv"); }
    private void put(String key,String contents) throws IOException { Files.writeString(file(key),contents); }
    private String run(int expected,String mode,String dest,String... extra) {
        var args=new ArrayList<>(List.of("catalog-match",mode,"--input",file("input").toString(),
                "--build","GRCh38","--catalog",file("catalog").toString(),"--release","2024-03-11",
                "--out",dir.resolve(dest).toString()));
        if (mode.equals("tpmi")) args.addAll(List.of("--mapping",file("mapping").toString()));
        if (mode.equals("cnv")) args.addAll(List.of("--ancestry",file("ancestry").toString()));
        args.addAll(List.of(extra));
        var buf=new ByteArrayOutputStream();
        try (var log=new PrintStream(buf)) {
            int rc=JLinAlgCli.run(args.toArray(String[]::new),log,log);
            assertEquals(expected,rc,buf.toString());
        }
        return buf.toString();
    }
    private String read(String path) throws IOException { return Files.readString(dir.resolve(path)); }
    private void base() throws IOException {
        put("input",INPUT+"a\tt\tchr1\t1000001\t1000001\t0\n");
        put("mapping","trait\tterm\nt\tBMI\nt\tweight\n");
        put("catalog",HEAD+ref("A",1,"rs1","4.999999999999999999e-8")
                +ref("B",2000001,"rs2","1e-420")+ref("C",2000002,"rs3","1e-11")
                +ref("D",42,"rs4","5e-8")+ref("E",2,"rs1","8e-22"));
    }

    @Test void tpmiIncludesBoundaryAndCountsRowsStudiesAndVariantsSeparately() throws Exception {
        base();
        assertTrue(run(0,"tpmi","ok").contains("LD INCOMPLETE"));
        assertTrue(read("ok/signals.tsv").contains("MATCH_LD_INCOMPLETE\t3\t3\t2\t0\tNA\t2\t2"));
        String matches=read("ok/matches.tsv");
        assertTrue(matches.contains("rs2\t1\t2000001\t1000000"));
        assertTrue(matches.contains("BMI | weight"));
        assertFalse(matches.contains("rs3") || matches.contains("rs4"));
        assertTrue(read("ok/skipped.tsv").contains("OUTSIDE_P_THRESHOLD"));
    }

    @Test void missingMappingAndNoHitDoNotImplyLowLd() throws Exception {
        base();
        put("input",INPUT+"missing\tu\t1\t12\t12\t1\nabsent\tv\t1\t1\t1\t0\nremote\tt\t2\t22\t22\t0\n");
        put("mapping","trait\tterm\nt\tBMI\nv\tbmi\n");
        run(0,"tpmi","test");
        String s=read("test/signals.tsv");
        for (String state:List.of("NO_TRAIT_MAPPING","TERM_ABSENT_FROM_REFERENCE","NO_MATCH_IN_INPUTS"))
            assertTrue(s.contains(state),s);
    }

    @Test void maximumLdRequiresCompleteCoverageForLowAndStrictlyLessThanPointOne() throws Exception {
        base();
        String a="id\tsnp\tr2\na\trs1\t0.01\n";
        int i=0;
        for (String second:List.of("","a\trs2\t0.099999999999999999\n","a\trs2\t0.1\n")) {
            put("pairs",a+second);
            run(0,"tpmi","d"+i,"--ld",file("pairs").toString());
            assertTrue(read("d"+i+"/signals.tsv").contains(
                    List.of("MATCH_LD_INCOMPLETE","MATCH_ALL_R2_LT_0.1","MATCH_R2_GE_0.1").get(i)));
            i++;
        }
    }

    @Test void cnvUsesIntervalEndsAndInitialStudiesOnly() throws Exception {
        put("ancestry","STAGE\tBROAD ANCESTRAL CATEGORY\tSTUDY ACCESSION\ninitial\tEuropean\tA\n"
                +"initial\tEuropean\tB\ninitial\tEast Asian\tB\nreplication\tEuropean\tC\nreplication\tNR\tA\n");
        put("input",INPUT+"wide\tall\t1\t1000001\t6000001\t1e-7\nshort\tall\t1\t4000000\t4000010\t0\n"
                +"excluded\tall\t1\t4000000\t4000010\t1e-6\n");
        put("catalog",HEAD+ref("A",1,"rs1","1e-5")+ref("A",7000001,"rs2","1e-7")+ref("A",7000002,"rs3","1e-9")
                +ref("B",4000005,"rs4","1e-10")+ref("C",4000002,"rs5","1e-12")+ref("A",4000003,"rs6","1e-9"));
        run(0,"cnv","exclusive");
        String s=read("exclusive/matches.tsv");
        assertFalse(s.contains("rs3") || s.contains("rs4") || s.contains("rs5"));
        assertTrue(s.contains("rs1") && s.contains("rs2") && s.contains("rs6"));
        assertTrue(read("exclusive/signals.tsv").contains("QUERY_P_OUTSIDE_THRESHOLD"));
        assertEquals(5,s.lines().count());
        run(0,"cnv","any","--ancestry-policy","any");
        assertEquals(7,read("any/matches.tsv").lines().count());
        assertTrue(read("any/WARNINGS.md").contains("Mixed discovery"));
    }

    @Test void interactionAndJointTestsRemainSeparate() throws Exception {
        put("input",INPUT+"g\tBMI\t1\t95\t95\t4e-9\n");
        put("catalog","test\ttrait\tpubmed\tchrom\tpos\tp\nG×E interaction\tBMI\t41\t1\t100\t3e-8\n"
                +"joint test\tBMI\t44\t1\t95\t1e-9\nG×E interaction\tBMI\t45\t1\t101\t1e-10\n");
        run(0,"gxe","valid","--radius","5");
        assertEquals(2,read("valid/matches.tsv").lines().count());
        assertTrue(read("valid/skipped.tsv").contains("NOT_CURATED_INTERACTION"));
        assertTrue(read("valid/signals.tsv").contains("INTERACTION_IN_WINDOW"));
    }

    @Test void gzipAndInvalidReferenceRowsAreAuditable() throws Exception {
        base();
        Path zipped=dir.resolve("reordered.tsv.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(zipped))) {
            out.write((HEAD+ref("A",11,"rs1; rs2","3e-7").replace("3e-7","1e-9")
                    +ref("A",10,"rs2","NaN")).getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var args=new String[]{"tpmi","--input",file("input").toString(),"--mapping",file("mapping").toString(),
                "--build","GRCh38","--release","test","--catalog",zipped.toString(),"--out",dir.resolve("bad").toString()};
        try (var silent=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(0,GwasCatalogMatch.run(args,silent,silent));
        }
        assertTrue(read("bad/WARNINGS.md").contains("UNREPORTABLE"));
        assertTrue(read("bad/signals.tsv").contains("NO_ELIGIBLE_REFERENCE"));
        assertTrue(read("bad/skipped.tsv").contains("AMBIGUOUS_VARIANT"));
    }

    @Test void malformedInputsMissingFilesAndOverwriteAreDistinct() throws Exception {
        assertTrue(run(3,"tpmi","missing").contains("SKIP3"));
        base();
        run(0,"tpmi","ok");
        String before=read("ok/matches.tsv");
        run(2,"tpmi","ok");
        assertEquals(before,read("ok/matches.tsv"));
        put("pairs","id\tsnp\tr2\na\trs1\t0.1\na\trs1\t0.2\n");
        assertTrue(run(2,"tpmi","conflict","--ld",file("pairs").toString()).contains("Duplicate LD"));
        put("input",INPUT+"q\tt\t1\t-1\t10\t0\n");
        run(2,"tpmi","wrong");
        assertFalse(Files.exists(dir.resolve("wrong/matches.tsv")));
    }
}
