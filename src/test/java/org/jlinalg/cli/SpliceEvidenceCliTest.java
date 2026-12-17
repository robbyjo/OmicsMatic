/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SpliceEvidenceCliTest {
    @TempDir Path root;
    private static final String SCORES="acceptor_score_plus\tdonor_score_plus\tacceptor_score_minus\tdonor_score_minus\t"+
            "acceptor_score_alphagenome_plus\tdonor_score_alphagenome_plus\tacceptor_score_alphagenome_minus\tdonor_score_alphagenome_minus\n";
    private static final String RARE="variant_id\tmaf\tis_snp\tvep\t"+SCORES;
    private static final String FINE="variant_id\tpip\tvep\t"+SCORES;
    private static final String ZERO="0\t0\t0\t0\t0\t0\t0\t0\n";
    private static final String LOSS="variant_id\tevent_id\tloss_type\tloss_score\tnearby_in_frame\tgain_score\n";
    private static final String FIRST="v\t1\tdonor\t0.6\tyes\t0.2\n";
    private static final String A="x\t0.005\tyes\tmissense_variant\t"+ZERO;

    List<String[]> run(int status,String op,String text) throws Exception {
        Path input=root.resolve("data.tsv.gz"), dest=root.resolve("out");
        if (text!=null) try (var out=new GZIPOutputStream(Files.newOutputStream(input))) {
            out.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var bytes=new ByteArrayOutputStream();
        var log=new PrintStream(bytes);
        assertEquals(status,SpliceEvidenceCli.run(new String[]{op,"--input",input.toString(),"--out",dest.toString()},
                log,log),bytes.toString());
        if (status!=0) {
            String marker=status==3 ? "SKIP3" : "FAIL2";
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            assertTrue(bytes.toString().contains(marker));
            assertFalse(Files.exists(dest.resolve("summary.tsv")));
            assertFalse(Files.exists(dest.resolve("evidence.tsv")));
            return List.of();
        }
        return Files.readAllLines(dest.resolve("evidence.tsv")).stream().skip(1).map(s->s.split("\t")).toList();
    }

    int count(String key) throws Exception {
        for (String line:Files.readAllLines(root.resolve("out/summary.tsv"))) {
            String[] row=line.split("\t");
            if (row[0].equals(key)) return Integer.parseInt(row[1]);
        }
        throw new AssertionError(key);
    }

    @Test void strictLossDeltaAndIndependentReasons() throws Exception {
        var rows=run(0,"pangolin",LOSS+FIRST+"v\t2\tacceptor\t0.6\tyes\t0.20001\n"+
                "y\t1\tdonor\t0.59\tyes\t0.19\nz\t1\tacceptor\t0.59\tyes\t0.2\n");
        assertEquals(List.of("NO","YES","YES","YES"),rows.stream().map(r->r[11]).toList());
        assertEquals(3,count("variants"));
        assertEquals(2,count("low"));
        assertEquals(2,count("rescue"));
        assertEquals(1,count("both"));
        assertEquals(3,count("excluded"));
    }

    @Test void signedConventionAndMagnitude() throws Exception {
        String header=LOSS.strip()+"\trescue_delta\n", x="\tdonor\t0.6\tyes\t1\t";
        var rows=run(0,"pangolin",header+"a\t1"+x+"NA\na\t2"+x+"-0.4\na\t3"+x+"0.4\n");
        assertEquals(List.of("UNKNOWN","YES","NO"),rows.stream().map(r->r[11]).toList());
        assertEquals(1,count("ambiguous_delta"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("rescue_delta"));
    }

    @Test void unknownIsNotZeroAndUnrelatedIsOutside() throws Exception {
        var rows=run(0,"pangolin",LOSS+"v\t1\tdonor\tNA\tno\tNA\nv\t2\tdonor\t0.9\tno\t0.85\n"+
                "v\t3\tacceptor\t0.4\tyes\tNA\nv\t4\tother\tNA\tNA\tNA\n");
        assertEquals(List.of("UNKNOWN","NO","YES","NA"),rows.stream().map(r->r[11]).toList());
        assertEquals(1,count("unresolved"));
    }

    @Test void strictMafAndSnpStatus() throws Exception {
        var rows=run(0,"rare",RARE+A+"y\t0.01\tyes\tmissense_variant\t"+ZERO+
                "z\t0.009\tno\tmissense_variant\t"+ZERO+"t\t0.009\tNA\tmissense_variant\t"+ZERO);
        assertEquals(List.of("YES","NO","NO","UNKNOWN"),rows.stream().map(r->r[14]).toList());
        assertEquals(3,count("in_range"));
        assertEquals(1,count("selected"));
    }

    @Test void exactVepTermsAndLiteralRegion() throws Exception {
        var rows=run(0,"rare",RARE+"x\t0\tyes\tsplice_donor_region_variant\t"+ZERO+
                "y\t0\tyes\tintron_variant,splice_region_variant\t"+ZERO+
                "z\t0\tyes\tmissense_variant&splice_region_variant\t"+ZERO);
        assertEquals(List.of("NO","YES","YES"),rows.stream().map(r->r[14]).toList());
        assertEquals(2,count("splice_region"));
        assertEquals(1,count("additional_region_hits"));
        assertEquals(0,count("splice"));
    }

    @Test void foldRepeatedContextsAndUseMagnitudes() throws Exception {
        var rows=run(0,"rare",RARE+A+"x\t5e-3\tyes\tother\t0\t-0.101\t0\t0\t0\t0\t0\tNA\n"+
                "x\t0.005\tyes\tother\t0\t0\t0\t0\t0\t0\t0.34\t0\n");
        assertEquals(1,rows.size());
        assertEquals(1,count("both_predictors"));
        assertEquals(1,count("both"));
        assertEquals("0.101",rows.get(0)[7]);
        assertEquals("0.34",rows.get(0)[8]);
    }

    @Test void strictScoresAndMissingAlphaChannel() throws Exception {
        var rows=run(0,"rare",RARE+"x\t0\tyes\tother\t-0.10\t0.1\t0\t0\t0\t0\t0\t0\n"+
                "y\t0\tyes\tother\t0\t0\t0\t0\t0\t0\tNA\t0\n"+
                "z\t0\tyes\tother\t0\t0\t0\t0\t0\t0\tNA\t-0.100000000000000001\n");
        assertEquals(List.of("NO","UNKNOWN","YES"),rows.stream().map(r->r[14]).toList());
        assertEquals(0,count("positive_only_splice"));
    }

    @Test void fineMapUsesMaximumPipAndNoVepRegionOverride() throws Exception {
        var rows=run(0,"fine-map",FINE+"x\t0.8\tmissense_variant\t"+ZERO+"y\t0.9\tsplice_region_variant\t"+ZERO+
                "z\t0.5\tother\t"+ZERO+"z\t0.81\tother\t0\t0\t0\t0.8\t0\t0\tNA\tNA\n");
        assertEquals(List.of("NO","NO","YES"),rows.stream().map(r->r[14]).toList());
        assertEquals(2,count("in_range"));
    }

    @Test void publishedLabelsWithoutScores() throws Exception {
        var rows=run(0,"published","variant_id\tpip\tis_splice\tis_missense\n"+
                "a\t0.9\tTRUE\tNA\na\t0.99\tNA\tTRUE\nb\t1\tNA\tNA\n");
        assertEquals("NA",rows.get(0)[9]);
        assertEquals("UNKNOWN",rows.get(1)[14]);
        assertEquals(1,count("both"));
        assertEquals(1,count("unresolved"));
    }

    @Test void absent() throws Exception { run(3,"rare",null); }

    @ParameterizedTest @ValueSource(strings={"","v\t1\tdonor\tNaN\tno\t0.6\n","v\t2\tdonor\t1.2\tyes\t0.3\n",
            "v\t2\tunknown\t1\tyes\t0.3\n","v\t2\tdonor\t0\tmaybe\t0.3\n",
            "v\t2\tdonor\t1\tyes\t-0.1\n",FIRST+FIRST})
    void badEvent(String body) throws Exception { run(2,"pangolin",LOSS+body); }

    @ParameterizedTest @ValueSource(strings={"x\t0.51\tyes\tother\t","x\t-0.1\tyes\tother\t",
            "x\t0.1\tyes\tother\t","x\t0.005\tno\tother\t","NA\t0.02\tno\tother\t",
            "x\t0.005\tyes\tother,\t"})
    void badRare(String row) throws Exception { run(2,"rare",RARE+A+row+ZERO); }

    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","-1.001","1.5"})
    void badScore(String value) throws Exception { run(2,"fine-map",FINE+"v\t1\tother\t"+value+ZERO.substring(1)); }

    @Test void rejectInconsistentDelta() throws Exception {
        run(2,"pangolin",LOSS.strip()+"\trescue_delta\n"+FIRST.strip()+"\t0.5\n");
    }

    @Test void unknownMafWithNonSnpDoesNotQualify() throws Exception {
        var rows=run(0,"rare",RARE+"v\tNA\tno\tmissense_variant\t"+ZERO+
                "x\tNA\tyes\tmissense_variant\t"+ZERO);
        assertEquals("NO",rows.get(0)[14]);
        assertEquals("UNKNOWN",rows.get(1)[14]);
        assertEquals(1,count("qualification_unknown"));
    }

    @Test void signedSensitivityAndObservedCounts() throws Exception {
        var rows=run(0,"rare",RARE+"v\t0.01\tyes\tother\t-0.7\tNA\t0\t0\t0\t0\tNA\tNA\n"+
                "y\t0.001\tyes\tother\t0\t0\t0\t0\t0\t0.6\tNA\t0\n");
        assertEquals("3",rows.get(0)[15]);
        assertEquals("2",rows.get(0)[16]);
        assertEquals("UNKNOWN",rows.get(0)[17]);
        assertEquals("YES",rows.get(1)[17]);
    }

    @Test void rejectExtremeScoreScale() throws Exception {
        run(2,"pangolin",LOSS+"x\t1\tdonor\t0.6\tyes\t1e-100000000\n");
    }

    @Test void rejectAbsentColumns() throws Exception { run(2,"fine-map",RARE+A); }
}
