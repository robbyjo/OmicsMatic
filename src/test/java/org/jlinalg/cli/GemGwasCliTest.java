/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GemGwasCliTest {
    @TempDir Path tmp;
    private static final int N = 120;

    private static int dosage(int i) { return (i*13+i/7)%3; }

    private String traits() {
        var b = new StringBuilder("id\ttrait\tcase\tscore\tage\tsex\tpc\n");
        for (int i=N-1;i>=0;i--) {
            int g=dosage(i), score=(i*7+4)%13-6, age=i%17-8, sex=i%2, noise=(i*23+i/11)%19;
            double y=0.15*score*g+0.1*age+noise-9;
            int bin=noise<8+score*g/3.0+2*sex ? 1 : 0;
            b.append("id").append(i+1).append('\t').append(y).append('\t').append(bin).append('\t')
                    .append(score).append('\t').append(age).append('\t').append(sex).append('\t').append(i%11-5).append('\n');
        }
        return b.toString();
    }

    private void create(boolean missing) throws Exception {
        var samples = new ArrayList<String>();
        for (int i=1;i<=N;i++) samples.add("id"+i);
        var variants = List.of(new BgenLayout2.Variant("v1","rs100","4",2001,"A","G"),
                new BgenLayout2.Variant("v2","rs101","4",3002,"A","G"));
        BgenLayout2.write(tmp.resolve("panel.bgen"),samples,variants,"",8,"zlib",false,(j,block) -> {
            for (int i=0;i<N;i++) {
                int g = j==0 ? dosage(i) : 0;
                if (missing && i==3) block.add(Double.NaN,Double.NaN,Double.NaN);
                else block.add(g==0 ? 1 : 0,g==1 ? 1 : 0,g==2 ? 1 : 0);
            }
        });
    }

    private Path run(String table, boolean binary, boolean multiple, int code, String... extra) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"run"), out=dir.resolve("out");
        var args = new ArrayList<>(List.of("scan","--bgen",tmp.resolve("panel.bgen").toString(),
                "--phenotypes",Files.writeString(dir.resolve("ph.tsv"),table).toString(),
                "--trait",binary ? "case" : "trait","--type",binary ? "binary" : "quantitative",
                "--exposures",multiple ? "score,sex" : "score","--covariates",multiple ? "pc" : "age,sex,pc",
                "--out",out.toString()));
        if (multiple) args.addAll(List.of("--adjust-interactions","age"));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages)) {
            assertEquals(code,GemGwasCli.run(args.toArray(String[]::new),log,log),messages::toString);
        }
        if (code!=0) {
            assertTrue(messages.toString().contains(code==2 ? "FAIL2" : "SKIP3"));
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertFalse(Files.exists(out.resolve("interaction-tails.tsv")));
        }
        return out;
    }

    private Map<String,String> first(Path out) throws IOException {
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(2,rows.size());
        String[] header=rows.get(0).split("\t"), values=rows.get(1).split("\t");
        assertEquals(header.length,values.length);
        var map = new HashMap<String,String>();
        for (int i=0;i<header.length;i++) map.put(header[i],values[i]);
        assertEquals(header.length,map.size());
        return map;
    }

    private static double value(Map<String,String> r,String key) { return Double.parseDouble(r.get(key)); }

    // Values printed by original v1.1 on this same 120-person panel, with phenotype rows reversed.
    @Test void quantitativeTwoExposuresAndOneAdjustment() throws Exception {
        create(false);
        Path out = run(traits(),false,true,0,"--set-name","set_1");
        var r = first(out);
        assertEquals("G",r.get("Allele2"));
        assertEquals("120",r.get("N_Samples"));
        assertEquals(0.5,value(r,"AF"),1e-14);
        assertEquals(0.11377,value(r,"Beta_Marginal"),5e-7);
        assertEquals(0.263568,value(r,"Beta_Interaction_1"),5e-7);
        assertEquals(0.497163,value(r,"Beta_Interaction_2"),5e-7);
        assertEquals(0.0370362,value(r,"Var_Beta_Interaction_1_2"),5e-8);
        assertEquals(1.77718,value(r,"Var_Beta_Interaction_2_2"),5e-6);
        assertEquals(0.309369,value(r,"P_Value_Interaction"),5e-7);
        assertEquals(0.497545,value(r,"P_Value_Joint"),5e-7);
        assertEquals(Math.sqrt(value(r,"Var_Beta_Interaction_2_2")),value(r,"SE_Interaction_2"));
        var tail = Files.readAllLines(out.resolve("interaction-tails.tsv"));
        assertEquals(2,tail.size());
        assertTrue(tail.get(1).endsWith("_1\tset_1\tchisq\t"+r.get("ChiSq_Interaction")+"\t2"));
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("v2\tfrequency"));
    }

    @Test void binarySandwichAndJoint() throws Exception {
        create(false);
        var r = first(run(traits(),true,true,0));
        assertEquals(-0.00513049,value(r,"Beta_Marginal"),5e-9);
        assertEquals(0.0390036,value(r,"Beta_Interaction_1"),5e-8);
        assertEquals(-0.132254,value(r,"Beta_Interaction_2"),5e-7);
        assertEquals(0.00285061,value(r,"Var_Beta_Interaction_1_2"),5e-9);
        assertEquals(0.781204,value(r,"P_Value_Interaction"),5e-7);
        assertEquals(0.920135,value(r,"P_Value_Joint"),5e-7);
        assertEquals(value(r,"ChiSq_Marginal")+value(r,"ChiSq_Interaction"),value(r,"ChiSq_Joint"));
    }

    @Test void singleExposureRobustVariance() throws Exception {
        create(false);
        assertEquals(0.0294566,value(first(run(traits(),false,false,0)),"Var_Beta_Interaction_1_1"),5e-8);
        assertEquals(0.516338,value(first(run(traits(),true,false,0)),"P_Value_Interaction"),5e-7);
    }

    @Test void missingGenotypeDiagnosticAndFilter() throws Exception {
        create(true);
        Path out = run(traits(),true,false,0);
        assertEquals("119",first(out).get("N_Samples"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("after logistic weighting"));
        run(traits(),false,false,3,"--max-missing","0");
    }

    @Test void matchedModeIsExplicit() throws Exception {
        create(false);
        String partial=traits().replace("id113\t","other\t").replaceFirst("id22\\t[^\\t]+","id22\tNA");
        run(partial,false,false,2);
        var row=first(run(partial,false,false,0,"--sample-mode","matched"));
        assertEquals("118",row.get("N_Samples"));
    }

    @Test void failureAndSkipAreDistinct() throws Exception {
        run(traits(),true,true,3);
        create(false);
        run(traits()+"id1\t1\t0\t1\t2\t3\t4\n",true,true,2);
        run(traits(),true,true,2,"--maf","0.51");
        run(traits(),false,false,2,"--adjust-interactions","score");
        run(traits().replaceFirst("\\t[01]\\t","\t5\t"),true,true,2);
        run(traits().replaceAll("(?m)^id(\\d+)\\t[^\\t]+\\t","id$1\t1\t"),false,true,2);
        run(traits(),true,true,2,"--samples",Files.writeString(tmp.resolve("ids"),"sample_id\nid1\n").toString());
    }

    @Test void rejectsRankDeficiency() throws Exception {
        create(false);
        Path out=run(traits().replaceAll("(?m)\\t-?[0-9]+$","\t1"),true,true,2);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Singular"));
    }
}
