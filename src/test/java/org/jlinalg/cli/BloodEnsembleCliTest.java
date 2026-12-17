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

class BloodEnsembleCliTest {
    @TempDir Path root;
    List<String[]> run(int status,String op,String text) throws Exception {
        Path input=root.resolve("data.tsv.gz"), dest=root.resolve("out");
        if (text!=null) try (var out=new GZIPOutputStream(Files.newOutputStream(input))) {
            out.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var bytes=new ByteArrayOutputStream();
        var log=new PrintStream(bytes);
        assertEquals(status,BloodEnsembleCli.run(new String[]{op,"--input",input.toString(),"--out",dest.toString()},
                log,log),bytes.toString());
        if (status!=0) {
            String marker=status==3 ? "SKIP3" : "FAIL2";
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            assertTrue(bytes.toString().contains(marker));
            assertFalse(Files.exists(dest.resolve("summary.tsv")));
            assertFalse(Files.exists(dest.resolve(op+".tsv")));
            return List.of();
        }
        return Files.readAllLines(dest.resolve(op+".tsv")).stream().skip(1).map(s->s.split("\t")).toList();
    }

    int count(String key) throws Exception {
        for (String line:Files.readAllLines(root.resolve("out/summary.tsv"))) {
            String[] row=line.split("\t");
            if (row[0].equals(key)) return Integer.parseInt(row[1]);
        }
        throw new AssertionError(key);
    }

    private static final String HEADER=String.join("\t",BloodEnsembleCli.reviewHeader())+"\n";
    private static final String GROWTH="id\tpreVAF\tpostVAF\tchange_in_days\n";
    private static final String BINS="id\tgroup_id\tstage\taverage_AF\n";

    private String entry(String subject,String sample,String event,String... changes) {
        List<String> fields=List.of(BloodEnsembleCli.reviewHeader());
        String[] values=("p s e 0 0.0001 1 0 0 0 0 1 1 1 1 0 0 0 0 0 0 0 0 "+
                "PASS 0.01 5 3 2 2.1e-6 NA NA NA NA NA NA NA NA NA NA NA NA").split(" ");
        values[0]=subject;
        values[1]=sample;
        values[2]=event;
        for (int i=0;i<changes.length;i+=2) values[fields.indexOf(changes[i])]=changes[i+1];
        return String.join("\t",values)+"\n";
    }

    private String row(String event,String... changes) {
        return entry("a","s",event,changes);
    }

    @Test void boundaries() throws Exception {
        var rows=run(0,"review",HEADER+row("a","FP_Filter_MVC4","1","AltFwd_Mutect","1","AltRev_Mutect","9")+
                row("b","gt_AF_Mutect",".0099")+row("c","pon_pvalue_Mutect","2.11e-6")+
                row("d","pon_pvalue_Mutect","NA")+row("e","gt_AD_alt_Mutect","11","FP_Filter_SB1","1")+
                row("f","FP_Filter_SB1","1","gt_AD_alt_Mutect","10")+row("g","PONvafstd","0")+
                row("h","PONvafmean","0.01","PONvafstd","0")+row("i","ch_pd","0"));
        assertEquals(List.of("NA","mutect_only_low","post_pon","combine_pon","SB1","NA","NA","panel_z","annotation"),
                rows.stream().map(r->r[15]).toList());
        assertEquals("Inf",rows.get(6)[9]);
        assertEquals("NA",rows.get(7)[9]);
        assertEquals(3,count("after_recurrence"));
        assertEquals(2,count("nonfinite_z"));
    }

    @Test void independentCallerEvidence() throws Exception {
        var result=run(0,"review",HEADER+row("a","gt_AF_Mutect","0","gt_AD_alt_Mutect","4",
                "status_Vardict","FILTERED","gt_AF_Vardict","0.002","gt_AD_alt_Vardict","20",
                "AltFwd_Vardict","19","AltRev_Vardict","1")).get(0);
        assertEquals("retained",result[14]);
        assertEquals("0.001",result[5]);
        assertEquals("12.0",result[6]);
        assertEquals("1",result[4]);
        assertEquals(1,count("partial_panel_p"));
    }

    @Test void groupSubjectsAndSerialSamples() throws Exception {
        StringBuilder input=new StringBuilder(HEADER);
        for (int i=0;i<5;i++) {
            String id="s"+i;
            input.append(entry(id,id,"a","n.HGVSc","26","recurrence_exception","1","gt_AF_Mutect",i==0 ? ".05" : ".04"))
                    .append(entry(id,id,"b","n.HGVSc","25","CosmicCount","50","recurrence_exception","1","gt_AF_Mutect",".05"))
                    .append(entry("same",id+"x","serial","gt_AF_Mutect",".45"));
        }
        input.append(entry("a","1","h","gt_AF_Mutect",".3")).append(entry("b","2","h","gt_AF_Mutect",".4"));
        var result=run(0,"review",input.toString());
        assertEquals(6,count("subjects_after_median"));
        assertEquals(2,count("first_high_median_unreported"));
        assertEquals(5,count("first_limited_support"));
        assertEquals(4,count("first_recurrent"));
        assertEquals(6,count("after_recurrence"));
        assertEquals("1",result.get(2)[12]);
        assertEquals("0.35",result.get(15)[13]);
    }

    @Test void ceilingAboveFloor() throws Exception {
        var input=new StringBuilder(HEADER);
        for (int i=0;i<101;i++) input.append(entry("p"+i,"s"+i,"e"+i));
        run(0,"review",input.toString());
        assertEquals(7,count("recurrent_threshold"));
        assertEquals(4,count("support_threshold"));
    }

    @Test void missingSupportDependsOnOtherBranch() throws Exception {
        var input=new StringBuilder(HEADER);
        for (int i=0;i<3;i++) {
            input.append(entry("p"+i,"s"+i,"a","n.HGVSc","NA","CosmicCount","51"));
            input.append(entry("p"+i,"s"+i,"b","n.HGVSc","NA","CosmicCount","50"));
        }
        run(0,"review",input.toString());
        assertEquals(3,count("after_recurrence"));
        assertEquals(3,count("support_unknown"));
    }

    @Test void fractionsNotPercents() throws Exception {
        var result=run(0,"bins",BINS+"a\tx\tpre\t.002\nb\tx\tpre\t.005\nc\tx\tpre\t.01\nd\tx\tpre\t.05\n"+
                "e\tx\tother\t.05\nf\ty\tpre\t.001\ng\tx\tpre\tNA\nh\tNA\tpre\t.05\n");
        assertEquals(4,result.size());
        for (var r:result) assertEquals("25.0",r[4]);
        assertEquals(4,count("included"));
        assertEquals(2,count("missing"));
    }

    @Test void zeroMissingAndSensitivityBoundary() throws Exception {
        var result=run(0,"growth",GROWTH+"a\t0\t.4\t10\nb\t.002\t.004\t2.5\nc\t.2\tNA\t3\nd\t.2\t.1\t5\n");
        assertEquals("NA",result.get(0)[4]);
        assertEquals(Math.log(2)/2.5,Double.parseDouble(result.get(1)[5]),1e-15);
        assertEquals("missing",result.get(2)[7]);
        assertEquals(-Math.log(2)/5,Double.parseDouble(result.get(3)[4]),1e-15);
        assertEquals(2,count("sensitivity"));
        assertEquals(1,count("strictly_above"));
    }

    @Test void skipMissing() throws Exception { run(3,"review",null); }
    @Test void noDuplicates() throws Exception { run(2,"review",HEADER+row("a")+row("a")); }
    @Test void consistentSample() throws Exception { run(2,"review",HEADER+row("a")+entry("b","s","b")); }
    @Test void empty() throws Exception { run(2,"review",HEADER); }

    @ParameterizedTest
    @ValueSource(strings={"PONvafstd -1","PONvafmean NaN","status_Mutect NA","gt_AD_alt_Lofreq 1",
            "pon_pvalue_Mutect 2","long_indel_pass NA","gt_AF_Mutect NA","n.HGVSc -1","ch_pd 1.5",
            "AltFwd_Mutect -1","status_Mutect OTHER","CosmicCount NA0","FP_Filter_SB1 2","sample_id NA"})
    void invalidReview(String change) throws Exception {
        run(2,"review",HEADER+row("a",change.split(" ")));
    }

    @ParameterizedTest
    @ValueSource(strings={"a\t.1\t.01\t0","a\t.1\t.01\t-1","a\t.1\tInf\t10","a\t.1\t1.1\t1"})
    void invalidGrowth(String bad) throws Exception { run(2,"growth",GROWTH+bad+"\n"); }

    @ParameterizedTest
    @ValueSource(strings={"a\tx\tpost\t.02","a\tNA\tpre\t-1","a\tx\tpre\t.2\na\tx\tpre\t.3"})
    void invalidBins(String bad) throws Exception { run(2,"bins",BINS+bad+"\n"); }
}
