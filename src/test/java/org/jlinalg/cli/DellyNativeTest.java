/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DellyNativeTest {
    @TempDir Path dir;
    static final String FORMAT="GT:DR:DV:RR:RV:RC:RCL:RCR";
    static String row(int pos,String id,String info,String... genotypes) {
        return "21\t"+pos+"\t"+id+"\tA\t<DEL>\t100\tPASS\t"+info+"\t"+FORMAT+"\t"+String.join("\t",genotypes)+"\n";
    }
    Path vcf(String samples,String rows) throws IOException {
        Path path=dir.resolve("test.vcf");
        Files.writeString(path,"##fileformat=VCFv4.2\n##contig=<ID=21,length=500000>\n"+
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+samples+"\n"+rows);
        return path;
    }
    int run(String op,Path input,String dest,String... options) {
        List<String> args=new ArrayList<>(List.of(op,"--vcf",input.toString(),"--out",dir.resolve(dest).toString()));
        args.addAll(List.of(options));
        return DellyCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    List<String> passed(String dest) throws IOException {
        return Files.readAllLines(dir.resolve(dest+"/calls.vcf")).stream().filter(x->!x.startsWith("#")).toList();
    }
    @Test void ordinaryRelativeBcfPathHasIdenticalSiteDecisions() throws IOException {
        Path input = Path.of("src/test/resources/org/jlinalg/cli/eagle-bcf/rich-bgzf.bcf");
        String[] options = {"--tumor","T0","--normal","T1","--support-mode","delly","--panel-af-info","AF"};
        assertEquals(0, run("p042-filter", input, "relative", options));
        assertEquals(0, run("p042-filter", input.toAbsolutePath(), "absolute", options));
        assertEquals(-1L, Files.mismatch(dir.resolve("absolute/evidence.tsv"), dir.resolve("relative/evidence.tsv")));
        assertTrue(Files.readAllLines(dir.resolve("relative/evidence.tsv")).size() > 1);
    }
    @Test void somaticUpperMedianUsesEveryCalledTumorAndInclusiveLength() throws Exception {
        Path roles=dir.resolve("roles.tsv");
        Files.writeString(roles,"T tumor\nT2 tumor\nN control\nN2 control\n");
        String[] samples={"0/1:8:2:10:0:20:5:5","0/0:10:0:10:0:80:5:5",
                          "0/0:10:0:8:2:10:5:5","0/0:10:0:10:0:30:5:5"};
        String info="SVTYPE=DEL;END=599;RDRATIO=999;SOMATIC";
        Path input=vcf("T\tT2\tN\tN2",row(100,"keep",info,samples)+
                row(101,"too-short",info,samples)+row(100,"split-support",info+";PRECISE",samples));
        assertEquals(0,run("somatic-filter",input,"out","--samples",roles.toString()));
        List<String> rows=passed("out");
        assertEquals(1,rows.size());
        assertTrue(rows.get(0).startsWith("21\t100\tkeep\t"));
        assertTrue(rows.get(0).contains("RDRATIO=2.6666667;SOMATIC"));
        assertFalse(rows.get(0).contains("999"));
        String evidence=Files.readString(dir.resolve("out/evidence.tsv"));
        assertTrue(evidence.contains("sv_size"));
        assertTrue(evidence.contains("tumor_support,control_support_or_genotype"));
    }
    @Test void zeroDepthFailsAndUncalledGenotypesLeaveDenominatorIntact() throws Exception {
        Path roles=dir.resolve("roles.tsv");Files.writeString(roles,"T,tumor\nN,control\nN2,control\n");
        String t="1|0:8:2:8:2:20:5:5",n="0/0:12:0:12:0:20:5:5";
        Path input=vcf("T\tN\tN2",row(10,"partial","SVTYPE=DEL;END=509",t,n,"./.")+
                row(10,"zero","SVTYPE=DEL;END=509",t,n,"0/0:0:0:0:0:10:0:0"));
        assertEquals(0,run("somatic-filter",input,"original","--samples",roles.toString()));
        assertTrue(passed("original").isEmpty());
        assertEquals(0,run("somatic-filter",input,"relaxed","--samples",roles.toString(),"--min-genotyped","0.66"));
        assertEquals(1,passed("relaxed").size());
        assertTrue(passed("relaxed").get(0).contains("\tpartial\t"));
    }
    @Test void paperEvidenceRemainsSeparateFromReleaseDefaults() throws Exception {
        String a="0/1:10:0:8:2:30:10:10", b="0/0:12:0:11:1:30:10:10";
        String info="SVTYPE=DEL;PRECISE;MAPQ=15;POPAF=0.05;END=1000";
        Path input=vcf("T\tN",row(20,"all-boundaries",info,a,b)+row(30,"frequent",info.replace("0.05","0.05001"),a,b)
                +row(40,"unknown",info.replace("POPAF=0.05;",""),a,b));
        String[] common={"--tumor","T","--normal","N","--support-mode","delly","--panel-af-info","POPAF"};
        assertEquals(0,run("p042-filter",input,"paper",common));
        assertEquals(1,passed("paper").size());
        assertEquals(row(20,"all-boundaries",info,a,b).strip(),passed("paper").get(0));
        String audit=Files.readString(dir.resolve("paper/evidence.tsv"));
        assertTrue(audit.contains("REJECT\tpanel_frequency"));
        assertTrue(audit.contains("UNTESTABLE\tmissing_panel_AF"));
        common[5]="dv";
        assertEquals(0,run("p042-filter",input,"pairs",common));assertTrue(passed("pairs").isEmpty());
    }
    @Test void panelAlleleDenominatorUsesCalledChromosomesAndNoImputation() throws Exception {
        String t="0/1:10:2:10:2:30:10:10",n="0/0:12:0:12:0:30:10:10";
        String[] geno=new String[12];geno[0]=t;geno[1]=n;Arrays.fill(geno,2,12,"0/0");geno[2]="0|1";
        List<String> names=new ArrayList<>();for(int i=1;i<=10;i++)names.add("P"+i);
        String info="SVTYPE=DEL;MAPQ=15;END=550";
        String rows=row(1,"threshold",info,geno);geno[11]="0/.";rows+=row(2,"fewer_alleles",info,geno);
        Arrays.fill(geno,2,12,"./.");rows+=row(3,"no_panel_calls",info,geno);
        Path input=vcf("T\tN\t"+String.join("\t",names),rows), panel=dir.resolve("panel");
        Files.write(panel,names);
        assertEquals(0,run("p042-filter",input,"joint","--tumor","T","--normal","N","--support-mode","dv","--panel-samples",panel.toString()));
        assertEquals(1,passed("joint").size());
        String evidence=Files.readString(dir.resolve("joint/evidence.tsv"));
        assertTrue(evidence.contains("0.05\t1\t20"));
        assertTrue(evidence.contains("0.05263157894736842\t1\t19"));
        assertTrue(evidence.contains("UNTESTABLE\tmissing_panel_AF"));
    }
    @Test void ambiguousPanelMatchesAndMalformedSampleHeadersFailAtomically() throws Exception {
        String t="0/1:10:2:8:2:20:5:5",n="0/0:10:0:8:0:20:5:5";
        String row=row(2,"same","SVTYPE=DEL;MAPQ=15;END=505",t,n);
        Path input=vcf("T\tN",row+row), panel=dir.resolve("af.tsv");
        Files.writeString(panel,"id\tpanel_af\nsame\t0.05\n");
        String[] options={"--tumor","T","--normal","N","--panel-file",panel.toString(),"--support-mode","sum"};
        assertEquals(2,run("p042-filter",input,"duplicate",options));
        assertFalse(Files.exists(dir.resolve("duplicate/calls.vcf")));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("multiple input records"));
        Path malformed=vcf("T\tN",row.strip()+"\t0/0\n");
        assertEquals(2,run("p042-filter",malformed,"malformed",options));
        assertTrue(Files.readString(dir.resolve("malformed/WARNINGS.md")).contains("#CHROM has"));
        assertFalse(Files.exists(dir.resolve("malformed/evidence.tsv")));
    }
}
