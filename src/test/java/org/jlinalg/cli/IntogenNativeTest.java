/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IntogenNativeTest {
    @TempDir Path temp;
    private static final String DRIVER="SYMBOL\tTRANSCRIPT\tCOHORT\tCANCER_TYPE\tMETHODS\tMUTATIONS\tSAMPLES\tQVALUE_COMBINATION\tROLE\tDOMAINS\t2D_CLUSTERS\n";
    private static final String TIERS="SYMBOL\tRANKING\tQVALUE_stouffer_w\tQVALUE_CGC_stouffer_w\tAll_Bidders\tSignificant_Bidders\tMUTS\tSAMPLES\twmis_cv\twnon_cv\twspl_cv\tn_mis\tn_non\n";

    private Path file(String name,String text) throws IOException { return Files.writeString(temp.resolve(name),text); }
    private Path dir(String name) throws IOException { return Files.createDirectory(temp.resolve(name)); }
    private Path zip(String name,String member,String contents) throws IOException {
        Path f=temp.resolve(name);
        try(var z=new ZipOutputStream(Files.newOutputStream(f))) {
            z.putNextEntry(new ZipEntry("edition/"+member));z.write(contents.getBytes(StandardCharsets.UTF_8));z.closeEntry();
            z.putNextEntry(new ZipEntry("edition/README.txt"));z.write("original source\n".getBytes(StandardCharsets.UTF_8));z.closeEntry();
        }
        return f;
    }
    private static String rank(String gene,int ranking,String q,String cg,double wm,double wn,int miss,int non) {
        return String.join("\t",gene,Integer.toString(ranking),q,cg,"cbase,dndscv","cbase","4","3",
                Double.toString(wm),Double.toString(wn),"1.0",Integer.toString(miss),Integer.toString(non))+"\n";
    }
    @Test void preservesHistoricalRawWidthsAndOrderedGeneEvidenceFromDifferentCohorts() throws Exception {
        String a="X\tT1\tC2\tCOREAD\tcombo,dndscv\t8.0\t4\t1.0e-4\tAct";
        String b="X\tT2\tC1\tCOREAD\tdndscv\t3\t3\t0.021\tFalse\t20:22";
        String c="Z\tT3\tC2\tCOREAD\tcombo\t3\t1\t0.01\tLoF";
        Path f=zip("d.zip","Compendium_Cancer_Genes.tsv",DRIVER+a+"\n"+b+"\n"+c+"\n");
        Path metadata=zip("c.zip","cohorts.tsv","COHORT\tCANCER_TYPE\tSAMPLES\nC1\tCOREAD\t3\nC2\tCOREAD\t7\nC3\tLUAD\t9\n");
        Path genes=file("genes.tsv","genename\tother\nX\t12\nAbsent\t20\nX\t44\n");
        Path out=dir("query");
        var r=IntogenNative.run("lookup",Map.of("release","2020","drivers",f.toString(),"cohorts",metadata.toString(),"cancer-type","COREAD",
                "genes",genes.toString(),"gene-column","genename"),out);
        assertEquals(List.of(DRIVER.strip(),a,b),Files.readAllLines(out.resolve("drivers.tsv")));
        assertEquals(2,r.get("matched_rows"));assertEquals(2,r.get("ragged_matched_rows"));assertEquals(1,r.get("distinct_matched_genes"));
        assertEquals(List.of("COHORT\tCANCER_TYPE\tSAMPLES","C1\tCOREAD\t3","C2\tCOREAD\t7"),Files.readAllLines(out.resolve("cohorts.tsv")));
        assertEquals(List.of("X\t2\t2\tC2,C1\tCOREAD\tcombo,dndscv\tAct,False","Absent\t0\t0\t\t\t\t","X\t2\t2\tC2,C1\tCOREAD\tcombo,dndscv\tAct,False"),
                Files.readAllLines(out.resolve("gene-evidence.tsv")).subList(1,4));
        assertEquals(2,((List<?>)r.get("warnings")).size());
        Path legacy=file("legacy.tsv",DRIVER+a+"\n"+b.replace("False","")+"\n");
        var legacyOut=dir("legacy-query");
        var legacyResult=IntogenNative.run("lookup",Map.of("release","2020","drivers",legacy.toString(),"cohorts",metadata.toString()),legacyOut);
        assertTrue(legacyResult.get("warnings").toString().contains("ROLE"));
        assertEquals("",Files.readAllLines(legacyOut.resolve("cohort-gene-evidence.tsv")).get(2).split("\t",-1)[9]);
    }

    @Test void releaseShapeAndUnknownCohortRemainExplicit() throws Exception {
        Path cohorts=file("cohorts.tsv","COHORT\tCANCER\nX\tCOADREAD\n");
        Path drivers=file("drivers.tsv",DRIVER.strip()+"\tIS_DRIVER\tTOTAL_SAMPLES\nA\tENST\tX\tCOADREAD\tcombination\t1\t1\t.002\tAct\t\t\tTrue\t10\n");
        var opts=new HashMap<>(Map.of("release","2024","cohorts",cohorts.toString(),"drivers",drivers.toString(),"cohort","X,Y"));
        var r=IntogenNative.run("lookup",opts,dir("a"));
        assertEquals("2024-09-20",r.get("release"));assertEquals(1,r.get("selected_cohorts"));assertTrue(r.get("warnings").toString().contains("Y"));
        opts.put("cancer-type","COREAD");
        var empty=IntogenNative.run("lookup",opts,dir("empty"));
        assertEquals(0,empty.get("matched_rows"));assertEquals(1,Files.readAllLines(temp.resolve("empty/drivers.tsv")).size());
        opts.remove("cancer-type");opts.put("release","2023");
        assertThrows(IOException.class,()->IntogenNative.run("lookup",opts,dir("bad-release")));
    }

    @Test void mismatchedReleaseJoinFailsEvenIfRowWasNotSelected() throws Exception {
        Path cohorts=file("cohorts.tsv","COHORT\tCANCER\nC1\tCOADREAD\n");
        Path drivers=file("drivers.tsv",DRIVER+"X\tT\tC2\tLUAD\tcbase\t3\t1\t0.004\tLoF\n");
        var opts=Map.of("release","2023","cohorts",cohorts.toString(),"drivers",drivers.toString(),"cohort","C1");
        assertTrue(assertThrows(IOException.class,()->IntogenNative.run("lookup",opts,dir("bad"))).getMessage().contains("paired release"));
    }

    @Test void tiersUseStrictRankLimitInclusiveMainCutoffStrictRescueAndDndsRoles() throws Exception {
        String rows=rank("A",1,"0.001","0.9",4,1,2,1)+rank("B",2,"0.07","0.2499",.2,3,1,2)
                +rank("C",3,"0.010","0.25",3,0,0,2)+rank("D",4,"0.2","0.25",1.05,1,2,2)
                +rank("E",5,"0.001","",2,1,2,1)+rank("F",5,"0.002","",4,2,2,1)+rank("G",6,"0.5","0",1,1,1,1);
        Path in=temp.resolve("input.stouffer.out.gz");
        try(var gzip=new GZIPOutputStream(Files.newOutputStream(in))) {gzip.write((TIERS+rows).getBytes(StandardCharsets.UTF_8));}
        Path out=dir("tiers");var report=IntogenNative.run("tiers",Map.of("combined",in.toString()),out);
        List<String[]> table=Files.readAllLines(out.resolve("tiers.tsv")).stream().skip(1).map(x->x.split("\t",-1)).toList();
        assertEquals(List.of("A","B","C","D"),table.stream().map(x->x[0]).toList());
        assertEquals(List.of("1","2","3","4"),table.stream().map(x->x[1]).toList());
        assertEquals(List.of("Act","LoF","ambiguous","ambiguous"),table.stream().map(x->x[14]).toList());
        assertEquals(7,report.get("source_rows"));assertEquals(6,report.get("below_half"));
    }

    @Test void tiedRanksPreserveKeyedDecisionsAndFlagOrderDependentDuplicateSymbols() throws Exception {
        String first=rank("A",1,"0.001","0.9",2,1,2,2)+rank("B",2,"0.1","0.9",1,1,2,2);
        String tied=rank("C",3,"0.005","0.9",1,2,2,2)+rank("D",3,"0.2","0.9",2,1,2,2);
        String last=rank("E",4,"0.008","0.9",2,1,2,2)+rank("F",5,"0.009","0.9",2,1,2,2);
        String f=file("tied.tsv",TIERS+first+tied+last).toString();
        var r=IntogenNative.run("tiers",Map.of("combined",f),dir("tied"));
        assertTrue(r.get("warnings").toString().contains("share RANKING"));
        var rows=Files.readAllLines(temp.resolve("tied/tiers.tsv"));
        assertTrue(rows.stream().anyMatch(x->x.startsWith("C\t3\t")));
        assertTrue(rows.stream().anyMatch(x->x.startsWith("D\t4\t")));
        String g=file("duplicate.tsv",TIERS+first+tied.replace("D\t3\t","C\t3\t")+last).toString();
        assertTrue(assertThrows(IOException.class,()->IntogenNative.run("tiers",Map.of("combined",g),dir("duplicate"))).getMessage().contains("conflicting tier"));
    }

    @Test void singletonEligibleAndTiedMaximumReturnOriginalHeaderWithoutRole() throws Exception {
        for (int n:List.of(1,2)) {
            Path in=file("s"+n+".tsv",TIERS+rank("A",1,"0.009","0",4,1,2,1)+(n==1?"":rank("B",1,"0.001","0",4,1,2,1)));
            Path out=dir("s"+n); var result=IntogenNative.run("tiers",Map.of("combined",in.toString()),out);
            List<String> lines=Files.readAllLines(out.resolve("tiers.tsv"));
            assertEquals(1,lines.size());assertEquals(14,lines.get(0).split("\t").length);assertFalse(lines.get(0).endsWith("ROLE"));
            assertTrue(result.get("warnings").toString().contains("no rows"));
        }
    }
}
