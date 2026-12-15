/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Lme4CliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private int run(String family,String formula,Path source,String target,String... extra){
        var args=new ArrayList<>(List.of("lme4","fit","--family",family,"--formula",formula,
                "--input",source.toString(),"--out",dir.resolve(target).toString(),"--no-config","--no-log"));
        Collections.addAll(args,extra);
        var stream=new PrintStream(messages);
        return JLinAlgCli.run(args.toArray(String[]::new),stream,stream);
    }

    @Test void pairedGaussianReproducesWithinGroupContrastAndDenominatorDf() throws Exception {
        var source=dir.resolve("pairs.tsv");
        var text=new StringBuilder("score\ttype\tdonor\n");
        int[] delta={2,4,3,5,1};
        for(int i=0;i<delta.length;i++){
            int baseline=7*i;
            text.append(baseline+delta[i]).append("\tluminal\t").append(i).append('\n');
            text.append(baseline).append("\tbasal\t").append(i).append('\n');
        }
        text.append("NA\tluminal\t5\n");Files.writeString(source,text);
        assertEquals(0,run("gaussian","score ~ type + (1 | donor)",source,"g","--df-method","satterthwaite"),messages.toString());
        var fixed=Files.readAllLines(dir.resolve("g/fixed-effects.tsv")).get(2).split("\t");
        assertEquals("typeluminal",fixed[0]);assertEquals(3,Double.parseDouble(fixed[1]),1e-9);
        assertEquals(Math.sqrt(.5),Double.parseDouble(fixed[2]),2e-6);
        var infer=Files.readAllLines(dir.resolve("g/inference.tsv")).get(2).split("\t");
        assertEquals(4,Double.parseDouble(infer[1]),2e-4);
        assertEquals(11,Files.readAllLines(dir.resolve("g/fitted.tsv")).size());
        assertTrue(Files.readString(dir.resolve("g/WARNINGS.md")).contains("Omitted 1"));
    }
    @Test void groupedAndWeightedProportionsGiveIdenticalConditionalFits() throws Exception {
        Path source=dir.resolve("counts.tsv");
        StringBuilder counts=new StringBuilder("success\ttotal\ty\tvis\tfam\n");
        int[][] success={{1,2},{1,3},{4,6},{7,8},{8,9},{7,6}};
        for(int g=0;g<success.length;g++) for(int i=0;i<2;i++){
            int k=success[g][i];
            counts.append(k+"\t10\t"+(k/10.0)+"\t"+i+"\tg"+g+"\n");
        }
        Files.writeString(source,counts);
        assertEquals(0,run("binomial","cbind(success,total-success) ~ vis+(1|fam)",source,"count"),messages.toString());
        assertEquals(0,run("binomial","y ~ vis+(1|fam)",source,"prop","--weights","total"),messages.toString());
        for(String f:List.of("fixed-effects.tsv","random-effects.tsv","fitted.tsv"))
            assertEquals(Files.readString(dir.resolve("count/"+f)),Files.readString(dir.resolve("prop/"+f)));
        var rows=Files.readAllLines(dir.resolve("count/fitted.tsv"));
        assertNotEquals(rows.get(1).split("\t")[1],rows.get(9).split("\t")[1]);
    }

    @Test void reportedLikelihoodTracksQuadratureAndPriorWeightConventions() throws Exception {
        Path file=dir.resolve("grouped.tsv");
        StringBuilder text=new StringBuilder("k\tn\tx\tg\tw\n");
        int[] k={1,2,3,2,7,6,8,9,3,4,6,5};
        double saturated=0;
        for(int i=0;i<k.length;i++){
            int w=1+i%3;
            text.append(k[i]+"\t10\t"+i%2+"\t"+i/2+"\t"+w+"\n");
            saturated+=w*jdistlib.Binomial.density(k[i],10,k[i]/10.0,true);
        }
        Files.writeString(file,text);
        for(int nodes:new int[]{1,7}){
            String target="q"+nodes;
            assertEquals(0,run("binomial","cbind(k,n-k)~x+(1|g)",file,target,"--n-agq",String.valueOf(nodes),"--weights","w"),messages.toString());
            var r=com.google.gson.JsonParser.parseString(Files.readString(dir.resolve(target+"/runtime.json"))).getAsJsonObject();
            assertEquals(saturated,r.get("saturated_log_likelihood").getAsDouble(),1e-10);
            double full=r.get("full_log_likelihood").getAsDouble();
            assertEquals(nodes==1 ? full : full-saturated,r.get("log_likelihood").getAsDouble(),1e-10);
        }
    }

    @Test void missingInputAndUnsupportedRandomSlopeHaveDistinctActionableReports() throws Exception {
        Path missing=dir.resolve("absent.tsv");
        assertEquals(3,run("gaussian","y~x+(1|g)",missing,"absent"));
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("SKIP3"));
        Path s=Files.writeString(dir.resolve("rows.tsv"),"y\tx\tg\n1\t2\ta\n");
        assertEquals(2,run("gaussian","y~x+(1+x|g)",s,"slope"));assertFalse(Files.exists(dir.resolve("slope/fixed-effects.tsv")));
        assertTrue(Files.readString(dir.resolve("slope/WARNINGS.md")).contains("fit-original"));
    }
}
