/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class NumbatNativeTest {
    @TempDir Path dir;
    private Path input(String name,String text) throws IOException {return Files.writeString(dir.resolve(name),text);}
    private Path run(String op,String... argv) {
        var list=new ArrayList<>(List.of(op));list.addAll(Arrays.asList(argv));
        Path out=dir.resolve("out-"+op);
        list.addAll(List.of("--out",out.toString()));
        var msg=new ByteArrayOutputStream();
        try (var stream=new PrintStream(msg)) {
            assertEquals(0,NumbatCli.run(list.toArray(String[]::new),stream,stream),msg::toString);
        }
        return out;
    }
    @Test void pseudobulkFiltersAfterIndexAndPhasesDepth() throws Exception {
        Path file=input("alleles","snp_id\tCHROM\tPOS\tcM\tREF\tALT\tGT\tgene\tAD\tDP\n"+
                "s1\t1\t1\t1\tA\tT\t1|0\tgeneA\t0\t1\n"+
                "s2\t1\t2\t2\tA\tT\t0|1\tgeneA\t2\t5\n"+
                "s2\t1\t2\t2\tA\tT\t0|1\tgeneA\t1\t2\n"+
                "s3\t1\t3\t2\tA\tT\t1|0\tgeneB\t1\t3\n"+
                "s4\t2\t5\t1\tA\tT\t1|0\tgeneA\t1\t3\n");
        var rows=Files.readAllLines(run("allele-bulk","--input",file.toString(),"--min-depth","2").resolve("bulk.tsv"));
        assertEquals(3,rows.size());
        String[] first=rows.get(1).split("\t"),second=rows.get(2).split("\t");
        assertEquals("2",first[11]);assertEquals("4",first[13]);assertEquals("NA",first[14]);
        assertEquals(1e-10,Double.parseDouble(second[15]),0);
    }
    @Test void phaseSequenceMatchesEnumerationAndSingletonMissing() throws Exception {
        Path file=input("sites","CHROM\tPOS\tpAD\tDP\tp_s\tGT\n1\t1\t1\t1\t0\t1|0\n1\t2\t0\t1\t0.1\t1|0\n2\t1\t0\t0\t0\t0|1\n");
        Path out=run("allele-hmm","--input",file.toString(),"--theta","0.2");
        var rows=Files.readAllLines(out.resolve("sites.tsv"));
        double jointUp=0.5*0.7*(0.9*0.3+0.1*0.7),jointDown=0.5*0.3*(0.1*0.3+0.9*0.7);
        assertEquals(jointUp/(jointUp+jointDown),Double.parseDouble(rows.get(1).split("\t")[4]),1e-12);
        assertEquals("NA",rows.get(3).split("\t")[4]);
        var fits=Files.readAllLines(out.resolve("likelihoods.tsv"));
        assertEquals(Math.log(jointUp+jointDown),Double.parseDouble(fits.get(1).split("\t")[3]),1e-12);
    }
    @Test void viterbiKeepsLongStrongImbalance() throws Exception {
        StringBuilder s=new StringBuilder("CHROM\tPOS\tpAD\tDP\tp_s\n");
        for (int i=1;i<=30;i++) s.append("1\t").append(i).append("\t20\t20\t0.001\n");
        var out=run("allele-segment","--input",input("high",s.toString()).toString());
        assertEquals(List.of("CHROM\tseg\tstart_pos\tend_pos\tsites\tstate","1\t.\t1\t30\t30\ttheta_2_up"),Files.readAllLines(out.resolve("segments.tsv")));
    }
    @Test void deletionProbabilityAndSourceLabels() throws Exception {
        Path file=input("likelihoods","cell\tseg\tl11\tl20\tl10\tl21\tl31\tl22\tl00\tprior_loh\tprior_amp\tprior_del\tprior_bamp\tprior_bdel\n"+
                "c\t1a\t-100\t-100\t-100\t-100\t-100\t-100\t0\t0\t0\t0\t0\t1\n");
        var row=Files.readAllLines(run("joint-posterior","--input",file.toString()).resolve("posterior.tsv")).get(1).split("\t");
        assertEquals(1,Double.parseDouble(row[15]),1e-12);
        assertEquals("neu",row[19]);assertEquals("neu",row[20]);
    }
    @Test void sumAllTumorClonesWithMissingNormal() throws Exception {
        Path clones=input("tree","GT\tclone\tcompartment\na\t2\ttumor\nb\t3\ttumor\n");
        String header="cell\tseg\tcnv_state\tZ_cnv\tZ_n\n";
        Path expr=input("expr",header+"c\ta\tdel\t1\t0\nc\tb\tdel\t1\t0\n");
        var run=run("clone-posterior","--clones",clones.toString(),"--expression",expr.toString(),
                "--alleles",input("empty",header).toString());
        var cell=Files.readAllLines(run.resolve("cells.tsv")).get(1).split("\t");
        assertEquals(Math.exp(1)/(1+Math.exp(1)),Double.parseDouble(cell[4]),1e-12);
        assertEquals(0.5,Double.parseDouble(cell[6]),1e-12);assertEquals("tumor",cell[7]);
    }
}
