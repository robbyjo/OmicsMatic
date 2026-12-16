package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HyprcolocPrepareTest {
    @TempDir Path work;
    static final String HEADER="gwas_locus\tsource_file\tphenotype\tsnp\tbeta\tbeta_se\n";
    String cell(String name,String trait,String snp,String beta,String se) {
        return String.join("\t",name,"QTLs/QTLTools/"+trait+"/pass/file","rna",snp,beta,se)+"\n";
    }
    Map<String,Object> prepare(String t,String profile,Map<String,String> extra) throws IOException {
        var opts=new HashMap<>(extra);
        opts.put("input",Files.writeString(work.resolve("input.tsv"),t).toString());
        opts.put("profile",profile);
        var m=new HashMap<String,Object>();
        HyprcolocPrepare.run(opts,work,m,new ArrayList<>());
        return m;
    }
    @Test void firstRecordAndRegionalMinimumPositiveSe() throws IOException {
        var m=prepare(HEADER+cell("g","A","v1","2","0")+cell("g","B","v1","3","0.4")
                +cell("g","A","v1","99","9")+cell("g","A","v2","-7","0.2")+cell("g","B","v2","8","0.3"),
                "r002-gene-legacy",Map.of("locus","g"));
        assertEquals(1L,m.get("zero_se_replacements"));assertEquals(1L,m.get("first_duplicate_rows_ignored"));
        assertEquals("v1\t2.0\t3.0",Files.readAllLines(work.resolve("betas.tsv")).get(1));
        assertEquals("v1\t0.2\t0.4",Files.readAllLines(work.resolve("ses.tsv")).get(1));
    }
    @Test void rejectsDifferentCompleteCaseAxes() {
        var input=HEADER+cell("g","A","v1","NA","0.1")+cell("g","B","v1","2","0.1");
        assertTrue(assertThrows(IOException.class,()->prepare(input,"r002-gene-legacy",Map.of("locus","g"))).getMessage().contains("axes differ"));
    }
    @Test void keepsUnknownAndSwappedGwasSignsAndSelectsBetaSeSeparately() throws IOException {
        Path gw=Files.writeString(work.resolve("gwas.tsv"),"chrom\tstart\tloci\tbeta\tSE\tA1\tA2\n"+
            "chr1\t3\tX_1_N_N_Y\tNA\t0.71\tT\tA\nchr1\t3\tX_1_N_N_Y\t-6\t0.88\tT\tA\nchr1\t4\tX_1_N_N_Y\t9\t0.5\tN\tC\n");
        var m=prepare(HEADER+cell("X_1_A_Y","Q","1:3:A:T","1","0.3")+cell("X_1_A_Y","Q","1:4:T:G","3","0.1"),"r002-gwas",Map.of("locus","X_1_Y","gwas",gw.toString()));
        assertEquals(1L,m.get("swapped_gwas_alleles_retained"));assertEquals(1L,m.get("unknown_gwas_alleles_retained"));
        assertEquals("1:3:A:T\t1.0\t-6.0",Files.readAllLines(work.resolve("betas.tsv")).get(1));
        assertEquals("1:3:A:T\t0.3\t0.71",Files.readAllLines(work.resolve("ses.tsv")).get(1));
    }
    @Test void activeGenePassFilterAndIdenticalSnpRows() throws IOException {
        for(String type:List.of("A","B","C")) {
            Path dir=Files.createDirectories(work.resolve("QTLTools").resolve(type));
            try(var gzip=new java.util.zip.GZIPOutputStream(Files.newOutputStream(dir.resolve("PermutationPassForColoc.txt.gz")))) {
                gzip.write(("phe_id adj_emp_pval\nrna:g "+(type.equals("C")?"0.01":"0.001")+"\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        var lines=new StringBuilder(HEADER);
        for(String key:List.of("v1","v2","v3")) {
            lines.append(cell("g","A",key,key.equals("v3")?"3":"0","0.1"));
            lines.append(cell("g","B",key,"2","0.2"));
            lines.append(cell("g","C",key,"9","0.3"));
        }
        var m=prepare(lines.toString(),"r002-gene",Map.of("locus","g","permutations",work.resolve("QTLTools").toString()));
        assertEquals(1L,m.get("collapsed_identical_variant_rows"));
        assertEquals(List.of("variant\tA;rna\tB;rna","v1\t0.0\t2.0","v3\t3.0\t2.0"),Files.readAllLines(work.resolve("betas.tsv")));
    }

    @Test void orientsSignedEffectsToAltAndRejectsStrandMismatch() throws IOException {
        String h="chr\tpos\tref\talt\teffect_allele\tother_allele\ttrait\tbeta\tse\n";
        var m=prepare(h+"1\t4\tA\tT\tA\tT\ta\t-0.6\t0.1\n1\t4\tA\tT\tT\tA\tb\t0.8\t0.2\n","aligned",Map.of("build","GRCh38"));
        assertEquals(1L,m.get("effect_signs_flipped"));assertEquals("1:4:A:T\t0.6\t0.8",Files.readAllLines(work.resolve("betas.tsv")).get(1));
        assertTrue(assertThrows(IOException.class,()->prepare(h+"1\t4\tA\tT\tC\tG\ta\t1\t0.1\n","aligned",Map.of("build","GRCh38"))).getMessage().contains("disagree"));
    }
}
