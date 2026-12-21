/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RapidoCliTest {
    @TempDir Path tmp;
    private static final String TABLE="SNPID\tCHR\tBP\tREF\tALT\tBETA\tSE\tALT_FREQ\tN\tld.block\n"
            +"b\t1\t10\tA\tC\t0.1\t0.2\t0.4\t100\t1\n"
            +"a\t1\t20\tG\tA\t-0.5\t0.1\t0.3\t200\t1\n"
            +"d\t2\t30\tG\tC\t0.2\t0.1\t0.1\t300\t2\n";

    private String input(String s) throws IOException {
        return Files.writeString(tmp.resolve(UUID.randomUUID()+".tsv"),s).toString();
    }

    private Path run(int code,String... args) throws IOException {
        Path dest=tmp.resolve(UUID.randomUUID().toString());
        var a=new ArrayList<>(List.of("rapidopgs"));
        a.addAll(List.of(args));
        a.addAll(List.of("--out",dest.toString(),"--no-config","--no-log"));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            assertEquals(code,JLinAlgCli.run(a.toArray(String[]::new),log,log),bytes::toString);
        }
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(bytes.toString().contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            try (var files=Files.list(dest)) {
                assertFalse(files.anyMatch(p->p.toString().endsWith(".tsv")||p.toString().endsWith(".score")));
            }
        }
        return dest;
    }

    @Test void alignedQuantitativeAndTwoScoreFormats() throws IOException {
        Path d=run(0,"single","--input",input(TABLE),"--trait","quant","--n-column","N");
        var post=Files.readAllLines(d.resolve("posteriors.tsv"));
        var scores=Files.readAllLines(d.resolve("plink.score"));
        var nativeWeights=Files.readAllLines(d.resolve("weights.tsv"));
        assertEquals(4,post.size());
        assertEquals("variant\tea\toa\tweight\tea_frequency",nativeWeights.get(0));
        assertEquals(3,scores.size());
        assertEquals("b\tC\t"+post.get(1).split("\t")[12],scores.get(0));
        assertTrue(nativeWeights.get(2).startsWith("a\tA\tG\t-"));
        double denominator=25*25+2*100*100;
        assertEquals(Math.sqrt((25*48+100*84+100*54)/denominator),
                Double.parseDouble(post.get(1).split("\t")[13]),1e-13);
    }

    @Test void missingAndFilteredRowsAccountedFor() throws IOException {
        String extra="z\t2\t50\tG\tA\t0.01\t0\t0.1\t50\t2\n"
                +"e\t2\t60\tG\tA\tNA\t0.03\t0.1\t50\t2\n"
                +"h\t2\t70\tG\tA\t0.1\t0.03\t0.1\t50\tNA\n";
        Path d=run(0,"single","--input",input(TABLE+extra),"--trait","cc","--filter","1");
        String audit=Files.readString(d.resolve("exclusions.tsv"));
        for (String k:List.of("cc_zero_se","missing_input","no_block","filtered")) assertTrue(audit.contains(k));
        assertEquals(6,audit.lines().count());
        assertEquals(1,Files.readAllLines(d.resolve("plink.score")).size());
    }

    @Test void ambiguousIdentifiersWithholdOnlyUnsafeExports() throws IOException {
        var dup=run(0,"single","--input",input(TABLE.replace("a\t1\t20","b\t1\t20")),"--trait","cc");
        assertFalse(Files.exists(dup.resolve("weights.tsv")));
        assertFalse(Files.exists(dup.resolve("plink.score")));
        assertTrue(Files.exists(dup.resolve("posteriors.tsv")));
        var ref=run(0,"single","--input",input(TABLE.replace("\tG\tA\t","\tNA\tA\t")),"--trait","cc");
        assertFalse(Files.exists(ref.resolve("weights.tsv")));
        assertTrue(Files.exists(ref.resolve("plink.score")));
        assertTrue(Files.readString(ref.resolve("WARNINGS.md")).contains("REF"));
    }

    @Test void plinkAndAssignedBlocksAgree() throws IOException {
        String q=input("CHR SNP BP BETA SE P\n1 a 20 -0.5 0.1 0.01\n1 b 10 0.1 0.2 0.5\n2 d 30 0.2 0.1 0.02\n");
        String f=input("CHR SNP A1 A2 MAF\n2 d C G 0.1\n1 b C A 0.4\n1 a A G 0.3\n");
        String map=input("CHR\tSTART\tEND\nchr1\t1\t20\nchr2\t25\t40\n");
        var a=run(0,"plink","--assoc",q,"--freq",f,"--n","200","--blocks",map);
        var b=run(0,"single","--input",input(TABLE.replace("\tN\t","\tNobs\t")),"--trait","quant","--n","200");
        var x=Files.readAllLines(a.resolve("plink.score"));
        var y=Files.readAllLines(b.resolve("plink.score"));
        assertEquals(List.of("a","b","d"),x.stream().map(v->v.split("\t")[0]).toList());
        assertEquals(new TreeSet<>(x),new TreeSet<>(y));
    }

    @Test void quantitativeDataTableScopingAndIncompleteSizes() throws IOException {
        var t=input(TABLE.replace("\t100\t1","\tNA\t1"));
        Path a=run(0,"single","--input",t,"--trait","quant","--n","9999");
        Path b=run(0,"single","--input",t,"--trait","quant","--n-column","N");
        var rows=Files.readAllLines(a.resolve("posteriors.tsv"));
        assertEquals(4,rows.size());
        assertEquals(rows,Files.readAllLines(b.resolve("posteriors.tsv")));
        assertEquals("NA",rows.get(1).split("\t")[8]);
        assertEquals(Math.sqrt(.69),Double.parseDouble(rows.get(1).split("\t")[13]),1e-12);
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("overrides"));
        run(2,"single","--trait","quant","--n-column","N","--input",
                input(TABLE.replaceAll("\\t[123]00\\t","\tNA\t")));
    }

    @Test void optionalCaseControlFields() throws IOException {
        Path d=run(0,"single","--input",input(TABLE.replace("\t0.4\t","\t-9\t")),
                "--trait","cc","--n-column","absent");
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("invalid optional ALT_FREQ"));
        assertTrue(Files.readAllLines(d.resolve("weights.tsv")).get(1).endsWith("\tNA"));
    }

    @Test void plinkMissingAlleleAndPaddedChromosome() throws IOException {
        String q=input("CHR SNP BP BETA SE P\n01 a 20 -0.5 0.1 0.01\n");
        String f=input("CHR SNP A1 A2 MAF\n1 a 0 G 0.3\n");
        String map=input("CHR\tSTART\tEND\nchr1\t1\t20\n");
        var d=run(0,"plink","--assoc",q,"--freq",f,"--n","200","--blocks",map);
        assertTrue(Files.exists(d.resolve("posteriors.tsv")));
        assertFalse(Files.exists(d.resolve("plink.score")));
        assertFalse(Files.exists(d.resolve("weights.tsv")));
        var failed=run(2,"plink","--assoc",q,"--freq",f,"--blocks",map);
        assertFalse(Files.readString(failed.resolve("WARNINGS.md")).contains("--n-column"));
    }

    @Test void priorUsesFirstRecordOnly() throws IOException {
        var d=run(0,"prior","--input",input("SNPID\tSE\tN\ns\t0.1\t100\ns\t0.3\t50\nt\t0.2\t25\n"),
                "--h2","0.5","--pi","0.1","--n-column","N");
        var row=Files.readAllLines(d.resolve("prior.tsv")).get(1).split("\t");
        assertEquals("2",row[2]);
        assertEquals("1",row[3]);
        assertEquals(Math.sqrt(2.5),Double.parseDouble(row[4]),1e-12);
    }

    @Test void missingInputsSkipAndInvalidInputsFail() throws IOException {
        String table=input(TABLE);
        run(3,"single","--input",tmp.resolve("absent").toString(),"--trait","cc");
        run(3,"single","--input",table,"--blocks",tmp.resolve("absent").toString(),"--trait","cc");
        run(2,"single","--input",table,"--trait","quant");
        run(2,"single","--input",table,"--trait","cc","--recalc","false");
        run(2,"single","--input",table,"--trait","cc","--filter","99");
        run(2,"single","--input",table,"--trait","quant","--n","300","--n-column","N");
        run(2,"single","--input",table,"--trait","quant","--n","0");
        run(2,"single","--input",table,"--trait","other");
    }
}
