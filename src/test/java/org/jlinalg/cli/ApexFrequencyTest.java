/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ApexFrequencyTest {
    @TempDir Path root;
    private static final String RESULTS = "gene\tbuild\tvariant\n";
    private static final String METAL = "MarkerName\tAllele1\tAllele2\tFreq1\n";
    private static final String LEAD = "G\tGRCh38\t1:100:A:C\n";
    private static final String FREQ = "1:100:A:C\tC\tA\t0.25\n";

    private Path file(String name, String text) throws IOException {
        Path path = root.resolve(name);
        if (!name.endsWith(".gz")) return Files.writeString(path,text);
        try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
            stream.write(text.getBytes(UTF_8));
        }
        return path;
    }

    private String run(int expected, Path results, Path metal, String scope, Path out) {
        var args = new ArrayList<>(List.of("frequencies","--results",results.toString(),
                "--metal",metal.toString(),"--build","GRCh38","--out",out.toString()));
        if (scope != null) args.addAll(List.of("--scope",scope));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,ApexQtlCli.run(args.toArray(String[]::new),console,console),log::toString);
        }
        String message = log.toString(UTF_8);
        if (expected != 0) assertTrue(message.contains(expected == 3 ? "SKIP3" : "FAIL2"),message);
        return message;
    }

    private void reject(int expected, Path results, Path metal, String scope) {
        Path out = root.resolve(UUID.randomUUID().toString());
        run(expected,results,metal,scope,out);
        assertFalse(Files.exists(out.resolve("annotated.tsv")));
        assertFalse(Files.exists(out.resolve("unused.tsv")));
    }

    private static void check(String row, String original, double eaf, String alignment) {
        assertTrue(row.startsWith(original + "\t"),row);
        String[] extra = row.substring(original.length()+1).split("\t",-1);
        assertEquals(2,extra.length,row);
        assertEquals(eaf,Double.parseDouble(extra[0]),1e-12,row);
        assertEquals(alignment,extra[1],row);
    }

    @Test void preservesPaddedNotesAndTinyTailsAndRejectsPaddedKeys() throws IOException {
        Path results = file("results.tsv",RESULTS.stripTrailing()+"\tnote\n"+LEAD.stripTrailing()+"\t extra \n");
        Path metal = file("metal.tsv",METAL+"1:100:C:A\tA\tC\t0.999999999999999999\n");
        Path out = root.resolve("tails");
        run(0,results,metal,"variant",out);
        String record = Files.readAllLines(out.resolve("annotated.tsv")).get(1);
        assertTrue(record.endsWith("\t\" extra \"\t1E-18\tSWAPPED"),record);
        reject(2,file("padded.tsv",RESULTS+LEAD.replace("1:100"," 1:100")),metal,"variant");
    }

    @Test void geneScopeKeepsLeadOrderQuotedFieldsAndUnmatchedResults() throws IOException {
        // SH3RF2 rank 2: S4 gives frequency for T, whereas the joint effect allele is C.
        String header = "gene\tbuild\tvariant\tjoint_p\tnote";
        String a = "ENSG00000156463\tGRCh38\t5:146012884:T:C\t1.14975e-07\t\"rank\t2\"";
        String b = "OTHER\tGRCh38\t5:146012884:T:C\tNA\tsecond gene";
        String c = "THIRD\tGRCh38\t5:146012884:T:C\t0.3\tunmatched";
        Path results = file("leads.tsv.gz",String.join("\n",header,a,b,c)+"\n");
        Path metal = file("pooled.tsv.gz",METAL.stripTrailing()+"\tbuild\n"
                +"OTHER|5:146012884:C:T\tc\tt\t.2\tGRCh38\n"
                +"ENSG00000156463|5:146012884:C:T\tt\tc\t0.381\tGRCh38\n"
                +"EXTRA|5:200:A:G\tG\tA\t.4\tGRCh38\n");
        Path out = root.resolve("joined");
        String log = run(0,results,metal,"gene",out);
        var rows = Files.readAllLines(out.resolve("annotated.tsv"));
        assertEquals(4,rows.size());
        assertEquals(header+"\tmetal_eaf\tmetal_alignment",rows.get(0));
        check(rows.get(1),a,.619,"SWAPPED");
        check(rows.get(2),b,.2,"DIRECT");
        assertEquals(c+"\tNA\tMISSING",rows.get(3));
        var unused = Files.readAllLines(out.resolve("unused.tsv"));
        assertEquals(2,unused.size());
        assertTrue(unused.get(1).contains("5:200:A:G"));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.lines().anyMatch(s -> !s.isBlank() && !s.startsWith("#") && log.contains(s)),log);
    }

    @Test void variantScopeReusesPooledNativeMetalFrequencyAcrossGenes() throws IOException {
        String header = "MARKER\tALLELE1\tALLELE2\tEFFECT\tPVALUE\tN\tSTDERR\tFREQ\tSTRAND\n";
        Path a = file("a.tsv",header+"1:100:A:C\tA\tC\t.2\t-\t100\t.2\t.2\t+\n");
        Path b = file("b.tsv",header+"1:100:A:C\tC\tA\t.1\t-\t100\t.1\t.6\t+\n");
        Path pooled = root.resolve("pooled"), out = root.resolve("annotated");
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(0,MetalNative.run(new String[]{"--scheme","stderr","--inputs",a.toString(),
                    b.toString(),"--out",pooled.toString()},console,console),log::toString);
        }
        String reverse = "H\tGRCh38\t1:100:C:A";
        Path results = file("results.tsv",RESULTS+LEAD+reverse+"\n");
        run(0,results,pooled.resolve("primary.tsv"),"variant",out);
        var rows = Files.readAllLines(out.resolve("annotated.tsv"));
        // A has frequency (25 * .2 + 100 * .4) / 125, irrespective of equal N.
        check(rows.get(1),LEAD.stripTrailing(),.64,"SWAPPED");
        check(rows.get(2),reverse,.36,"DIRECT");
        run(2,results,pooled.resolve("primary.tsv"),"variant",out);
        assertEquals(rows,Files.readAllLines(out.resolve("annotated.tsv")));
    }

    @Test void distinguishesMultiallelicSitesAndUsesExplicitPalindromicAndIndelAlleles() throws IOException {
        String pal = "G\tGRCh38\t1:100:A:T", indel = "G\tGRCh38\t1:101:AT:A";
        Path results = file("results",RESULTS+LEAD+pal+"\n"+indel+"\n");
        Path metal = file("metal",METAL+"1:101:A:AT\tat\ta\t1\n1:100:T:A\tT\tA\t0\n"+FREQ);
        Path out = root.resolve("out");
        run(0,results,metal,"variant",out);
        var rows = Files.readAllLines(out.resolve("annotated.tsv"));
        check(rows.get(1),LEAD.stripTrailing(),.25,"DIRECT");
        check(rows.get(2),pal,0,"DIRECT");
        check(rows.get(3),indel,0,"SWAPPED");
    }

    @Test void noOverlapAndAbsentInputsAreSkipped() throws IOException {
        Path results = file("results",RESULTS+LEAD), metal = file("metal",METAL+"H|"+FREQ);
        reject(3,results,metal,"gene");
        reject(3,root.resolve("absent"),metal,"gene");
        reject(3,results,root.resolve("absent"),"gene");
    }

    @Test void rejectsAmbiguousScopeAllelesDuplicatesAndMixedAssemblies() throws IOException {
        Path results = file("results",RESULTS+LEAD), metal = file("metal",METAL+FREQ);
        reject(2,results,metal,null);
        reject(2,results,metal,"gene");
        reject(2,results,file("wrong-scope",METAL+"G|"+FREQ),"variant");
        for (String row : List.of(LEAD,"G\tGRCh38\t1:100:C:A\n","H\tGRCh37\t1:100:A:C\n"))
            reject(2,file("bad-results",RESULTS+LEAD+row),metal,"variant");
        for (String row : List.of(FREQ,"1:100:C:A\tA\tC\t.75\n","1:200:A:C\tT\tG\t.1\n"))
            reject(2,results,file("bad-metal",METAL+FREQ+row),"variant");
        reject(2,results,file("wrong-build",METAL.stripTrailing()+"\tbuild\n"+FREQ.stripTrailing()+"\tGRCh37\n"),"variant");
    }

    @Test void refusesInvalidFrequenciesEvenAfterAnAdmissibleMatch() throws IOException {
        Path results = file("results",RESULTS+LEAD);
        for (String invalid : List.of("NaN","Infinity","-0.001","1.001","0x1p-2","0.2oops"))
            reject(2,results,file("metal",METAL+FREQ+"1:101:G:C\tG\tC\t"+invalid+"\n"),"variant");
    }
}
