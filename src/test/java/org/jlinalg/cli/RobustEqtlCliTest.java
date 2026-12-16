/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class RobustEqtlCliTest {
    @TempDir Path tmp;
    private static final String SITE = "variant\tchromosome\tposition\teffect_allele\tother_allele\nv1\t2\t3000000\tA\tT\n";
    private static final String HEADER = "id\tfold\texpression\tv1\n";
    private static final String INPUT = HEADER + "a\t1\t1.2\t0\nb\t2\t-3\t1\nc\t3\t2.4\t0\nd\t4\t2.9\t1\n";

    private void check(String panel, String sites, String engine, int code, String diagnostic) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"case"), out = dir.resolve("out");
        Files.writeString(dir.resolve("samples.tsv"),panel);
        Files.writeString(dir.resolve("variants.tsv"),sites);
        var err = new ByteArrayOutputStream();
        try (PrintStream log = new PrintStream(err)) {
            assertEquals(code,RobustEqtlCli.run(new String[]{"--input",dir.resolve("samples.tsv").toString(),
                    "--variants",dir.resolve("variants.tsv").toString(),"--engine",engine,"--region","test",
                    "--gene","demo","--chr","2","--tss","2000000","--out",out.toString()},log,log),err::toString);
        }
        String text = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(text.contains(code == 2 ? "FAIL2" : "SKIP3"),text);
        assertTrue(text.contains(diagnostic),text);
        assertTrue(err.toString().contains(diagnostic));
        assertFalse(Files.exists(out.resolve("results.tsv")));
        assertFalse(Files.exists(out.resolve("folds.tsv")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void requiresAnExplicitMethodEvenWhenNoRuntimeIsInstalled() throws Exception {
        check(INPUT,SITE,"combined",2,"Choose released or robustbase");
    }

    @Test void boundariesAndDependencyGuidance() throws Exception {
        check(INPUT,SITE,"released",3,"MASS and sfsmisc 1.1-20");
        check(INPUT,SITE.replace("3000000","1000000"),"robustbase",3,"robustbase 0.99-4-1");
        check(INPUT,SITE.replace("3000000","3000001"),"released",2,"No variants within");
        check(INPUT,SITE.replace("3000000","999999"),"released",2,"No variants within");
        check(INPUT,SITE.replace("\t2\t","\t3\t"),"released",2,"No variants within");
    }

    @Test void checksFoldCoverageAndTrainingVariation() throws Exception {
        check(INPUT.replace("d\t4","d\t3"),SITE,"released",2,"four nonempty folds");
        check(INPUT.replace("d\t4","d\t5"),SITE,"released",2,"folds 1 through 4");
        check(INPUT.replace("2.9\t1","2.9\t0"),SITE,"released",2,"No complete cis variant");
        check(INPUT.replace("2.9\t1","2.9\tNA"),SITE,"released",2,"No complete cis variant");
    }

    @Test void refusesDamagedSamplesOrDosages() throws Exception {
        check(INPUT.replace("d\t4","a\t4"),SITE,"robustbase",2,"Repeated sample ID");
        check(INPUT.replace("2.9\t1","2.9\t2.01"),SITE,"robustbase",2,"dosages in [0,2]");
        check(INPUT.replace("2.9\t1","2.9\tNaN"),SITE,"robustbase",2,"finite dosage");
        check(INPUT.replace("2.9\t1","NA\t1"),SITE,"robustbase",2,"finite expression");
    }

    @Test void checksVariantAndAlleleIdentity() throws Exception {
        check(INPUT,SITE.replace("A\tT","A\ta"),"released",2,"allele coding");
        check(INPUT,SITE+"v1\t2\t3000000\tT\tA\n","released",2,"duplicate variant IDs");
        check(INPUT,SITE.replace("v1","v2"),"released",2,"annotated variant IDs");
    }

    // First released variant from the paired direct-R control in docs/literature/robust-eqtl.
    private static final String FITS = """
            index\tfold\tn\tbeta\tse\tt\tstat\tp
            1\t1\t144\t0.2979510147054344\t0.16904331010051946\t1.7625720564053178\t2.9487562370879057\t0.0881238474533864
            1\t2\t144\t0.27388312994654285\t0.1869248393333932\t1.4652045759314716\t2.1349683559581325\t0.14618270148961293
            1\t3\t144\t0.4146901669564834\t0.18211758342202658\t2.2770462860552536\t4.984307830629381\t0.027143556465570703
            1\t4\t144\t0.5416675565917521\t0.17324409278862585\t3.1266148696489044\t9.479131982319025\t0.002495245598973322
            """;

    private Path combine(String contents) throws IOException {
        Path dir = Files.createTempDirectory(tmp,"stats");
        Files.writeString(dir.resolve("fits.tsv"),contents);
        var site = new RobustEqtlCli.Site("v1",1,200000,"A","G");
        RobustEqtlCli.writeResults(dir,dir,"DLPFC","demo",true,List.of(site),
                new int[]{48,48,48,48},192,new ArrayList<>());
        return dir;
    }

    @Test void releasePreservesFStatisticAndCombinesSummaryStandardErrors() throws Exception {
        Path dir = combine(FITS);
        var rows = Files.readAllLines(dir.resolve("folds.tsv"));
        assertEquals(5,rows.size());
        assertTrue(rows.get(1).contains("\tsfsmisc_F\t2.9487562370879057\t"));
        var estimates = Files.readAllLines(dir.resolve("results.tsv")).get(1).split("\t");
        assertEquals("v1",estimates[2]);
        assertEquals(0.38412399145879234,Double.parseDouble(estimates[7]),1e-14);
        assertEquals(0.08870647970512326,Double.parseDouble(estimates[8]),1e-14);
        assertEquals(1.489191261356827e-5,Double.parseDouble(estimates[9]),1e-16);
    }

    @Test void rejectsIncompleteDuplicateAndInvalidFits() {
        assertThrows(IOException.class,() -> combine(FITS.substring(0,FITS.indexOf("1\t4\t"))));
        assertThrows(IOException.class,() -> combine(FITS.replace("1\t4\t","1\t1\t")));
        assertThrows(IOException.class,() -> combine(FITS.replace("144\t0.297","145\t0.297")));
        assertThrows(IOException.class,() -> combine(FITS.replace("0.16904331010051946","0")));
        assertThrows(IOException.class,() -> combine(FITS.replace("0.0881238474533864","NaN")));
    }
}
