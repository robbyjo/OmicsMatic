/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SnpPolisherCliTest {
    @TempDir Path temp;
    final ByteArrayOutputStream log = new ByteArrayOutputStream();
    static final String HEAD = "probeset_id\tsnpid\tn_AA\tn_AB\tn_BB\tn_NC\tFLD\tHomFLD\tHetSO\tHomRO\tmin_genotype_p\n";
    static final String GOOD = "a\tx\t10\t6\t3\t1\t3.6\t7\t-0.1\t-0.9\t1e-6\n";
    static final String MONO = "b\tx\t19\t0\t0\t1\tNA\tNA\tNA\t0.6\t1\n";
    static final String NMH = "c\tx\t0\t2\t17\t1\tNA\tNA\tNA\t0.3\t1\n";
    static final String SAMPLE = "sample_id\tcall_rate\theterozygosity_z\tsex_discordant\tpca_outlier\n";
    static final String VAR = "snpid\tcall_rate\tmaf\thwe_p\n";

    int run(String... args) {
        var p = new PrintStream(log);
        return SnpPolisherCli.run(args,p,p);
    }
    Path out(String name) { return temp.resolve("out").resolve(name); }
    String write(String name,String text) throws IOException {
        return Files.writeString(temp.resolve(name),text).toString();
    }
    int classify(String rows) throws IOException {
        return run("classify","--input",write("in.tsv",HEAD+rows),"--out",temp.resolve("out").toString());
    }
    int screen(String samples,String variants) throws IOException {
        return run("study-qc","--samples",write("s.tsv",SAMPLE+samples),"--variants",write("v.tsv",VAR+variants),
                "--out",temp.resolve("out").toString());
    }
    List<String> values(String key) throws IOException {
        try (var table = AnalysisFileSupport.open(out("Ps.performance.txt"),key)) {
            return table.getRecords().stream().map(row -> row.get(key)).toList();
        }
    }
    void category(String row,String category) throws IOException {
        assertEquals(0,classify(row),log::toString);
        assertEquals(List.of(category),values("ConversionType"));
    }
    void invalid(String row) throws IOException {
        assertEquals(2,classify(row));
        assertFalse(Files.exists(out("Ps.performance.txt")));
        assertTrue(Files.readString(out("WARNINGS.md")).contains("FAIL2"));
    }

    @Test void help() { assertEquals(0,run("--help")); }
    @Test void unknownOperation() { assertEquals(2,run("call")); }
    @Test void missingFile() {
        assertEquals(3,run("classify","--input",temp.resolve("absent").toString(),"--out",temp.resolve("out").toString()));
        assertTrue(log.toString().contains("SKIP3"));
    }
    @Test void thresholdsInclusive() throws IOException {
        category(GOOD,"PolyHighResolution");
        assertEquals(List.of("95"),values("CR"));
        assertEquals(List.of("12"),values("nMinorAllele"));
    }
    @Test void publishedExample() throws IOException {
        category("AX-11481545\tAffx-27771153\t3112\t3383\t870\t57\t8.1936\t17.9734\t0.45\t2.5716\t1\n",
                "PolyHighResolution");
        assertEquals(List.of("5123"),values("nMinorAllele"));
        assertEquals(99.232012934519,Double.parseDouble(values("CR").get(0)),1e-11);
        assertEquals(List.of("1"),values("BestandRecommended"));
    }
    @Test void classPriority() throws IOException {
        assertEquals(0,classify(MONO+NMH+GOOD));
        assertEquals(List.of("0","0","1"),values("BestProbeset"));
        assertEquals(List.of("probeset_id","a"),Files.readAllLines(out("recommended.ps")));
    }
    @Test void oneCluster() throws IOException { category(MONO,"MonoHighResolution"); }
    @Test void twoClusters() throws IOException { category(NMH,"NoMinorHom"); }
    @Test void singletonAllele() throws IOException {
        category(NMH.replace("\t2\t17","\t1\t18"),"MonoHighResolution");
    }
    @Test void twoHomozygotes() throws IOException {
        category("d\ty\t12\t0\t7\t1\tNA\t8\tNA\t0.3\t1\n","PolyHighResolution");
    }
    @Test void lowCR() throws IOException {
        category(GOOD.replace("\t1\t3.6","\t2\t3.6"),"CallRateBelowThreshold");
        assertEquals(List.of("1"),values("BestProbeset"));
        assertEquals(List.of("0"),values("BestandRecommended"));
    }
    @Test void lowHom() throws IOException { category(NMH.replace("0.3","0.29"),"Other"); }
    @Test void lowFLD() throws IOException { category(GOOD.replace("3.6","3.59"),"Other"); }
    @Test void otvStrict() throws IOException { category(GOOD.replace("-0.1","-0.3"),"Other"); }
    @Test void candidateOTV() throws IOException { category(GOOD.replace("-0.1","-0.31"),"OTV"); }
    @Test void twoFailures() throws IOException {
        category(GOOD.replace("-0.1","-0.4").replace("\t1\t3.6","\t2\t3.6"),"Other");
    }
    @Test void frequencyException() throws IOException {
        category(GOOD.replace("-0.9","-1.1").replace("1e-6","0"),"UnexpectedGenotypeFreq");
    }
    @Test void identifierTie() throws IOException {
        assertEquals(0,classify(GOOD.replace("a\t","z\t")+GOOD));
        assertEquals(List.of("0","1"),values("BestProbeset"));
    }
    @Test void empty() throws IOException { invalid(""); }
    @Test void duplicatedProbe() throws IOException { invalid(GOOD+GOOD); }
    @Test void unsupportedClusters() throws IOException { invalid(GOOD.replace("10\t6\t3","0\t19\t0")); }
    @Test void negativeCounts() throws IOException { invalid(GOOD.replace("10\t","-1\t")); }
    @Test void missingThreeClusterMetric() throws IOException { invalid(GOOD.replace("3.6","NA")); }
    @Test void invalidMetric() throws IOException { invalid(GOOD.replace("3.6","Inf")); }
    @Test void invalidFrequencyP() throws IOException { invalid(GOOD.replace("1e-6","2")); }
    @Test void studyBoundaries() throws IOException {
        assertEquals(0,screen("a\t.95\t10\t0\t0\nb\t.94\t10.1\t1\t1\n","u\t.95\t.005\t1e-30\nv\t.94\t.004\t9.999e-31\n"));
        var samples = Files.readAllLines(out("samples.tsv"));
        assertTrue(samples.get(1).endsWith("\t1\t."));
        assertTrue(samples.get(2).endsWith("low_call_rate,high_heterozygosity,sex_discordant,pca_outlier"));
        var variants = Files.readAllLines(out("variants.tsv"));
        assertTrue(variants.get(1).endsWith("\t1\t."));
        assertTrue(variants.get(2).endsWith("low_call_rate,low_maf,low_hwe_p"));
    }
    @Test void badVariantRollsBackSamples() throws IOException {
        assertEquals(2,screen("a\t1\t0\t0\t0\n","x\t.97\t.501\t1\n"));
        assertFalse(Files.exists(out("samples.tsv")));
    }
    @Test void flagsBinary() throws IOException {
        assertEquals(2,screen("a\t1\t0\t2\t0\n","x\t.97\t.5\t1\n"));
    }
    @Test void ratesNotPercentages() throws IOException {
        assertEquals(2,screen("a\t95\t0\t0\t0\n","x\t.97\t.5\t1\n"));
    }
    @Test void noOverwrite() throws IOException {
        assertEquals(0,classify(GOOD));
        assertEquals(2,classify(MONO));
        assertEquals(List.of("PolyHighResolution"),values("ConversionType"));
    }
}
