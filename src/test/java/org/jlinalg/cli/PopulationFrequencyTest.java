/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.index.IndexFactory;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.variant.vcf.VCFCodec;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PopulationFrequencyTest {
    @TempDir Path tmp;
    private static final String PANELS = "population\tsource\trelease\tgenome_build\tvcf\tindex\tac\tan\taf\n";
    private static final String HEADER = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
            + "##FILTER=<ID=LowQual,Description=\"Synthetic filter\">\n"
            + "##INFO=<ID=AC_afr,Number=A,Type=Integer,Description=\"ALT counts\">\n"
            + "##INFO=<ID=AN_afr,Number=1,Type=Integer,Description=\"Allele number\">\n"
            + "##INFO=<ID=AF_afr,Number=A,Type=Float,Description=\"ALT frequencies\">\n"
            + "##INFO=<ID=EUR_AF,Number=A,Type=Float,Description=\"ALT frequencies\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String COUNTS = "AC_afr\tAN_afr\t.";
    private static final String BOTH = "AC_afr\tAN_afr\tAF_afr";
    private static final String MULTI = "chr1\t100\t.\tA\tC,G\t.\tPASS\t"
            + "AC_afr=2,15;AN_afr=20;AF_afr=0.1,0.75;EUR_AF=0.03,0.17\n";
    private static final String ZERO = "chr1\t130\t.\tA\tT\t.\tPASS\tAC_afr=0;AN_afr=100;AF_afr=0\n";

    private static String panel(String file, String index, String tags) {
        return "afr\tgnomAD\t2.1.1\tGRCh37\t"+file+"\t"+index+"\t"+tags+"\n";
    }

    private Path run(int expected, String name, String variants, String panels) throws Exception {
        Path query = Files.writeString(tmp.resolve(name+"-query.tsv"),"variant_id\n"+variants);
        Path spec = Files.writeString(tmp.resolve(name+"-panels.tsv"),PANELS+panels);
        Path dir = tmp.resolve(name);
        String[] args = {"population-frequency","--input",query.toString(),"--panels",spec.toString(),
                "--profile","annotate","--build","GRCh37","--out",dir.toString()};
        var message = new ByteArrayOutputStream();
        try (var out = new PrintStream(message,true,StandardCharsets.UTF_8)) {
            assertEquals(expected,StudyStatsCli.run(args,out,out),message::toString);
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(marker),message::toString);
            try (var files = Files.walk(dir)) {
                assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv")), "Partial results published");
            }
        }
        return dir;
    }

    private static List<Map<String,String>> rows(Path dir) throws Exception {
        var records = new ArrayList<Map<String,String>>();
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var in = Files.newBufferedReader(dir.resolve("frequencies.tsv")); var table = format.parse(in)) {
            assertEquals(List.of("variant_id","population","allele_count","allele_number","filter","genome_build"),
                    table.getHeaderNames().subList(0,6));
            for (var record : table) records.add(record.toMap());
        }
        return records;
    }

    private static Map<String,String> find(List<Map<String,String>> rows, String key, String population) {
        var matches = rows.stream().filter(r -> key.equals(r.get("variant_id"))
                && population.equals(r.get("population"))).toList();
        assertEquals(1,matches.size(),key+" "+population);
        return matches.get(0);
    }

    @Test void multipleAltsAreMatchedByAlleleAndFrequencyOnlyDoesNotInventCounts() throws Exception {
        Files.writeString(tmp.resolve("panel.vcf"),HEADER+MULTI);
        var rows = rows(run(0,"multi","1:100:A:G\n1:100:A:C\n",panel("panel.vcf",".",BOTH)
                + "EUR\t1000G\tphase3\tGRCh37\tpanel.vcf\t.\t.\t.\tEUR_AF\n"));
        assertEquals(4,rows.size());
        var g = find(rows,"1:100:A:G","afr");
        assertEquals("OK",g.get("status"));
        assertEquals("GRCh37",g.get("genome_build"));
        assertEquals("PASS",g.get("filter"));
        assertEquals("15",g.get("allele_count"));
        assertEquals("20",g.get("allele_number"));
        assertEquals(0.75,Double.parseDouble(g.get("alt_frequency")));
        assertEquals("2",find(rows,"1:100:A:C","afr").get("allele_count"));
        var eur = find(rows,"1:100:A:G","EUR");
        assertEquals("OK",eur.get("status"));
        assertEquals(".",eur.get("allele_count"));
        assertEquals(".",eur.get("allele_number"));
        assertEquals(0.17,Double.parseDouble(eur.get("alt_frequency")));
        assertEquals(0.03,Double.parseDouble(find(rows,"1:100:A:C","EUR").get("alt_frequency")));
    }

    @Test void countsOnlyDistinguishExplicitZeroFromMissingAndFiltered() throws Exception {
        Files.writeString(tmp.resolve("counts.vcf"),HEADER
                + "chr1\t110\t.\tC\tT\t.\tPASS\tAC_afr=3;AN_afr=8\n"
                + "chr1\t120\t.\tT\tC\t.\tLowQual\tAC_afr=1;AN_afr=8\n"+ZERO);
        var rows = rows(run(0,"counts","1:110:C:T\n1:110:T:C\n1:120:T:C\n1:130:A:T\n1:140:A:T\n",
                panel("counts.vcf",".",COUNTS)));
        assertEquals(5,rows.size());
        assertEquals(0.375,Double.parseDouble(find(rows,"1:110:C:T","afr").get("alt_frequency")));
        assertEquals("ALLELE_MISMATCH",find(rows,"1:110:T:C","afr").get("status"));
        var filtered = find(rows,"1:120:T:C","afr");
        assertEquals("FILTERED",filtered.get("status"));
        assertEquals("LowQual",filtered.get("filter"));
        var zero = find(rows,"1:130:A:T","afr");
        assertEquals("OK",zero.get("status"));
        assertEquals("0",zero.get("allele_count"));
        assertEquals(0.0,Double.parseDouble(zero.get("alt_frequency")));
        var absent = find(rows,"1:140:A:T","afr");
        assertEquals("NOT_FOUND",absent.get("status"));
        assertTrue(List.of(".","NA").contains(absent.get("alt_frequency")));
    }

    @Test void plainGzipAndIndexedBgzfAgreeIncludingAnOverlappingDeletion() throws Exception {
        Path plain = Files.writeString(tmp.resolve("panel.vcf"),HEADER
                + "chr1\t99\t.\tGA\tG\t.\tPASS\tAC_afr=3;AN_afr=20;AF_afr=0.15\n"+MULTI+ZERO);
        Path bg = tmp.resolve("panel.vcf.gz");
        try (var out = new BlockCompressedOutputStream(bg.toFile())) { Files.copy(plain,out); }
        IndexFactory.createTabixIndex(bg,new VCFCodec(),TabixFormat.VCF,null).writeBasedOnFeaturePath(bg);
        try (var out = new GZIPOutputStream(Files.newOutputStream(tmp.resolve("plain.vcf.gz")))) {
            Files.copy(plain,out);
        }
        String variants = "1:130:A:T\n1:100:A:G\n1:99:GA:G\n1:100:A:T\n1:150:G:A\n";
        var sequential = rows(run(0,"sequential",variants,panel("panel.vcf",".",BOTH)));
        assertEquals(5,sequential.size());
        assertEquals("3",find(sequential,"1:99:GA:G","afr").get("allele_count"));
        assertEquals("15",find(sequential,"1:100:A:G","afr").get("allele_count"));
        assertEquals("ALLELE_MISMATCH",find(sequential,"1:100:A:T","afr").get("status"));
        assertEquals(sequential,rows(run(0,"gzip",variants,panel("plain.vcf.gz",".",BOTH))));
        assertEquals(sequential,rows(run(0,"indexed",variants,panel("panel.vcf.gz","panel.vcf.gz.tbi",BOTH))));
    }

    @Test void repeatedExactMatchesAreAmbiguous() throws Exception {
        Files.writeString(tmp.resolve("duplicate.vcf"),HEADER+MULTI+MULTI);
        run(2,"duplicate","1:100:A:G\n",panel("duplicate.vcf",".",BOTH));
    }

    @ParameterizedTest @ValueSource(strings={"-1","21","1.5"})
    void rejectsInvalidAlleleCountsAfterAValidRow(String ac) throws Exception {
        Files.writeString(tmp.resolve("bad.vcf"),HEADER+MULTI
                + "chr1\t115\t.\tG\tA\t.\tPASS\tAC_afr="+ac+";AN_afr=20\n");
        run(2,"bad","1:100:A:G\n1:115:G:A\n",panel("bad.vcf",".",COUNTS));
    }

    @Test void rejectsScalarInfoForAMultiallelicSite() throws Exception {
        Files.writeString(tmp.resolve("scalar.vcf"),HEADER.replace("AC_afr,Number=A","AC_afr,Number=1")
                + MULTI.replace("AC_afr=2,15","AC_afr=2"));
        run(2,"scalar","1:100:A:G\n",panel("scalar.vcf",".",COUNTS));
    }

    @Test void refusesConflictingBuild() throws Exception {
        Files.writeString(tmp.resolve("panel.vcf"),HEADER+MULTI);
        run(2,"build","1:100:A:G\n",panel("panel.vcf",".",COUNTS).replace("GRCh37","GRCh38"));
    }

    @Test void absentReferenceSkipsWithoutPublishingOtherPopulations() throws Exception {
        Files.writeString(tmp.resolve("panel.vcf"),HEADER+MULTI);
        run(3,"missing","1:100:A:G\n",panel("panel.vcf",".",BOTH)
                + "EUR\t1000G\tphase3\tGRCh37\tmissing.vcf\t.\t.\t.\tEUR_AF\n");
    }
}
